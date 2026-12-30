//! Elimination in Markowitz order with threshold pivoting.
use super::{Factors, Part, Pivot, Rows, rows::allocation, rows::filled};
use crate::MnaError;
use crate::analysis::mna::direct::{dense, front};
use electra_network::CompactEntry;
use std::collections::BTreeSet;

/// A pivot must reach this fraction of the largest magnitude left in its row.
pub(in crate::analysis::mna::direct) const THRESHOLD: f64 = 0.1;
/// Rows of least count compared before each elimination step.
const CANDIDATES: usize = 4;
/// A row this many times longer than the pivot row is searched, not merged.
const SHORT: usize = 16;
/// Least fill kept unsorted at the end of a long row before it is sorted into place.
/// The limit grows with the square root of the row, so that a hub stays cheap.
const FILL: usize = 64;
/// Least order of a remaining block that is eliminated as a dense one.
const DENSE_ORDER: usize = 32;
/// Such a block has at least one entry in this many.
const DENSE_SHARE: usize = 3;
/// Least number of rows worth a separate order and dense fronts.
const FRONT_ORDER: usize = 200;
/// Longest pivot row that is always eliminated here. Sources, chains and trees need no more.
const FRONT_COUNT: u32 = 4;

/// One row under elimination: a part sorted by column, then recent fill in any order.
pub(in crate::analysis::mna::direct) struct Line {
    pub entries: Vec<CompactEntry>,
    sorted: usize,
}

impl Line {
    /// A row whose entries are sorted by column.
    pub fn new(entries: Vec<CompactEntry>) -> Self {
        let sorted = entries.len();
        Self { entries, sorted }
    }

    fn find(&self, column: u32) -> Option<usize> {
        let (sorted, fill) = self.entries.split_at(self.sorted);
        match sorted.binary_search_by_key(&column, |entry| entry.index()) {
            Ok(at) => Some(at),
            Err(_) => fill
                .iter()
                .position(|entry| entry.index() == column)
                .map(|at| at + self.sorted),
        }
    }

    /// Drop eliminated columns and sort the fill into place.
    fn compact(&mut self, gone: &[bool]) {
        let fill = self.entries.len() > self.sorted;
        self.entries.retain(|entry| !gone[entry.index() as usize]);
        if fill {
            // A stable sort takes the sorted part as one run.
            self.entries.sort_by_key(|entry| entry.index());
        }
        self.sorted = self.entries.len();
    }
}

/// Rows that hold each column, in the order they joined it. All columns share one
/// allocation.
struct Columns {
    /// First and last link of each column.
    ends: Vec<[u32; 2]>,
    /// A row and the next link.
    links: Vec<[u32; 2]>,
    /// First link given back by an eliminated column.
    free: u32,
    counts: Vec<u32>,
}

/// Marks the end of a list.
const NONE: u32 = u32::MAX;

impl Columns {
    fn new(rows: &Rows) -> Result<Self, MnaError> {
        let mut columns = Self {
            ends: filled(rows.len(), [NONE; 2])?,
            links: Vec::new(),
            free: NONE,
            counts: filled(rows.len(), 0)?,
        };
        let most = rows.entries().len();
        columns.links.try_reserve(most).map_err(allocation)?;
        for (i, row) in rows.iter().enumerate() {
            for entry in row {
                columns.push(entry.index(), i as u32)?;
            }
        }
        Ok(columns)
    }

    fn push(&mut self, column: u32, row: u32) -> Result<(), MnaError> {
        let link = if self.free == NONE {
            let link = u32::try_from(self.links.len()).unwrap_or(NONE);
            if link == NONE {
                return Err(allocation(()));
            }
            self.links.push([row, NONE]);
            link
        } else {
            let link = self.free;
            self.free = std::mem::replace(&mut self.links[link as usize], [row, NONE])[1];
            link
        };
        let [first, last] = &mut self.ends[column as usize];
        if *first == NONE {
            *first = link;
        } else {
            self.links[*last as usize][1] = link;
        }
        *last = link;
        self.counts[column as usize] += 1;
        Ok(())
    }

    /// Remove the first row of an eliminated column.
    fn pop(&mut self, column: u32) -> Option<usize> {
        let link = self.ends[column as usize][0];
        if link == NONE {
            return None;
        }
        let [row, next] = std::mem::replace(&mut self.links[link as usize], [NONE, self.free]);
        self.free = link;
        self.ends[column as usize][0] = next;
        Some(row as usize)
    }
}

/// The current pivot row by column.
#[derive(Clone, Copy)]
struct Cell {
    value: f64,
    /// One where the pivot row has an entry, else zero.
    here: u32,
    /// Last row that takes fill and holds the column.
    met: u32,
}

const EMPTY: Cell = Cell {
    value: 0.,
    here: 0,
    met: NONE,
};

/// Queue key that sorts by count, then by row.
fn key(count: u32, row: usize) -> u64 {
    u64::from(count) << 32 | row as u64
}

fn magnitude(row: &[CompactEntry]) -> f64 {
    let sizes = row.iter().map(|entry| entry.value().abs());
    sizes.fold(0., |m, size| {
        if !m.is_finite() || !size.is_finite() {
            f64::NAN
        } else if size > m {
            size
        } else {
            m
        }
    })
}

/// Rows ready for elimination, and the size at which an entry of each counts as rounding.
pub(super) fn prepare(rows: &Rows) -> (Vec<Line>, Vec<f64>) {
    let line = |row: &[CompactEntry]| Line::new(row.to_vec());
    let floor = |row: &[CompactEntry]| 4. * f64::EPSILON * magnitude(row);
    (
        rows.iter().map(line).collect(),
        rows.iter().map(floor).collect(),
    )
}

/// Factor merged rows, or report that they are dependent.
pub(in crate::analysis::mna) fn eliminate(rows: Rows) -> Result<Factors, MnaError> {
    if rows.entries().iter().any(|e| !e.value().is_finite()) {
        return Err(MnaError::Arithmetic);
    }
    let n = rows.len();
    let (mut active, floor) = prepare(&rows);
    // Removal is lazy, so that a hub joined to many leaves costs little work
    // per leaf: entries of eliminated columns stay in a row, and finished rows
    // stay in a column list, until the next merge. The counts are exact.
    let mut columns = Columns::new(&rows)?;
    let mut row_count: Vec<u32> = rows.iter().map(|row| row.len() as u32).collect();
    let mut stored = rows.entries().len();
    drop(rows);
    let mut gone = vec![false; n];
    let mut done = vec![false; n];
    let mut queue: BTreeSet<_> = row_count
        .iter()
        .enumerate()
        .map(|(i, &count)| key(count, i))
        .collect();
    // This loop fills `part`. The blocks at the end add their own parts to `factors`.
    let mut factors = Factors::default();
    let mut part = Part::default();
    part.pivots.try_reserve_exact(n).map_err(allocation)?;
    let mut scattered = vec![EMPTY; n];
    let mut fronts = n >= FRONT_ORDER;
    for step in 0..n {
        let left = n - step;
        if left >= DENSE_ORDER && stored >= left * left / DENSE_SHARE {
            let rows: Vec<usize> = (0..n).filter(|&i| !done[i]).collect();
            // Put each diagonal in place, and other columns in the positions that remain.
            let mut other = (0..n).filter(|&j| done[j] && !gone[j]);
            let columns = rows
                .iter()
                .filter_map(|&i| if gone[i] { other.next() } else { Some(i) })
                .collect();
            dense::eliminate(&mut active, rows, columns, &floor, &mut factors)?;
            break;
        }
        let mut best: Option<(u64, f64, usize, u32)> = None;
        for record in queue.iter().take(CANDIDATES) {
            let (count, i) = ((record >> 32) as u32, *record as u32 as usize);
            if active[i].entries.len() != count as usize || active[i].sorted != count as usize {
                active[i].compact(&gone);
            }
            let limit = THRESHOLD * magnitude(&active[i].entries);
            // An acceptable diagonal keeps the pattern of a passive network symmetric,
            // so its fill stays that of a minimum degree order.
            let diagonal = active[i].find(i as u32).filter(|&at| {
                let size = active[i].entries[at].value().abs();
                size.is_finite() && limit.is_finite() && size >= limit && size > floor[i]
            });
            let eligible = match diagonal {
                Some(at) => &active[i].entries[at..=at],
                None => &active[i].entries[..],
            };
            for entry in eligible {
                let (j, size) = (entry.index(), entry.value().abs());
                if !size.is_finite() || !limit.is_finite() || size < limit || size <= floor[i] {
                    continue;
                }
                let cost = u64::from(count - 1) * u64::from(columns.counts[j as usize] - 1);
                if best.is_none_or(|(c, s, ..)| cost < c || (cost == c && size > s)) {
                    best = Some((cost, size, i, j));
                }
            }
            if best.is_some_and(|(cost, ..)| cost == 0) {
                break;
            }
        }
        let Some((_, _, row, column)) = best else {
            return Err(MnaError::RankDeficient);
        };
        // Once no short row is left, eliminate the rest through dense fronts.
        if fronts
            && queue
                .first()
                .is_some_and(|record| (record >> 32) as u32 > FRONT_COUNT)
        {
            fronts = false;
            let rows: Vec<usize> = (0..n).filter(|&i| !done[i]).collect();
            if rows.len() >= FRONT_ORDER
                && front::eliminate(&active, &rows, &gone, &floor, &mut factors)
            {
                break;
            }
        }
        queue.remove(&key(row_count[row], row));
        done[row] = true;
        stored -= row_count[row] as usize;
        gone[column as usize] = true;
        let mut value = None;
        let (start, first) = (part.upper.len(), part.lower.len());
        for entry in std::mem::take(&mut active[row].entries) {
            if entry.index() == column {
                value = Some(entry.value());
            } else {
                columns.counts[entry.index() as usize] -= 1;
                scattered[entry.index() as usize] = Cell {
                    value: entry.value(),
                    here: 1,
                    met: NONE,
                };
                part.upper.push(entry.index(), entry.value());
            }
        }
        let value = value.ok_or(MnaError::Backend("sparse pivot is missing"))?;
        let upper = part.upper.from(start);
        while let Some(i) = columns.pop(column) {
            if done[i] {
                continue;
            }
            let line = &mut active[i];
            let Some(at) = line.find(column) else {
                continue;
            };
            let factor = line.entries[at].value() / value;
            if !factor.is_finite() {
                return Err(MnaError::Arithmetic);
            }
            part.lower.push(i as u32, factor);
            let before = row_count[i];
            row_count[i] -= 1;
            let mut fill = |line: &mut Line, j: usize, y: f64| {
                line.entries.push(CompactEntry::new(j as u32, -factor * y));
                row_count[i] += 1;
                columns.push(j as u32, i as u32)
            };
            if upper.len() * SHORT < line.entries.len() {
                // Short pivot row: update a long row in place and append its fill.
                for (j, y) in upper.iter() {
                    if let Some(at) = line.find(j as u32) {
                        let x = &mut line.entries[at];
                        *x = CompactEntry::new(x.index(), x.value() - factor * y);
                    } else {
                        fill(line, j, y)?;
                    }
                }
                if line.entries.len() - line.sorted > FILL.max(line.sorted.isqrt()) {
                    line.compact(&gone);
                }
            } else {
                if line.entries.len() > 2 * before as usize - 2 {
                    line.compact(&gone);
                }
                // Subtract through the scattered pivot row. Other columns subtract zero.
                let mut shared = 0;
                for x in &mut line.entries {
                    let y = scattered[x.index() as usize];
                    *x = CompactEntry::new(x.index(), x.value() - factor * y.value);
                    shared += y.here;
                }
                if (shared as usize) < upper.len() {
                    for x in &line.entries {
                        scattered[x.index() as usize].met = i as u32;
                    }
                    for (j, y) in upper.iter() {
                        if scattered[j].met != i as u32 {
                            fill(line, j, y)?;
                        }
                    }
                }
            }
            stored = stored + row_count[i] as usize - before as usize;
            if row_count[i] != before {
                queue.remove(&key(before, i));
                queue.insert(key(row_count[i], i));
            }
        }
        for (j, _) in upper.iter() {
            scattered[j] = EMPTY;
        }
        part.pivots.push(Pivot {
            row: row as u32,
            column,
            value,
            upper: upper.len() as u32,
            lower: (part.lower.len() - first) as u32,
        });
    }
    factors.parts.insert(0, part);
    factors.parts.iter_mut().for_each(Part::shrink_to_fit);
    Ok(factors)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn columns_keep_their_order_and_reuse_links_of_eliminated_columns() {
        let entries = |columns: &[usize]| columns.iter().map(|&c| (c, 1.)).collect();
        let rows = Rows::from_lists(&[entries(&[0, 1]), entries(&[0, 1, 2]), entries(&[0, 2])]);
        let mut columns = Columns::new(&rows).unwrap();
        assert_eq!(columns.counts, [3, 2, 2]);
        // Fill joins other columns while the pivot column is still being read.
        assert_eq!(columns.pop(0), Some(0));
        columns.push(2, 0).unwrap();
        assert_eq!(columns.pop(0), Some(1));
        assert_eq!(columns.pop(0), Some(2));
        columns.push(1, 2).unwrap();
        assert_eq!(columns.pop(0), None);
        assert_eq!(columns.links.len(), rows.entries().len());
        let mut left = |column| std::iter::from_fn(|| columns.pop(column)).collect::<Vec<_>>();
        assert_eq!((left(1), left(2)), (vec![0, 1, 2], vec![1, 2, 0]));
    }
}
