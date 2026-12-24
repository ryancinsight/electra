//! Elimination of a dense block: a front, or what is left when a sparse factor has filled in.
use super::kernel::{self, Packed, multipliers};
use super::sparse::{Line, Pivot, THRESHOLD, zeros};
use crate::analysis::mna::MnaError;

/// Pivots collected before they update the rows below.
const PANEL: usize = 64;
/// Square block by rows. The first `pivots` rows and columns may be eliminated.
/// `rows` and `columns` hold the matrix index at each position.
pub(super) struct Block {
    pub order: usize,
    pub pivots: usize,
    pub values: Vec<f64>,
    pub rows: Vec<usize>,
    pub columns: Vec<usize>,
}

/// Eliminate the rows in `rows`, whose entries all lie in `columns`, and append the pivots.
/// A row is paired with the column at the same position.
pub(super) fn eliminate(
    active: &mut [Line],
    rows: Vec<usize>,
    columns: Vec<usize>,
    floor: &[f64],
    pivots: &mut Vec<Pivot>,
) -> Result<(), MnaError> {
    let order = rows.len();
    let size = order
        .checked_mul(order)
        .ok_or(MnaError::Backend("sparse factor allocation failed"))?;
    let mut place = vec![usize::MAX; floor.len()];
    for (at, &j) in columns.iter().enumerate() {
        place[j] = at;
    }
    let mut values = zeros(size)?;
    for (row, &i) in values.chunks_exact_mut(order).zip(&rows) {
        for (j, value) in std::mem::take(&mut active[i].entries) {
            if place[j] != usize::MAX {
                row[place[j]] = value;
            }
        }
    }
    let mut block = Block {
        order,
        pivots: order,
        values,
        rows,
        columns,
    };
    block.eliminate(floor, true)?;
    if block.pivots < order {
        return Err(MnaError::RankDeficient);
    }
    block.collect(pivots);
    Ok(())
}

/// Subtract the multiples held in `row[start..]` of the rows in `panel` from the columns
/// `from..` of `row`.
fn subtract(row: &mut [f64], panel: &[f64], start: usize, from: usize) {
    let order = row.len();
    let (left, target) = row.split_at_mut(from);
    let factors = &left[start..start + panel.len() / order];
    let mut rows = panel.chunks_exact(4 * order);
    let mut groups = factors.chunks_exact(4);
    for (four, f) in rows.by_ref().zip(groups.by_ref()) {
        let [a, b, c, d] = std::array::from_fn(|g| &four[g * order + from..(g + 1) * order]);
        for ((((x, a), b), c), d) in target.iter_mut().zip(a).zip(b).zip(c).zip(d) {
            *x -= f[0] * a + f[1] * b + f[2] * c + f[3] * d;
        }
    }
    for (pivot, f) in rows.remainder().chunks_exact(order).zip(groups.remainder()) {
        for (x, a) in target.iter_mut().zip(&pivot[from..]) {
            *x -= f * a;
        }
    }
}

impl Block {
    /// Eliminate as many pivot rows as possible and set `pivots` to their number. The rows
    /// below keep their multipliers and what is left.
    ///
    /// The pivot rules are those of the sparse part: the paired column when it reaches the
    /// threshold of its row, otherwise the largest pivot column that does, and never a value
    /// below the row's floor. A row without one waits behind the other pivot rows, and is
    /// tried again after them.
    pub fn eliminate(&mut self, floor: &[f64], parallel: bool) -> Result<(), MnaError> {
        let order = self.order;
        // Position of the column paired with each pivot row.
        let mut place: Vec<usize> = (0..self.pivots).collect();
        let mut packed = Packed::default();
        let mut start = 0;
        // Rows from here to `pivots` wait. `tried` is the progress when they were last tried.
        let mut limit = self.pivots;
        let mut tried = 0;
        loop {
            let end = self.factor_panel(start, &mut limit, floor, &mut place);
            let (above, below) = self.values.split_at_mut(end * order);
            let panel = &above[start * order..];
            packed
                .load(panel, order, end)
                .map_err(|_| MnaError::Backend("sparse factor allocation failed"))?;
            kernel::update(below, order, panel, &packed, start, parallel);
            start = end;
            if start == limit {
                if limit == self.pivots || start == tried {
                    break;
                }
                tried = start;
                limit = self.pivots;
            }
        }
        self.pivots = start;
        Ok(())
    }

    fn swap_rows(&mut self, a: usize, b: usize) {
        if a != b {
            let (a, b) = (a.min(b), a.max(b));
            let (head, tail) = self.values.split_at_mut(b * self.order);
            head[a * self.order..][..self.order].swap_with_slice(&mut tail[..self.order]);
            self.rows.swap(a, b);
        }
    }

    fn swap_columns(&mut self, a: usize, b: usize, place: &mut [usize]) {
        if a != b {
            for row in self.values.chunks_exact_mut(self.order) {
                row.swap(a, b);
            }
            self.columns.swap(a, b);
            for at in place {
                if *at == a {
                    *at = b;
                } else if *at == b {
                    *at = a;
                }
            }
        }
    }

    /// Choose up to `PANEL` pivots from row `start` on, prepare their rows, and return the
    /// end of the panel. A row without a pivot moves to `limit`, which then drops by one.
    fn factor_panel(
        &mut self,
        start: usize,
        limit: &mut usize,
        floor: &[f64],
        place: &mut [usize],
    ) -> usize {
        let order = self.order;
        let mut before = Vec::with_capacity(order);
        let mut k = start;
        while k < *limit && k < start + PANEL {
            let (above, below) = self.values.split_at_mut(k * order);
            let row = &mut below[..order];
            before.clear();
            before.extend_from_slice(row);
            let panel = &above[start * order..];
            multipliers(row, panel, start);
            subtract(row, panel, start, k);
            let largest = row[k..].iter().fold(0_f64, |m, v| m.max(v.abs()));
            let floor = floor[self.rows[k]];
            let usable = |size: f64| size > floor && size >= THRESHOLD * largest;
            let paired = place[k];
            let column = if paired >= k && usable(row[paired].abs()) {
                paired
            } else {
                let (at, size) =
                    row[k..self.pivots]
                        .iter()
                        .enumerate()
                        .fold((0, 0_f64), |best, (at, v)| {
                            if v.abs() > best.1 {
                                (at, v.abs())
                            } else {
                                best
                            }
                        });
                if !usable(size) {
                    // Undo the panel, which `update` applies to all rows below it.
                    row.copy_from_slice(&before);
                    *limit -= 1;
                    self.swap_rows(k, *limit);
                    place.swap(k, *limit);
                    continue;
                }
                k + at
            };
            self.swap_columns(k, column, place);
            k += 1;
        }
        k
    }

    /// Append the pivots with their entries that are not zero.
    pub fn collect(&self, pivots: &mut Vec<Pivot>) {
        let first = pivots.len();
        let later = |k: usize, row: &[f64]| {
            let entries = self.columns[k + 1..].iter().zip(&row[k + 1..]);
            // Exact zeros are common in small fronts. Count first, so that no space is lost.
            let count = entries.clone().filter(|entry| *entry.1 != 0.).count();
            let mut upper = Vec::with_capacity(count);
            upper.extend(
                entries
                    .filter(|entry| *entry.1 != 0.)
                    .map(|(&j, &value)| (j, value)),
            );
            upper
        };
        let rows = self.values.chunks_exact(self.order);
        for (k, row) in rows.clone().take(self.pivots).enumerate() {
            pivots.push(Pivot {
                row: self.rows[k],
                column: self.columns[k],
                value: row[k],
                upper: later(k, row),
                lower: Vec::new(),
            });
        }
        let pivots = &mut pivots[first..];
        let mut counts = vec![0_usize; self.pivots];
        for (i, row) in rows.clone().enumerate() {
            for (count, &factor) in counts.iter_mut().zip(&row[..i.min(self.pivots)]) {
                *count += usize::from(factor != 0.);
            }
        }
        for (pivot, count) in pivots.iter_mut().zip(counts) {
            pivot.lower.reserve_exact(count);
        }
        for ((i, row), &name) in rows.enumerate().zip(&self.rows) {
            for (pivot, &factor) in pivots.iter_mut().zip(&row[..i.min(self.pivots)]) {
                if factor != 0. {
                    pivot.lower.push((name, factor));
                }
            }
        }
    }
}
