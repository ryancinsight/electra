//! Sparse LU with Markowitz ordering and threshold pivoting.
use super::{DirectFactor, Matrix, MnaError, dense, front};
use crate::analysis::mna::system::rank::{Independent, independent};
use std::{cmp::Reverse, collections::BinaryHeap};

/// A pivot must reach this fraction of the largest magnitude left in its row.
pub(super) const THRESHOLD: f64 = 0.1;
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
const FRONT_COUNT: usize = 4;

pub(in crate::analysis::mna) struct Pivot {
    pub row: usize,
    pub column: usize,
    pub value: f64,
    /// Entries of the pivot row in columns eliminated later.
    pub upper: Vec<(usize, f64)>,
    /// Rows updated by this pivot, with their multipliers.
    pub lower: Vec<(usize, f64)>,
}

/// One row under elimination: a part sorted by column, then recent fill in any order.
pub(super) struct Line {
    pub entries: Vec<(usize, f64)>,
    sorted: usize,
}
impl Line {
    /// A row whose entries are sorted by column.
    pub fn new(entries: Vec<(usize, f64)>) -> Self {
        let sorted = entries.len();
        Self { entries, sorted }
    }
    fn find(&self, column: usize) -> Option<usize> {
        let (sorted, fill) = self.entries.split_at(self.sorted);
        match sorted.binary_search_by_key(&column, |entry| entry.0) {
            Ok(at) => Some(at),
            Err(_) => fill
                .iter()
                .position(|entry| entry.0 == column)
                .map(|at| at + self.sorted),
        }
    }
    /// Drop eliminated columns and sort the fill into place.
    fn compact(&mut self, gone: &[bool]) {
        let fill = self.entries.len() > self.sorted;
        self.entries.retain(|entry| !gone[entry.0]);
        if fill {
            // A stable sort takes the sorted part as one run.
            self.entries.sort_by_key(|entry| entry.0);
        }
        self.sorted = self.entries.len();
    }
}

/// Sparse factor for resistive networks with sources of any supported kind.
///
/// Networks close to a tree, such as rails, ladders and wire lattices, factor
/// with little fill. The iterative solvers can stall on the same circuits,
/// because their conditioning grows with the square of the rail length.
///
/// ```
/// use electra_circuit::{direct::SparseLu, parse};
/// let circuit = parse("V1 in 0 9\nR1 in tap 1k\nR2 tap 0 2k").unwrap();
/// let point = circuit.operating_point_direct::<SparseLu>(Default::default()).unwrap();
/// assert!((point.probes.volts[2].1.into_base() - 6.).abs() < 1e-12);
/// ```
pub struct SparseLu {
    pivots: Vec<Pivot>,
    /// Factor on each unknown. Empty when the columns are not scaled.
    scale: Vec<f64>,
    work: Vec<f64>,
}

fn allocation<T>(_: T) -> MnaError {
    MnaError::Backend("sparse factor allocation failed")
}

pub(super) fn zeros(n: usize) -> Result<Vec<f64>, MnaError> {
    let mut values = Vec::new();
    values.try_reserve_exact(n).map_err(allocation)?;
    values.resize(n, 0.);
    Ok(values)
}

/// Sum repeated coordinates and drop entries that cancel exactly.
pub(in crate::analysis::mna) fn merge(row: &mut Vec<(usize, f64)>) {
    row.sort_unstable_by_key(|entry| entry.0);
    row.dedup_by(|next, kept| {
        let same = next.0 == kept.0;
        if same {
            kept.1 += next.1;
        }
        same
    });
    row.retain(|entry| entry.1 != 0.);
}

fn magnitude(row: &[(usize, f64)]) -> f64 {
    row.iter().fold(0., |m, entry| m.max(entry.1.abs()))
}

impl SparseLu {
    pub(in crate::analysis::mna) fn eliminate(
        rows: &[Vec<(usize, f64)>],
    ) -> Result<Vec<Pivot>, MnaError> {
        let n = rows.len();
        let mut active: Vec<Line> = rows.iter().map(|row| Line::new(row.clone())).collect();
        let floor: Vec<f64> = rows
            .iter()
            .map(|row| 4. * f64::EPSILON * magnitude(row))
            .collect();
        // Removal is lazy, so that a hub joined to many leaves costs little work
        // per leaf: entries of eliminated columns stay in a row, and finished rows
        // stay in a column list, until the next merge. The counts are exact.
        let mut columns = vec![Vec::new(); n];
        let mut row_count: Vec<usize> = rows.iter().map(Vec::len).collect();
        let mut column_count = vec![0_usize; n];
        let mut gone = vec![false; n];
        for (i, row) in rows.iter().enumerate() {
            for &(j, _) in row {
                columns[j].push(i);
                column_count[j] += 1;
            }
        }
        let mut queue: BinaryHeap<_> = rows
            .iter()
            .enumerate()
            .map(|(i, row)| Reverse((row.len(), i)))
            .collect();
        let mut done = vec![false; n];
        let mut pivots = Vec::with_capacity(n);
        let mut kept = Vec::with_capacity(CANDIDATES);
        // The current pivot row by column, and the columns met in a row that takes fill.
        let mut scattered = vec![(0_f64, false); n];
        let mut met = vec![usize::MAX; n];
        let mut stored: usize = row_count.iter().sum();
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
                dense::eliminate(&mut active, rows, columns, &floor, &mut pivots)?;
                break;
            }
            kept.clear();
            let mut best: Option<(usize, f64, usize, usize)> = None;
            while kept.len() < CANDIDATES {
                let Some(Reverse((count, i))) = queue.pop() else {
                    break;
                };
                // Counts are updated by pushing a new record, so older ones are stale.
                if done[i] || count != row_count[i] || kept.contains(&(count, i)) {
                    continue;
                }
                kept.push((count, i));
                active[i].compact(&gone);
                let limit = THRESHOLD * magnitude(&active[i].entries);
                // An acceptable diagonal keeps the pattern of a passive network symmetric,
                // so its fill stays that of a minimum degree order.
                let diagonal = active[i].find(i).filter(|&at| {
                    let size = active[i].entries[at].1.abs();
                    size >= limit && size > floor[i]
                });
                let eligible = match diagonal {
                    Some(at) => &active[i].entries[at..=at],
                    None => &active[i].entries[..],
                };
                for &(j, value) in eligible {
                    let size = value.abs();
                    if size < limit || size <= floor[i] {
                        continue;
                    }
                    let cost = (count - 1) * (column_count[j] - 1);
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
            if fronts && kept[0].0 > FRONT_COUNT {
                fronts = false;
                let rows: Vec<usize> = (0..n).filter(|&i| !done[i]).collect();
                if rows.len() >= FRONT_ORDER
                    && front::eliminate(&active, &rows, &gone, &floor, &mut pivots)?
                {
                    break;
                }
            }
            for &(count, i) in kept.iter().filter(|(_, i)| *i != row) {
                queue.push(Reverse((count, i)));
            }
            done[row] = true;
            stored -= row_count[row];
            let mut upper = std::mem::take(&mut active[row].entries);
            let at = upper
                .iter()
                .position(|entry| entry.0 == column)
                .ok_or(MnaError::Backend("sparse pivot is missing"))?;
            let value = upper.remove(at).1;
            for &(j, _) in &upper {
                column_count[j] -= 1;
            }
            gone[column] = true;
            for &(j, y) in &upper {
                scattered[j] = (y, true);
            }
            let mut lower = Vec::new();
            for i in std::mem::take(&mut columns[column]) {
                if done[i] {
                    continue;
                }
                let line = &mut active[i];
                let Some(at) = line.find(column) else {
                    continue;
                };
                let factor = line.entries[at].1 / value;
                lower.push((i, factor));
                row_count[i] -= 1;
                stored -= 1;
                if upper.len() * SHORT < line.entries.len() {
                    // Short pivot row: update a long row in place and append its fill.
                    for &(j, y) in &upper {
                        if let Some(at) = line.find(j) {
                            line.entries[at].1 -= factor * y;
                        } else {
                            line.entries.push((j, -factor * y));
                            columns[j].push(i);
                            column_count[j] += 1;
                            row_count[i] += 1;
                            stored += 1;
                        }
                    }
                    if line.entries.len() - line.sorted > FILL.max(line.sorted.isqrt()) {
                        line.compact(&gone);
                    }
                    queue.push(Reverse((row_count[i], i)));
                    continue;
                }
                if line.entries.len() > 2 * row_count[i] {
                    line.compact(&gone);
                }
                // Subtract through the scattered pivot row. Other columns subtract zero.
                let mut shared = 0;
                for (j, x) in &mut line.entries {
                    let (y, here) = scattered[*j];
                    *x -= factor * y;
                    shared += usize::from(here);
                }
                if shared < upper.len() {
                    for &(j, _) in &line.entries {
                        met[j] = i;
                    }
                    for &(j, y) in upper.iter().filter(|entry| met[entry.0] != i) {
                        line.entries.push((j, -factor * y));
                        columns[j].push(i);
                        column_count[j] += 1;
                        row_count[i] += 1;
                        stored += 1;
                    }
                    // Another pivot can fill the same row again.
                    for &(j, _) in &line.entries {
                        met[j] = usize::MAX;
                    }
                }
                queue.push(Reverse((row_count[i], i)));
            }
            for &(j, _) in &upper {
                scattered[j] = (0., false);
            }
            pivots.push(Pivot {
                row,
                column,
                value,
                upper,
                lower,
            });
        }
        Ok(pivots)
    }

    /// Solve for the right-hand side held in `work`, writing to `solution`.
    fn substitute(&mut self, solution: &mut [f64]) {
        for p in &self.pivots {
            let lead = self.work[p.row];
            for &(i, factor) in &p.lower {
                self.work[i] -= factor * lead;
            }
        }
        for p in self.pivots.iter().rev() {
            let known: f64 = p.upper.iter().map(|&(j, v)| v * solution[j]).sum();
            solution[p.column] = (self.work[p.row] - known) / p.value;
        }
    }
}

impl DirectFactor for SparseLu {
    const MAX_ORDER: usize = 1 << 24;
    const PROVES_RANK: bool = true;

    fn factor(matrix: Matrix<'_>) -> Result<Self, MnaError> {
        let n = matrix.order();
        let mut rows = Vec::new();
        rows.try_reserve_exact(n).map_err(allocation)?;
        rows.resize_with(n, Vec::new);
        matrix.for_each_entry(|i, j, v| rows[i].push((j, v)));
        let (pivots, scale) = if matrix.0.controlled {
            let Independent { pivots, scale } = independent(rows)?;
            (pivots, scale)
        } else {
            rows.iter_mut().for_each(merge);
            (Self::eliminate(&rows)?, Vec::new())
        };
        Ok(Self {
            pivots,
            scale,
            work: zeros(n)?,
        })
    }

    fn solve_into(&mut self, rhs: &[f64], solution: &mut [f64]) -> Result<(), MnaError> {
        if rhs.len() != self.work.len() || solution.len() != rhs.len() {
            return Err(MnaError::Backend("sparse factor order mismatch"));
        }
        self.work.copy_from_slice(rhs);
        self.substitute(solution);
        for (value, scale) in solution.iter_mut().zip(&self.scale) {
            *value *= scale;
        }
        if solution.iter().all(|v| v.is_finite()) {
            Ok(())
        } else {
            Err(MnaError::Arithmetic)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic integers in -3..=3, about half of them zero.
    fn draw(seed: &mut u64) -> i64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        if *seed & 1 == 0 {
            0
        } else {
            ((*seed >> 20) % 7) as i64 - 3
        }
    }

    /// Integer determinant by cofactors.
    fn determinant(m: &[Vec<i64>]) -> i64 {
        if m.is_empty() {
            return 1;
        }
        (0..m.len())
            .filter(|&j| m[0][j] != 0)
            .map(|j| {
                let minor: Vec<Vec<i64>> = m[1..]
                    .iter()
                    .map(|row| [&row[..j], &row[j + 1..]].concat())
                    .collect();
                let sign = if j % 2 == 0 { 1 } else { -1 };
                sign * m[0][j] * determinant(&minor)
            })
            .sum()
    }

    #[test]
    fn uneven_mesh_fills_like_a_minimum_degree_order() {
        // Conductances of a square mesh, with a small load on every node.
        let (n, mut seed) = (60, 0x9e37_79b9_7f4a_7c15);
        let mut rows = vec![Vec::new(); n * n];
        for k in 0..n * n {
            rows[k].push((k, 0.01));
            for (inside, next) in [(k % n + 1 < n, k + 1), (k + n < n * n, k + n)] {
                if inside {
                    let g = (4 + draw(&mut seed)) as f64;
                    rows[k].extend([(k, g), (next, -g)]);
                    rows[next].extend([(next, g), (k, -g)]);
                }
            }
        }
        rows.iter_mut().for_each(merge);
        let pivots = SparseLu::eliminate(&rows).unwrap();
        assert!(pivots.iter().all(|p| p.row == p.column));
        // SuperLU with multiple minimum degree stores 51 thousand off the diagonal.
        let upper: usize = pivots.iter().map(|p| p.upper.len()).sum();
        assert!(upper < 70_000, "{upper}");
    }

    /// Factor of a matrix taken as one dense block.
    fn all_dense(rows: &[Vec<(usize, f64)>]) -> Result<Vec<Pivot>, MnaError> {
        let mut active: Vec<Line> = rows.iter().map(|row| Line::new(row.clone())).collect();
        let floor: Vec<f64> = rows
            .iter()
            .map(|row| 4. * f64::EPSILON * magnitude(row))
            .collect();
        let all: Vec<usize> = (0..rows.len()).collect();
        let mut pivots = Vec::new();
        dense::eliminate(&mut active, all.clone(), all, &floor, &mut pivots)?;
        Ok(pivots)
    }

    /// Orders around the panel and tile sizes, with and without one dependent row.
    #[test]
    fn dense_blocks_of_every_size_solve_and_detect_a_dependent_row() {
        let mut seed = 0x9e37_79b9_7f4a_7c15;
        for n in [31, 47, 48, 49, 97, 150, 310] {
            for dependent in [false, true] {
                let mut m: Vec<Vec<f64>> = (0..n)
                    .map(|_| (0..n).map(|_| draw(&mut seed) as f64).collect())
                    .collect();
                if dependent {
                    m[n / 2] = (0..n).map(|j| m[0][j] - m[n - 1][j]).collect();
                }
                let want: Vec<f64> = (0..n).map(|_| draw(&mut seed) as f64).collect();
                let rhs: Vec<f64> = m
                    .iter()
                    .map(|row| row.iter().zip(&want).map(|(a, x)| a * x).sum())
                    .collect();
                let mut rows: Vec<Vec<(usize, f64)>> = m
                    .iter()
                    .map(|row| row.iter().copied().enumerate().collect())
                    .collect();
                rows.iter_mut().for_each(merge);
                let singular = dependent;
                match all_dense(&rows) {
                    Err(MnaError::RankDeficient) => assert!(singular, "{n}"),
                    Err(error) => panic!("{n}: {error}"),
                    Ok(pivots) => {
                        // Rounding can hide a dependent row of a large block; the last
                        // pivot is then at rounding level.
                        if singular {
                            let least = pivots.iter().map(|p| p.value.abs()).fold(1., f64::min);
                            assert!(least < 1e-9, "{n} {least}");
                            continue;
                        }
                        let mut factor = SparseLu {
                            pivots,
                            scale: Vec::new(),
                            work: vec![0.; n],
                        };
                        let mut got = vec![0.; n];
                        factor.solve_into(&rhs, &mut got).unwrap();
                        for (a, b) in got.iter().zip(&want) {
                            assert!((a - b).abs() < 1e-8, "{n} {a} {b}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn random_matrices_match_exact_rank_and_solution() {
        let mut seed = 0x9e37_79b9_7f4a_7c15;
        let (mut singular, mut regular) = (0, 0);
        for case in 0..20_000 {
            let n = 2 + case % 5;
            let m: Vec<Vec<i64>> = (0..n)
                .map(|_| (0..n).map(|_| draw(&mut seed)).collect())
                .collect();
            let want: Vec<f64> = (0..n).map(|_| draw(&mut seed) as f64).collect();
            let mut rows: Vec<Vec<(usize, f64)>> = m
                .iter()
                .map(|row| row.iter().map(|&v| v as f64).enumerate().collect())
                .collect();
            rows.iter_mut().for_each(merge);
            let rhs: Vec<f64> = rows
                .iter()
                .map(|row| row.iter().map(|&(j, v)| v * want[j]).sum())
                .collect();
            let sparse = SparseLu::eliminate(&rows);
            // The dense elimination alone must reach the same verdict and solution.
            for result in [sparse, all_dense(&rows)] {
                match result {
                    Err(error) => {
                        assert!(matches!(error, MnaError::RankDeficient));
                        assert_eq!(determinant(&m), 0, "{m:?}");
                        singular += 1;
                    }
                    Ok(pivots) => {
                        assert_ne!(determinant(&m), 0, "{m:?}");
                        let mut factor = SparseLu {
                            pivots,
                            scale: Vec::new(),
                            work: vec![0.; n],
                        };
                        let mut got = vec![0.; n];
                        factor.solve_into(&rhs, &mut got).unwrap();
                        for (a, b) in got.iter().zip(&want) {
                            assert!((a - b).abs() < 1e-9, "{m:?}");
                        }
                        regular += 1;
                    }
                }
            }
        }
        assert!(singular > 1000 && regular > 1000);
    }
}
