//! Elimination of the dense block that is left when a sparse factor has filled in.
use super::sparse::{Line, Pivot, THRESHOLD, zeros};
use crate::analysis::mna::MnaError;

/// Pivots collected before they update the rows below.
const PANEL: usize = 48;
/// Columns updated together, so that the panel stays in cache.
const TILE: usize = 256;
/// Pivots applied in one pass over a row.
const GROUP: usize = 4;

/// Square block by rows. `rows` and `columns` hold the matrix index at each position.
struct Block {
    order: usize,
    values: Vec<f64>,
    rows: Vec<usize>,
    columns: Vec<usize>,
}

/// Eliminate the rows in `rows`, whose entries all lie in `columns`, and append the pivots.
///
/// The rules for a pivot are those of the sparse part: the diagonal when it reaches the
/// threshold of its row, otherwise the largest entry, and never a value below the row's floor.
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
    // Position of each column of the matrix within the block.
    let mut place = vec![usize::MAX; floor.len()];
    for (at, &j) in columns.iter().enumerate() {
        place[j] = at;
    }
    let mut block = Block {
        order,
        values: zeros(size)?,
        rows,
        columns,
    };
    for (row, &i) in block.values.chunks_exact_mut(order).zip(&block.rows) {
        for (j, value) in std::mem::take(&mut active[i].entries) {
            if place[j] != usize::MAX {
                row[place[j]] = value;
            }
        }
    }
    let mut start = 0;
    while start < order {
        let end = (start + PANEL).min(order);
        block.factor_panel(start, end, floor, &mut place)?;
        block.update(start, end);
        start = end;
    }
    block.collect(pivots);
    Ok(())
}

/// Subtract the multiples in `row[start..start + pivots]` of the panel rows from the
/// columns `from..to` of `row`.
fn subtract(row: &mut [f64], panel: &[f64], start: usize, pivots: usize, from: usize, to: usize) {
    let order = row.len();
    let (left, right) = row.split_at_mut(from);
    let target = &mut right[..to - from];
    let factors = &left[start..start + pivots];
    let source = |k: usize| &panel[k * order + from..k * order + to];
    let mut k = 0;
    while k + GROUP <= pivots {
        let f: [f64; GROUP] = std::array::from_fn(|g| factors[k + g]);
        let [a, b, c, d]: [&[f64]; GROUP] = std::array::from_fn(|g| source(k + g));
        for ((((x, a), b), c), d) in target.iter_mut().zip(a).zip(b).zip(c).zip(d) {
            *x -= f[0] * a + f[1] * b + f[2] * c + f[3] * d;
        }
        k += GROUP;
    }
    for (k, factor) in factors.iter().enumerate().skip(k) {
        for (x, a) in target.iter_mut().zip(source(k)) {
            *x -= factor * a;
        }
    }
}

impl Block {
    fn swap_columns(&mut self, a: usize, b: usize, place: &mut [usize]) {
        if a != b {
            for row in self.values.chunks_exact_mut(self.order) {
                row.swap(a, b);
            }
            self.columns.swap(a, b);
            place[self.columns[a]] = a;
            place[self.columns[b]] = b;
        }
    }
    /// Turn the entries `start..end` of a row into multipliers of the finished pivots
    /// there. `panel` holds the pivot rows.
    fn multipliers(row: &mut [f64], panel: &[f64], start: usize, end: usize) {
        let order = row.len();
        for k in start..end {
            let pivot = &panel[(k - start) * order..][..order];
            let factor = row[k] / pivot[k];
            row[k] = factor;
            for (x, y) in row[k + 1..end].iter_mut().zip(&pivot[k + 1..end]) {
                *x -= factor * y;
            }
        }
    }
    /// Choose the pivots of the rows `start..end` and prepare these rows.
    fn factor_panel(
        &mut self,
        start: usize,
        end: usize,
        floor: &[f64],
        place: &mut [usize],
    ) -> Result<(), MnaError> {
        let order = self.order;
        for k in start..end {
            let (above, below) = self.values.split_at_mut(k * order);
            let row = &mut below[..order];
            let panel = &above[start * order..];
            Self::multipliers(row, panel, start, k);
            subtract(row, panel, start, k - start, k, order);
            let (at, largest) = row[k..]
                .iter()
                .enumerate()
                .fold((0, 0_f64), |best, (at, v)| {
                    if v.abs() > best.1 {
                        (at, v.abs())
                    } else {
                        best
                    }
                });
            let index = self.rows[k];
            // Later pivots change this row by multiples of what is left of it, so a row
            // at rounding level stays there.
            if largest <= floor[index] {
                return Err(MnaError::RankDeficient);
            }
            let diagonal = place[index];
            let usable = (k..order).contains(&diagonal) && {
                let size = row[diagonal].abs();
                size >= THRESHOLD * largest && size > floor[index]
            };
            self.swap_columns(k, if usable { diagonal } else { k + at }, place);
        }
        Ok(())
    }
    /// Subtract the pivot rows `start..end` from every row below.
    fn update(&mut self, start: usize, end: usize) {
        let order = self.order;
        let (above, below) = self.values.split_at_mut(end * order);
        let panel = &above[start * order..];
        for row in below.chunks_exact_mut(order) {
            Self::multipliers(row, panel, start, end);
        }
        for from in (end..order).step_by(TILE) {
            let to = (from + TILE).min(order);
            for row in below.chunks_exact_mut(order) {
                subtract(row, panel, start, end - start, from, to);
            }
        }
    }
    fn collect(self, pivots: &mut Vec<Pivot>) {
        let first = pivots.len();
        let entry = |(&index, &value): (&usize, &f64)| (value != 0.).then_some((index, value));
        for (k, row) in self.values.chunks_exact(self.order).enumerate() {
            for (pivot, &factor) in pivots[first..].iter_mut().zip(row) {
                if factor != 0. {
                    pivot.lower.push((self.rows[k], factor));
                }
            }
            pivots.push(Pivot {
                row: self.rows[k],
                column: self.columns[k],
                value: row[k],
                upper: self.columns[k + 1..]
                    .iter()
                    .zip(&row[k + 1..])
                    .filter_map(entry)
                    .collect(),
                lower: Vec::new(),
            });
        }
    }
}
