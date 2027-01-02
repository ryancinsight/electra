//! Repeated factors of one pattern with new values.
//!
//! The first matrix is ordered and factored by [`eliminate`]. Later ones take the same
//! pivots, so they need neither an ordering nor memory. A pivot that has become too small
//! for its row starts over with a new order.
use super::{Factors, Rows, eliminate, rows::allocation, rows::filled};
use crate::{MnaError, analysis::mna::power_of_two};
use electra_network::CompactEntry;

/// Least pivot of a replayed row over its largest entry. The first order asks for 0.1.
const LEAST: f64 = 1e-3;

/// Matrix with a fixed pattern that collects additive stamps in a fixed order.
pub(crate) struct Pattern {
    /// End of each row in `columns`, after a leading zero.
    ends: Vec<usize>,
    columns: Vec<u32>,
    values: Vec<f64>,
    /// Entry that takes each stamp.
    slots: Vec<u32>,
    /// Position of the next stamp in `slots`.
    next: usize,
    /// Values and position that [`Pattern::restore`] returns to.
    held: (Vec<f64>, usize),
}

impl Pattern {
    /// Prepare for stamps at the zero-based rows and columns that `visit` produces.
    pub fn new(
        order: usize,
        visit: impl FnOnce(&mut dyn FnMut(usize, usize)),
    ) -> Result<Self, MnaError> {
        let mut stamps: Vec<(u32, u32, u32)> = Vec::new();
        visit(&mut |row, column| {
            let at = stamps.len() as u32;
            stamps.push((row as u32, column as u32, at));
        });
        if order > u32::MAX as usize || stamps.len() > u32::MAX as usize {
            return Err(allocation(()));
        }
        stamps.sort_unstable();
        let mut slots = filled(stamps.len(), 0_u32)?;
        let mut ends = filled(order + 1, 0_usize)?;
        let mut columns = Vec::new();
        let mut last = None;
        for &(row, column, at) in &stamps {
            if last != Some((row, column)) {
                last = Some((row, column));
                columns.push(column);
                ends[row as usize + 1] = columns.len();
            }
            slots[at as usize] = columns.len() as u32 - 1;
        }
        for row in 1..=order {
            ends[row] = ends[row].max(ends[row - 1]);
        }
        columns.shrink_to_fit();
        Ok(Self {
            ends,
            values: filled(columns.len(), 0.)?,
            columns,
            slots,
            next: 0,
            held: (Vec::new(), 0),
        })
    }

    /// Set every entry to zero and expect the first stamp again.
    pub fn clear(&mut self) {
        self.values.fill(0.);
        self.next = 0;
    }

    /// Keep the stamps so far for every later matrix.
    pub fn hold(&mut self) {
        self.held.0.clone_from(&self.values);
        self.held.1 = self.next;
    }

    /// Return to the stamps that were held and expect the first one after them.
    pub fn restore(&mut self) {
        self.values.copy_from_slice(&self.held.0);
        self.next = self.held.1;
    }

    /// Set the entries of a row to zero. The stamps to come count from there.
    pub fn clear_row(&mut self, row: usize) {
        self.values[self.ends[row]..self.ends[row + 1]].fill(0.);
    }

    /// Add the next stamp in the order of the first visit.
    #[inline]
    pub fn add(&mut self, value: f64) {
        self.values[self.slots[self.next] as usize] += value;
        self.next += 1;
    }

    /// Multiply rows and columns by powers of two that bring the largest entry of each close
    /// to one, and keep these in `rows` and `columns`. Rounding does not enter.
    ///
    /// The test of a pivot compares it with its row. It cannot tell a small pivot from
    /// rounding if the row is large only because another unknown has a small unit.
    pub fn balance(&mut self, rows: &mut [f64], columns: &mut [f64]) {
        let inverse = |size: f64| {
            if size > 0. {
                power_of_two(size).recip()
            } else {
                1.
            }
        };
        columns.fill(0.);
        for (ends, factor) in self.ends.windows(2).zip(&mut *rows) {
            let entries = &mut self.values[ends[0]..ends[1]];
            *factor = inverse(entries.iter().fold(0., |most, v| v.abs().max(most)));
            for (value, &column) in entries.iter_mut().zip(&self.columns[ends[0]..ends[1]]) {
                *value *= *factor;
                let most = &mut columns[column as usize];
                *most = most.max(value.abs());
            }
        }
        columns.iter_mut().for_each(|size| *size = inverse(*size));
        for (value, &column) in self.values.iter_mut().zip(&self.columns) {
            *value *= columns[column as usize];
        }
    }

    fn row(&self, row: usize) -> (&[u32], &[f64]) {
        let range = self.ends[row]..self.ends[row + 1];
        (&self.columns[range.clone()], &self.values[range])
    }

    /// The entries that are not zero.
    pub(in crate::analysis) fn rows(&self) -> Result<Rows, MnaError> {
        let order = self.ends.len() - 1;
        let mut ends = filled(order + 1, 0_usize)?;
        let mut entries = Vec::new();
        entries
            .try_reserve_exact(self.values.len())
            .map_err(allocation)?;
        for row in 0..order {
            let (columns, values) = self.row(row);
            let kept = columns.iter().zip(values).filter(|entry| *entry.1 != 0.);
            entries.extend(kept.map(|(&column, &value)| CompactEntry::new(column, value)));
            ends[row + 1] = entries.len();
        }
        Ok(Rows::from_parts(ends, entries))
    }
}

/// `L` and `U` by rows in the order of elimination. An index counts eliminated columns.
pub(crate) struct Replay {
    /// Row and column of the matrix that each step eliminates.
    steps: Vec<[u32; 2]>,
    /// Step that eliminates each column.
    place: Vec<u32>,
    /// End of the multipliers and of the row of `U` for each step, after leading zeros.
    ends: Vec<[usize; 2]>,
    index: [Vec<u32>; 2],
    value: [Vec<f64>; 2],
    pivots: Vec<f64>,
    work: Vec<f64>,
}

impl Clone for Replay {
    fn clone(&self) -> Self {
        Self {
            steps: self.steps.clone(),
            place: self.place.clone(),
            ends: self.ends.clone(),
            index: [self.index[0].clone(), self.index[1].clone()],
            value: [self.value[0].clone(), self.value[1].clone()],
            pivots: self.pivots.clone(),
            work: self.work.clone(),
        }
    }

    fn clone_from(&mut self, source: &Self) {
        self.steps.clone_from(&source.steps);
        self.place.clone_from(&source.place);
        self.ends.clone_from(&source.ends);
        self.index[0].clone_from(&source.index[0]);
        self.index[1].clone_from(&source.index[1]);
        self.value[0].clone_from(&source.value[0]);
        self.value[1].clone_from(&source.value[1]);
        self.pivots.clone_from(&source.pivots);
        self.work.clone_from(&source.work);
    }
}

impl Replay {
    /// Factor a matrix and keep its order and the pattern of its fill.
    pub fn new(matrix: &Pattern) -> Result<Self, MnaError> {
        let mut replay = Self::with_order(matrix, &eliminate(matrix.rows()?)?)?;
        if replay.refresh(matrix) {
            Ok(replay)
        } else {
            // The threshold of the first elimination is stricter, so this is an overflow.
            Err(MnaError::Arithmetic)
        }
    }

    fn with_order(matrix: &Pattern, factors: &Factors) -> Result<Self, MnaError> {
        let order = factors.order();
        let steps: Vec<[u32; 2]> = factors.steps().map(|(p, ..)| [p.row, p.column]).collect();
        let mut place = filled(order, 0_u32)?;
        for (at, step) in steps.iter().enumerate() {
            place[step[1] as usize] = at as u32;
        }
        // Entries of `L U`, with those that are zero in this matrix but not in every other.
        let mut ends = vec![[0; 2]];
        let mut index = [Vec::new(), Vec::new()];
        let mut seen = filled(order, u32::MAX)?;
        let mut before = std::collections::BinaryHeap::new();
        for (at, step) in steps.iter().enumerate() {
            let start: [usize; 2] = ends[at];
            let mut meet =
                |place: u32, before: &mut std::collections::BinaryHeap<_>, after: &mut Vec<u32>| {
                    if std::mem::replace(&mut seen[place as usize], at as u32) != at as u32 {
                        match (place as usize).cmp(&at) {
                            std::cmp::Ordering::Less => before.push(std::cmp::Reverse(place)),
                            std::cmp::Ordering::Equal => (),
                            std::cmp::Ordering::Greater => after.push(place),
                        }
                    }
                };
            let [lower, upper] = &mut index;
            let mut fresh = Vec::new();
            for &column in matrix.row(step[0] as usize).0 {
                meet(place[column as usize], &mut before, &mut fresh);
            }
            while let Some(std::cmp::Reverse(pivot)) = before.pop() {
                lower.push(pivot);
                let range = ends[pivot as usize][1]..ends[pivot as usize + 1][1];
                for &place in &upper[range] {
                    meet(place, &mut before, &mut fresh);
                }
            }
            fresh.sort_unstable();
            upper.extend(fresh);
            debug_assert!(start[0] <= lower.len());
            ends.push([lower.len(), upper.len()]);
        }
        index.iter_mut().for_each(Vec::shrink_to_fit);
        Ok(Self {
            value: [filled(index[0].len(), 0.)?, filled(index[1].len(), 0.)?],
            index,
            pivots: filled(order, 0.)?,
            work: filled(order, 0.)?,
            steps,
            place,
            ends,
        })
    }

    /// Factor new values of the same pattern. Returns false if a pivot is no longer usable;
    /// the factors are then not usable either.
    pub fn refresh(&mut self, matrix: &Pattern) -> bool {
        let work = &mut self.work;
        let [lower_index, upper_index] = &self.index;
        let [lower, upper] = &mut self.value;
        for (at, step) in self.steps.iter().enumerate() {
            let [from, to] = [self.ends[at], self.ends[at + 1]];
            // Clear the row before use, so that an early return leaves nothing behind.
            for &place in &lower_index[from[0]..to[0]] {
                work[place as usize] = 0.;
            }
            for &place in &upper_index[from[1]..to[1]] {
                work[place as usize] = 0.;
            }
            work[at] = 0.;
            let (columns, values) = matrix.row(step[0] as usize);
            let mut size = 0_f64;
            for (&column, &value) in columns.iter().zip(values) {
                if !value.is_finite() {
                    return false;
                }
                work[self.place[column as usize] as usize] = value;
                size = size.max(value.abs());
            }
            for k in from[0]..to[0] {
                let pivot = lower_index[k] as usize;
                let factor = work[pivot] / self.pivots[pivot];
                if !factor.is_finite() {
                    return false;
                }
                lower[k] = factor;
                if factor != 0. {
                    let range = self.ends[pivot][1]..self.ends[pivot + 1][1];
                    for (&place, &value) in upper_index[range.clone()].iter().zip(&upper[range]) {
                        work[place as usize] -= factor * value;
                    }
                }
            }
            let pivot = work[at];
            if !pivot.is_finite() {
                return false;
            }
            let mut largest = pivot.abs();
            for k in from[1]..to[1] {
                let value = work[upper_index[k] as usize];
                if !value.is_finite() {
                    return false;
                }
                upper[k] = value;
                largest = largest.max(value.abs());
            }
            // A pivot at the size of rounding means dependent rows. Not a number fails as well.
            let usable = pivot.abs() > 4. * f64::EPSILON * size;
            if !(usable && pivot.abs() >= LEAST * largest && largest.is_finite()) {
                return false;
            }
            self.pivots[at] = pivot;
        }
        true
    }

    /// `x` with `A x = b`.
    pub fn solve(&mut self, b: &[f64], x: &mut [f64]) {
        let work = &mut self.work;
        let known = |part: usize, at: usize, work: &[f64]| {
            let range = self.ends[at][part]..self.ends[at + 1][part];
            let index = self.index[part][range.clone()].iter();
            let terms = index.zip(&self.value[part][range]);
            terms.map(|(&k, v)| v * work[k as usize]).sum::<f64>()
        };
        for (at, step) in self.steps.iter().enumerate() {
            work[at] = b[step[0] as usize] - known(0, at, work);
        }
        for (at, step) in self.steps.iter().enumerate().rev() {
            work[at] = (work[at] - known(1, at, work)) / self.pivots[at];
            x[step[1] as usize] = work[at];
        }
    }

    /// `y` with `transpose(A) y = c`.
    pub fn solve_transpose(&mut self, c: &[f64], y: &mut [f64]) {
        let work = &mut self.work;
        let entries = |part: usize, at: usize| {
            let range = self.ends[at][part]..self.ends[at + 1][part];
            let index = self.index[part][range.clone()].iter();
            index.zip(&self.value[part][range])
        };
        for (value, step) in work.iter_mut().zip(&self.steps) {
            *value = c[step[1] as usize];
        }
        for at in 0..self.steps.len() {
            let lead = work[at] / self.pivots[at];
            work[at] = lead;
            for (&k, v) in entries(1, at) {
                work[k as usize] -= v * lead;
            }
        }
        for (at, step) in self.steps.iter().enumerate().rev() {
            let lead = work[at];
            y[step[0] as usize] = lead;
            for (&k, v) in entries(0, at) {
                work[k as usize] -= v * lead;
            }
        }
    }

    /// Number of entries in both factors besides the pivots.
    #[cfg(test)]
    fn entries(&self) -> usize {
        self.index[0].len() + self.index[1].len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn draw(seed: &mut u64) -> f64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        (*seed >> 11) as f64 / (1_u64 << 53) as f64
    }

    /// Mesh with some coupled sources, so that the pattern is not symmetric.
    fn stamps(side: usize) -> Vec<(usize, usize)> {
        let mut list = Vec::new();
        for k in 0..side * side {
            list.push((k, k));
            for (inside, next) in [
                (k % side + 1 < side, k + 1),
                (k + side < side * side, k + side),
            ] {
                if inside {
                    list.extend([(k, k), (k, next), (next, k), (next, next)]);
                }
            }
            if k % 7 == 3 {
                list.push((k, (5 * k + 2) % (side * side)));
            }
        }
        list
    }

    fn matrix(stamps: &[(usize, usize)], order: usize) -> Pattern {
        let mut a = Pattern::new(order, |add| stamps.iter().for_each(|&(i, j)| add(i, j))).unwrap();
        // Every later matrix starts from zero.
        a.hold();
        a
    }

    fn fill(a: &mut Pattern, stamps: &[(usize, usize)], seed: &mut u64) {
        a.restore();
        for &(i, j) in stamps {
            let size = 0.1 + draw(seed);
            a.add(if i == j { size } else { -size });
        }
    }

    fn product(a: &Pattern, x: &[f64]) -> Vec<f64> {
        (0..x.len())
            .map(|row| {
                let (columns, values) = a.row(row);
                columns
                    .iter()
                    .zip(values)
                    .map(|(&j, v)| v * x[j as usize])
                    .sum()
            })
            .collect()
    }

    fn transposed(a: &Pattern, x: &[f64]) -> Vec<f64> {
        let mut out = vec![0.; x.len()];
        for (row, x) in x.iter().enumerate() {
            let (columns, values) = a.row(row);
            for (&j, v) in columns.iter().zip(values) {
                out[j as usize] += v * x;
            }
        }
        out
    }

    #[test]
    fn new_values_solve_with_the_first_order() {
        let mut seed = 0x9e37_79b9_7f4a_7c15;
        for side in [1, 2, 5, 20] {
            let order = side * side;
            let stamps = stamps(side);
            let mut a = matrix(&stamps, order);
            fill(&mut a, &stamps, &mut seed);
            let mut factor = Replay::new(&a).unwrap();
            for _ in 0..5 {
                let want: Vec<f64> = (0..order).map(|_| draw(&mut seed) - 0.5).collect();
                let mut got = vec![0.; order];
                factor.solve(&product(&a, &want), &mut got);
                for (got, want) in got.iter().zip(&want) {
                    assert!((got - want).abs() < 1e-10, "{side} {got} {want}");
                }
                factor.solve_transpose(&transposed(&a, &want), &mut got);
                for (got, want) in got.iter().zip(&want) {
                    assert!((got - want).abs() < 1e-10, "{side} {got} {want}");
                }
                fill(&mut a, &stamps, &mut seed);
                assert!(factor.refresh(&a));
            }
        }
    }

    /// An entry that is zero at first takes a value later, and its fill has a place.
    #[test]
    fn zeros_of_the_first_matrix_keep_their_place() {
        let stamps = [(0, 0), (0, 2), (1, 1), (1, 0), (2, 2), (2, 1)];
        let mut a = matrix(&stamps, 3);
        [2., 0., 3., 0., 4., 1.].into_iter().for_each(|v| a.add(v));
        let mut factor = Replay::new(&a).unwrap();
        a.restore();
        [2., 1., 3., 1., 4., 1.].into_iter().for_each(|v| a.add(v));
        assert!(factor.refresh(&a));
        assert!(factor.entries() >= 4);
        let mut x = [0.; 3];
        factor.solve(&product(&a, &[1., -2., 3.]), &mut x);
        for (got, want) in x.into_iter().zip([1., -2., 3.]) {
            assert!((got - want).abs() < 1e-15);
        }
    }

    #[test]
    fn a_pivot_that_vanishes_is_reported() {
        let stamps = [(0, 0), (0, 1), (1, 0), (1, 1)];
        let mut a = matrix(&stamps, 2);
        [2., 1., 1., 3.].into_iter().for_each(|v| a.add(v));
        let mut factor = Replay::new(&a).unwrap();
        for values in [
            [0., 1., 1., 0.],
            [1., 1., 1., 1.],
            [0.1, 0.3, 0.3, 0.9],
            [f64::NAN, 1., 1., 1.],
        ] {
            a.restore();
            values.into_iter().for_each(|v| a.add(v));
            assert!(!factor.refresh(&a), "{values:?}");
        }
        // The factor recovers with regular values.
        a.restore();
        [2., 1., 1., 3.].into_iter().for_each(|v| a.add(v));
        assert!(factor.refresh(&a));
        assert!(matches!(
            Replay::new(&matrix(&[(0, 0), (1, 1)], 2)),
            Err(MnaError::RankDeficient)
        ));
    }
}
