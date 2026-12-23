//! A homogeneous right-hand side can satisfy every residual even at a singular feedback loop.
//! Prove numerical row independence once, before GMRES or the sweep predictor can accept zero.
mod assembly;
mod owners;
use super::System;
use crate::MnaError;
use assembly::SparseRows;
use athena_core::LinearOperator;
use electra_network::RowOffset;
use owners::RankIndex;
use std::{cmp::Reverse, collections::BinaryHeap};

/// Distinct columns from which a row counts as long, about three times a square mesh row.
const LONG_ROW: usize = 16;

/// One row under elimination, scattered over all columns.
struct Row {
    values: Vec<f64>,
    present: Vec<bool>,
    /// Columns without a pivot that this row has touched, in any order.
    free: Vec<usize>,
    /// Earlier pivots still to be cleared, first created on top.
    pending: BinaryHeap<Reverse<(usize, usize)>>,
    /// The finished row without its pivot, by column.
    entries: Vec<(usize, f64)>,
    // Bound the magnitude before cancellation, including row eliminations.
    scale: f64,
}
impl Row {
    fn new(dimension: usize) -> Self {
        Self {
            values: vec![0.; dimension],
            present: vec![false; dimension],
            free: Vec::new(),
            pending: BinaryHeap::new(),
            entries: Vec::new(),
            scale: 0.,
        }
    }
    fn add<I: RankIndex>(&mut self, column: usize, value: f64, owner: &[I]) {
        if column == 0 || value == 0. {
            return;
        }
        if !self.present[column] {
            self.present[column] = true;
            let prior = owner[column];
            if prior == I::UNASSIGNED {
                self.free.push(column);
            } else {
                self.pending.push(Reverse((prior.index(), column)));
            }
        }
        self.values[column] += value;
    }
    fn take(&mut self, column: usize) -> f64 {
        self.present[column] = false;
        std::mem::take(&mut self.values[column])
    }
    fn reduce<I: RankIndex, P: RankIndex>(
        &mut self,
        equation: usize,
        previous: &[P::Coefficient],
        coefficients: &[(usize, f64)],
        owner: &[I],
    ) -> Result<usize, MnaError> {
        // Clear pivots in creation order. A stored row contains only later pivots or free columns.
        while let Some(Reverse((prior, column))) = self.pending.pop() {
            let factor = self.take(column);
            if factor == 0. {
                continue;
            }
            let (end, scale) = P::load(previous[prior]);
            self.scale += factor.abs() * scale;
            let start = if prior == 0 {
                0
            } else {
                P::load(previous[prior - 1]).0
            };
            for &(c, k) in &coefficients[start..end] {
                self.add(c, -factor * k, owner);
            }
        }
        self.entries.clear();
        self.free.sort_unstable();
        for at in 0..self.free.len() {
            let column = self.free[at];
            let value = self.take(column);
            if value != 0. {
                self.entries.push((column, value));
            }
        }
        self.free.clear();
        let (index, &(_, weight)) = self
            .entries
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| {
                // For equal magnitudes keep the natural diagonal. This preserves
                // sparsity and avoids growth from swapping a passive ladder's neighbors.
                a.1.abs()
                    .total_cmp(&b.1.abs())
                    .then_with(|| (a.0 == equation).cmp(&(b.0 == equation)))
            })
            .ok_or(MnaError::RankDeficient)?;
        if !weight.is_finite() || !self.scale.is_finite() {
            return Err(MnaError::Arithmetic);
        }
        if weight.abs() <= 64. * f64::EPSILON * self.scale {
            return Err(MnaError::RankDeficient);
        }
        let (column, _) = self.entries.remove(index);
        for (_, k) in &mut self.entries {
            *k /= weight;
        }
        self.scale /= weight.abs();
        Ok(column)
    }
}
pub(super) fn verify(system: &System) -> Result<(), MnaError> {
    let dimension = system.dimension();
    if u32::try_from(dimension).is_err() {
        verify_rows::<usize, usize, usize>(&SparseRows::new(system), dimension)
    } else if system.compact_coefficient_offsets() {
        verify_compact_columns::<u32>(system, dimension)
    } else {
        verify_compact_columns::<usize>(system, dimension)
    }
}

fn verify_compact_columns<O: RowOffset>(system: &System, dimension: usize) -> Result<(), MnaError> {
    let rows = SparseRows::<u32, O>::new(system);
    if compact_pivot_ends(dimension) {
        verify_rows::<u32, O, u32>(&rows, dimension)
    } else {
        verify_rows::<u32, O, usize>(&rows, dimension)
    }
}

fn compact_pivot_ends(dimension: usize) -> bool {
    // The ground slot is excluded. The kth pivot stores only the remaining
    // n - k columns, so the total fits in the strict triangular bound.
    let n = dimension.saturating_sub(1) as u128;
    n * n.saturating_sub(1) / 2 <= u128::from(u32::MAX)
}

fn verify_rows<I: RankIndex, O: RowOffset, P: RankIndex>(
    rows: &SparseRows<I, O>,
    dimension: usize,
) -> Result<(), MnaError> {
    let mut owner = vec![I::UNASSIGNED; dimension];
    let mut pivots = Vec::with_capacity(dimension - 1);
    let mut coefficients = Vec::new();
    let mut row = Row::new(dimension);
    let span = |i: usize| rows.offsets[i].position()..rows.offsets[i + 1].position();
    // Long rows last. A rail joined to many loads then comes after the loads, which
    // each leave it one coefficient instead of filling in one another. Other rows
    // keep their order, so that a mesh keeps its narrow front.
    // Parallel elements repeat a column, so count each column once.
    let mut seen = vec![0; dimension];
    let mut order: Vec<(Option<u32>, usize)> = (1..dimension)
        .map(|i| {
            let columns = rows.data[span(i)]
                .iter()
                .filter(|&&term| std::mem::replace(&mut seen[I::load(term).0], i) != i)
                .count();
            ((columns / LONG_ROW).checked_ilog2(), i)
        })
        .collect();
    order.sort_unstable();
    for (_, i) in order {
        row.scale = 0.;
        for (column, value) in rows.data[span(i)].iter().copied().map(I::load) {
            row.scale = row.scale.max(value.abs());
            row.add(column, value, &owner);
        }
        let column = row.reduce::<I, P>(i, &pivots, &coefficients, &owner)?;
        owner[column] = I::from_index(pivots.len());
        coefficients.extend_from_slice(&row.entries);
        pivots.push(P::store(coefficients.len(), row.scale));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rank_agrees_across_index_and_pivot_widths() {
        check_rank::<u32, u32, u32>();
        check_rank::<u32, u32, usize>();
        check_rank::<u32, usize, u32>();
        check_rank::<u32, usize, usize>();
        check_rank::<usize, usize, usize>();
    }

    #[test]
    fn pivot_width_accounts_for_dense_fill_in() {
        assert!(compact_pivot_ends(1));
        assert!(compact_pivot_ends(92_683));
        assert!(!compact_pivot_ends(92_684));
        assert!(!compact_pivot_ends(usize::MAX));
    }

    /// Rows of `n` loads on one rail; each load pulls `gain` from the rail.
    fn rail(n: usize, feed: f64, gain: f64) -> SparseRows<u32, u32> {
        let (g, h) = (0.5, 0.25);
        let mut data = vec![(1, feed + g * n as f64)];
        data.extend((2..n + 2).map(|leaf| (leaf, gain - g)));
        let mut offsets = vec![0, 0, data.len() as u32];
        for leaf in 2..n + 2 {
            data.extend([(1, -g), (leaf, g + h)]);
            offsets.push(data.len() as u32);
        }
        SparseRows {
            offsets,
            data: data.into_iter().map(|(c, v)| u32::store(c, v)).collect(),
        }
    }

    #[test]
    fn loads_on_one_rail_leave_one_coefficient_each() {
        // The loads outweigh the feed, so the rail row taken first would fill
        // every later row: about n^2 / 2 coefficients and n^3 / 3 operations.
        let n = 20_000;
        let rows = rail(n, 1., 0.125);
        verify_rows::<u32, u32, u32>(&rows, n + 2).unwrap();
        // The rail row reduces to feed + n g - n g (g - gain) / (g + h), which
        // is zero for this gain.
        let n = 64;
        let gain = 0.5 - 0.75 * (1. + 0.5 * n as f64) / (0.5 * n as f64);
        let rows = rail(n, 1., gain);
        assert!(matches!(
            verify_rows::<u32, u32, u32>(&rows, n + 2),
            Err(MnaError::RankDeficient)
        ));
    }

    fn check_rank<I: RankIndex, O: RowOffset, P: RankIndex>() {
        let two = O::ONE.checked_add(O::ONE).unwrap();
        let four = two.checked_add(two).unwrap();
        let mut rows = SparseRows {
            offsets: vec![O::ZERO, O::ZERO, two, four],
            data: [(1, 1.0), (2, 1.0), (1, 2.0), (2, 3.0)]
                .into_iter()
                .map(|(column, value)| I::store(column, value))
                .collect(),
        };
        verify_rows::<I, O, P>(&rows, 3).unwrap();

        rows.data[3] = I::store(2, 2.0);
        assert!(matches!(
            verify_rows::<I, O, P>(&rows, 3),
            Err(MnaError::RankDeficient)
        ));
    }
}
