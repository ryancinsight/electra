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

#[derive(Default)]
struct Row {
    entries: Vec<(usize, f64)>,
    // Bound the magnitude before cancellation, including row eliminations.
    scale: f64,
}
impl Row {
    fn add(&mut self, column: usize, value: f64) {
        if column == 0 || value == 0. {
            return;
        }
        match self.entries.binary_search_by_key(&column, |&(c, _)| c) {
            Ok(i) => {
                self.entries[i].1 += value;
                if self.entries[i].1 == 0. {
                    self.entries.remove(i);
                }
            }
            Err(i) => self.entries.insert(i, (column, value)),
        }
    }
    fn reduce<I: RankIndex, P: RankIndex>(
        &mut self,
        equation: usize,
        previous: &[P::Coefficient],
        coefficients: &[(usize, f64)],
        owner: &[I],
    ) -> Result<usize, MnaError> {
        // Clear pivots in creation order. A stored row contains only later pivots or free columns.
        while let Some((i, prior)) = self
            .entries
            .iter()
            .enumerate()
            .filter_map(|(i, &(column, _))| {
                let prior = owner[column];
                (prior != I::UNASSIGNED).then(|| (i, prior.index()))
            })
            .min_by_key(|&(_, prior)| prior)
        {
            let (_, factor) = self.entries.remove(i);
            let (end, scale) = P::load(previous[prior]);
            self.scale += factor.abs() * scale;
            let start = if prior == 0 {
                0
            } else {
                P::load(previous[prior - 1]).0
            };
            for &(c, k) in &coefficients[start..end] {
                self.add(c, -factor * k);
            }
        }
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
    let mut row = Row::default();
    for i in 1..dimension {
        row.entries.clear();
        row.scale = 0.;
        for (column, value) in rows.data[rows.offsets[i].position()..rows.offsets[i + 1].position()]
            .iter()
            .copied()
            .map(I::load)
        {
            row.scale = row.scale.max(value.abs());
            row.add(column, value);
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
