//! Sparse LU with Markowitz ordering and threshold pivoting.
mod eliminate;
mod factors;
mod replay;
mod rows;

use super::{DirectFactor, Matrix, MnaError};
use crate::analysis::mna::system::rank::{Independent, independent};
pub(in crate::analysis::mna) use eliminate::eliminate;
pub(super) use eliminate::{Line, THRESHOLD};
pub(in crate::analysis::mna) use factors::Factors;
pub(super) use factors::{Part, Pivot};
pub(crate) use replay::{Pattern, Replay};
pub(in crate::analysis) use rows::Rows;
pub(super) use rows::filled;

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
    factors: Factors,
    /// Factor on each unknown. Empty when the columns are not scaled.
    scale: Vec<f64>,
    work: Vec<f64>,
}

impl SparseLu {
    fn new(factors: Factors, scale: Vec<f64>) -> Result<Self, MnaError> {
        Ok(Self {
            work: filled(factors.order(), 0.)?,
            factors,
            scale,
        })
    }
}

impl DirectFactor for SparseLu {
    const MAX_ORDER: usize = 1 << 24;
    const PROVES_RANK: bool = true;

    fn factor(matrix: Matrix<'_>) -> Result<Self, MnaError> {
        let mut rows = Rows::new(matrix.0)?;
        if matrix.0.controlled {
            let Independent { factors, scale } = independent(rows)?;
            Self::new(factors, scale)
        } else {
            rows.merge();
            Self::new(eliminate(rows)?, Vec::new())
        }
    }

    fn solve_into(&mut self, rhs: &[f64], solution: &mut [f64]) -> Result<(), MnaError> {
        if rhs.len() != self.work.len() || solution.len() != rhs.len() {
            return Err(MnaError::Backend("sparse factor order mismatch"));
        }
        self.work.copy_from_slice(rhs);
        self.factors.solve(&mut self.work, solution);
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
    use crate::analysis::mna::direct::dense;

    fn merged(lists: &[Vec<(usize, f64)>]) -> Rows {
        let mut rows = Rows::from_lists(lists);
        rows.merge();
        rows
    }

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
        let factors = eliminate(merged(&rows)).unwrap();
        assert!(factors.steps().all(|(p, ..)| p.row == p.column));
        // SuperLU with multiple minimum degree stores 51 thousand off the diagonal.
        let upper = factors.parts.iter().map(|p| p.upper.len()).sum::<usize>();
        assert!(upper < 70_000, "{upper}");
    }

    /// Factor of a matrix taken as one dense block.
    fn all_dense(rows: &Rows) -> Result<Factors, MnaError> {
        let (mut active, floor) = eliminate::prepare(rows);
        let all: Vec<usize> = (0..rows.len()).collect();
        let mut factors = Factors::default();
        dense::eliminate(&mut active, all.clone(), all, &floor, &mut factors)?;
        Ok(factors)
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
                let rows: Vec<Vec<(usize, f64)>> = m
                    .iter()
                    .map(|row| row.iter().copied().enumerate().collect())
                    .collect();
                let singular = dependent;
                match all_dense(&merged(&rows)) {
                    Err(MnaError::RankDeficient) => assert!(singular, "{n}"),
                    Err(error) => panic!("{n}: {error}"),
                    Ok(factors) => {
                        // Rounding can hide a dependent row of a large block; the last
                        // pivot is then at rounding level.
                        if singular {
                            let least = factors
                                .steps()
                                .map(|(p, ..)| p.value.abs())
                                .fold(1., f64::min);
                            assert!(least < 1e-9, "{n} {least}");
                            continue;
                        }
                        let mut factor = SparseLu::new(factors, Vec::new()).unwrap();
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
            let rows: Vec<Vec<(usize, f64)>> = m
                .iter()
                .map(|row| row.iter().map(|&v| v as f64).enumerate().collect())
                .collect();
            let rhs: Vec<f64> = rows
                .iter()
                .map(|row| row.iter().map(|&(j, v)| v * want[j]).sum())
                .collect();
            let sparse = eliminate(merged(&rows));
            // The dense elimination alone must reach the same verdict and solution.
            for result in [sparse, all_dense(&merged(&rows))] {
                match result {
                    Err(error) => {
                        assert!(matches!(error, MnaError::RankDeficient));
                        assert_eq!(determinant(&m), 0, "{m:?}");
                        singular += 1;
                    }
                    Ok(factors) => {
                        assert_ne!(determinant(&m), 0, "{m:?}");
                        let mut factor = SparseLu::new(factors, Vec::new()).unwrap();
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

    #[test]
    fn non_finite_off_diagonal_entries_are_rejected_across_sparse_dense_and_replay() {
        use super::replay::{Pattern, Replay};

        // Case 1: off-diagonal NaN in row 0 while row 1 is clean [0, 1].
        let nan_rows = vec![vec![(0, 1.0), (1, f64::NAN)], vec![(1, 1.0)]];
        assert!(eliminate(merged(&nan_rows)).is_err());
        assert!(all_dense(&merged(&nan_rows)).is_err());

        // Case 2: NaN on diagonal must not be chosen as pivot.
        let diag_nan = vec![vec![(0, f64::NAN), (1, 1.0)], vec![(0, 1.0), (1, 2.0)]];
        assert!(eliminate(merged(&diag_nan)).is_err());
        assert!(all_dense(&merged(&diag_nan)).is_err());

        // Case 3: Replay::refresh must reject off-diagonal NaN even when pivot is finite.
        let mut pat = Pattern::new(2, |visit| {
            for r in 0..2 {
                for c in 0..2 {
                    visit(r, c);
                }
            }
        })
        .unwrap();
        let set = |p: &mut Pattern, vals: [[f64; 2]; 2]| {
            p.clear();
            for row in vals {
                for v in row {
                    p.add(v);
                }
            }
        };
        set(&mut pat, [[2.0, 1.0], [1.0, 3.0]]);
        let mut replay = Replay::new(&pat).unwrap();
        assert!(replay.refresh(&pat));
        set(&mut pat, [[2.0, f64::NAN], [0.0, 3.0]]);
        assert!(!replay.refresh(&pat));
        set(&mut pat, [[2.0, f64::INFINITY], [0.0, 3.0]]);
        assert!(!replay.refresh(&pat));
    }
}
