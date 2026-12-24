//! Sparse LU with Markowitz ordering and threshold pivoting.
mod eliminate;
mod factors;
mod rows;

use super::{DirectFactor, Matrix, MnaError};
use crate::analysis::mna::system::rank::{Independent, independent};
pub(in crate::analysis::mna) use eliminate::eliminate;
pub(in crate::analysis::mna) use factors::Factors;
pub(in crate::analysis::mna) use rows::Rows;

/// Refinement passes against the assembled coefficients.
const REFINEMENTS: usize = 2;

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
    /// The factored matrix by elimination step.
    rows: Rows,
    factors: Factors,
    /// Factor on each unknown. Empty when the columns are not scaled.
    scale: Vec<f64>,
    /// Solution and its correction by elimination step.
    solution: Vec<f64>,
    work: Vec<f64>,
}

impl SparseLu {
    fn new(rows: &Rows, factors: Factors, scale: Vec<f64>) -> Result<Self, MnaError> {
        Ok(Self {
            rows: rows.by_step(&factors.pivots)?,
            solution: rows::filled(rows.len(), 0.)?,
            work: rows::filled(rows.len(), 0.)?,
            factors,
            scale,
        })
    }
}

impl DirectFactor for SparseLu {
    const MAX_ORDER: usize = 1 << 20;
    const PROVES_RANK: bool = true;

    fn factor(matrix: Matrix<'_>) -> Result<Self, MnaError> {
        let mut rows = Rows::new(matrix.0)?;
        let (rows, factors, scale) = if matrix.0.controlled {
            let Independent {
                rows,
                factors,
                scale,
            } = independent(rows)?;
            (rows, factors, scale)
        } else {
            rows.merge();
            let factors = eliminate(&rows)?;
            (rows, factors, Vec::new())
        };
        Self::new(&rows, factors, scale)
    }

    fn solve_into(&mut self, rhs: &[f64], solution: &mut [f64]) -> Result<(), MnaError> {
        if rhs.len() != self.rows.len() || solution.len() != self.rows.len() {
            return Err(MnaError::Backend("sparse factor order mismatch"));
        }
        let (x, pivots) = (&mut self.solution, &self.factors.pivots);
        x.fill(0.);
        for pass in 0..=REFINEMENTS {
            for ((value, p), row) in self.work.iter_mut().zip(pivots).zip(self.rows.iter()) {
                *value = rhs[p.row as usize];
                if pass != 0 {
                    *value -= factors::known(row, x);
                }
            }
            self.factors.solve(&mut self.work);
            for (x, dx) in x.iter_mut().zip(&self.work) {
                *x += dx;
            }
        }
        for (x, p) in x.iter().zip(pivots) {
            solution[p.column as usize] = *x;
        }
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
        let factors = eliminate(&merged(&rows)).unwrap();
        assert!(factors.pivots.iter().all(|p| p.row == p.column));
        // SuperLU with multiple minimum degree stores 51 thousand off the diagonal.
        let upper = factors.upper.len();
        assert!(upper < 70_000, "{upper}");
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
            let lists: Vec<Vec<(usize, f64)>> = m
                .iter()
                .map(|row| row.iter().map(|&v| v as f64).enumerate().collect())
                .collect();
            let rhs: Vec<f64> = lists
                .iter()
                .map(|row| row.iter().map(|&(j, v)| v * want[j]).sum())
                .collect();
            let rows = merged(&lists);
            match eliminate(&rows) {
                Err(error) => {
                    assert!(matches!(error, MnaError::RankDeficient));
                    assert_eq!(determinant(&m), 0, "{m:?}");
                    singular += 1;
                }
                Ok(factors) => {
                    assert_ne!(determinant(&m), 0, "{m:?}");
                    let mut factor = SparseLu::new(&rows, factors, Vec::new()).unwrap();
                    let mut got = vec![0.; n];
                    factor.solve_into(&rhs, &mut got).unwrap();
                    for (a, b) in got.iter().zip(&want) {
                        assert!((a - b).abs() < 1e-9, "{m:?}");
                    }
                    regular += 1;
                }
            }
        }
        assert!(singular > 1000 && regular > 1000);
    }
}
