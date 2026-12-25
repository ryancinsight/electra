//! Partial row pivoting on a breadth-first ordered complex band.
use super::Row;
use crate::ac::scaling::quotient;
use electra_ac::Complex64;
mod storage;
use std::error::Error;
use storage::Matrix;

const MAX_HALF_BAND: usize = 32;

/// Upper factor in place, with each multiplier in the entry that it cleared.
pub(super) struct Factor {
    matrix: Matrix,
    /// Row that took the place of each row when its column was cleared.
    pivots: Vec<usize>,
    width: usize,
}

impl Factor {
    pub(super) fn new(
        rows: &[Option<Row>],
        slots: &mut [usize],
        nodes: &mut Vec<usize>,
    ) -> Result<Self, Box<dyn Error>> {
        let mut width = super::ordering::width(rows, slots, nodes);
        if width > MAX_HALF_BAND {
            // The last BFS node lies in the farthest level from the original seed.
            let seed = *nodes.last().expect("nonempty core");
            for &node in nodes.iter() {
                slots[node] = usize::MAX;
            }
            super::ordering::visit(rows, seed, slots, nodes);
            width = super::ordering::width(rows, slots, nodes);
        }
        if width > MAX_HALF_BAND {
            return Err(format!(
                "irreducible AC core half-bandwidth {width} exceeds {MAX_HALF_BAND}"
            )
            .into());
        }
        let mut matrix = Matrix::new(nodes.len(), width);
        for (i, &node) in nodes.iter().enumerate() {
            let row = rows[node].as_ref().unwrap();
            for (&j, value) in &row.edges {
                matrix[(i, slots[j])] = value.total();
            }
            matrix[(i, i)] = row.diagonal.total();
        }
        Self::eliminate(matrix, nodes.len(), width)
    }

    fn eliminate(mut matrix: Matrix, order: usize, width: usize) -> Result<Self, Box<dyn Error>> {
        let mut pivots = Vec::with_capacity(order);
        for k in 0..order {
            let end = (k + width + 1).min(order);
            let magnitude = |row: usize| {
                let z = matrix[(row, k)];
                z.re.abs().max(z.im.abs())
            };
            let pivot = (k..end)
                .max_by(|&i, &j| magnitude(i).total_cmp(&magnitude(j)))
                .unwrap();
            if magnitude(pivot) == 0. {
                return Err("singular AC band pivot".into());
            }
            let upper = (k + 2 * width + 1).min(order);
            matrix.swap_active(k, pivot, upper);
            pivots.push(pivot);
            for j in k + 1..end {
                let value = matrix[(j, k)];
                if value == Complex64::default() {
                    continue;
                }
                let factor = quotient(value, matrix[(k, k)])?;
                matrix[(j, k)] = factor;
                for column in k + 1..upper {
                    let coefficient = matrix[(k, column)];
                    matrix[(j, column)] -= factor * coefficient;
                }
            }
        }
        Ok(Self {
            matrix,
            pivots,
            width,
        })
    }

    /// Replace the right-hand side by the solution.
    pub(super) fn solve(&self, rhs: &mut [Complex64]) -> Result<(), Box<dyn Error>> {
        let (matrix, order) = (&self.matrix, rhs.len());
        for (k, &pivot) in self.pivots.iter().enumerate() {
            rhs.swap(k, pivot);
            let pivot_rhs = rhs[k];
            for j in k + 1..(k + self.width + 1).min(order) {
                let factor = matrix[(j, k)];
                if factor != Complex64::default() {
                    rhs[j] -= factor * pivot_rhs;
                }
            }
        }
        for k in (0..order).rev() {
            let mut value = rhs[k];
            for j in k + 1..(k + 2 * self.width + 1).min(order) {
                let entry = matrix[(k, j)];
                value -= entry * rhs[j];
            }
            rhs[k] = quotient(value, matrix[(k, k)])?;
        }
        Ok(())
    }

    /// Real numbers in the factor.
    pub(super) fn size(&self) -> usize {
        2 * self.matrix.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn successive_pivots_at_the_lower_band_edge_recover_complex_solution() {
        let n = 31;
        let width = 3;
        let mut matrix = Matrix::new(n, width);
        let expected: Vec<_> = (0..n)
            .map(|i| Complex64::new(i as f64 - 4., 2. - i as f64))
            .collect();
        let mut rhs = vec![Complex64::default(); n];
        for i in 0..n {
            for j in i.saturating_sub(width)..(i + width + 1).min(n) {
                let value = if i == j + width || (i < width && j == i + width) {
                    Complex64::new(3., 1.)
                } else if i == j {
                    Complex64::new(1., -0.5)
                } else {
                    Complex64::new(0.125, 0.)
                };
                matrix[(i, j)] = value;
                rhs[i] += value * expected[j];
            }
        }
        let factor = Factor::eliminate(matrix, n, width).unwrap();
        factor.solve(&mut rhs).unwrap();
        for (actual, reference) in rhs.iter().zip(expected) {
            assert!(
                (actual.re - reference.re).abs() < 1e-8 && (actual.im - reference.im).abs() < 1e-8
            );
        }
    }

    #[test]
    fn zero_diagonal_row_swap_preserves_second_superdiagonal_fill() {
        let mut matrix = Matrix::new(3, 1);
        for (i, j, value) in [
            (0, 1, 1.),
            (1, 0, 2.),
            (1, 1, 1.),
            (1, 2, 3.),
            (2, 1, 1.),
            (2, 2, 2.),
        ] {
            matrix[(i, j)] = Complex64::from(value);
        }
        let mut rhs = [2., 13., 8.].map(Complex64::from);
        let factor = Factor::eliminate(matrix, 3, 1).unwrap();
        factor.solve(&mut rhs).unwrap();
        assert_eq!(rhs, [1., 2., 3.].map(Complex64::from));
    }
}
