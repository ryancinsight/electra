//! Dense LU factorization with partial pivoting for the transient
//! solver's constant systems, factored once per step size.

use super::solve::TranError;

/// Dense LU factorization with partial pivoting, factored once per
/// constant system.
pub(super) struct Lu {
    rows: Vec<Vec<f64>>,
    perm: Vec<usize>,
}

impl Lu {
    pub(super) fn factor(mut rows: Vec<Vec<f64>>) -> Result<Self, TranError> {
        let n = rows.len();
        let mut perm: Vec<usize> = (0..n).collect();
        for col in 0..n {
            let pivot = (col..n)
                .max_by(|&r, &s| rows[r][col].abs().total_cmp(&rows[s][col].abs()))
                .expect("nonempty system");
            if rows[pivot][col] == 0. {
                return Err(TranError::Singular);
            }
            rows.swap(col, pivot);
            perm.swap(col, pivot);
            for row in col + 1..n {
                let factor = rows[row][col] / rows[col][col];
                rows[row][col] = factor;
                if factor != 0. {
                    let (head, tail) = rows.split_at_mut(row);
                    let pivot = &head[col];
                    let target = &mut tail[0];
                    for (k, &p) in pivot.iter().enumerate().skip(col + 1) {
                        target[k] -= factor * p;
                    }
                }
            }
        }
        Ok(Self { rows, perm })
    }

    pub(super) fn solve(&self, rhs: Vec<f64>) -> Vec<f64> {
        let n = self.rows.len();
        // perm[i] is the original row now sitting at position i, so the
        // permuted right-hand side is b[perm[i]].
        let mut b: Vec<f64> = self.perm.iter().map(|&row| rhs[row]).collect();
        for i in 0..n {
            for j in 0..i {
                b[i] -= self.rows[i][j] * b[j];
            }
        }
        let mut x = vec![0.; n];
        for i in (0..n).rev() {
            let mut sum = b[i];
            for (j, &x_j) in x.iter().enumerate().skip(i + 1) {
                sum -= self.rows[i][j] * x_j;
            }
            x[i] = sum / self.rows[i][i];
        }
        x
    }
}
