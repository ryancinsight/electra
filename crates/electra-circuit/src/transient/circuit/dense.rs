//! Dense factorization for the few unknowns of one circuit phase.

/// Row-pivoted factor of an equilibrated square matrix.
#[derive(Clone, Debug, Default)]
pub(in crate::transient) struct Factor {
    n: usize,
    lu: Vec<f64>,
    order: Vec<usize>,
    row: Vec<f64>,
    column: Vec<f64>,
}

/// Smallest pivot of the equilibrated matrix, whose entries reach one.
const PIVOT: f64 = 64. * f64::EPSILON;

impl Factor {
    /// Factor a row-major matrix. Rows and columns are scaled by powers of two
    /// first, because one system mixes siemens, henries and incidences.
    pub(in crate::transient) fn new(mut a: Vec<f64>, n: usize) -> Option<Self> {
        debug_assert_eq!(a.len(), n * n);
        if n == 0 {
            return Some(Self::default());
        }
        let scale = |largest: f64| {
            let s = (-largest.log2().round()).exp2();
            (s.is_finite() && s > 0.).then_some(s)
        };
        let (mut row, mut column) = (vec![1.; n], vec![1.; n]);
        for _ in 0..3 {
            for (line, total) in a.chunks_exact_mut(n).zip(&mut row) {
                let s = scale(line.iter().fold(0., |m: f64, v| m.max(v.abs())))?;
                line.iter_mut().for_each(|v| *v *= s);
                *total *= s;
            }
            for (j, total) in column.iter_mut().enumerate() {
                let s = scale((0..n).fold(0., |m: f64, i| m.max(a[i * n + j].abs())))?;
                (0..n).for_each(|i| a[i * n + j] *= s);
                *total *= s;
            }
        }
        let mut order: Vec<usize> = (0..n).collect();
        for k in 0..n {
            let pivot = (k..n).fold(k, |p, i| {
                if a[i * n + k].abs() > a[p * n + k].abs() {
                    i
                } else {
                    p
                }
            });
            let size = a[pivot * n + k].abs();
            if size.is_nan() || size <= PIVOT {
                return None;
            }
            if pivot != k {
                order.swap(k, pivot);
                (0..n).for_each(|j| a.swap(k * n + j, pivot * n + j));
            }
            let (upper, lower) = a.split_at_mut((k + 1) * n);
            let lead = &upper[k * n..];
            for line in lower.chunks_exact_mut(n) {
                let factor = line[k] / lead[k];
                line[k] = factor;
                if factor != 0. {
                    for (value, above) in line[k + 1..].iter_mut().zip(&lead[k + 1..]) {
                        *value -= factor * above;
                    }
                }
            }
        }
        Some(Self {
            n,
            lu: a,
            order,
            row,
            column,
        })
    }

    /// Solve in place for every right-hand side; `rhs[i]` holds row `i` of all of them.
    pub(in crate::transient) fn solve<const M: usize>(&self, rhs: &mut Vec<[f64; M]>) {
        let n = self.n;
        let mut x: Vec<[f64; M]> = self
            .order
            .iter()
            .map(|&i| rhs[i].map(|v| v * self.row[i]))
            .collect();
        let eliminate = |x: &mut [[f64; M]], i: usize, j: usize| {
            let factor = self.lu[i * n + j];
            if factor != 0. {
                let known = x[j];
                for (value, k) in x[i].iter_mut().zip(known) {
                    *value -= factor * k;
                }
            }
        };
        for i in 0..n {
            (0..i).for_each(|j| eliminate(&mut x, i, j));
        }
        for i in (0..n).rev() {
            (i + 1..n).for_each(|j| eliminate(&mut x, i, j));
            let pivot = self.lu[i * n + i];
            x[i].iter_mut().for_each(|v| *v /= pivot);
        }
        for (line, s) in x.iter_mut().zip(&self.column) {
            line.iter_mut().for_each(|v| *v *= s);
        }
        *rhs = x;
    }
}

/// Whether a symmetric matrix has only positive eigenvalues, after scaling to a unit diagonal.
pub(super) fn positive_definite(a: &[f64], n: usize) -> bool {
    let d: Vec<f64> = (0..n).map(|i| a[i * n + i].sqrt()).collect();
    let mut l = vec![0.; n * n];
    for i in 0..n {
        for j in 0..=i {
            let known: f64 = (0..j).map(|k| l[i * n + k] * l[j * n + k]).sum();
            let value = a[i * n + j] / d[i] / d[j] - known;
            if i == j {
                if value.is_nan() || value <= PIVOT {
                    return false;
                }
                l[i * n + i] = value.sqrt();
            } else {
                l[i * n + j] = value / l[j * n + j];
            }
        }
    }
    true
}
