//! Energy is nonnegative precisely when the dimensionless coupling matrix
//! is positive semidefinite. Scaling by positive winding roots is a congruence.
use eunomia::{Interval, Rational};
use std::cmp::Ordering;
use std::ops::{Div, Mul, Sub};

/// Sign evidence for the Schur complement. A straddling interval needs an
/// exact decision on the original binary coefficients, including subnormals.
trait Coefficient: Clone + Div<Output = Self> + Mul<Output = Self> + Sub<Output = Self> {
    fn lift(x: f64) -> Option<Self>;
    fn sign(&self) -> Option<Ordering>;
}

impl Coefficient for Interval<f64> {
    fn lift(x: f64) -> Option<Self> {
        Self::try_point(x)
    }

    fn sign(&self) -> Option<Ordering> {
        if self.lo() > 0. {
            Some(Ordering::Greater)
        } else if self.hi() < 0. {
            Some(Ordering::Less)
        } else if self.lo() == 0. && self.hi() == 0. {
            Some(Ordering::Equal)
        } else {
            None
        }
    }
}

impl Coefficient for Rational {
    fn lift(x: f64) -> Option<Self> {
        Self::from_f64_exact(x)
    }

    fn sign(&self) -> Option<Ordering> {
        Some(self.cmp(&Self::zero()))
    }
}

/// For a positive pivot p, completing the square leaves A - vvᵀ/p.
/// For p = 0 every adjacent 2×2 principal minor is -vᵢ², so v must
/// vanish. Induction on the trailing block proves necessity and sufficiency.
fn classify<T: Coefficient>(matrix: &[Vec<f64>]) -> Option<bool> {
    let mut rows = matrix
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row[..=i]
                .iter()
                .copied()
                .map(T::lift)
                .collect::<Option<Vec<_>>>()
        })
        .collect::<Option<Vec<_>>>()?;
    for k in 0..rows.len() {
        let pivot = rows[k][k].clone();
        match pivot.sign()? {
            Ordering::Less => return Some(false),
            Ordering::Equal => {
                for row in &rows[k + 1..] {
                    if row[k].sign()? != Ordering::Equal {
                        return Some(false);
                    }
                }
            }
            Ordering::Greater => {
                for i in k + 1..rows.len() {
                    if rows[i][k].sign() == Some(Ordering::Equal) {
                        continue;
                    }
                    let (above, rest) = rows.split_at_mut(i);
                    let row = &mut rest[0];
                    let column = row[k].clone();
                    let ratio = column.clone() / pivot.clone();
                    for (value, previous) in row[k + 1..i].iter_mut().zip(&above[k + 1..]) {
                        *value = value.clone() - ratio.clone() * previous[k].clone();
                    }
                    row[i] = row[i].clone() - ratio * column;
                }
            }
        }
    }
    Some(true)
}

pub(super) fn passive(matrix: &[Vec<f64>]) -> bool {
    classify::<Interval<f64>>(matrix).or_else(|| classify::<Rational>(matrix)) == Some(true)
}
