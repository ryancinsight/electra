//! Stack-allocated forward-mode dual numbers `Dual<K>` for exact analytical Jacobians.
//!
//! Shared across pure-Rust compact models (`Psp103`, `Bsim3`, `Vbic`, `HicumL2`) so resistive
//! currents and terminal charges produce machine-precision `dI/dV` and `dQ/dV` matrices without
//! heap allocation or finite-difference error.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// Stack-allocated `K`-variable forward-mode dual number `(v, [dv/dx_0, ..., dv/dx_{K-1}])`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Dual<const K: usize> {
    pub v: f64,
    pub d: [f64; K],
}

#[allow(dead_code)]
impl<const K: usize> Dual<K> {
    /// Constant with zero derivatives.
    #[inline]
    pub const fn constant(v: f64) -> Self {
        Self { v, d: [0.0; K] }
    }

    /// Independent variable `idx` (`0 <= idx < K`) with unit derivative along axis `idx`.
    #[inline]
    pub const fn var(v: f64, idx: usize) -> Self {
        let mut d = [0.0; K];
        d[idx] = 1.0;
        Self { v, d }
    }

    /// Sum `self + rhs`.
    #[inline]
    pub fn add(self, rhs: Self) -> Self {
        Self {
            v: self.v + rhs.v,
            d: std::array::from_fn(|i| self.d[i] + rhs.d[i]),
        }
    }

    /// Difference `self - rhs`.
    #[inline]
    pub fn sub(self, rhs: Self) -> Self {
        Self {
            v: self.v - rhs.v,
            d: std::array::from_fn(|i| self.d[i] - rhs.d[i]),
        }
    }

    /// Scalar multiple `c * self`.
    #[inline]
    pub fn scale(self, c: f64) -> Self {
        Self {
            v: self.v * c,
            d: self.d.map(|x| x * c),
        }
    }

    /// Shift `self + c`.
    #[inline]
    pub fn add_const(self, c: f64) -> Self {
        Self {
            v: self.v + c,
            d: self.d,
        }
    }

    /// Product `self * rhs`.
    #[inline]
    pub fn mul(self, rhs: Self) -> Self {
        Self {
            v: self.v * rhs.v,
            d: std::array::from_fn(|i| self.d[i] * rhs.v + self.v * rhs.d[i]),
        }
    }

    /// Quotient `self / rhs`.
    #[inline]
    pub fn div(self, rhs: Self) -> Self {
        let inv = rhs.v.recip();
        let inv2 = inv * inv;
        Self {
            v: self.v * inv,
            d: std::array::from_fn(|i| (self.d[i] * rhs.v - self.v * rhs.d[i]) * inv2),
        }
    }

    /// Reciprocal `1 / self`.
    #[inline]
    pub fn recip(self) -> Self {
        let inv = self.v.recip();
        let factor = -(inv * inv);
        Self {
            v: inv,
            d: self.d.map(|x| x * factor),
        }
    }

    /// Square root `sqrt(self)`.
    #[inline]
    pub fn sqrt(self) -> Self {
        let s = self.v.sqrt();
        let factor = if s == 0.0 { 0.0 } else { 0.5 / s };
        Self {
            v: s,
            d: self.d.map(|x| x * factor),
        }
    }

    /// Natural logarithm `ln(self)`.
    #[inline]
    pub fn ln(self) -> Self {
        let inv = self.v.recip();
        Self {
            v: self.v.ln(),
            d: self.d.map(|x| x * inv),
        }
    }

    /// `ln(1 + self)` with full precision for small `self`.
    #[inline]
    pub fn ln_1p(self) -> Self {
        let inv = (1.0 + self.v).recip();
        Self {
            v: self.v.ln_1p(),
            d: self.d.map(|x| x * inv),
        }
    }

    /// Exponential `exp(self)`.
    #[inline]
    pub fn exp(self) -> Self {
        let e = self.v.exp();
        Self {
            v: e,
            d: self.d.map(|x| x * e),
        }
    }

    /// `exp(self) - 1` with full precision for small `self`.
    #[inline]
    pub fn exp_m1(self) -> Self {
        let e = self.v.exp();
        Self {
            v: self.v.exp_m1(),
            d: self.d.map(|x| x * e),
        }
    }

    /// Constant real power `self^p` for `self.v > 0`.
    #[inline]
    pub fn powf(self, p: f64) -> Self {
        if p == 0.0 {
            return Self::constant(1.0);
        }
        if p == 1.0 {
            return self;
        }
        let v = self.v.powf(p);
        let factor = if self.v == 0.0 { 0.0 } else { p * v / self.v };
        Self {
            v,
            d: self.d.map(|x| x * factor),
        }
    }

    /// Hyperbolic tangent `tanh(self)`.
    #[inline]
    pub fn tanh(self) -> Self {
        let t = self.v.tanh();
        let factor = 1.0 - t * t;
        Self {
            v: t,
            d: self.d.map(|x| x * factor),
        }
    }

    /// Overflow-safe `exp(self)` clamped linearly above `max_arg` (`C^1` continuous).
    #[inline]
    pub fn exp_clamped(self, max_arg: f64) -> Self {
        if self.v <= max_arg {
            self.exp()
        } else {
            let e = max_arg.exp();
            let v = e * (1.0 + (self.v - max_arg));
            Self {
                v,
                d: self.d.map(|x| x * e),
            }
        }
    }

    /// Overflow-safe `exp(self) - 1` clamped linearly above `max_arg` (`C^1` continuous).
    #[inline]
    pub fn exp_m1_clamped(self, max_arg: f64) -> Self {
        if self.v <= max_arg {
            self.exp_m1()
        } else {
            let e = max_arg.exp();
            let v = e * (1.0 + (self.v - max_arg)) - 1.0;
            Self {
                v,
                d: self.d.map(|x| x * e),
            }
        }
    }

    /// Smooth `C^∞` positive part `0.5 * (self + sqrt(self^2 + eps^2))`.
    #[inline]
    pub fn smooth_pos(self, eps: f64) -> Self {
        let r = self.v.hypot(eps);
        let (v, slope) = if r == 0.0 {
            (0.0, 0.0)
        } else if self.v >= 0.0 {
            (0.5 * (self.v + r), 0.5 * (1.0 + self.v / r))
        } else {
            let v = 0.5 * (eps * eps) / (r - self.v);
            (v, v / r)
        };
        Self {
            v,
            d: self.d.map(|x| x * slope),
        }
    }
}

impl<const K: usize> Add for Dual<K> {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Dual::add(self, rhs)
    }
}

impl<const K: usize> Sub for Dual<K> {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Dual::sub(self, rhs)
    }
}

impl<const K: usize> Mul for Dual<K> {
    type Output = Self;
    #[inline]
    fn mul(self, rhs: Self) -> Self {
        Dual::mul(self, rhs)
    }
}

impl<const K: usize> Div for Dual<K> {
    type Output = Self;
    #[inline]
    fn div(self, rhs: Self) -> Self {
        Dual::div(self, rhs)
    }
}

impl<const K: usize> Neg for Dual<K> {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self {
            v: -self.v,
            d: self.d.map(|x| -x),
        }
    }
}

impl<const K: usize> Add<f64> for Dual<K> {
    type Output = Self;
    #[inline]
    fn add(self, rhs: f64) -> Self {
        self.add_const(rhs)
    }
}

impl<const K: usize> Sub<f64> for Dual<K> {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: f64) -> Self {
        self.add_const(-rhs)
    }
}

impl<const K: usize> Mul<f64> for Dual<K> {
    type Output = Self;
    #[inline]
    fn mul(self, rhs: f64) -> Self {
        self.scale(rhs)
    }
}

impl<const K: usize> Div<f64> for Dual<K> {
    type Output = Self;
    #[inline]
    fn div(self, rhs: f64) -> Self {
        self.scale(rhs.recip())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dual_ops_match_central_finite_differences() {
        let eps = 1e-7;
        let eval = |x: f64, y: f64| {
            let dx = Dual::<2>::var(x, 0);
            let dy = Dual::<2>::var(y, 1);
            let a = (dx * dy + dx.recip() - dy.add_const(2.5)) / (dx.sqrt() + dy.ln());
            let b = (dx.ln_1p() + dy.exp_m1_clamped(5.0)).tanh();
            let c = dx.powf(1.7) * dy.smooth_pos(0.2) + (-dy).exp_clamped(4.0);
            a + b + c
        };
        for &(x, y) in &[(1.3, 0.7), (2.4, 1.8), (0.6, 6.0)] {
            let res = eval(x, y);
            let df_dx = (eval(x + eps, y).v - eval(x - eps, y).v) / (2.0 * eps);
            let df_dy = (eval(x, y + eps).v - eval(x, y - eps).v) / (2.0 * eps);
            assert!(
                (res.d[0] - df_dx).abs() <= 1e-6 * (1.0 + df_dx.abs()),
                "d/dx mismatch at ({x}, {y}): dual={} fd={df_dx}",
                res.d[0]
            );
            assert!(
                (res.d[1] - df_dy).abs() <= 1e-6 * (1.0 + df_dy.abs()),
                "d/dy mismatch at ({x}, {y}): dual={} fd={df_dy}",
                res.d[1]
            );
        }
    }
}
