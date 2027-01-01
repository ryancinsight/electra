//! Stack-allocated forward-mode dual numbers [`Dual<K>`] covering the IEEE 1364-2005 Verilog-A
//! mathematical operator set with exact analytical derivatives and finite-domain guards.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// Default threshold for Verilog-A `limexp(x)` linear continuation (`exp(80) ≈ 5.54e34`).
pub const DEFAULT_LIMEXP_THRESHOLD: f64 = 80.0;

/// Stack-allocated `K`-variable forward-mode dual number `(v, [dv/dx_0, ..., dv/dx_{K-1}])`.
///
/// Supports zero-allocation exact first-order automatic differentiation across all 30+ IEEE
/// 1364-2005 Verilog-A transcendental and algebraic functions, plus `checked_*` domain guards
/// returning `None` whenever a primal value or partial derivative becomes `NaN` or infinite.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dual<const K: usize> {
    /// Primal scalar value.
    pub v: f64,
    /// Exact partial derivatives `[dv/dx_0, ..., dv/dx_{K-1}]`.
    pub d: [f64; K],
}

impl<const K: usize> Dual<K> {
    /// Zero constant `(0.0, [0.0; K])`.
    pub const ZERO: Self = Self {
        v: 0.0,
        d: [0.0; K],
    };

    /// Unit constant `(1.0, [0.0; K])`.
    pub const ONE: Self = Self {
        v: 1.0,
        d: [0.0; K],
    };

    /// Construct a constant with zero derivatives.
    #[inline]
    #[must_use]
    pub const fn constant(v: f64) -> Self {
        Self { v, d: [0.0; K] }
    }

    /// Construct an independent variable along axis `idx` (`0 <= idx < K`) with unit derivative.
    #[inline]
    #[must_use]
    pub const fn var(v: f64, idx: usize) -> Self {
        let mut d = [0.0; K];
        d[idx] = 1.0;
        Self { v, d }
    }

    /// Primal scalar value.
    #[inline]
    #[must_use]
    pub const fn value(self) -> f64 {
        self.v
    }

    /// Partial derivative array `[dv/dx_0, ..., dv/dx_{K-1}]`.
    #[inline]
    #[must_use]
    pub const fn derivs(self) -> [f64; K] {
        self.d
    }

    /// True if both `self.v` and every derivative entry in `self.d` are finite.
    #[inline]
    #[must_use]
    pub fn is_finite(self) -> bool {
        self.v.is_finite() && self.d.iter().all(|x| x.is_finite())
    }

    /// Return `Some(self)` if primal value and all derivatives are finite, else `None`.
    #[inline]
    #[must_use]
    pub fn checked(self) -> Option<Self> {
        self.is_finite().then_some(self)
    }

    /// Sum `self + rhs`.
    #[inline]
    #[must_use]
    #[allow(clippy::should_implement_trait)]
    pub fn add(self, rhs: Self) -> Self {
        Self {
            v: self.v + rhs.v,
            d: std::array::from_fn(|i| self.d[i] + rhs.d[i]),
        }
    }

    /// Difference `self - rhs`.
    #[inline]
    #[must_use]
    #[allow(clippy::should_implement_trait)]
    pub fn sub(self, rhs: Self) -> Self {
        Self {
            v: self.v - rhs.v,
            d: std::array::from_fn(|i| self.d[i] - rhs.d[i]),
        }
    }

    /// Negation `-self`.
    #[inline]
    #[must_use]
    #[allow(clippy::should_implement_trait)]
    pub fn neg(self) -> Self {
        Self {
            v: -self.v,
            d: self.d.map(|x| -x),
        }
    }

    /// Scalar shift `self + c`.
    #[inline]
    #[must_use]
    pub fn add_const(self, c: f64) -> Self {
        Self {
            v: self.v + c,
            d: self.d,
        }
    }

    /// Scalar multiple `c * self`.
    #[inline]
    #[must_use]
    pub fn scale(self, c: f64) -> Self {
        Self {
            v: self.v * c,
            d: self.d.map(|x| x * c),
        }
    }

    /// Product `self * rhs`.
    #[inline]
    #[must_use]
    #[allow(clippy::should_implement_trait)]
    pub fn mul(self, rhs: Self) -> Self {
        Self {
            v: self.v * rhs.v,
            d: std::array::from_fn(|i| self.d[i] * rhs.v + self.v * rhs.d[i]),
        }
    }

    /// Quotient `self / rhs` computed without squaring `1 / rhs.v` so extreme scales
    /// (`|rhs.v| < 1e-154` or `> 1e154`) avoid spurious overflow/underflow.
    #[inline]
    #[must_use]
    #[allow(clippy::should_implement_trait)]
    pub fn div(self, rhs: Self) -> Self {
        let v = self.v / rhs.v;
        Self {
            v,
            d: std::array::from_fn(|i| (self.d[i] - v * rhs.d[i]) / rhs.v),
        }
    }

    /// Domain-guarded quotient `self / rhs`, returning `None` if `rhs.v == 0` or non-finite.
    #[inline]
    #[must_use]
    pub fn checked_div(self, rhs: Self) -> Option<Self> {
        if rhs.v == 0.0 {
            return None;
        }
        self.div(rhs).checked()
    }

    /// Reciprocal `1 / self`.
    #[inline]
    #[must_use]
    pub fn recip(self) -> Self {
        let inv = self.v.recip();
        let factor = -(inv * inv);
        Self {
            v: inv,
            d: self.d.map(|x| x * factor),
        }
    }

    /// Domain-guarded reciprocal `1 / self`, returning `None` if `self.v == 0` or non-finite.
    #[inline]
    #[must_use]
    pub fn checked_recip(self) -> Option<Self> {
        if self.v == 0.0 {
            return None;
        }
        self.recip().checked()
    }

    /// Absolute value `|self|` (subgradient `0` at `self.v == 0`; propagates `NaN`).
    #[inline]
    #[must_use]
    pub fn abs(self) -> Self {
        if self.v.is_nan() {
            Self {
                v: f64::NAN,
                d: [f64::NAN; K],
            }
        } else if self.v > 0.0 {
            self
        } else if self.v < 0.0 {
            self.neg()
        } else {
            Self::ZERO
        }
    }

    /// Componentwise minimum `min(self, rhs)` (propagating the winning operand's derivatives,
    /// and propagating `NaN` symmetrically if either operand is `NaN`).
    #[inline]
    #[must_use]
    pub fn min(self, rhs: Self) -> Self {
        if self.v.is_nan() || rhs.v.is_nan() {
            Self {
                v: f64::NAN,
                d: [f64::NAN; K],
            }
        } else if self.v <= rhs.v {
            self
        } else {
            rhs
        }
    }

    /// Componentwise maximum `max(self, rhs)` (propagating the winning operand's derivatives,
    /// and propagating `NaN` symmetrically if either operand is `NaN`).
    #[inline]
    #[must_use]
    pub fn max(self, rhs: Self) -> Self {
        if self.v.is_nan() || rhs.v.is_nan() {
            Self {
                v: f64::NAN,
                d: [f64::NAN; K],
            }
        } else if self.v >= rhs.v {
            self
        } else {
            rhs
        }
    }

    /// Square root `sqrt(self)`.
    #[inline]
    #[must_use]
    pub fn sqrt(self) -> Self {
        let s = self.v.sqrt();
        let factor = if s == 0.0 { 0.0 } else { 0.5 / s };
        Self {
            v: s,
            d: self.d.map(|x| x * factor),
        }
    }

    /// Domain-guarded square root `sqrt(self)`, returning `None` if `self.v < 0`, or if
    /// `self.v == 0` with a non-zero derivative (unbounded slope `1 / (2 sqrt(0))`).
    #[inline]
    #[must_use]
    pub fn checked_sqrt(self) -> Option<Self> {
        if self.v < 0.0 || (self.v == 0.0 && self.d.iter().any(|&x| x != 0.0)) {
            return None;
        }
        self.sqrt().checked()
    }

    /// Exponential `exp(self)`.
    #[inline]
    #[must_use]
    pub fn exp(self) -> Self {
        let e = self.v.exp();
        Self {
            v: e,
            d: self.d.map(|x| x * e),
        }
    }

    /// Domain-guarded exponential `exp(self)`, returning `None` on overflow or `NaN`.
    #[inline]
    #[must_use]
    pub fn checked_exp(self) -> Option<Self> {
        self.exp().checked()
    }

    /// `exp(self) - 1` with full precision near `self.v = 0`.
    #[inline]
    #[must_use]
    pub fn expm1(self) -> Self {
        let e = self.v.exp();
        Self {
            v: self.v.exp_m1(),
            d: self.d.map(|x| x * e),
        }
    }

    /// Domain-guarded `exp(self) - 1`, returning `None` on overflow or `NaN`.
    #[inline]
    #[must_use]
    pub fn checked_expm1(self) -> Option<Self> {
        self.expm1().checked()
    }

    /// Overflow-safe `exp(self)` clamped linearly above `max_arg` (`C^1` continuous).
    #[inline]
    #[must_use]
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

    /// Verilog-A `limexp(self)` using [`DEFAULT_LIMEXP_THRESHOLD`] (`80.0`).
    #[inline]
    #[must_use]
    pub fn limexp(self) -> Self {
        self.exp_clamped(DEFAULT_LIMEXP_THRESHOLD)
    }

    /// Natural logarithm `ln(self)`.
    #[inline]
    #[must_use]
    pub fn ln(self) -> Self {
        let inv = self.v.recip();
        Self {
            v: self.v.ln(),
            d: self.d.map(|x| x * inv),
        }
    }

    /// Domain-guarded natural logarithm `ln(self)`, returning `None` if `self.v <= 0`.
    #[inline]
    #[must_use]
    pub fn checked_ln(self) -> Option<Self> {
        if self.v.is_nan() || self.v <= 0.0 {
            return None;
        }
        self.ln().checked()
    }

    /// `ln(1 + self)` with full precision near `self.v = 0`.
    #[inline]
    #[must_use]
    pub fn ln1p(self) -> Self {
        let inv = (1.0 + self.v).recip();
        Self {
            v: self.v.ln_1p(),
            d: self.d.map(|x| x * inv),
        }
    }

    /// Domain-guarded `ln(1 + self)`, returning `None` if `self.v <= -1`.
    #[inline]
    #[must_use]
    pub fn checked_ln1p(self) -> Option<Self> {
        if self.v.is_nan() || self.v <= -1.0 {
            return None;
        }
        self.ln1p().checked()
    }

    /// Base-10 logarithm `log10(self)`.
    #[inline]
    #[must_use]
    pub fn log10(self) -> Self {
        let factor = std::f64::consts::LOG10_E / self.v;
        Self {
            v: self.v.log10(),
            d: self.d.map(|x| x * factor),
        }
    }

    /// Domain-guarded base-10 logarithm `log10(self)`, returning `None` if `self.v <= 0`.
    #[inline]
    #[must_use]
    pub fn checked_log10(self) -> Option<Self> {
        if self.v.is_nan() || self.v <= 0.0 {
            return None;
        }
        self.log10().checked()
    }

    /// Constant real power `self^p`.
    #[inline]
    #[must_use]
    pub fn powf(self, p: f64) -> Self {
        if p == 0.0 {
            return Self::ONE;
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

    /// Domain-guarded constant real power `self^p`, returning `None` on invalid base/exponent or
    /// non-finite input/derivative.
    #[inline]
    #[must_use]
    pub fn checked_powf(self, p: f64) -> Option<Self> {
        if !self.is_finite() || !p.is_finite() {
            return None;
        }
        if self.v == 0.0 && p < 1.0 && p != 0.0 && self.d.iter().any(|&x| x != 0.0) {
            return None;
        }
        if self.v < 0.0 && p.fract() != 0.0 {
            return None;
        }
        self.powf(p).checked()
    }

    /// General dual power `self^rhs`.
    ///
    /// Uses `d(a^b) = b * a^(b-1) * da + a^b * ln(a) * db` when `a > 0`, and handles constant
    /// exponents (`rhs.d == 0`) cleanly even at `a <= 0` for integer exponents.
    #[inline]
    #[must_use]
    pub fn pow(self, rhs: Self) -> Self {
        let rhs_is_const = rhs.d.iter().all(|&x| x == 0.0);
        if rhs_is_const {
            return self.powf(rhs.v);
        }
        let v = self.v.powf(rhs.v);
        let ln_a = self.v.ln();
        let da_coeff = if self.v == 0.0 {
            0.0
        } else {
            rhs.v * v / self.v
        };
        let db_coeff = v * ln_a;
        Self {
            v,
            d: std::array::from_fn(|i| da_coeff * self.d[i] + db_coeff * rhs.d[i]),
        }
    }

    /// Domain-guarded dual power `self^rhs`, returning `None` on domain violations or non-finite
    /// value/derivatives.
    #[inline]
    #[must_use]
    pub fn checked_pow(self, rhs: Self) -> Option<Self> {
        if !self.is_finite() || !rhs.is_finite() {
            return None;
        }
        let rhs_is_const = rhs.d.iter().all(|&x| x == 0.0);
        if rhs_is_const {
            return self.checked_powf(rhs.v);
        }
        if self.v <= 0.0 {
            return None;
        }
        self.pow(rhs).checked()
    }

    /// Overflow-safe Euclidean norm `hypot(self, rhs) = sqrt(self^2 + rhs^2)`.
    #[inline]
    #[must_use]
    pub fn hypot(self, rhs: Self) -> Self {
        let r = self.v.hypot(rhs.v);
        if r == 0.0 {
            return Self::ZERO;
        }
        let sx = self.v / r;
        let sy = rhs.v / r;
        Self {
            v: r,
            d: std::array::from_fn(|i| sx * self.d[i] + sy * rhs.d[i]),
        }
    }

    /// Domain-guarded `hypot(self, rhs)`.
    #[inline]
    #[must_use]
    pub fn checked_hypot(self, rhs: Self) -> Option<Self> {
        self.hypot(rhs).checked()
    }

    /// Smooth `C^∞` positive part `0.5 * (self + sqrt(self^2 + eps^2))` without cancellation for
    /// negative `self.v`.
    #[inline]
    #[must_use]
    pub fn smooth_pos(self, eps: f64) -> Self {
        let r = self.v.hypot(eps);
        let (v, slope) = if r == 0.0 {
            (0.0, 0.0)
        } else if self.v >= 0.0 {
            (0.5 * (self.v + r), 0.5 * (1.0 + self.v / r))
        } else {
            let v = 0.5 * (eps / (r - self.v)) * eps;
            (v, v / r)
        };
        Self {
            v,
            d: self.d.map(|x| x * slope),
        }
    }

    /// Sine `sin(self)`.
    #[inline]
    #[must_use]
    pub fn sin(self) -> Self {
        let (s, c) = self.v.sin_cos();
        Self {
            v: s,
            d: self.d.map(|x| x * c),
        }
    }

    /// Cosine `cos(self)`.
    #[inline]
    #[must_use]
    pub fn cos(self) -> Self {
        let (s, c) = self.v.sin_cos();
        Self {
            v: c,
            d: self.d.map(|x| -x * s),
        }
    }

    /// Tangent `tan(self)`.
    #[inline]
    #[must_use]
    pub fn tan(self) -> Self {
        let t = self.v.tan();
        let sec2 = 1.0 + t * t;
        Self {
            v: t,
            d: self.d.map(|x| x * sec2),
        }
    }

    /// Domain-guarded tangent `tan(self)`.
    #[inline]
    #[must_use]
    pub fn checked_tan(self) -> Option<Self> {
        self.tan().checked()
    }

    /// Inverse sine `asin(self)`.
    #[inline]
    #[must_use]
    pub fn asin(self) -> Self {
        let factor = (1.0 - self.v * self.v).sqrt().recip();
        Self {
            v: self.v.asin(),
            d: self.d.map(|x| x * factor),
        }
    }

    /// Domain-guarded inverse sine `asin(self)`, returning `None` if `|self.v| >= 1` (or `> 1`
    /// with zero derivatives).
    #[inline]
    #[must_use]
    pub fn checked_asin(self) -> Option<Self> {
        if self.v.abs() > 1.0 || (self.v.abs() == 1.0 && self.d.iter().any(|&x| x != 0.0)) {
            return None;
        }
        if self.v.abs() == 1.0 {
            return Self::constant(self.v.asin()).checked();
        }
        self.asin().checked()
    }

    /// Inverse cosine `acos(self)`.
    #[inline]
    #[must_use]
    pub fn acos(self) -> Self {
        let factor = -(1.0 - self.v * self.v).sqrt().recip();
        Self {
            v: self.v.acos(),
            d: self.d.map(|x| x * factor),
        }
    }

    /// Domain-guarded inverse cosine `acos(self)`, returning `None` if `|self.v| >= 1` (or `> 1`
    /// with zero derivatives).
    #[inline]
    #[must_use]
    pub fn checked_acos(self) -> Option<Self> {
        if self.v.abs() > 1.0 || (self.v.abs() == 1.0 && self.d.iter().any(|&x| x != 0.0)) {
            return None;
        }
        if self.v.abs() == 1.0 {
            return Self::constant(self.v.acos()).checked();
        }
        self.acos().checked()
    }

    /// Inverse tangent `atan(self)`.
    #[inline]
    #[must_use]
    pub fn atan(self) -> Self {
        let factor = (1.0 + self.v * self.v).recip();
        Self {
            v: self.v.atan(),
            d: self.d.map(|x| x * factor),
        }
    }

    /// Four-quadrant inverse tangent `atan2(self, x)` (`y = self`, `x = rhs`), computed without
    /// squaring `r = hypot(y, x)` so extreme scales avoid overflow/underflow.
    #[inline]
    #[must_use]
    pub fn atan2(self, x: Self) -> Self {
        let r = self.v.hypot(x.v);
        let dy_coeff = (x.v / r) / r;
        let dx_coeff = -(self.v / r) / r;
        Self {
            v: self.v.atan2(x.v),
            d: std::array::from_fn(|i| dy_coeff * self.d[i] + dx_coeff * x.d[i]),
        }
    }

    /// Domain-guarded `atan2(self, x)`, returning `None` at `(0, 0)` or on non-finite results.
    #[inline]
    #[must_use]
    pub fn checked_atan2(self, x: Self) -> Option<Self> {
        if self.v == 0.0 && x.v == 0.0 {
            return None;
        }
        self.atan2(x).checked()
    }

    /// Hyperbolic sine `sinh(self)`.
    #[inline]
    #[must_use]
    pub fn sinh(self) -> Self {
        let c = self.v.cosh();
        Self {
            v: self.v.sinh(),
            d: self.d.map(|x| x * c),
        }
    }

    /// Domain-guarded `sinh(self)`.
    #[inline]
    #[must_use]
    pub fn checked_sinh(self) -> Option<Self> {
        self.sinh().checked()
    }

    /// Hyperbolic cosine `cosh(self)`.
    #[inline]
    #[must_use]
    pub fn cosh(self) -> Self {
        let s = self.v.sinh();
        Self {
            v: self.v.cosh(),
            d: self.d.map(|x| x * s),
        }
    }

    /// Domain-guarded `cosh(self)`.
    #[inline]
    #[must_use]
    pub fn checked_cosh(self) -> Option<Self> {
        self.cosh().checked()
    }

    /// Hyperbolic tangent `tanh(self)`.
    #[inline]
    #[must_use]
    pub fn tanh(self) -> Self {
        let t = self.v.tanh();
        let factor = 1.0 - t * t;
        Self {
            v: t,
            d: self.d.map(|x| x * factor),
        }
    }

    /// Inverse hyperbolic sine `asinh(self)`.
    #[inline]
    #[must_use]
    pub fn asinh(self) -> Self {
        let factor = self.v.hypot(1.0).recip();
        Self {
            v: self.v.asinh(),
            d: self.d.map(|x| x * factor),
        }
    }

    /// Inverse hyperbolic cosine `acosh(self)`, factoring `sqrt(v - 1) * sqrt(v + 1)` to avoid
    /// `(v - 1) * (v + 1)` overflow for large `v > 1e154`.
    #[inline]
    #[must_use]
    pub fn acosh(self) -> Self {
        let factor = ((self.v - 1.0).sqrt() * (self.v + 1.0).sqrt()).recip();
        Self {
            v: self.v.acosh(),
            d: self.d.map(|x| x * factor),
        }
    }

    /// Domain-guarded `acosh(self)`, returning `None` if `self.v < 1`, or `self.v == 1` with
    /// non-zero derivatives.
    #[inline]
    #[must_use]
    pub fn checked_acosh(self) -> Option<Self> {
        if self.v < 1.0 || (self.v == 1.0 && self.d.iter().any(|&x| x != 0.0)) {
            return None;
        }
        if self.v == 1.0 {
            return Self::ZERO.checked();
        }
        self.acosh().checked()
    }

    /// Inverse hyperbolic tangent `atanh(self)`.
    #[inline]
    #[must_use]
    pub fn atanh(self) -> Self {
        let factor = (1.0 - self.v * self.v).recip();
        Self {
            v: self.v.atanh(),
            d: self.d.map(|x| x * factor),
        }
    }

    /// Domain-guarded `atanh(self)`, returning `None` if `|self.v| >= 1`.
    #[inline]
    #[must_use]
    pub fn checked_atanh(self) -> Option<Self> {
        if self.v.is_nan() || self.v.abs() >= 1.0 {
            return None;
        }
        self.atanh().checked()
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
        Dual::neg(self)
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
