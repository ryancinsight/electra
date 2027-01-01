//! Stack-allocated forward-mode dual numbers [`Dual<K>`] covering the IEEE 1364-2005 Verilog-A
//! mathematical operator set with exact analytical derivatives and finite-domain guards.

mod elementary;
mod operators;
pub(crate) mod slopes;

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
            d: std::array::from_fn(|i| slopes::quotient(self.v, rhs.v, self.d[i], rhs.d[i])),
        }
    }

    /// Domain-guarded quotient `self / rhs`, returning `None` if `rhs.v == 0` or non-finite.
    #[inline]
    #[must_use]
    pub fn checked_div(self, rhs: Self) -> Option<Self> {
        if !self.is_finite() || !rhs.is_finite() || rhs.v == 0.0 {
            return None;
        }
        self.div(rhs).checked()
    }

    /// Reciprocal `1 / self`.
    #[inline]
    #[must_use]
    pub fn recip(self) -> Self {
        let inv = self.v.recip();

        Self {
            v: inv,
            d: self.d.map(|x| -(x / self.v) / self.v),
        }
    }

    /// Domain-guarded reciprocal `1 / self`, returning `None` if `self.v == 0` or non-finite.
    #[inline]
    #[must_use]
    pub fn checked_recip(self) -> Option<Self> {
        if !self.is_finite() || self.v == 0.0 {
            return None;
        }
        self.recip().checked()
    }

    /// Absolute value `|self|` (subgradient `0` at `self.v == 0`; propagates `NaN`).
    #[inline]
    #[must_use]
    pub fn abs(self) -> Self {
        if self.v.is_nan() || self.d.iter().any(|seed| !seed.is_finite()) {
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
}
