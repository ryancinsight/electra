use super::*;
impl<const K: usize> Dual<K> {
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
            d: self.d.map(slopes::exp(self.v, e)),
        }
    }

    /// Domain-guarded exponential `exp(self)`, returning `None` on overflow or `NaN`.
    #[inline]
    #[must_use]
    pub fn checked_exp(self) -> Option<Self> {
        self.is_finite().then(|| self.exp())?.checked()
    }

    /// `exp(self) - 1` with full precision near `self.v = 0`.
    #[inline]
    #[must_use]
    pub fn expm1(self) -> Self {
        let e = self.v.exp();
        Self {
            v: self.v.exp_m1(),
            d: self.d.map(slopes::exp(self.v, e)),
        }
    }

    /// Domain-guarded `exp(self) - 1`, returning `None` on overflow or `NaN`.
    #[inline]
    #[must_use]
    pub fn checked_expm1(self) -> Option<Self> {
        self.is_finite().then(|| self.expm1())?.checked()
    }

    /// Overflow-safe `exp(self)` clamped linearly above `max_arg` (`C^1` continuous).
    #[inline]
    #[must_use]
    pub fn exp_clamped(self, max_arg: f64) -> Self {
        if self.v.is_nan() || max_arg.is_nan() {
            return Self {
                v: f64::NAN,
                d: [f64::NAN; K],
            };
        }
        if self.v <= max_arg {
            self.exp()
        } else {
            let e = max_arg.exp();
            // Apply exp(max_arg) only after scaling both directions.
            let slope = slopes::exp(max_arg, e);
            let distance = 1.0 + (self.v - max_arg);
            let v = if distance.is_infinite() && self.v.is_finite() && max_arg.is_finite() {
                // Opposite signs. Scale each finite addend before summing.
                slope(self.v) + slope(1.0 - max_arg)
            } else {
                slope(distance)
            };
            if v.is_nan() {
                Self {
                    v: f64::NAN,
                    d: [f64::NAN; K],
                }
            } else {
                Self {
                    v,
                    d: self.d.map(slope),
                }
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
        Self {
            v: self.v.ln(),
            d: self.d.map(|x| x / self.v),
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
        Self {
            v: self.v.log10(),
            d: self.d.map(|a| slopes::log10(self.v, a)),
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
        Self {
            v,
            d: self.d.map(slopes::power(self.v, p, v)),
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

        let da_coeff = slopes::power(self.v, rhs.v, v);
        let db_coeff = slopes::exponent(self.v, rhs.v, v);
        Self {
            v,
            d: std::array::from_fn(|i| da_coeff(self.d[i]) + db_coeff(rhs.d[i])),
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
        if r == 0.0 && self.is_finite() && rhs.is_finite() {
            return Self::ZERO;
        }
        let (sx, sy) = slopes::radial(self.v, rhs.v, r);
        Self {
            v: r,
            d: std::array::from_fn(|i| sx * self.d[i] + sy * rhs.d[i]),
        }
    }

    /// Domain-guarded `hypot(self, rhs)`.
    #[inline]
    #[must_use]
    pub fn checked_hypot(self, rhs: Self) -> Option<Self> {
        if !self.is_finite() || !rhs.is_finite() {
            return None;
        }
        // At the origin a nonzero direction gives a cusp proportional to |t|.
        if self.v == 0. && rhs.v == 0. && self.d.iter().chain(&rhs.d).any(|d| *d != 0.) {
            return None;
        }
        self.hypot(rhs).checked()
    }

    /// Smooth `C^∞` positive part `0.5 * (self + sqrt(self^2 + eps^2))` without cancellation for
    /// negative `self.v`.
    #[inline]
    #[must_use]
    pub fn smooth_pos(self, eps: f64) -> Self {
        let (v, slope, sy) = slopes::positive(self.v, eps);
        Self {
            v,
            d: self
                .d
                .map(|a| slopes::smooth_direction(self.v, eps, slope, sy, a, 0.)),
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
        let r = self.v.hypot(1.);
        Self {
            v: self.v.atan(),
            d: self.d.map(|x| (x / r) / r),
        }
    }

    /// Four-quadrant inverse tangent `atan2(self, x)` (`y = self`, `x = rhs`), computed without
    /// squaring `r = hypot(y, x)` so extreme scales avoid overflow/underflow.
    #[inline]
    #[must_use]
    pub fn atan2(self, x: Self) -> Self {
        let slope = slopes::angle(self.v, x.v);
        Self {
            v: self.v.atan2(x.v),
            d: std::array::from_fn(|i| slope(self.d[i], x.d[i])),
        }
    }

    /// Domain-guarded `atan2(self, x)`, returning `None` at `(0, 0)` or on non-finite results.
    #[inline]
    #[must_use]
    pub fn checked_atan2(self, x: Self) -> Option<Self> {
        if !self.is_finite() || !x.is_finite() || (self.v == 0.0 && x.v == 0.0) {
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
        let factor = slopes::sech(self.v);
        Self {
            v: t,
            d: self.d.map(|x| (x * factor) * factor),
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
