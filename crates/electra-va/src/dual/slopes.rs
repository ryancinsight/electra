//! Directional derivatives shared by fixed-width and flat-slab evaluation.

/// Split a finite nonzero binary64 number as m * 2^e, 1 <= |m| < 2.
/// Multiplying subnormals by 2^52 lifts even the minimum to normal range.
fn split(mut v: f64) -> (f64, i32) {
    let mut adjustment = 0;
    if v.is_subnormal() {
        v *= 4503599627370496.;
        adjustment = 52;
    }
    let bits = v.to_bits();
    let field = ((bits >> 52) & 2047) as i32;
    (
        f64::from_bits((bits & !(2047 << 52)) | (1023 << 52)),
        field - 1023 - adjustment,
    )
}
/// Scale a normal mantissa without forming a nonrepresentable scale factor.
/// The intermediate stays normal whenever the final value can be represented.
fn scale(mut v: f64, mut e: i32) -> f64 {
    while e > 1023 {
        v *= f64::from_bits(2046 << 52);
        e -= 1023;
    }
    while e < -1022 {
        v *= f64::MIN_POSITIVE;
        e += 1022;
    }
    v * f64::from_bits(((e + 1023) as u64) << 52)
}

/// Evaluate (dx*y - x*dy)/y², aligning the two products by powers of two.
/// Correct the rounded second product with its FMA residual. In particular,
/// proportional inputs cancel even when x/y is not representable.
#[inline]
pub(crate) fn quotient(x: f64, y: f64, dx: f64, dy: f64) -> f64 {
    determinant(x, y, dx, dy, 1.)
}

/// Divide the cross product by y² times a dimensionless norm in [1,2].
/// For atan2 the larger coordinate is y. Swapping axes negates the result.
fn determinant(x: f64, y: f64, dx: f64, dy: f64, norm: f64) -> f64 {
    if !x.is_finite() || !y.is_finite() || !dx.is_finite() || !dy.is_finite() || y == 0. {
        return f64::NAN;
    }
    if dy == 0. || x == 0. {
        let d = dx / y;
        return if d.is_finite() {
            d / norm
        } else {
            (dx / norm) / y
        };
    }
    let (a, i) = split(x);
    let (b, j) = split(y);
    let (d, l) = split(dy);
    if dx == 0. {
        return scale((-(a * d) / b) / (b * norm), i + l - 2 * j);
    }
    let (c, k) = split(dx);
    let top = (j + k).max(i + l);
    let c = scale(c, j + k - top);
    let d = scale(d, i + l - top);
    let prod = a * d;
    let det = b.mul_add(c, -prod) - a.mul_add(d, -prod);
    scale((det / b) / (b * norm), top - 2 * j)
}

/// Hold two factors of the slope until the directional seed is known.
/// A nonrepresentable partial derivative can have a finite directional product.
#[inline]
pub(crate) fn power(x: f64, p: f64, v: f64) -> impl Fn(f64) -> f64 {
    let factor = if p == 1. {
        1.
    } else if p == 0. || x == 0. {
        0.
    } else {
        let num = p * v;
        if v.is_normal() && num.is_normal() {
            num / x
        } else {
            p * x.powf(p - 1.)
        }
    };
    let split = !factor.is_normal() && p != 0. && x != 0.;
    let half = if split {
        x.abs().powf(0.5 * (p - 1.))
    } else {
        1.
    };
    move |dx| {
        if !split || dx == 0. {
            if dx == 0. { 0. } else { factor * dx }
        } else {
            ((dx * half) * half) * p * v.signum() * x.signum()
        }
    }
}

#[inline]
pub(crate) fn exp(x: f64, v: f64) -> impl Fn(f64) -> f64 {
    let half = if v.is_normal() {
        None
    } else {
        Some((x * 0.5).exp())
    };
    move |dx| match half {
        Some(h) => (dx * h) * h,
        None => dx * v,
    }
}

#[inline]
pub(crate) fn log10(x: f64, dx: f64) -> f64 {
    let q = dx / x;
    if q.is_finite() {
        q * std::f64::consts::LOG10_E
    } else {
        (dx * std::f64::consts::LOG10_E) / x
    }
}

/// atan2(y,x) is homogeneous of degree zero. Normalize only the denominator.
/// Retain both original coordinates for the compensated cross product. The squared
/// length then lies in [1,2], even if hypot itself would overflow.
#[inline]
pub(crate) fn angle(y: f64, x: f64) -> impl Fn(f64, f64) -> f64 {
    let swap = y.abs() > x.abs();
    let (small, large) = if swap { (x, y) } else { (y, x) };
    let ratio = small / large;
    let norm = 1. + ratio * ratio;
    move |dy, dx| {
        if swap {
            -determinant(x, y, dx, dy, norm)
        } else {
            determinant(y, x, dy, dx, norm)
        }
    }
}

/// Return the smooth positive part and both partials. For negative x,
/// (x+r)/2 = eps²/(2(r-x)). Rationalize using normalized coordinates
/// so neither the sum nor r has to fit before the factor of one half.
#[inline]
pub(crate) fn positive(x: f64, eps: f64) -> (f64, f64, f64) {
    if !x.is_finite() || !eps.is_finite() {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let scale = x.abs().max(eps.abs());
    if scale == 0. {
        return (0., 0., 0.);
    }
    let (u, w) = (x / scale, eps / scale);
    let h = u.hypot(w);
    let (value, slope) = if x >= 0. {
        let part = 0.5 * (u + h);
        (scale * part, part / h)
    } else {
        let factor = 0.5 * (w / (h - u));
        (eps * factor, (w / h) * factor)
    };
    (value, slope, 0.5 * (w / h))
}

/// sech² x = [2 exp(-|x|)/(1+exp(-2|x|))]². Apply the factors
/// separately to avoid losing representable tangents in the saturated tail.
#[inline]
pub(crate) fn sech(x: f64) -> f64 {
    let e = (-x.abs()).exp();
    (2. * e) / (1. + e * e)
}

/// For x<0 the x partial is (eps/r) * (eps/(2*(r-x))).
/// Multiply the direction first if this product is already subnormal.
pub(crate) fn smooth_direction(x: f64, eps: f64, sx: f64, sy: f64, dx: f64, de: f64) -> f64 {
    if x < 0. && !sx.is_normal() && eps != 0. {
        let scale = x.abs().max(eps.abs());
        let (u, w) = (x / scale, eps / scale);
        let h = u.hypot(w);
        return ((dx * (w / h)) * 0.5) * (w / (h - u)) + sy * de;
    }
    sx * dx + sy * de
}

/// d(x^p)/dp = x^p ln(x). For a subnormal primal, apply two
/// square-root factors to the seed before multiplying by the logarithm.
pub(crate) fn exponent(x: f64, p: f64, v: f64) -> impl Fn(f64) -> f64 {
    let log = x.ln();
    let factor = log * v;
    let half = (!v.is_normal() || !factor.is_normal()).then(|| x.powf(0.5 * p));
    move |dp| match half {
        None => dp * factor,
        Some(h) if log.abs() > 1. => ((dp * h) * h) * log,
        Some(h) => ((dp * log) * h) * h,
    }
}

/// Dividing by a rounded subnormal norm loses direction. Normalize
/// first, since scaling both coordinates leaves the gradient unchanged.
pub(crate) fn radial(x: f64, y: f64, r: f64) -> (f64, f64) {
    if r.is_subnormal() {
        let s = x.abs().max(y.abs());
        let (a, b) = (x / s, y / s);
        let h = a.hypot(b);
        (a / h, b / h)
    } else {
        (x / r, y / r)
    }
}
