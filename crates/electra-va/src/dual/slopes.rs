//! Directional derivatives shared by fixed-width and flat-slab evaluation.

/// For q=x/y, dq=(dx-q*dy)/y. Divide the terms separately only if the
/// numerator cannot be represented, e.g. x=1e308, y=5e307, dy=1e308.
#[inline]
pub(crate) fn quotient(q: f64, y: f64, dx: f64, dy: f64) -> f64 {
    let top = (-q).mul_add(dy, dx);
    if top.is_finite() {
        top / y
    } else {
        dx / y - q * (dy / y)
    }
}

/// Derive x^p before rounding the primal to zero. Retain the inexpensive
/// p*v/x path when both v and the numerator have a normal representation.
#[inline]
pub(crate) fn power(x: f64, p: f64, v: f64) -> f64 {
    if p == 1. {
        return 1.;
    }
    if p == 0. || x == 0. {
        return 0.;
    }
    let num = p * v;
    if v.is_normal() && num.is_normal() {
        num / x
    } else {
        p * x.powf(p - 1.)
    }
}

/// atan2(y,x) is homogeneous of degree zero. Normalize both coordinates by
/// their largest magnitude before computing the cross product. The squared
/// length then lies in [1,2], even if hypot itself would overflow.
#[inline]
pub(crate) fn angle(y: f64, x: f64) -> impl Fn(f64, f64) -> f64 {
    let scale = y.abs().max(x.abs());
    let (u, v) = (y / scale, x / scale);
    let norm = u * u + v * v;
    move |dy, dx| {
        let cross = v * dy - u * dx;
        if cross.is_finite() {
            (cross / scale) / norm
        } else {
            (v * (dy / scale) - u * (dx / scale)) / norm
        }
    }
}

/// Return the smooth positive part and both partials. For negative x,
/// (x+r)/2 = eps²/(2(r-x)). Rationalize using normalized coordinates
/// so neither the sum nor r has to fit before the factor of one half.
#[inline]
pub(crate) fn positive(x: f64, eps: f64) -> (f64, f64, f64) {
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
