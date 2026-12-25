//! Kernels of the radial diffusion equation. All arguments are dimensionless.
use crate::Complex64;

/// `(x/2) I0(x) / I1(x) - 1` for `x = (1 + j) depth`, where `depth` is the wire
/// radius over the skin depth. It is the relative rise of the impedance above DC.
///
/// The continued fraction `y/(2 + y/(3 + ...))` with `y = x^2/4` keeps both
/// components of a small rise. Above a depth of 20 the terms of order
/// `exp(-2 depth)` vanish and the ratio of the two asymptotic series is exact to
/// the last digits.
pub(super) fn rise(depth: f64) -> Complex64 {
    if depth <= 20. {
        let half = 0.5 * depth * depth;
        // At most 44 terms, chosen for full precision in both components.
        let terms = 12 + (1.6 * depth) as u32;
        let mut tail = Complex64::default();
        for k in (2..=terms).rev() {
            let (re, im) = (f64::from(k) + tail.re, tail.im);
            let scale = half / (re * re + im * im);
            tail = Complex64::new(im * scale, re * scale);
        }
        return tail;
    }
    // 1 / (8 x), and the term ratios of I0 and I1.
    let step = Complex64::new(0.0625, -0.0625) / depth;
    let one = Complex64::from(1.);
    let (mut a, mut b, mut i0, mut i1) = (one, one, one, one);
    for k in 1..=22_u32 {
        let odd = f64::from(2 * k - 1).powi(2);
        let scale = f64::from(k).recip();
        a = a * step * (odd * scale);
        b = b * step * ((odd - 4.) * scale);
        i0 += a;
        i1 += b;
        if a.norm_sqr() < 1e-36 {
            break;
        }
    }
    Complex64::new(0.5, 0.5) * depth * (i0 / i1) - 1.
}

/// Field `u` and enclosed current moment `g = integral of r u dr` at one surface of a
/// tube whose other surface carries no field, with `u = 1` there. The march runs from
/// that surface to the outer one if `outwards`, otherwise to the bore. Lengths are in
/// units of the skin depth.
///
/// The solution grows along the march, so successive Taylor series are stable. A wall
/// thicker than 20 skin depths starts inside the metal, because the far surface
/// contributes less than `exp(-40)`.
pub(super) fn march(bore: f64, wall: f64, outwards: bool) -> (Complex64, Complex64) {
    // A smaller bore is the same as none. Its square would leave the numeric range.
    let bore = bore.max(1e-100);
    let mut left = wall.min(20.);
    // Outwards the radius adds up from the bore, so that a small one keeps its digits.
    let mut out = bore + (wall - left);
    let sign = if outwards { -1. } else { 1. };
    let mut u = Complex64::from(1.);
    let mut g = Complex64::default();
    while left > 0. {
        let r = if outwards { out } else { bore + left };
        // Series in s with r' = r (1 - s). Terms fall like s^n and |M s|^n / n!.
        let step = left.min(0.25 * r).min(4.);
        let s = step / r;
        left -= step;
        out += step;
        // (1 - s) u' = M^2 G and G' = (1 - s) u, with M^2 = 2 j r^2 and G = g / r^2.
        // A march outwards reverses the sign of s and G.
        let square = 2. * r * r;
        let (mut before, mut last) = (Complex64::default(), u);
        let mut moment = g / (r * r);
        let (mut sum, mut total, mut power) = (u, moment, 1.);
        for n in 0..60_u32 {
            let inverse = f64::from(n + 1).recip();
            let driven = Complex64::new(-moment.im, moment.re) * square;
            let next = (last * (sign * f64::from(n)) + driven) * inverse;
            moment = (last - before * sign) * inverse;
            (before, last) = (last, next);
            power *= s;
            let (du, dg) = (next * power, moment * power);
            sum += du;
            total += dg;
            if n > 2 && settled(du, sum) && settled(dg, total) {
                break;
            }
        }
        u = sum;
        g = total * (r * r);
    }
    (u, g)
}

/// Each component of the last term is below the rounding of its sum.
fn settled(term: Complex64, sum: Complex64) -> bool {
    let limit = 0.125 * f64::EPSILON;
    term.re.abs() <= limit * sum.re.abs() && term.im.abs() <= limit * sum.im.abs()
}
