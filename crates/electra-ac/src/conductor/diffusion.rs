//! Kernels of the diffusion equation. All arguments are dimensionless.
use crate::Complex64;

/// Relative rise of the wire impedance above DC, `(x/2) I0(x) / I1(x) - 1` for
/// `x = (1 + j) depth`, where `depth` is the wire radius over the skin depth.
pub(crate) fn rise(depth: f64) -> Complex64 {
    let [rise] = tails(depth);
    rise
}

/// `t[i] = (x/2) I(n-1, x) / I(n, x) - n` with `n = i + 1` and `x = (1 + j) depth`:
/// how the field of each angular order `n` enters a wire.
///
/// The continued fraction `t[i] = y/(n + 1 + t[i+1])` with `y = x^2/4` keeps both
/// components of a small value. Above a depth of 20 the terms of order
/// `exp(-2 depth)` vanish and the ratio of the two asymptotic series starts an
/// upward recurrence. Its rounding grows like `exp(n^2 / (1.4 depth))`, so it serves
/// only while that stays near ten. Higher orders take the fraction at any depth.
pub(crate) fn tails<const ORDERS: usize>(depth: f64) -> [Complex64; ORDERS] {
    let mut out = [Complex64::default(); ORDERS];
    let half = 0.5 * depth * depth;
    if depth <= 20. || (ORDERS * ORDERS) as f64 > 3.2 * depth {
        // At 1.6 terms per skin depth above the highest order both components keep
        // full precision.
        let terms = 11 + (1.6 * depth) as usize + ORDERS;
        let mut tail = Complex64::default();
        for k in (2..=terms).rev() {
            let (re, im) = (k as f64 + tail.re, tail.im);
            let scale = half / (re * re + im * im);
            tail = Complex64::new(im * scale, re * scale);
            if let Some(slot) = out.get_mut(k - 2) {
                *slot = tail;
            }
        }
        return out;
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
        if a.l1_norm() < 1e-18 {
            break;
        }
    }
    let mut tail = Complex64::new(0.5, 0.5) * depth * (i0 / i1) - 1.;
    for (n, slot) in out.iter_mut().enumerate() {
        *slot = tail;
        tail = Complex64::new(0., half) / tail - (n + 2) as f64;
    }
    out
}

/// `x coth x` and `x tanh(x/2)` for `x = (1 + j) depth`, where `depth` is the
/// thickness of a flat conductor over the skin depth.
pub(crate) fn slab(depth: f64) -> [Complex64; 2] {
    let one = Complex64::from(1.);
    if depth <= 3. {
        // x^2/(3 + x^2/(5 + ...)) and (x^2/2)/(1 + y/(3 + y/(5 + ...))) with y = x^2/4.
        let fraction = |square: f64, last: u32| {
            let mut tail = Complex64::default();
            for k in (last..=20).rev() {
                let (re, im) = (f64::from(2 * k + 1) + tail.re, tail.im);
                let scale = square / (re * re + im * im);
                tail = Complex64::new(im * scale, re * scale);
            }
            tail
        };
        let square = 2. * depth * depth;
        let shield = one + fraction(0.25 * square, 1);
        return [
            one + fraction(square, 1),
            Complex64::new(0., 0.5 * square) / shield,
        ];
    }
    let x = Complex64::new(depth, depth);
    let decay = (-x).exp();
    let square = decay * decay;
    [
        x * ((one + square) / (one - square)),
        x * ((one - decay) / (one + decay)),
    ]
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

#[cfg(test)]
mod tests {
    use super::tails;

    /// Order, depth and value from mpmath with 50 digits, on both sides of the switch
    /// between the fraction and the recurrence.
    #[test]
    fn every_order_keeps_its_digits() {
        fn check<const ORDERS: usize>(depth: f64, [re, im]: [f64; 2]) {
            let t = tails::<ORDERS>(depth)[ORDERS - 1];
            let error = (t.re / re - 1.).abs().max((t.im / im - 1.).abs());
            assert!(error < 1e-14, "order {ORDERS} at {depth}: {error:e}");
        }
        check::<1>(0.01, [2.0833333329861111e-10, 2.4999999997395832e-5]);
        check::<8>(20.5, [6.396601799150096, 9.849245313959504]);
        check::<8>(5000., [2495.7515937504604, 2499.9984059317103]);
        check::<24>(20.5, [1.9512094858321563, 7.320502660588086]);
        check::<32>(25., [2.0179386747988954, 8.476327135891811]);
        check::<32>(319., [143.6516625391631, 159.09808927750996]);
        check::<32>(321., [144.64915369171095, 160.1005949582804]);
    }
}
