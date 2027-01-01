//! PSP 103.6 long-channel pinch-off interpolation (AX = 3).
//! All potentials here are normalized by the thermal voltage. Electra
//! applies its separate high-field correction to the resulting current.
use super::*;

/// The ordered source fixes the saturation scale. At small d the drop
/// d/(1+(d/s)^3)^(1/3) differs from d by O(d^4), so exchanging ends at
/// zero bias preserves the differential conductance and the noise limit.
pub(super) fn effective_drop(x: Dual3, qi: Dual3, g: f64, d: Dual3) -> Dual3 {
    let (depletion, slope) = depletion_field_and_slope(x.smooth_pos(0.05));
    let qb = depletion.scale(g);
    let alpha = slope.scale(g).add_const(1.);
    let p = qi.div(alpha).add_const(1.);
    let a = qi.add(qb).add_const(0.5 * g * g);
    let k = qi.mul(qi.add(qb.scale(2.)));

    // The 98% threshold gives q = 0.98 k/(a + sqrt(a² − 0.98 k)).
    // Since (qi+qb)² = k + qb², the radicand is strictly positive.
    // Carry q/k, then phi/k through the smooth minimum to avoid 0/0
    // at vanishing inversion. There the limit of s is −ln(1−0.98).
    let q_over_k = a
        .add(a.mul(a).sub(k.scale(0.98)).sqrt())
        .recip()
        .scale(0.98);
    let q = k.mul(q_over_k);
    let diff = p.sub(q);
    let radical = diff.mul(diff).add(p.mul(q).scale(0.04)).sqrt();
    let phi_over_k = p.scale(2.).mul(q_over_k).div(p.add(q).add(radical));
    let phi = k.mul(phi_over_k);
    let limit = phi.sub(phi_over_k.mul(phi.sub(a.scale(2.))).ln_1p());

    // Equivalent reciprocal cube law with a ratio in [0,1].
    let (small, large) = if d.v < limit.v {
        (d, limit)
    } else {
        (limit, d)
    };
    let r = small.div(large);
    small.mul(r.mul(r).mul(r).add_const(1.).powf(-1. / 3.))
}
