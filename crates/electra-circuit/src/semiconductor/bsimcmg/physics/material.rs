use super::*;
#[inline]
pub(super) fn dual_hypot_const(x: Dual5, c: f64) -> Dual5 {
    let r = x.v.hypot(c);
    if r == 0.0 {
        Dual5::constant(0.0)
    } else {
        let slope = x.v / r;
        Dual5 {
            v: r,
            d: x.d.map(|d| d * slope),
        }
    }
}

/// Solve the unified multi-gate charge equation
/// `F(u) = u + ln(1 + exp(u) / q0) + 2 * exp(u) - v = 0`
/// for `u = ln(q)` via Halley's method, returning `(q, u)` with exact IFT derivatives in `Dual5`.
#[inline]
pub(super) fn solve_norm_charge(v: Dual5, q0: f64) -> (Dual5, Dual5) {
    let vv = v.v;
    if vv < -45.0 {
        // Deep subthreshold: `q = exp(v)` is exact to < 1e-16 and avoids exp underflow issues.
        let qv = if vv < -700.0 { 0.0 } else { vv.exp() };
        let q = Dual5 {
            v: qv,
            d: v.d.map(|d| d * qv),
        };
        return (q, v);
    }

    let mut u = if vv > 2.0 {
        let q_init = 0.5 * (vv - (0.5 * vv).max(1.0).ln());
        q_init.max(1e-12).ln()
    } else if vv < -2.0 {
        vv
    } else {
        0.5 * vv - 0.5
    };

    for _ in 0..32 {
        let q = u.min(500.0).exp();
        let r = q / q0;
        let f = u + r.ln_1p() + 2.0 * q - vv;
        let df = 1.0 + r / (1.0 + r) + 2.0 * q;
        let d2f = r / ((1.0 + r) * (1.0 + r)) + 2.0 * q;
        let denom = df - 0.5 * f * d2f / df;
        let step = f / denom;
        u -= step;
        if step.abs() <= 1e-14 * (1.0 + u.abs()) {
            break;
        }
    }

    let qv = u.min(500.0).exp();
    let r = qv / q0;
    let df = 1.0 + r / (1.0 + r) + 2.0 * qv;
    let inv_df = df.recip();
    let u_dual = Dual5 {
        v: u,
        d: v.d.map(|d| d * inv_df),
    };
    let q_dual = Dual5 {
        v: qv,
        d: u_dual.d.map(|d| d * qv),
    };
    (q_dual, u_dual)
}

/// Silicon bandgap `E_g(T)` in `Dual5`.
#[inline]
pub(super) fn dual_silicon_eg(t_k: Dual5) -> Dual5 {
    Dual5::constant(1.16) - (t_k * t_k).scale(7.02e-4) / t_k.add_const(1108.0)
}

/// Intrinsic carrier concentration `n_i(T)` in `Dual5` (`1.45e16 m^-3` at `300.15 K`).
#[inline]
pub(super) fn dual_silicon_ni(t_k: Dual5, eg_t: Dual5, vt: Dual5) -> Dual5 {
    let eg_ref = silicon_eg(T_REF_NI);
    let vt_ref = K_B * T_REF_NI / Q_E;
    let ratio = t_k.scale(1.0 / T_REF_NI);
    let expo = (Dual5::constant(eg_ref / vt_ref) - eg_t / vt).scale(0.5);
    ratio.powf(1.5).scale(1.45e16) * expo.exp()
}

/// Smooth junction depletion charge `Q_j(v_j)` (`C^1` continuous across `fc * pb`).
#[inline]
pub(super) fn junction_charge(v_j: Dual5, cj0: f64, pb: f64, mj: f64) -> Dual5 {
    if cj0 <= 0.0 {
        return Dual5::constant(0.0);
    }
    const FC: f64 = 0.5;
    let fcp = FC * pb;
    let one_m = 1.0 - mj;
    if v_j.v <= fcp {
        let s = Dual5::constant(1.0) - v_j.scale(1.0 / pb);
        (Dual5::constant(1.0) - s.powf(one_m)).scale(cj0 * pb / one_m)
    } else {
        let s0 = 1.0 - FC;
        let q0 = cj0 * pb * (1.0 - s0.powf(one_m)) / one_m;
        let c0 = cj0 * s0.powf(-mj);
        let dc0 = cj0 * mj * s0.powf(-mj - 1.0) / pb;
        let dv = v_j.add_const(-fcp);
        Dual5::constant(q0) + dv.scale(c0) + (dv * dv).scale(0.5 * dc0)
    }
}

/// Temperature-dependent extrinsic resistor conductance `(G(T), dG/dΔT)`.
#[inline]
pub(super) fn ext_res_conductance(r0: f64, m: f64, t_dev: f64, t_nom: f64) -> (f64, f64) {
    if r0 <= 0.0 {
        return (0.0, 0.0);
    }
    // Mild positive metallic TCR `alpha = 1e-3 / K`, floored at 0.2 to stay strictly positive.
    const TCR: f64 = 1.0e-3;
    let raw = 1.0 + TCR * (t_dev - t_nom);
    let (scale, dscale_dt) = if raw > 0.2 { (raw, TCR) } else { (0.2, 0.0) };
    let r_eff = (r0 / m) * scale;
    let g = 1.0 / r_eff;
    let dg_dt = -g * dscale_dt / scale;
    (g, dg_dt)
}
