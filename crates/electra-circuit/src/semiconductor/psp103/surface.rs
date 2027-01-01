use super::*;

#[inline]
pub(super) fn dual_hypot_const(x: Dual3, c: f64) -> Dual3 {
    let r = x.v.hypot(c);
    let slope = if r == 0.0 { 0.0 } else { x.v / r };
    Dual3 {
        v: r,
        d: x.d.map(|d| d * slope),
    }
}

/// Evaluate exact depletion field `S_dep(t) = sqrt(exp(-t) + t - 1)` and its no-chain slope
/// `alpha_term(t) = (1 - exp(-t)) / (2 * S_dep(t))` (approaching `1 / sqrt(2)` as `t -> 0+`)
/// with an 11-term Taylor branch for `t < 0.05` so both value and derivatives are smooth to
/// machine precision across flatband and across the `t = 0.05` transition.
#[inline]
pub(super) fn depletion_field_and_slope(t: Dual3) -> (Dual3, Dual3) {
    if t.v < 0.05 {
        const INV_FACT_P: [f64; 11] = [
            1.0 / 2.0,
            1.0 / 6.0,
            1.0 / 24.0,
            1.0 / 120.0,
            1.0 / 720.0,
            1.0 / 5_040.0,
            1.0 / 40_320.0,
            1.0 / 362_880.0,
            1.0 / 3_628_800.0,
            1.0 / 39_916_800.0,
            1.0 / 479_001_600.0,
        ];
        const INV_FACT_Q: [f64; 11] = [
            1.0,
            1.0 / 2.0,
            1.0 / 6.0,
            1.0 / 24.0,
            1.0 / 120.0,
            1.0 / 720.0,
            1.0 / 5_040.0,
            1.0 / 40_320.0,
            1.0 / 362_880.0,
            1.0 / 3_628_800.0,
            1.0 / 39_916_800.0,
        ];
        let mut p = Dual3::constant(0.0);
        let mut q = Dual3::constant(0.0);
        for n in (0..INV_FACT_P.len()).rev() {
            let sgn = if n % 2 == 0 { 1.0 } else { -1.0 };
            p = p.mul(t).add_const(sgn * INV_FACT_P[n]);
            q = q.mul(t).add_const(sgn * INV_FACT_Q[n]);
        }
        let sqrt_p = p.sqrt();
        let s_dep = t.mul(sqrt_p);
        let alpha_term = q.div(sqrt_p.scale(2.0));
        (s_dep, alpha_term)
    } else {
        let neg_em1 = (-t).exp_m1();
        let f_dep = neg_em1.add(t);
        let s_dep = f_dep.sqrt();
        let alpha_term = (-neg_em1).div(s_dep.scale(2.0));
        (s_dep, alpha_term)
    }
}

/// Evaluate signed normalized semiconductor field function `S(x, x_n)` and its partial derivatives
/// `(S, ∂S/∂x, ∂S/∂x_n)` where:
/// `F(x, x_n) = exp(-x) + x - 1 + exp(-x_n) * (exp(x) - x - 1) >= 0`,
/// `S(x, x_n) = sgn(x) * sqrt(F(x, x_n))` (globally `C^∞`, strictly increasing, `S'(0) > 0`).
#[inline]
pub(super) fn field_at(xn: f64) -> impl Fn(f64) -> (f64, f64, f64) {
    // x_n is fixed throughout this endpoint solve. In the scaled regime
    // only exp(x_n) is needed. Avoid forming an overflowing exp(−x_n).
    let carrier = if -xn > 300. { xn.exp() } else { (-xn).exp() };
    move |x| eval_field_s(x, xn, carrier)
}

fn eval_field_s(x: f64, xn: f64, carrier: f64) -> (f64, f64, f64) {
    // Small-|x| Taylor series eliminates 0/0 cancellation near flatband x = 0 and keeps S through
    // d³S/dx³ smooth to machine precision across the |x| = 0.05 transition.
    if x.abs() < 0.05 {
        const INV_FACT: [f64; 11] = [
            1.0 / 2.0,
            1.0 / 6.0,
            1.0 / 24.0,
            1.0 / 120.0,
            1.0 / 720.0,
            1.0 / 5_040.0,
            1.0 / 40_320.0,
            1.0 / 362_880.0,
            1.0 / 3_628_800.0,
            1.0 / 39_916_800.0,
            1.0 / 479_001_600.0,
        ];
        // Factor exp(-x_n) when -x_n > 300 so extreme forward-bulk calls never overflow exp(-x_n).
        let (a, b, scale, xn_factor) = if -xn > 300.0 {
            let e_pos_xn = carrier;
            (e_pos_xn + 1.0, e_pos_xn - 1.0, (-0.5 * xn).exp(), 1.0)
        } else {
            let e_neg_xn = carrier;
            (1.0 + e_neg_xn, 1.0 - e_neg_xn, 1.0, e_neg_xn)
        };
        // F(x) / (scale^2 * x^2) = sum_{n=0}^{10} c_n * x^n / (n + 2)!, c_{2k} = a, c_{2k+1} = -b.
        let mut g = 0.0_f64;
        let mut dg_dx = 0.0_f64;
        let mut h_xn = 0.0_f64;
        for n in (0..INV_FACT.len()).rev() {
            let cn = if n % 2 == 0 { a } else { -b } * INV_FACT[n];
            g = g * x + cn;
            if n > 0 {
                dg_dx = dg_dx * x + (n as f64) * cn;
            }
            h_xn = h_xn * x + INV_FACT[n];
        }
        let sqrt_g = g.sqrt();
        let s = scale * x * sqrt_g;
        let ds_dx = scale * (sqrt_g + 0.5 * x * dg_dx / sqrt_g);
        // ∂(F/(scale^2 * x^2))/∂x_n = -xn_factor * sum_{n=0}^{10} x^n / (n + 2)!
        let dg_dxn = -xn_factor * h_xn;
        let ds_dxn = scale * 0.5 * x * dg_dxn / sqrt_g;
        return (s, ds_dx, ds_dxn);
    }

    let e_neg_xn = carrier;

    // Overflow-safe evaluation: factor `exp(m)` when any exponent exceeds 300 so trial steps
    // under large gate or bulk swings never compute `INF / INF = NaN`.
    let m = (-x).max(x - xn).max(-xn).max(0.0);
    if m > 300.0 {
        let e_neg_m = (-m).exp();
        let e_neg_x_m = (-x - m).exp();
        let e_x_xn_m = (x - xn - m).exp();
        let e_neg_xn_m = (-xn - m).exp();
        let f_dep_s = e_neg_x_m + (x - 1.0) * e_neg_m;
        let f_inv_s = e_x_xn_m - (x + 1.0) * e_neg_xn_m;
        let f_s = (f_dep_s + f_inv_s).max(1e-300);
        let sqrt_fs = f_s.sqrt();
        let half_scale = (0.5 * m).exp();
        let sgn = if x >= 0.0 { 1.0 } else { -1.0 };
        let s = sgn * half_scale * sqrt_fs;
        let df_dx_s = (e_neg_m - e_neg_x_m) + (e_x_xn_m - e_neg_xn_m);
        let ds_dx = sgn * 0.5 * half_scale * df_dx_s / sqrt_fs;
        let ds_dxn = -sgn * 0.5 * half_scale * f_inv_s / sqrt_fs;
        return (s, ds_dx, ds_dxn);
    }

    let neg_x_expm1 = (-x).exp_m1();
    let f_dep = neg_x_expm1 + x;
    let (f_inv, df_inv_dx) = if x.abs() < 1.0 {
        let x_expm1 = x.exp_m1();
        (e_neg_xn * (x_expm1 - x), e_neg_xn * x_expm1)
    } else {
        let e_x_minus_xn = (x - xn).exp();
        (e_x_minus_xn - (x + 1.0) * e_neg_xn, e_x_minus_xn - e_neg_xn)
    };
    let f = (f_dep + f_inv).max(0.0);
    let sqrt_f = f.sqrt();
    let sgn = if x >= 0.0 { 1.0 } else { -1.0 };
    let s = sgn * sqrt_f;
    // dF/dx = (1 - exp(-x)) + (exp(x - xn) - exp(-xn))
    let df_dx = -neg_x_expm1 + df_inv_dx;
    let ds_dx = sgn * 0.5 * df_dx / sqrt_f;
    // dF/dxn = -f_inv
    let ds_dxn = -sgn * 0.5 * f_inv / sqrt_f;
    (s, ds_dx, ds_dxn)
}

/// Solve `x + G * S(x, x_n) = x_g` to `< 1e-14` accuracy and lift the root into [`Dual3`] via
/// the exact implicit function theorem.
pub(super) fn solve_sp_dual(xg: Dual3, xn: Dual3, g: f64) -> Dual3 {
    let xgv = xg.v;
    let xnv = xn.v;
    let g2 = g * g;

    // Globally accurate smooth analytic initial guess across accumulation, depletion, and inversion.
    let mut x = if xgv <= 0.0 {
        // Accumulation: x < 0, x - G * exp(-x/2) ≈ xg -> x ≈ -2 ln((|xg| + G) / G).
        let ax = -xgv;
        let guess_lin = xgv / (1.0 + g * std::f64::consts::FRAC_1_SQRT_2);
        let guess_exp = -2.0 * (ax / g + 1.0).ln();
        guess_lin.max(guess_exp)
    } else {
        // Depletion guess: (xg - x)^2 = G^2 (x - 1) => x_dep = xg + G^2/2 - G sqrt(xg + G^2/4 - 1)
        let rad = (xgv + 0.25 * g2).max(0.0);
        let x_dep = (xgv + 0.5 * g2 - g * rad.sqrt()).max(0.0);
        // Strong-inversion cap: x_inv ≈ xn + 2 ln(max((xg - xn)/G, 1))
        let excess = ((xgv - xnv) / g).max(1.0);
        let x_inv = xnv + 2.0 * excess.ln();
        x_dep.min(x_inv)
    };

    // Tight, exact monotone bracket so bisection never wanders into exponential overflow even
    // for huge |xg| (e.g. |V_gs| > 25 V).
    let (mut lo, mut hi) = if xgv >= 0.0 {
        let hi_cap = xnv.max(0.0) + 2.0 * (xgv / g + 2.0).ln() + 4.0;
        (0.0_f64, xgv.min(hi_cap))
    } else {
        let lo_cap = -2.0 * (xgv.abs() / g + 2.0).ln() - 4.0;
        (xgv.max(lo_cap), 0.0_f64)
    };
    x = x.clamp(lo, hi);

    // Invariant at every loop boundary, including the iteration limit:
    // field is the value and both partial derivatives at the current x.
    let evaluate = field_at(xnv);
    let mut field = evaluate(x);
    for _ in 0..64 {
        let (s, ds_dx, _) = field;
        let h = x + g * s - xgv;
        if h.abs() <= 1e-14 * (1.0 + xgv.abs()) {
            break;
        }
        if h < 0.0 {
            lo = lo.max(x);
        } else {
            hi = hi.min(x);
        }
        let dh = 1.0 + g * ds_dx;
        let trial = x - h / dh;
        if trial > lo && trial < hi {
            x = trial;
        } else {
            x = 0.5 * (lo + hi);
        }
        field = evaluate(x);
    }

    let (_, ds_dx, ds_dxn) = field;
    let inv_dh = (1.0 + g * ds_dx).recip();
    let dx_dxg = inv_dh;
    let dx_dxn = -(g * ds_dxn) * inv_dh;
    Dual3 {
        v: x,
        d: [
            dx_dxg * xg.d[0] + dx_dxn * xn.d[0],
            dx_dxg * xg.d[1] + dx_dxn * xn.d[1],
            dx_dxg * xg.d[2] + dx_dxn * xn.d[2],
        ],
    }
}

/// Globally `C^∞` rationalized normalized inversion charge `q_i(x, x_n) = G * F_inv / (S + S_dep)`
/// with smooth positive-part regularization `x_eff = x.smooth_pos(0.05)` so weak-inversion
/// subthreshold current retains full 16-digit precision without `S - S_dep` cancellation and
/// accumulation smoothly decays as `exp(x - x_n)` with zero branch discontinuities.
pub(super) fn inversion_charge_dual<const K: usize>(x: Dual<K>, xn: Dual<K>, g: f64) -> Dual<K> {
    let x_eff = x.smooth_pos(0.05);
    // Small-x_eff Taylor series prevents 1 - (1+t)e^{-t} and e^{-t}+t-1 cancellation in
    // accumulation while keeping value and derivatives smooth to machine precision across t = 0.05.
    let (one_minus_lin, f_dep) = if x_eff.v < 0.05 {
        const INV_FACT: [f64; 11] = [
            1.0 / 2.0,
            1.0 / 6.0,
            1.0 / 24.0,
            1.0 / 120.0,
            1.0 / 720.0,
            1.0 / 5_040.0,
            1.0 / 40_320.0,
            1.0 / 362_880.0,
            1.0 / 3_628_800.0,
            1.0 / 39_916_800.0,
            1.0 / 479_001_600.0,
        ];
        // (1 - (1 + t)e^{-t}) / t^2 = sum_{n=0}^{10} (-1)^n (n + 1) t^n / (n + 2)!
        // (e^{-t} + t - 1) / t^2     = sum_{n=0}^{10} (-1)^n t^n / (n + 2)!
        let t = x_eff.v;
        let mut p_oml = 0.0_f64;
        let mut dp_oml = 0.0_f64;
        let mut p_fd = 0.0_f64;
        let mut dp_fd = 0.0_f64;
        for n in (0..INV_FACT.len()).rev() {
            let sgn = if n % 2 == 0 { 1.0 } else { -1.0 };
            let c_fd = sgn * INV_FACT[n];
            let c_oml = c_fd * ((n + 1) as f64);
            p_oml = p_oml * t + c_oml;
            p_fd = p_fd * t + c_fd;
            if n > 0 {
                dp_oml = dp_oml * t + (n as f64) * c_oml;
                dp_fd = dp_fd * t + (n as f64) * c_fd;
            }
        }
        let t2 = t * t;
        let oml_v = t2 * p_oml;
        let doml_dt = 2.0 * t * p_oml + t2 * dp_oml;
        let fd_v = t2 * p_fd;
        let dfd_dt = 2.0 * t * p_fd + t2 * dp_fd;
        (
            Dual {
                v: oml_v,
                d: x_eff.d.map(|dx| dx * doml_dt),
            },
            Dual {
                v: fd_v,
                d: x_eff.d.map(|dx| dx * dfd_dt),
            },
        )
    } else {
        let t = x_eff.v;
        let neg_em1 = (-t).exp_m1();
        let e_neg = neg_em1 + 1.0;
        // 1 - (1 + t) * exp(-t) = -(exp(-t) - 1) - t * exp(-t); d/dt = t * exp(-t).
        let oml_v = -neg_em1 - t * e_neg;
        let doml_dt = t * e_neg;
        // exp(-t) + t - 1 = (exp(-t) - 1) + t; d/dt = 1 - exp(-t) = -(exp(-t) - 1).
        let fd_v = neg_em1 + t;
        let dfd_dt = -neg_em1;
        (
            Dual {
                v: oml_v,
                d: x_eff.d.map(|dx| dx * doml_dt),
            },
            Dual {
                v: fd_v,
                d: x_eff.d.map(|dx| dx * dfd_dt),
            },
        )
    };
    let u = x.sub(xn);
    if u.v > 300.0 {
        let half_u = u.scale(0.5);
        let e_neg_u = u.scale(-1.0).exp();
        let e_neg_half_u = half_u.scale(-1.0).exp();
        let s_dep_s = f_dep.sqrt().mul(e_neg_half_u);
        let s_tot_s = f_dep.mul(e_neg_u).add(one_minus_lin).sqrt();
        return half_u
            .exp()
            .mul(one_minus_lin)
            .div(s_tot_s.add(s_dep_s))
            .scale(g);
    }
    let f_inv = u.exp().mul(one_minus_lin);
    let s_dep = f_dep.sqrt();
    let s_tot = f_dep.add(f_inv).sqrt();
    f_inv.div(s_tot.add(s_dep)).scale(g)
}
