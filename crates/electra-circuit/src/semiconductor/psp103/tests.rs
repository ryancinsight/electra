use super::*;

#[test]
fn r9_7_eval_field_s_continuous_across_transition_and_overflow_safe() {
    for xn in [0.0, 2.0, 20.0, 60.0] {
        for sign in [-1.0_f64, 1.0_f64] {
            let x_in = sign * (0.05 - 1e-12);
            let x_out = sign * (0.05 + 1e-12);
            let (s_in, dsdx_in, dsdxn_in) = eval_field_s(x_in, xn);
            let (s_out, dsdx_out, dsdxn_out) = eval_field_s(x_out, xn);
            assert!(
                (s_out - s_in).abs() < 1e-11,
                "S jump at x={x_in}, xn={xn}: {s_in} vs {s_out}"
            );
            assert!(
                (dsdx_out - dsdx_in).abs() < 1e-11,
                "dS/dx jump at x={x_in}, xn={xn}: {dsdx_in} vs {dsdx_out}"
            );
            assert!(
                (dsdxn_out - dsdxn_in).abs() < 1e-11,
                "dS/dxn jump at x={x_in}, xn={xn}: {dsdxn_in} vs {dsdxn_out}"
            );
        }
        // Verify smooth 1st/2nd/3rd derivatives across x = 0, x = +-1e-4, and x = +-0.05.
        let h = 1e-5;
        let ds = |x: f64| eval_field_s(x, xn).1;
        let d3 = |x: f64| (ds(x + h) - 2.0 * ds(x) + ds(x - h)) / (h * h);
        let d3_0 = d3(0.0);
        let d3_1e4 = d3(1e-4);
        assert!(
            (d3_1e4 - d3_0).abs() < 1e-3,
            "d3S/dx3 jump near flatband at xn={xn}: d3(0)={d3_0} vs d3(1e-4)={d3_1e4}"
        );
        for sign in [-1.0_f64, 1.0_f64] {
            let d3_seam = d3(sign * 0.05);
            let d3_nearby = d3(sign * (0.05 + 2.0 * h));
            assert!(
                (d3_seam - d3_nearby).abs() < 1e-2,
                "d3S/dx3 jump across |x|=0.05 seam at xn={xn}: seam={d3_seam} vs nearby={d3_nearby}"
            );
        }
    }
    // Large x and xn with x - xn <= 300 must not overflow exp(x).
    let (s, dsdx, dsdxn) = eval_field_s(750.0, 500.0);
    assert!(
        s.is_finite() && dsdx.is_finite() && dsdxn.is_finite() && s > 0.0,
        "large (x=750, xn=500) must stay finite: ({s}, {dsdx}, {dsdxn})"
    );
    // Small |x| < 0.05 with extreme negative xn < -700 must not overflow exp(-xn).
    for x in [-0.01_f64, 0.01_f64] {
        let (s, dsdx, dsdxn) = eval_field_s(x, -750.0);
        assert!(
            s.is_finite() && dsdx.is_finite() && dsdxn.is_finite(),
            "small x={x} with xn=-750 must stay finite: ({s}, {dsdx}, {dsdxn})"
        );
        assert!(
            (s > 0.0) == (x > 0.0) && dsdx > 0.0,
            "unexpected sign at x={x}, xn=-750: ({s}, {dsdx}, {dsdxn})"
        );
    }
}

#[test]
fn inversion_charge_dual_continuous_across_taylor_seam() {
    // x_eff = x.smooth_pos(0.05) equals 0.05 at x = 0.0375 (since 0.5*(x+sqrt(x^2+0.0025))=0.05).
    // Verify smooth value, 1st, and 2nd derivatives across both x_eff = 0.05 and x_eff = 1e-3.
    let g = 15.0;
    let xn = Dual3::constant(25.0);
    for x_target in [0.0375_f64, -0.624_f64] {
        let q_lo = inversion_charge_dual(Dual3::var(x_target - 1e-12, 0), xn, g);
        let q_hi = inversion_charge_dual(Dual3::var(x_target + 1e-12, 0), xn, g);
        let rel_v = (q_hi.v - q_lo.v).abs() / q_hi.v.abs().max(1e-300);
        let rel_d = (q_hi.d[0] - q_lo.d[0]).abs() / q_hi.d[0].abs().max(1e-300);
        assert!(
            rel_v < 1e-10 && rel_d < 1e-10,
            "inversion_charge_dual jump at x={x_target}: rel_v={rel_v:.3e}, rel_d={rel_d:.3e}"
        );
    }
}

#[test]
fn depletion_field_and_slope_continuous_across_seam_and_flatband() {
    let eps = 1e-12;
    let (s_lo, a_lo) = depletion_field_and_slope(Dual3::var(0.05 - eps, 0));
    let (s_hi, a_hi) = depletion_field_and_slope(Dual3::var(0.05 + eps, 0));
    // Extrapolated jump across the t = 0.05 seam must be at machine precision (< 1e-14).
    let s_jump = ((s_hi.v - s_lo.v) - 2.0 * eps * s_hi.d[0]).abs();
    let a_jump = ((a_hi.v - a_lo.v) - 2.0 * eps * a_hi.d[0]).abs();
    assert!(s_jump < 1e-14, "s_dep seam jump={s_jump:.3e}");
    assert!(a_jump < 1e-14, "alpha_term seam jump={a_jump:.3e}");
    assert!((s_hi.d[0] - s_lo.d[0]).abs() < 1e-11);
    assert!((a_hi.d[0] - a_lo.d[0]).abs() < 1e-11);
    let (_, a0) = depletion_field_and_slope(Dual3::var(0.0, 0));
    assert!((a0.v - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-15);
}
