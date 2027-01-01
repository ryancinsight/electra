use super::*;

/// Suite 1: Surface-potential residual `< 1e-12` across accumulation, flatband, depletion, weak,
/// moderate, and strong inversion, plus exact `n_i(300.15 K) == 8.7780912583e15 m^-3` consistency.
#[test]
fn suite1_surface_potential_residual_and_ni_consistency() {
    let t_ref = 300.15;
    let room = ThermodynamicTemperature::from_base(t_ref);
    let spec = Psp103Spec {
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let model = Psp103::new(&spec, room).expect("valid model");

    // Verify CODATA 2022 VACUUM_PERMITTIVITY is exact.
    assert!((EPS_0 - 8.854_187_818_8e-12).abs() < 1e-22);

    // Verify ni(300.15 K) == 8.7780912583e15 m^-3 (PSP 103.6, Eqs. 4.9–12).
    let phi_t = t_ref * K_B / Q_E;
    let expected_phi_b = 2.0 * phi_t * (spec.substrate_doping_m3 / 8.778_091_258_3e15).ln();
    assert!(
        (model.bulk_fermi_potential().into_base() - expected_phi_b).abs() < 1e-12,
        "phi_b mismatch: got {:.15}, expected {:.15}",
        model.bulk_fermi_potential().into_base(),
        expected_phi_b
    );

    let g = model.body_factor();
    let vfb = model.flatband_voltage().into_base();
    let phi_b = model.bulk_fermi_potential().into_base();

    // Sweep from strong accumulation through flatband, depletion, weak, moderate, and strong inv.
    let vgs_points = [
        -2.0, -1.3, -0.95, -0.6, -0.2, 0.05, 0.25, 0.45, 0.7, 1.2, 1.8, 3.0,
    ];
    let vds_vbs_pairs = [
        (0.0, 0.0),
        (0.05, 0.0),
        (1.0, 0.0),
        (0.8, -0.5),
        (-0.4, -0.2),
    ];

    for &vgs in &vgs_points {
        for &(vds, vbs) in &vds_vbs_pairs {
            let pt = model.evaluate([v(vgs), v(vds), v(vbs)]);
            let xs = pt.surface_potential_source.into_base() / phi_t;
            let xd = pt.surface_potential_drain.into_base() / phi_t;
            let vgb = vgs - vbs + correction(-vbs, vds, phi_b);
            let vsb = -vbs + correction(-vbs, vds, phi_b);
            let vdb = vds + vsb;
            let xg = (vgb - vfb) / phi_t;
            let source = (vsb.min(vdb) + phi_b) / phi_t;
            let forward = vds >= 0.;
            let drain =
                source + drain_drop(if forward { xs } else { xd }, source, g, vds.abs() / phi_t);
            let (xns, xnd) = if forward {
                (source, drain)
            } else {
                (drain, source)
            };

            let res_s = (xs + g * ref_field_s(xs, xns) - xg).abs() / (1.0 + xg.abs());
            let res_d = (xd + g * ref_field_s(xd, xnd) - xg).abs() / (1.0 + xg.abs());
            assert!(
                res_s < 1e-12,
                "source SP residual too large at Vgs={vgs}, Vds={vds}, Vbs={vbs}: {res_s:.3e}"
            );
            assert!(
                res_d < 1e-12,
                "drain SP residual too large at Vgs={vgs}, Vds={vds}, Vbs={vbs}: {res_d:.3e}"
            );
        }
    }

    // Verify PMOS mirror residual as well.
    let pspec = Psp103Spec {
        polarity: Polarity::P,
        ..spec
    };
    let pmodel = pspec.with_etamu(0.5).build(room).unwrap();
    let pt_p = pmodel.evaluate([v(-1.2), v(-0.8), v(0.2)]);
    let pt_n = model.evaluate([v(1.2), v(0.8), v(-0.2)]);
    assert!(
        (pt_p.surface_potential_source.into_base() + pt_n.surface_potential_source.into_base())
            .abs()
            < 1e-14
    );
    // PMOS: zsat is reduced by 1/(1+|lat|), so current magnitude
    // strictly exceeds its NMOS counterpart at finite saturation.
    assert!(-pt_p.drain_current.into_base() > pt_n.drain_current.into_base());
    let without = |polarity, sign| {
        let bare = Psp103Spec {
            polarity,
            velocity_saturation: PerVolt::from_base(0.),
            ..spec
        };
        bare.with_etamu(0.5)
            .build(room)
            .unwrap()
            .evaluate([v(1.2 * sign), v(0.8 * sign), v(-0.2 * sign)])
            .drain_current
            .into_base()
    };
    assert_eq!(without(Polarity::N, 1.), -without(Polarity::P, -1.));
}

/// Suite 2: `q_bm` and `alpha_m` flatband limit `1 + G/sqrt(2) = 2.146065114490137` and exact
/// depletion/inversion formulas.
#[test]
fn suite2_qbm_and_alpha_m_flatband_and_depletion() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let spec = Psp103Spec {
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let model = Psp103::new(&spec, room).unwrap();
    let g = model.body_factor();
    let phi_t = model.thermal_voltage().into_base();

    let expected_alpha_fb = 1.0 + g / 2.0_f64.sqrt();
    assert!(
        (expected_alpha_fb - 2.146_065_114_490_137).abs() < 1e-12,
        "expected flatband alpha_m = 2.146065114490137, got {expected_alpha_fb:.15}"
    );

    // At exact flatband V_gb = V_fb = -0.95 V, V_ds = 0, V_bs = 0: x_m == 0.
    let (alpha_fb, qbm_fb) = model.evaluate_midpoint_alpha_and_qbm([v(-0.95), v(0.0), v(0.0)]);
    assert!(
        (alpha_fb - expected_alpha_fb).abs() < 1e-6,
        "flatband alpha_m={alpha_fb:.12}, expected {expected_alpha_fb:.12}"
    );
    assert!(
        qbm_fb < 1e-5,
        "flatband q_bm should approach 0, got {qbm_fb:.3e}"
    );

    // Across depletion through strong inversion: match exact closed-form formulas and monotonicity.
    let mut prev_alpha = alpha_fb;
    for vgs in [-0.5, -0.2, 0.1, 0.4, 0.9, 1.8] {
        let pt = model.evaluate([v(vgs), v(0.0), v(0.0)]);
        let xm = pt.surface_potential_source.into_base() / phi_t;
        let (alpha_m, qbm) = model.evaluate_midpoint_alpha_and_qbm([v(vgs), v(0.0), v(0.0)]);
        let s_dep_ref = ((-xm).exp_m1() + xm).sqrt();
        let qbm_ref = g * s_dep_ref;
        let alpha_ref = 1.0 + g * (-(-xm).exp_m1()) / (2.0 * s_dep_ref);
        assert!(
            (qbm - qbm_ref).abs() <= 1e-10 * qbm_ref.max(1.0),
            "Vgs={vgs}: qbm={qbm:.12} vs ref={qbm_ref:.12}"
        );
        assert!(
            (alpha_m - alpha_ref).abs() <= 1e-10 * alpha_ref,
            "Vgs={vgs}: alpha_m={alpha_m:.12} vs ref={alpha_ref:.12}"
        );
        assert!(
            alpha_m < prev_alpha,
            "alpha_m must decrease monotonically into inversion: {alpha_m} vs {prev_alpha}"
        );
        prev_alpha = alpha_m;
    }
}

/// Suite 3: 8-decade subthreshold slope accuracy `< 1e-4` against the exact surface-potential
/// weak-inversion log-slope.
#[test]
fn suite3_eight_decade_subthreshold_slope() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let spec = Psp103Spec {
        mobility_reduction: PerVolt::from_base(0.0),
        velocity_saturation: PerVolt::from_base(0.0),
        channel_length_modulation: Dimensionless::from_base(0.0),
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let model = Psp103::new(&spec, room).unwrap();
    let phi_t = model.thermal_voltage().into_base();
    let g = model.body_factor();

    // Sweep pure weak inversion at V_ds = 0.5 V (>> phi_t) spanning > 8 decades of I_ds.
    let vds = 0.5;
    let vgs_min = -0.65;
    let vgs_max = -0.05;
    let id_min = model
        .evaluate([v(vgs_min), v(vds), v(0.0)])
        .drain_current
        .into_base();
    let id_max = model
        .evaluate([v(vgs_max), v(vds), v(0.0)])
        .drain_current
        .into_base();
    let decades = (id_max / id_min).log10();
    assert!(
        decades > 8.0,
        "subthreshold sweep must span > 8 decades, got {decades:.2} (I_min={id_min:.3e}, I_max={id_max:.3e})"
    );

    for i in 0..=13 {
        let vgs = vgs_min + (vgs_max - vgs_min) * (i as f64 / 13.0);
        let pt = model.evaluate([v(vgs), v(vds), v(0.0)]);
        let id = pt.drain_current.into_base();
        let gm = pt.transconductance.into_base();
        let xs = pt.surface_potential_source.into_base() / phi_t;

        // Exact weak-inversion slope: d(ln I_ds)/dV_gs = (d(ln q_is)/dx_s) / (phi_t * alpha_s).
        let f_dep = (-xs).exp_m1() + xs;
        let s_dep = f_dep.sqrt();
        let one_minus_exp = -(-xs).exp_m1();
        let one_minus_lin = one_minus_exp - xs * (-xs).exp();
        let alpha_s = 1.0 + g * one_minus_exp / (2.0 * s_dep);
        let dln_qi_dx = 1.0 + (xs * (-xs).exp()) / one_minus_lin - one_minus_exp / (2.0 * f_dep);
        let expected_slope = dln_qi_dx / (phi_t * alpha_s);
        let actual_slope = gm / id;

        let rel_err = (actual_slope - expected_slope).abs() / expected_slope;
        assert!(
            rel_err < 1e-4,
            "subthreshold slope mismatch at Vgs={vgs:.3} (I_d={id:.3e}): actual={actual_slope:.6} expected={expected_slope:.6} rel_err={rel_err:.3e}"
        );
    }
}
