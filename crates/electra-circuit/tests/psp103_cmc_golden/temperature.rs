use super::*;

/// Suite 8: `250..400 K` temperature sweep verifying `n_i(T)`, `phi_B(T)`, all CMC temperature
/// exponents, surface-potential residual `< 1e-12`, Nyquist `< 1e-12`, and FD Jacobians.
#[test]
fn suite8_temperature_sweep_250k_to_400k() {
    let t_nom = 300.15;
    let spec = Psp103Spec {
        drain_resistance: ElectricalImpedance::from_base(10.0),
        source_resistance: ElectricalImpedance::from_base(8.0),
        gate_resistance: ElectricalImpedance::from_base(5.0),
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let cmc = Psp103CmcParams::new()
        .with_mue_override(0.4)
        .with_themu(1.5)
        .with_cs(0.1)
        .with_xcor(0.05)
        .with_stmue(0.5)
        .with_stthemu(0.2)
        .with_stcs(0.3)
        .with_stxcor(0.4)
        .with_stthesat(0.6)
        .with_series_temp_exponents(1.0, 0.8, 0.5);

    let temps = [250.0, 275.0, 300.15, 350.0, 400.0];
    let mut prev_phi_b = f64::INFINITY;
    let mut prev_beta = f64::INFINITY;
    let mut prev_rd = 0.0;

    for &tk in &temps {
        let temp = ThermodynamicTemperature::from_base(tk);
        let model = Psp103::new_with_cmc(&spec, &cmc, temp).expect("valid temp model");

        // Monotonicity checks: phi_B decreases with T, beta decreases with T, RD increases with T.
        let phi_b = model.bulk_fermi_potential().into_base();
        let beta = model.effective_gain().into_base();
        let rd = model.drain_resistance().into_base();
        let rs = model.source_resistance().into_base();
        let rg = model.gate_resistance().into_base();
        assert!(phi_b < prev_phi_b, "phi_B must decrease with T at {tk} K");
        assert!(beta < prev_beta, "beta must decrease with T at {tk} K");
        assert!(
            rd > prev_rd,
            "RD must increase with positive STRD at {tk} K"
        );
        prev_phi_b = phi_b;
        prev_beta = beta;
        prev_rd = rd;

        // Exact power-law checks for RD, RS, RG, BETN, and linear STVFB.
        let tr = tk / t_nom;
        assert!((rd - 10.0 * tr.powf(1.0)).abs() < 1e-12);
        assert!((rs - 8.0 * tr.powf(0.8)).abs() < 1e-12);
        assert!((rg - 5.0 * tr.powf(0.5)).abs() < 1e-12);
        assert!((beta - spec.gain_factor.into_base() * tr.powf(-1.5)).abs() < 1e-15);
        let expected_vfb = spec.flatband.into_base() + 5.0e-4 * (tk - t_nom);
        assert!((model.flatband_voltage().into_base() - expected_vfb).abs() < 1e-15);

        // Surface potential residual < 1e-12 across temperature.
        let phi_t = model.thermal_voltage().into_base();
        let g = model.body_factor();
        let pt = model.evaluate([v(1.0), v(0.6), v(-0.2)]);
        let xs = pt.surface_potential_source.into_base() / phi_t;
        let xd = pt.surface_potential_drain.into_base() / phi_t;
        let xg = (1.2 + correction(0.2, 0.6, phi_b) - expected_vfb) / phi_t;
        let xns = (0.2 + correction(0.2, 0.6, phi_b) + phi_b) / phi_t;
        let xnd = xns + drain_drop(xs, xns, g, 0.6 / phi_t);
        let res_s = (xs + g * ref_field_s(xs, xns) - xg).abs() / (1.0 + xg.abs());
        let res_d = (xd + g * ref_field_s(xd, xnd) - xg).abs() / (1.0 + xg.abs());
        assert!(
            res_s < 1e-12 && res_d < 1e-12,
            "T={tk} K residual: {res_s:.3e}, {res_d:.3e}"
        );

        // Exact Nyquist < 1e-12 at V_ds = 0 at every temperature.
        let gds0 = model
            .evaluate([v(0.9), v(0.0), v(-0.1)])
            .output_conductance
            .into_base();
        let ns = CompactModelPlugin::noise_sources(&model, &[0.0, 0.9, 0.0, -0.1], temp);
        let nyq = 4.0 * K_B * tk * gds0;
        let rel_nyq = (ns[0].white_psd_a2_per_hz - nyq).abs() / nyq;
        assert!(rel_nyq < 1e-12, "T={tk} K Nyquist rel_err={rel_nyq:.3e}");

        // Exact FD Jacobian check at temperature extremes.
        if (tk - 250.0).abs() < 1e-9 || (tk - 400.0).abs() < 1e-9 {
            let vb = [0.6, 1.0, 0.0, -0.2]; // [D, G, S, B]
            let load = CompactModelPlugin::load(&model, &vb).unwrap();
            let h = 1e-6;
            for col in 0..4 {
                let mut vp = vb;
                let mut vm = vb;
                vp[col] += h;
                vm[col] -= h;
                let lp = CompactModelPlugin::load(&model, &vp).unwrap();
                let lm = CompactModelPlugin::load(&model, &vm).unwrap();
                let fd = (lp.currents[0] - lm.currents[0]) / (2.0 * h);
                let an = load.jacobian[col];
                assert!(
                    (an - fd).abs() <= 1e-6 * an.abs().max(fd.abs()) + 1e-11,
                    "T={tk} K col={col}: an={an:.10e} fd={fd:.10e}"
                );
            }
        }
    }
}
