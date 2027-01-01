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

/// Regression checks for extreme forward/reverse bulk biases, sub-linear `THEMU`, negative
/// `THESATB` zero-crossing, `VFB` overflow rejection, `CompactModelPlugin::limit` mismatched
/// buffer safety, and `M`-multiplier noise scaling.
#[test]
fn psp103_extreme_bias_overflow_guard_and_multiplier_scaling() {
    use electra_circuit::semiconductor::VoltPerKelvin;

    let t_k = 300.15;
    let room = ThermodynamicTemperature::from_base(t_k);

    // 1. Overflowing V_FB(T) must be rejected cleanly by Psp103::new.
    let overflow_spec = Psp103Spec {
        vfb_temp_coeff: VoltPerKelvin::from_base(1e308),
        ..Psp103Spec::default()
    };
    assert!(
        Psp103::new(&overflow_spec, ThermodynamicTemperature::from_base(400.0)).is_none(),
        "overflowing vfb must return None"
    );

    // 2. Extreme bias + sub-linear THEMU + negative THESATB stay finite, preserve Nyquist, and
    //    match central finite-difference Jacobians across the THESATB zero crossing.
    let cmc = Psp103CmcParams::new()
        .with_mue_override(0.5)
        .with_themu(0.5)
        .with_etamu(0.5)
        .with_cs(0.2)
        .with_xcor(0.2)
        .with_thesatb(-0.5)
        .with_thesatg(0.1)
        .with_flicker_noise(1e24, 1e9, 1e-7, 1.3);
    let model = Psp103::new_with_cmc(&Psp103Spec::default(), &cmc, room).unwrap();

    for &vbs in &[-20.0, 0.0, 20.0] {
        for &vgs in &[-50.0, -0.95, 1.2, 20.0] {
            for &vds in &[-20.0, 0.0, 20.0] {
                assert!(CompactModel::load(&model, &[vds, vgs, vbs, 0.0]).is_some());
                assert!(CompactModel::stored(&model, &[vds, vgs, vbs, 0.0]).is_some());
                let ns = CompactModelPlugin::noise_sources(&model, &[vds, vgs, 0.0, vbs], room);
                assert!(
                    ns[0].white_psd_a2_per_hz.is_finite()
                        && ns[0].white_psd_a2_per_hz >= 0.0
                        && ns[0].flicker_psd_1hz.is_finite()
                        && ns[0].flicker_psd_1hz >= 0.0
                );
            }
        }
    }

    // Nyquist at forward bulk bias V_bs = +2.0 V.
    let gds0 = model
        .evaluate([v(1.0), v(0.0), v(2.0)])
        .output_conductance
        .into_base();
    let ns_fb = CompactModelPlugin::noise_sources(&model, &[0.0, 1.0, 0.0, 2.0], room);
    let nyq = 4.0 * K_B * t_k * gds0;
    assert!((ns_fb[0].white_psd_a2_per_hz - nyq).abs() <= 1e-12 * nyq.max(1e-300));

    // FD Jacobian at thesatb * V_sb == -1.0 and deep accumulation.
    for vb in [[0.8, 1.2, -2.0, 0.0], [0.5, -5.0, 0.0, 0.0]] {
        let load = CompactModel::load(&model, &vb).unwrap();
        let h = 1e-6;
        for col in 0..4 {
            let mut vp = vb;
            let mut vm = vb;
            vp[col] += h;
            vm[col] -= h;
            let lp = CompactModel::load(&model, &vp).unwrap();
            let lm = CompactModel::load(&model, &vm).unwrap();
            let fd = (lp.currents[0] - lm.currents[0]) / (2.0 * h);
            let an = load.jacobian[0][col];
            assert!((an - fd).abs() <= 1e-6 * an.abs().max(fd.abs()) + 1e-11);
        }
    }

    // CompactModelPlugin::limit with mismatched slice lengths must not panic.
    let mut short_out = [0.0; 2];
    CompactModelPlugin::limit(&model, &[1.0, 1.0, 0.0, 0.0], &[0.0; 4], &mut short_out);

    // 3. Parallel multiplier M=4 scales both thermal and McWhorter flicker PSD by ~4x.
    let make_deck = |m: f64| {
        format!(
            "\
* PSP103 M={m} noise scaling
.model NPSP PSP103(W=1u L=100n TOX=2.2n VFB=-0.95 NEFF=5e23 BETN=2e-3 MUE=0.45 THEMU=1.5 ETAMU=0.5 CS=0.05 XCOR=0.02 THESAT=0.5 ALP=0.05 VP=0.05 CF=0.02 NFA=8e24 NFB=3e9 NFC=1e-7 EF=1.2)
Vdd vdd 0 1.2
Vin in 0 0.9 AC 1
Rload vdd out 1
M1 out in 0 0 NPSP M={m}
.end
"
        )
    };
    let noise_spec = NoiseSpec {
        output_positive: "out".into(),
        output_negative: None,
        input_source: Some("Vin".into()),
        temperature: room,
    };
    let freqs = [Frequency::from_base(10.0)];
    let n1 = parse_nonlinear(&make_deck(1.0))
        .unwrap()
        .noise_sweep(&noise_spec, &freqs, NewtonOptions::default())
        .unwrap();
    let n4 = parse_nonlinear(&make_deck(4.0))
        .unwrap()
        .noise_sweep(&noise_spec, &freqs, NewtonOptions::default())
        .unwrap();
    let get = |pt: &electra_circuit::nonlinear::NoisePoint, lbl: &str| {
        pt.contributions
            .iter()
            .find(|(l, _)| l.eq_ignore_ascii_case(lbl))
            .unwrap()
            .1
            .into_base()
    };
    let th_ratio = get(&n4.points[0], "M1:ch_th") / get(&n1.points[0], "M1:ch_th");
    let fl_ratio = get(&n4.points[0], "M1:flicker") / get(&n1.points[0], "M1:flicker");
    assert!((th_ratio - 4.0).abs() < 0.05, "th_ratio={th_ratio}");
    assert!((fl_ratio - 4.0).abs() < 0.05, "fl_ratio={fl_ratio}");
}
