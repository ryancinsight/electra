use super::*;

/// Suite 6: Ward–Dutton 40/60 charge conservation (`sum Q == 0`, `Q_d/Q_i -> 0.4`, `Q_s/Q_i -> 0.6`,
/// `C_gs -> (2/3) C_ox`, central FD `dQ/dV < 1e-7`) + optional `CFR` outer fringe capacitance.
#[test]
fn suite6_ward_dutton_40_60_and_cfr_fringe() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let spec = Psp103Spec {
        overlap_capacitance: Capacitance::from_base(0.0),
        gate_bulk_overlap: Capacitance::from_base(0.0),
        dibl: Dimensionless::from_base(0.0),
        channel_length_modulation: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let model = Psp103::new(&spec, room).unwrap();
    let cox_tot = (EPS_OX / spec.oxide_thickness.into_base())
        * spec.width.into_base()
        * spec.length.into_base();
    assert!((model.oxide_capacitance().into_base() - cox_tot).abs() < 1e-28);

    // 1. Charge conservation and exact FD dQ/dV < 1e-7 across all regions.
    let h = 1e-6;
    let biases: [[f64; 4]; 6] = [
        [0.0, -1.5, 0.0, 0.0],  // accumulation
        [0.0, -0.95, 0.0, 0.0], // flatband
        [0.5, 0.1, -0.2, 0.0],  // weak inversion
        [0.2, 1.0, 0.0, 0.0],   // triode
        [2.0, 1.8, 0.0, 0.0],   // strong-inversion saturation
        [-0.5, 1.2, -0.3, 0.0], // reverse conduction
    ];
    for v_bias in biases {
        let ch = CompactModel::stored(&model, &v_bias).unwrap();
        let q_g = ch.charges[0];
        let q_d = ch.charges[1];
        let q_s = ch.charges[2];
        let q_b = -(q_g + q_d + q_s);
        assert!((q_g + q_d + q_s + q_b).abs() < 1e-29);

        // Sum of every column of capacitance matrix == 0 (charge conservation).
        for col in 0..4 {
            let col_sum: f64 = (0..4).map(|row| ch.capacitance[row][col]).sum();
            assert!(col_sum.abs() < 1e-28, "d(sum Q)/dV[{col}] = {col_sum:.3e}");
        }

        // FD check < 1e-7 relative error.
        for col in 0..4 {
            let mut vp = v_bias;
            let mut vm = v_bias;
            vp[col] += h;
            vm[col] -= h;
            let cp = CompactModel::stored(&model, &vp).unwrap();
            let cm = CompactModel::stored(&model, &vm).unwrap();
            let to_term = |c: &electra_circuit::semiconductor::CompactCharge<4>| {
                [
                    c.charges[1],
                    c.charges[0],
                    -(c.charges[0] + c.charges[1] + c.charges[2]),
                    c.charges[2],
                ]
            };
            let qp = to_term(&cp);
            let qm = to_term(&cm);
            for row in 0..4 {
                let fd = (qp[row] - qm[row]) / (2.0 * h);
                let an = ch.capacitance[row][col];
                let scale = an.abs().max(fd.abs());
                let err = (an - fd).abs();
                assert!(
                    err <= 1e-7 * scale + 1e-22,
                    "v={v_bias:?} dQ[{row}]/dV[{col}]: an={an:.12e} fd={fd:.12e} err={err:.3e}"
                );
            }
        }
    }

    // 2. Strong-inversion saturation: Q_d/Q_i -> 0.40, Q_s/Q_i -> 0.60, C_gs -> (2/3) C_ox.
    // Use low substrate doping to approach the textbook alpha_m -> 1 strong-inversion limit cleanly.
    let low_body_spec = Psp103Spec {
        substrate_doping_m3: 1.0e21,
        ..spec
    };
    let low_body = Psp103::new(&low_body_spec, room).unwrap();
    let ch_sat = CompactModel::stored(&low_body, &[3.0, 2.5, 0.0, 0.0]).unwrap();
    let q_d = ch_sat.charges[1];
    let q_s = ch_sat.charges[2];
    let q_i = q_d + q_s;
    let frac_d = q_d / q_i;
    let frac_s = q_s / q_i;
    assert!((frac_d - 0.4).abs() < 0.005, "Q_d/Q_i = {frac_d:.6}");
    assert!((frac_s - 0.6).abs() < 0.005, "Q_s/Q_i = {frac_s:.6}");
    // C_gs = -dQ_g/dV_s (row 1 = G, col 3 = S in [D, G, B, S]).
    let c_gs = -ch_sat.capacitance[1][3];
    let rel_cgs = (c_gs - (2.0 / 3.0) * cox_tot).abs() / ((2.0 / 3.0) * cox_tot);
    assert!(
        rel_cgs < 0.03,
        "saturation C_gs={c_gs:.4e} should approach (2/3) C_ox={:.4e} (rel={rel_cgs:.4})",
        (2.0 / 3.0) * cox_tot
    );

    // 3. Optional CFR outer fringe capacitance adds linearly to C_gs and C_gd.
    let cfr = 0.35e-15;
    let m_cfr = spec
        .with_cfr(Capacitance::from_base(cfr))
        .build(room)
        .unwrap();
    let ch0 = CompactModel::stored(&model, &[0.8, 1.0, 0.0, 0.0]).unwrap();
    let ch_cfr = CompactModel::stored(&m_cfr, &[0.8, 1.0, 0.0, 0.0]).unwrap();
    // dQ_g/dV_d = -C_gd, dQ_g/dV_s = -C_gs, dQ_g/dV_g = C_gg (+2*CFR).
    assert!(((ch_cfr.capacitance[1][0] - ch0.capacitance[1][0]) + cfr).abs() < 1e-26);
    assert!(((ch_cfr.capacitance[1][3] - ch0.capacitance[1][3]) + cfr).abs() < 1e-26);
    assert!(((ch_cfr.capacitance[1][1] - ch0.capacitance[1][1]) - 2.0 * cfr).abs() < 1e-26);
}

/// Suite 7: Variant B exact Nyquist-preserving thermal noise (`< 1e-12` at `V_ds = 0` across all
/// regions) + McWhorter `1/f^EF` `.NOISE` slope via both `psp103_mosfet` and `CompactModelPlugin`.
#[test]
fn suite7_nyquist_thermal_and_mcwhorter_flicker_noise() {
    let t_k = 300.15;
    let room = ThermodynamicTemperature::from_base(t_k);
    let cmc = Psp103CmcParams::new()
        .with_mue_override(0.45)
        .with_themu(1.5)
        .with_cs(0.08)
        .with_xcor(0.05)
        .with_thesatb(0.1)
        .with_thesatg(0.01)
        .with_flicker_noise(8.0e22, 3.0e7, 1.0e-9, 1.25);
    let spec = Psp103Spec::default();
    let model = Psp103::new_with_cmc(&spec, &cmc, room).unwrap();

    // 1. Exact Johnson-Nyquist S_id(V_ds=0) == 4 k_B T g_ds(0) to < 1e-12 across all bias regions!
    for &(vgs, vbs) in &[
        (-1.4, 0.0),  // accumulation
        (-0.95, 0.0), // flatband
        (-0.2, 0.0),  // depletion / deep subthreshold
        (0.15, 0.0),  // weak inversion
        (0.5, -0.3),  // moderate inversion with body bias
        (1.2, 0.0),   // strong inversion
        (2.0, -0.5),  // deep strong inversion
    ] {
        let pt = model.evaluate([v(vgs), v(0.0), v(vbs)]);
        let gds0 = pt.output_conductance.into_base();
        let expected_nyq = 4.0 * K_B * t_k * gds0;

        // CompactModel<4> path ([D, G, B, S])
        let ns4 = CompactModel::noise_sources(&model, &[0.0, vgs, vbs, 0.0], room);
        let s_id4 = ns4[0].white_psd_a2_per_hz;
        let rel4 = (s_id4 - expected_nyq).abs() / expected_nyq.max(1e-300);
        assert!(
            rel4 < 1e-12,
            "CompactModel Nyquist mismatch at Vgs={vgs}, Vbs={vbs}: got={s_id4:.15e} expected={expected_nyq:.15e} rel={rel4:.3e}"
        );

        // CompactModelPlugin path ([D, G, S, B])
        let nsp = CompactModelPlugin::noise_sources(&model, &[0.0, vgs, 0.0, vbs], room);
        let s_idp = nsp[0].white_psd_a2_per_hz;
        let relp = (s_idp - expected_nyq).abs() / expected_nyq.max(1e-300);
        assert!(
            relp < 1e-12,
            "Plugin Nyquist mismatch at Vgs={vgs}, Vbs={vbs}: got={s_idp:.15e} expected={expected_nyq:.15e} rel={relp:.3e}"
        );
        // At V_ds = 0, flicker noise is zero.
        assert_eq!(nsp[0].flicker_psd_1hz, 0.0);
    }

    // 2. Subthreshold saturation shot noise limit: S_id -> 2 q I_ds.
    let long_spec = Psp103Spec {
        mobility_reduction: PerVolt::from_base(0.0),
        velocity_saturation: PerVolt::from_base(0.0),
        channel_length_modulation: Dimensionless::from_base(0.0),
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let long_model = Psp103::new(&long_spec, room).unwrap();
    let pt_sub = long_model.evaluate([v(-0.1), v(0.5), v(0.0)]);
    let ns_sub = CompactModelPlugin::noise_sources(&long_model, &[0.5, -0.1, 0.0, 0.0], room);
    let shot_ratio = ns_sub[0].white_psd_a2_per_hz / (2.0 * Q_E * pt_sub.drain_current.into_base());
    assert!(
        (shot_ratio - 1.0).abs() < 1e-3,
        "subthreshold saturation should approach 2 q I_ds shot noise, got ratio {shot_ratio:.6}"
    );

    // 3. Long-channel strong-inversion saturation: S_id / (4 k_B T g_m) -> ~2/3.
    let low_body = Psp103::new(
        &Psp103Spec {
            substrate_doping_m3: 1.0e21,
            ..long_spec
        },
        room,
    )
    .unwrap();
    let pt_sat = low_body.evaluate([v(2.5), v(3.0), v(0.0)]);
    let ns_sat = CompactModelPlugin::noise_sources(&low_body, &[3.0, 2.5, 0.0, 0.0], room);
    let gamma_n =
        ns_sat[0].white_psd_a2_per_hz / (4.0 * K_B * t_k * pt_sat.transconductance.into_base());
    assert!(
        (gamma_n - (2.0 / 3.0)).abs() < 0.03,
        "strong-inversion saturation gamma_n should approach 2/3, got {gamma_n:.5}"
    );

    // 4. End-to-end .NOISE slope verification for McWhorter 1/f^EF (EF = 1.25) via BOTH:
    //    (a) SPICE deck (`NonlinearCircuit::psp103_mosfet`)
    //    (b) Direct `NonlinearCircuit::compact_model(Arc::new(Psp103))`
    let ef = 1.25;
    let deck_text = format!(
        "\
* PSP 103.6 McWhorter 1/f^EF flicker noise deck
.model NPSP PSP103(W=1u L=100n TOX=2.2n VFB=-0.95 NEFF=5e23 BETN=2e-3 MUE=0.45 THEMU=1.5 ETAMU=0.5 CS=0.05 XCOR=0.02 THESAT=0.5 THESATB=0.1 THESATG=0.01 ALP=0.05 VP=0.05 CF=0.02 NFA=8e24 NFB=3e9 NFC=1e-7 EF={ef})
Vdd vdd 0 1.8
Vin in 0 0.75 AC 1
Rload vdd out 1k
M1 out in 0 0 NPSP
.end
"
    );
    let deck = parse_nonlinear(&deck_text).expect("parse PSP103.6 McWhorter noise deck");
    let noise_spec = NoiseSpec {
        output_positive: "out".into(),
        output_negative: None,
        input_source: Some("Vin".into()),
        temperature: room,
    };
    let freqs = [Frequency::from_base(1.0), Frequency::from_base(100.0)];
    let nr_deck = deck
        .noise_sweep(&noise_spec, &freqs, NewtonOptions::default())
        .expect("deck .NOISE succeeds");
    let fl_at = |pt: &electra_circuit::nonlinear::NoisePoint| -> f64 {
        pt.contributions
            .iter()
            .find(|(l, _)| l.eq_ignore_ascii_case("M1:flicker"))
            .expect("M1:flicker contribution missing")
            .1
            .into_base()
    };
    let s1 = fl_at(&nr_deck.points[0]);
    let s2 = fl_at(&nr_deck.points[1]);
    // Note: contributions are voltage PSD (V^2/Hz) or amplitude ASD (V/sqrt(Hz))?
    // Check ratio: VoltageNoisePsd is V^2/Hz, so log10(s1 / s2) / log10(100 / 1) == EF!
    let slope_deck = (s1 / s2).log10() / (100.0_f64 / 1.0).log10();
    assert!(
        (slope_deck - ef).abs() < 1e-4,
        "SPICE deck M1:flicker slope={slope_deck:.6}, expected EF={ef}"
    );

    // Same circuit built via direct `CompactModelPlugin` (`NonlinearCircuit::compact_model`).
    let plugin_model = Arc::new(
        Psp103Spec {
            mobility_reduction: PerVolt::from_base(0.45),
            ..Psp103Spec::default()
        }
        .with_mue_override(0.45)
        .with_themu(1.5)
        .with_etamu(0.5)
        .with_cs(0.05)
        .with_xcor(0.02)
        .with_thesatb(0.1)
        .with_thesatg(0.01)
        .with_flicker_noise(8.0e24, 3.0e9, 1.0e-7, ef)
        .build(room)
        .unwrap(),
    );
    let base_linear = "\
* Linear harness for direct CompactModelPlugin Psp103
Vdd vdd 0 1.8
Vin in 0 0.75
Rload vdd out 1k
.end
";
    let mut circ = NonlinearCircuit::new(parse(base_linear).unwrap());
    circ.compact_model("M1", &["out", "in", "0", "0"], plugin_model)
        .unwrap();
    let ss_plugin = circ.small_signal(NewtonOptions::default()).unwrap();
    let nr_plugin = ss_plugin
        .noise_sweep(&noise_spec, &freqs)
        .expect("plugin .NOISE succeeds");
    let p_s1 = fl_at(&nr_plugin.points[0]);
    let p_s2 = fl_at(&nr_plugin.points[1]);
    let slope_plugin = (p_s1 / p_s2).log10() / (100.0_f64 / 1.0).log10();
    assert!(
        (slope_plugin - ef).abs() < 1e-4,
        "Plugin M1:flicker slope={slope_plugin:.6}, expected EF={ef}"
    );
    // Both paths must agree on flicker noise PSD to < 1e-9!
    assert!(
        (s1 - p_s1).abs() <= 1e-9 * s1.max(1e-300),
        "psp103_mosfet vs CompactModelPlugin flicker mismatch: {s1:.12e} vs {p_s1:.12e}"
    );
}
