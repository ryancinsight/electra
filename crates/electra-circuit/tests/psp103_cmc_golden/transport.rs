use super::*;

/// Suite 4: `TOX`-scaled `MUE` (`2.2 nm` vs `4.4 nm`) + `THEMU` / `ETAMU` / `CS` / `XCOR`
/// exact CMC `G_mob` formula parity and Jacobian checks.
#[test]
fn suite4_tox_scaled_mue_themu_cs_xcor() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let base_spec = |tox_m: f64| Psp103Spec {
        oxide_thickness: Length::from_base(tox_m),
        mobility_reduction: PerVolt::from_base(0.0),
        velocity_saturation: PerVolt::from_base(0.0),
        channel_length_modulation: Dimensionless::from_base(0.0),
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };

    let mue = 0.5;
    let themu = 1.5;
    let etamu = 0.5;
    let cs = 0.12;
    let xcor = 0.08;

    let mut g_mob_at_tox = Vec::new();
    for tox in [2.2e-9, 4.4e-9] {
        let spec = base_spec(tox);
        let ref_model = Psp103::new(&spec, room).unwrap();
        let cmc_model = spec
            .with_mue_override(mue)
            .with_themu(themu)
            .with_etamu(etamu)
            .with_cs(cs)
            .with_xcor(xcor)
            .build(room)
            .unwrap();

        let phi_t = cmc_model.thermal_voltage().into_base();
        let phi_b = cmc_model.bulk_fermi_potential().into_base();
        let g = cmc_model.body_factor();
        let e_eff0 = 1.0e-8 * (EPS_OX / (EPS_SI * tox));

        for &(vgs, vds, vbs) in &[(1.2, 0.2, 0.0), (1.0, 0.6, -0.4), (0.6, 0.1, -0.2)] {
            let i_ref = ref_model
                .evaluate([v(vgs), v(vds), v(vbs)])
                .drain_current
                .into_base();
            let pt_cmc = cmc_model.evaluate([v(vgs), v(vds), v(vbs)]);
            let i_cmc = pt_cmc.drain_current.into_base();
            let g_mob_measured = i_ref / i_cmc;

            let xs = pt_cmc.surface_potential_source.into_base() / phi_t;
            let xd = pt_cmc.surface_potential_drain.into_base() / phi_t;
            let xm = 0.5 * (xs + xd);
            let xns = (-vbs + correction(-vbs, vds, phi_b) + phi_b) / phi_t;
            let xnd = xns + drain_drop(xs, xns, g, vds / phi_t);
            let qim = 0.5 * (ref_qi(xs, xns, g) + ref_qi(xd, xnd, g));
            let qbm = g * ((-xm).exp_m1() + xm).sqrt();
            let e_effm = e_eff0 * phi_t * (qbm + etamu * qim);
            let mu_term = (mue * e_effm).powf(themu);
            let cs_term = cs * (qbm / (qbm + qim + 1e-30)).powi(2);
            let correction = xcor * body_bias(-vbs, vds, phi_b);
            let g_mob_expected =
                (1.0 + mu_term + cs_term) * (1. + 0.2 * correction) / (1. + correction);

            let rel_err = (g_mob_measured - g_mob_expected).abs() / g_mob_expected;
            assert!(
                rel_err < 1e-11,
                "TOX={tox:.1e} G_mob mismatch: measured={g_mob_measured:.14} expected={g_mob_expected:.14} rel_err={rel_err:.3e}"
            );
            if (vgs - 1.2).abs() < 1e-12 && (vds - 0.2).abs() < 1e-12 && vbs == 0.0 {
                g_mob_at_tox.push(g_mob_measured);
            }
        }

        // Verify analytical Jacobian matches central FD with all CMC mobility terms active.
        let v_test = [0.6, 1.1, -0.3, 0.0];
        let load = CompactModel::load(&cmc_model, &v_test).unwrap();
        let h = 1e-6;
        for col in 0..4 {
            let mut vp = v_test;
            let mut vm = v_test;
            vp[col] += h;
            vm[col] -= h;
            let lp = CompactModel::load(&cmc_model, &vp).unwrap();
            let lm = CompactModel::load(&cmc_model, &vm).unwrap();
            let fd = (lp.currents[0] - lm.currents[0]) / (2.0 * h);
            let an = load.jacobian[0][col];
            assert!(
                (an - fd).abs() <= 1e-6 * an.abs().max(fd.abs()) + 1e-11,
                "TOX={tox:.1e} col={col}: an={an:.10e} fd={fd:.10e}"
            );
        }
    }

    // Thinner oxide (2.2 nm) has 2x E_eff0 vs 4.4 nm -> strictly higher mobility degradation G_mob.
    assert!(
        g_mob_at_tox[0] > g_mob_at_tox[1],
        "2.2 nm oxide must experience stronger vertical-field G_mob than 4.4 nm: {} vs {}",
        g_mob_at_tox[0],
        g_mob_at_tox[1]
    );

    // XCOR in denominator reduces G_mob (increases I_ds) when V_mb > 0.
    let spec = base_spec(2.2e-9);
    let m_no_xcor = spec
        .with_mue_override(0.5)
        .with_themu(1.5)
        .build(room)
        .unwrap();
    let m_xcor = spec
        .with_mue_override(0.5)
        .with_themu(1.5)
        .with_xcor(0.2)
        .build(room)
        .unwrap();
    let i_no_xcor = m_no_xcor
        .evaluate([v(1.2), v(0.8), v(-0.4)])
        .drain_current
        .into_base();
    let i_xcor = m_xcor
        .evaluate([v(1.2), v(0.8), v(-0.4)])
        .drain_current
        .into_base();
    assert!(
        i_xcor > i_no_xcor,
        "positive XCOR in G_mob denominator must increase I_ds when V_mb > 0: {i_xcor} vs {i_no_xcor}"
    );
}

/// Suite 5: Mobility-coupled `G_vsat` (`THESAT`, `THESATB`, `THESATG`), pinch-off-excess `G_clm`
/// with `g_ds(0)` bit-for-bit independent of `ALP`, `CompactAdapter::limit` exact preservation
/// when `V_s != 0`, and direct `CompactModelPlugin` parity on `Psp103`.
#[test]
fn suite5_gvsat_gclm_alp_independence_and_plugin_limit() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let base = Psp103Spec {
        mobility_reduction: PerVolt::from_base(0.0),
        velocity_saturation: PerVolt::from_base(0.0),
        channel_length_modulation: Dimensionless::from_base(0.0),
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };

    // 1. Verify G_vsat with 1/G_mob coupling + THESATB + THESATG to < 1e-11.
    let spec_mob = Psp103Spec {
        mobility_reduction: PerVolt::from_base(0.25),
        ..base
    };
    let spec_mob_vsat = Psp103Spec {
        velocity_saturation: PerVolt::from_base(0.8),
        ..spec_mob
    };
    let thesatb = 0.15;
    let thesatg = 0.02;

    let m_bare = Psp103::new(&base, room).unwrap();
    let m_mob = Psp103::new(&spec_mob, room).unwrap();
    let m_vsat = spec_mob_vsat
        .with_thesatb(thesatb)
        .with_thesatg(thesatg)
        .build(room)
        .unwrap();

    let phi_t = m_vsat.thermal_voltage().into_base();
    let phi_b = m_vsat.bulk_fermi_potential().into_base();
    let g = m_vsat.body_factor();

    for &(vgs, vds, vbs) in &[(1.2, 0.4, 0.0), (1.4, 1.0, -0.5)] {
        let i_bare = m_bare
            .evaluate([v(vgs), v(vds), v(vbs)])
            .drain_current
            .into_base();
        let i_mob = m_mob
            .evaluate([v(vgs), v(vds), v(vbs)])
            .drain_current
            .into_base();
        let pt_vsat = m_vsat.evaluate([v(vgs), v(vds), v(vbs)]);
        let i_vsat = pt_vsat.drain_current.into_base();

        let g_mob = i_bare / i_mob;
        let g_vsat_measured = i_mob / i_vsat;

        let dpsi = pt_vsat.surface_potential_drain.into_base()
            - pt_vsat.surface_potential_source.into_base();
        let xs = pt_vsat.surface_potential_source.into_base() / phi_t;
        let xd = pt_vsat.surface_potential_drain.into_base() / phi_t;
        let xns = (-vbs + correction(-vbs, vds, phi_b) + phi_b) / phi_t;
        let xnd = xns + drain_drop(xs, xns, g, vds / phi_t);
        let qim = 0.5 * (ref_qi(xs, xns, g) + ref_qi(xd, xnd, g));
        let q = phi_t * qim * (1. + thesatb * body_bias(-vbs, vds, phi_b));
        let thesat_eff = 0.8 * (1. + thesatg * 100. * q / (100. + q));
        let lat = (thesat_eff * dpsi) / g_mob;
        let g_vsat_expected = 0.5 * (1.0 + (1.0 + 2.0 * lat * lat).sqrt());

        let rel_err = (g_vsat_measured - g_vsat_expected).abs() / g_vsat_expected;
        assert!(
            rel_err < 1e-11,
            "G_vsat mismatch: measured={g_vsat_measured:.14} expected={g_vsat_expected:.14} rel_err={rel_err:.3e}"
        );
    }

    // 2. Verify G_clm driven by v_pinch = V_ds - dpsi AND g_ds(0) bit-for-bit independent of ALP!
    let alp_vals = [0.0, 0.05, 0.25, 0.8];
    let models_clm: Vec<Psp103> = alp_vals
        .iter()
        .map(|&alp| {
            let s = Psp103Spec {
                channel_length_modulation: Dimensionless::from_base(alp),
                ..Psp103Spec::default()
            };
            Psp103::new(&s, room).unwrap()
        })
        .collect();

    for &(vgs, vbs) in &[(0.1, 0.0), (0.6, 0.0), (1.2, -0.3), (-0.95, 0.0)] {
        let ref_gds0 = models_clm[0]
            .evaluate([v(vgs), v(0.0), v(vbs)])
            .output_conductance
            .into_base();
        for (idx, m) in models_clm.iter().enumerate().skip(1) {
            let gds0 = m
                .evaluate([v(vgs), v(0.0), v(vbs)])
                .output_conductance
                .into_base();
            assert_eq!(
                gds0.to_bits(),
                ref_gds0.to_bits(),
                "g_ds(0) must be bit-for-bit independent of ALP (alp={}, Vgs={vgs}, Vbs={vbs}): {gds0:.17e} vs {ref_gds0:.17e}",
                alp_vals[idx]
            );
        }
    }

    // In saturation (V_ds = 1.5 V), verify exact G_clm formula to < 1e-12.
    let pt0 = models_clm[0].evaluate([v(1.0), v(1.5), v(0.0)]);
    let pt_clm = models_clm[2].evaluate([v(1.0), v(1.5), v(0.0)]);
    let g_clm_measured = pt_clm.drain_current.into_base() / pt0.drain_current.into_base();
    let dpsi = pt0.surface_potential_drain.into_base() - pt0.surface_potential_source.into_base();
    let v_pinch = 1.5 - dpsi;
    let vp = Psp103Spec::default().clm_voltage.into_base();
    let dv_clm = (v_pinch * v_pinch) / (v_pinch.hypot(vp) + vp);
    let g_clm_expected = 1.0 + 0.25 * (dv_clm / vp).ln_1p();
    assert!(
        (g_clm_measured - g_clm_expected).abs() < 1e-12,
        "G_clm mismatch: {g_clm_measured:.15} vs {g_clm_expected:.15}"
    );

    // 3. Verify CompactAdapter::limit preserves exact bits when V_s != 0 and no limiting fires.
    let model = Psp103::new(&Psp103Spec::default(), room).unwrap();
    let adapter = CompactAdapter::with_permutation(model, "psp103", [0, 1, 3, 2]).unwrap();
    // Caller order [D, G, S, B] with non-zero V_s = 0.3712345678901234 that triggers 1-ULP rounding
    // if (x - vs) + vs is recomputed unconditionally.
    let old = [
        0.912_345_678_901_234,
        0.871_234_567_890_123,
        0.371_234_567_890_123,
        0.1,
    ];
    let new = [
        0.912_345_678_901_234_5,
        0.871_234_567_890_123_5,
        0.371_234_567_890_123_4,
        0.1,
    ];
    let mut out_adapter = [0.0; 4];
    CompactModelPlugin::limit(&adapter, &new, &old, &mut out_adapter);
    for i in 0..4 {
        assert_eq!(
            out_adapter[i].to_bits(),
            new[i].to_bits(),
            "CompactAdapter::limit altered bit at index {i} when no limiting fired"
        );
    }

    // 4. Direct CompactModelPlugin on Psp103 matches CompactAdapter and preserves exact bits.
    let mut out_direct = [0.0; 4];
    CompactModelPlugin::limit(&model, &new, &old, &mut out_direct);
    for i in 0..4 {
        assert_eq!(
            out_direct[i].to_bits(),
            new[i].to_bits(),
            "Psp103::limit (CompactModelPlugin) altered bit at index {i} when no limiting fired"
        );
    }
    let load_direct = CompactModelPlugin::load(&model, &new).unwrap();
    let load_adapter = CompactModelPlugin::load(&adapter, &new).unwrap();
    for i in 0..4 {
        assert!((load_direct.currents[i] - load_adapter.currents[i]).abs() < 1e-15);
    }
    for k in 0..16 {
        assert!((load_direct.jacobian[k] - load_adapter.jacobian[k]).abs() < 1e-14);
    }
    let stored_direct = CompactModelPlugin::stored(&model, &new).unwrap();
    let stored_adapter = CompactModelPlugin::stored(&adapter, &new).unwrap();
    for k in 0..16 {
        assert!((stored_direct.capacitance[k] - stored_adapter.capacitance[k]).abs() < 1e-26);
    }
}
