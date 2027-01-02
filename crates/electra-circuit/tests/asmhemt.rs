//! Comprehensive verification and golden tests for native pure-Rust CMC ASM-HEMT (`LEVEL=101`, `#433`).

use aequitas::systems::si::quantities::{
    Angle, ElectricPotential, Frequency, ThermodynamicTemperature, Time,
};
use electra_ac::Complex64;
use electra_circuit::nonlinear::{
    AcExcitation, HarmonicBalanceSpec, HbExcitation, NewtonOptions, NoiseSpec, NonlinearCircuit,
    TransientAccuracy,
};
use electra_circuit::semiconductor::{
    AsmHemt, AsmHemtSpec, CompactModelPlugin, DynCompactCharge, DynCompactLoad,
};
use electra_circuit::{Dimensionless, TranSpec, parse, parse_nonlinear};
use std::sync::Arc;

const K_B: f64 = 1.380_649e-23;

fn sample_v(samples: &[electra_circuit::TranSample], idx: usize, node: &str) -> f64 {
    samples[idx]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .unwrap_or_else(|| panic!("node {node} missing from transient sample"))
        .1
        .into_base()
}

#[test]
fn intrinsic_2deg_gummel_symmetry_and_quantum_cap_nyquist_including_minus_40v() {
    let t = ThermodynamicTemperature::from_base(300.15);

    // Pure intrinsic 3-terminal GaN HEMT (no access resistance) to test exact symmetry & Nyquist.
    let mut spec = AsmHemtSpec {
        external_terminals: 3,
        rsc: 0.0,
        rdc: 0.0,
        ns0accs: 0.0,
        ns0accd: 0.0,
        rg: 0.0,
        igmod: 0,
        shmod: 0,
        trapmod: 0,
        ..AsmHemtSpec::default()
    };
    let m = AsmHemt::new(&spec, t).unwrap();
    assert_eq!(m.total_nodes(), 3);
    assert!(!m.uses_ground_reference());

    // 1. Pinch-off & strong 2DEG turn-on across V_g from -5 V to +1 V at V_d = 1.0 V.
    let id_off = m.load(&[1.0, -5.0, 0.0]).unwrap().currents[0];
    let id_th = m.load(&[1.0, -3.0, 0.0]).unwrap().currents[0];
    let id_on = m.load(&[1.0, 0.0, 0.0]).unwrap().currents[0];
    assert!(
        id_off > 0.0 && id_off < 1e-12 && id_th > id_off * 1e6 && id_on > 1e-2,
        "2DEG turn-on failed: off={id_off:.3e}, th={id_th:.3e}, on={id_on:.3e}"
    );

    // 2. Gummel symmetry < 1e-14 for both drain current and Ward-Dutton terminal charges.
    let vg = 0.0;
    for vx in [1e-4, 1e-2, 0.1, 0.5] {
        let lp = m.load(&[vx, vg, -vx]).unwrap();
        let ln = m.load(&[-vx, vg, vx]).unwrap();
        let id_p = lp.currents[0];
        let id_n = ln.currents[0];
        let sym_err = (id_p + id_n).abs() / id_p.abs().max(1e-18);
        assert!(
            sym_err < 1e-14,
            "vx={vx}: Gummel symmetry err={sym_err:.3e}"
        );

        let qp = m.stored(&[vx, vg, -vx]).unwrap();
        let qn = m.stored(&[-vx, vg, vx]).unwrap();
        // Total charge conservation: Q_d + Q_g + Q_s == 0 (star stores: [0,2]=Q_d, [1,2]=Q_g)
        let qd_p = qp.charges[0];
        let qs_n = -(qn.charges[0] + qn.charges[1]);
        let q_err = (qd_p - qs_n).abs() / qd_p.abs().max(1e-24);
        assert!(q_err < 1e-14, "vx={vx}: charge symmetry err={q_err:.3e}");
    }

    // 3. Exact quantum-capacitance Nyquist thermal noise at V_ds = 0 (< 1e-9).
    for vg_bias in [-3.5, -3.0, -2.0, -1.0, 0.0, 1.0] {
        let volts = [0.0, vg_bias, 0.0];
        let load = m.load(&volts).unwrap();
        let g_ds0 = load.jacobian[0];
        let ns = m.noise_sources(&volts, t);
        let white = ns[0].white_psd_a2_per_hz;
        let nyquist = 4.0 * K_B * t.into_base() * g_ds0;
        let rel_err = (white - nyquist).abs() / nyquist;
        assert!(
            rel_err < 1e-9,
            "vg={vg_bias}: quantum-cap Nyquist rel_err={rel_err:.3e} (white={white:.6e}, 4kTg={nyquist:.6e})"
        );
    }

    // 4. C6 deep-subthreshold `-40 V` non-NaN guard for load, stored, and noise_sources.
    for vg_deep in [-10.0, -40.0, -100.0] {
        let v_deep = [5.0, vg_deep, 0.0];
        let load = m
            .load(&v_deep)
            .expect("deep-subthreshold load must stay finite");
        assert!(load.is_finite());
        let charge = m
            .stored(&v_deep)
            .expect("deep-subthreshold charge must stay finite");
        assert!(charge.is_finite());
        let noise = m.noise_sources(&v_deep, t);
        assert!(
            noise
                .iter()
                .all(|n| n.white_psd_a2_per_hz.is_finite() && n.white_psd_a2_per_hz >= 0.0),
            "deep-subthreshold noise must be finite & non-negative at vg={vg_deep}"
        );
    }

    // 5. Subband quantum energies (`GAMMA0I`/`GAMMA1I`) visibly reduce 2DEG density vs classical.
    spec.gamma0i = 0.0;
    spec.gamma1i = 0.0;
    let m_classical = AsmHemt::new(&spec, t).unwrap();
    let id_cl = m_classical.load(&[1.0, 0.0, 0.0]).unwrap().currents[0];
    assert!(
        id_on < id_cl,
        "2-subband quantum confinement must reduce I_d vs classical: {id_on:.4e} vs {id_cl:.4e}"
    );
}

#[test]
fn c3_topology_paths_junctions_and_igmod_gate_leakage() {
    let t = ThermodynamicTemperature::from_base(300.15);

    // IGMOD = 0, 3-terminal: NO `[gi, si]` or `[gi, di]` in paths() or junctions() (C3).
    let s_no_ig = AsmHemtSpec {
        external_terminals: 3,
        igmod: 0,
        shmod: 0,
        trapmod: 0,
        ..AsmHemtSpec::default()
    };
    let m_no_ig = AsmHemt::new(&s_no_ig, t).unwrap();
    // External: 0=D, 1=G, 2=S; internal: 3=di, 4=si
    assert!(!m_no_ig.paths().contains(&[1, 3]) && !m_no_ig.paths().contains(&[1, 4]));
    assert!(m_no_ig.junctions().is_empty());

    // IGMOD = 1, 4-terminal: `[gi, si]`, `[gi, di]`, `[b, si]`, `[b, di]` in paths() & junctions().
    let s_ig = AsmHemtSpec {
        external_terminals: 4,
        igmod: 1,
        shmod: 0,
        trapmod: 0,
        ..AsmHemtSpec::default()
    };
    let m_ig = AsmHemt::new(&s_ig, t).unwrap();
    // External: 0=D, 1=G, 2=S, 3=B; internal: 4=di, 5=si
    assert!(m_ig.paths().contains(&[1, 5]) && m_ig.paths().contains(&[1, 4]));
    assert!(m_ig.junctions().contains(&[1, 5]) && m_ig.junctions().contains(&[1, 4]));
    assert!(m_ig.paths().contains(&[3, 5]) && m_ig.paths().contains(&[3, 4]));
    assert!(m_ig.junctions().contains(&[3, 5]) && m_ig.junctions().contains(&[3, 4]));

    // Forward Schottky gate current (> 0) and reverse Poole-Frenkel leakage (< 0).
    let ig_fwd = m_ig.load(&[0.0, 1.0, 0.0, 0.0, 0.0, 0.0]).unwrap().currents[1];
    let ig_rev = m_ig
        .load(&[0.0, -5.0, 0.0, 0.0, 0.0, 0.0])
        .unwrap()
        .currents[1];
    assert!(
        ig_fwd > 1e-4,
        "forward Schottky gate leakage must turn on: {ig_fwd:.4e}"
    );
    assert!(
        ig_rev < -1e-12,
        "reverse Poole-Frenkel gate leakage must be negative: {ig_rev:.4e}"
    );

    // 5-pin `!self_heating`: `[dt, gnd]` in both paths() and junctions() (C3).
    let s_5_off = AsmHemtSpec {
        external_terminals: 5,
        shmod: 0,
        rth0: 0.0,
        trapmod: 0,
        ..AsmHemtSpec::default()
    };
    let m_5_off = AsmHemt::new(&s_5_off, t).unwrap();
    // 0=D, 1=G, 2=S, 3=B, 4=DT, 5=di, 6=si, 7=gnd
    assert!(m_5_off.uses_ground_reference());
    assert!(m_5_off.paths().contains(&[4, 7]));
    assert!(m_5_off.junctions().contains(&[4, 7]));

    // TRAPMOD = 2 + SHMOD = 1: `[dt, gnd]`, `[tr1, gnd]`, `[tr2, gnd]` all in paths() (C3).
    let s_full = AsmHemtSpec {
        external_terminals: 5,
        shmod: 1,
        rth0: 50.0,
        rg: 5.0,
        igmod: 1,
        trapmod: 2,
        ..AsmHemtSpec::default()
    };
    let m_full = AsmHemt::new(&s_full, t).unwrap();
    // 0=D, 1=G, 2=S, 3=B, 4=DT, 5=di, 6=si, 7=gi, 8=tr1, 9=tr2, 10=gnd
    assert_eq!(m_full.total_nodes(), 11);
    assert!(m_full.paths().contains(&[4, 10]));
    assert!(m_full.paths().contains(&[8, 10]));
    assert!(m_full.paths().contains(&[9, 10]));
    assert!(!m_full.junctions().contains(&[4, 10]));
}

#[test]
fn c5_uncontaminated_trapmod0_self_heating_and_trapmod2_current_collapse() {
    let opts = NewtonOptions::default();

    // 1. C5: TRAPMOD=0 must be bit-for-bit unaffected by RDTR1/RDTR2/VOFFTR1/VOFFTR2.
    let make_deck = |extra: &str| {
        format!(
            "\
VDD d 0 5.0
VG g 0 0.0
Z1 d g 0 hmod
.model hmod asmhemt(L=0.25u W=100u VOFF=-3.0 U0=0.15 VSAT=1.5e5 RSC=1.0 RDC=1.0 {extra})
.end
"
        )
    };
    let p_a = parse_nonlinear(&make_deck("TRAPMOD=0 RDTR1=0 RDTR2=0 VOFFTR1=0 VOFFTR2=0")).unwrap();
    let p_b = parse_nonlinear(&make_deck(
        "TRAPMOD=0 RDTR1=50 RDTR2=50 VOFFTR1=5 VOFFTR2=5",
    ))
    .unwrap();
    let ckt_a = p_a.build().unwrap();
    let ckt_b = p_b.build().unwrap();
    let dc_a = ckt_a.operating_point(opts).unwrap();
    let dc_b = ckt_b.operating_point(opts).unwrap();
    let id_a = dc_a.devices().find(|(n, _)| *n == "Z1").unwrap().1[0].into_base();
    let id_b = dc_b.devices().find(|(n, _)| *n == "Z1").unwrap().1[0].into_base();
    assert_eq!(
        id_a, id_b,
        "TRAPMOD=0 must be uncontaminated by trap parameters: {id_a} vs {id_b}"
    );
    assert!(
        id_a > 1e-2,
        "expected tens of mA GaN HEMT drain current: {id_a:.6e}"
    );

    // 2. Self-heating (SHMOD=1, V_d = 10 V): verify ΔT == P_diss * RTH0 and thermal droop.
    let sh_deck = "\
VDD d 0 10.0
VG g 0 0.0
Z1 d g 0 0 dt hmod
.model hmod asmhemt(L=0.25u W=100u VOFF=-3.0 U0=0.15 VSAT=1.5e5 RSC=1.0 RDC=1.0
+ SHMOD=1 RTH0=50.0 CTH0=1u UTE=-1.5 UTER=1.5)
.end
";
    let p_sh = parse_nonlinear(sh_deck).unwrap();
    let ckt_sh = p_sh.build().unwrap();
    let dc_sh = ckt_sh.operating_point(opts).unwrap();
    let dt = dc_sh.voltage("dt").unwrap().into_base();
    let id_sh = dc_sh.devices().find(|(n, _)| *n == "Z1").unwrap().1[0].into_base();
    let expected_dt = id_sh * 10.0 * 50.0;
    assert!(
        dt > 5.0 && (dt - expected_dt).abs() / expected_dt < 1e-6,
        "self-heating ΔT={dt:.6} K must equal P_diss*RTH0={expected_dt:.6} K"
    );

    // 3. C5: TRAPMOD=2 DC current collapse vs TRAPMOD=0 at V_d = 10 V.
    let p_t0 = parse_nonlinear(
        "\
VDD d 0 10.0
VG g 0 0.0
Z1 d g 0 hmod
.model hmod asmhemt(L=0.25u W=100u VOFF=-3.0 U0=0.15 VSAT=1.5e5 RSC=1.0 RDC=1.0 TRAPMOD=0)
.end
",
    )
    .unwrap();
    let p_t2 = parse_nonlinear(
        "\
VDD d 0 10.0
VG g 0 0.0
Z1 d g 0 hmod
.model hmod asmhemt(L=0.25u W=100u VOFF=-3.0 U0=0.15 VSAT=1.5e5 RSC=1.0 RDC=1.0
+ TRAPMOD=2 ATRAP1=0.05 VOFFTR1=0.35 RDTR1=4.0 ATRAP2=0.04 VOFFTR2=0.25 RDTR2=3.0)
.end
",
    )
    .unwrap();
    let id_t0 = p_t0
        .build()
        .unwrap()
        .operating_point(opts)
        .unwrap()
        .devices()
        .find(|(n, _)| *n == "Z1")
        .unwrap()
        .1[0]
        .into_base();
    let id_t2 = p_t2
        .build()
        .unwrap()
        .operating_point(opts)
        .unwrap()
        .devices()
        .find(|(n, _)| *n == "Z1")
        .unwrap()
        .1[0]
        .into_base();
    let collapse_pct = 100.0 * (id_t0 - id_t2) / id_t0;
    assert!(
        collapse_pct > 5.0 && collapse_pct < 50.0,
        "TRAPMOD=2 must show clear GaN current collapse: id_t0={id_t0:.6e}, id_t2={id_t2:.6e}, collapse={collapse_pct:.2}%"
    );
}

#[test]
fn c4_transient_fast_capture_10ns_slow_detrap_1ms_table_b5() {
    let t = ThermodynamicTemperature::from_base(300.15);
    let spec = AsmHemtSpec {
        external_terminals: 3,
        rsc: 0.0,
        rdc: 0.0,
        ns0accs: 0.0,
        ns0accd: 0.0,
        trapmod: 1,
        taucap1: 10.0e-9,
        tauem1: 1.0e-3,
        ctrap1: 1.0e-9,
        atrap1: 0.05,
        vtrapth1: 0.0,
        vofftr1: 0.5,
        rdtr1: 0.0,
        ..AsmHemtSpec::default()
    };
    let model_raw = Arc::new(AsmHemt::new(&spec, t).unwrap());
    let model: Arc<dyn CompactModelPlugin> = model_raw.clone();

    // Exact I_tr(0) == 0 at zero bias (C4).
    // Nodes: 0=D, 1=G, 2=S, 3=tr1, 4=gnd
    let zero_load = model_raw.load(&[0.0, 0.0, 0.0, 0.0, 0.0]).unwrap();
    assert_eq!(
        zero_load.currents[3], 0.0,
        "C4: trap current I_tr(0) must be identically zero"
    );
    // Strict monotonicity of I_tr1 with respect to V_tr1.
    for v_tr in [-0.5, 0.0, 0.25, 0.5, 1.0] {
        let l = model_raw.load(&[10.0, 0.0, 0.0, v_tr, 0.0]).unwrap();
        let m_tot = model_raw.total_nodes();
        assert!(
            l.jacobian[3 * m_tot + 3] > 0.0,
            "C4: dI_tr1/dV_tr1 must be strictly positive at v_tr={v_tr}"
        );
    }

    // Phase 1: Fast capture pulse (V_d = 10 V for 50 ns, tau_cap = 10 ns) -> Table B5 check!
    let cap_deck = "\
* ASM-HEMT Table B5 fast capture (tau_cap = 10 ns)
VD d 0 PULSE(0 10 0 0.2n 0.2n 100n 200n)
VG g 0 -4.0
.end
";
    let mut ckt_cap = NonlinearCircuit::new(parse(cap_deck).unwrap());
    ckt_cap
        .compact_model("Z1", &["d", "g", "0"], Arc::clone(&model))
        .unwrap();
    let tr_cap = ckt_cap
        .transient_within(
            TranSpec {
                step: Time::from_base(0.5e-9),
                stop: Time::from_base(50.0e-9),
                start: Time::from_base(0.0),
                max_step: Some(Time::from_base(0.5e-9)),
            },
            NewtonOptions::default(),
            TransientAccuracy::FINEST,
        )
        .unwrap();

    let interp_tr1 = |samples: &[electra_circuit::TranSample], target_s: f64| -> f64 {
        let idx = samples
            .iter()
            .position(|s| s.time.into_base() >= target_s)
            .unwrap_or(samples.len() - 1);
        if idx == 0 {
            return sample_v(samples, 0, "Z1#tr1");
        }
        let t0 = samples[idx - 1].time.into_base();
        let t1 = samples[idx].time.into_base();
        let v0 = sample_v(samples, idx - 1, "Z1#tr1");
        let v1 = sample_v(samples, idx, "Z1#tr1");
        if (t1 - t0).abs() < 1e-30 {
            v1
        } else {
            v0 + (v1 - v0) * ((target_s - t0) / (t1 - t0))
        }
    };

    let v_10ns = interp_tr1(&tr_cap.samples, 10.0e-9);
    let v_50ns = interp_tr1(&tr_cap.samples, 50.0e-9);
    assert!(
        (v_10ns - 0.3088).abs() < 0.015,
        "Table B5 capture at 10 ns: got {v_10ns:.4} V, expected ~0.3088 V"
    );
    assert!(
        (v_50ns - 0.4852).abs() < 0.01,
        "Table B5 capture at 50 ns: got {v_50ns:.4} V, expected ~0.4852 V"
    );

    // Phase 2: Slow detrapping (V_d drops from 10 V to 0 V at t = 1 us, tau_em = 1 ms) -> Table B5 check!
    // Start at DC V_d = 10 V so Z1#tr1 starts fully captured (~0.488 V), then drop V_d to 0 V at t = 0!
    let detrap_deck = "\
* ASM-HEMT Table B5 slow detrap (tau_em = 1 ms)
VD d 0 PULSE(10 0 1u 1u 1u 2m 4m)
VG g 0 -4.0
.end
";
    let mut ckt_det = NonlinearCircuit::new(parse(detrap_deck).unwrap());
    ckt_det
        .compact_model("Z1", &["d", "g", "0"], Arc::clone(&model))
        .unwrap();
    let tr_det = ckt_det
        .transient_within(
            TranSpec {
                step: Time::from_base(10.0e-6),
                stop: Time::from_base(1.005e-3),
                start: Time::from_base(0.0),
                max_step: Some(Time::from_base(10.0e-6)),
            },
            NewtonOptions::default(),
            TransientAccuracy::FINEST,
        )
        .unwrap();
    // Reference start right after fall edge at t_ref = 2.5 us.
    let t_ref = 2.5e-6;
    let v_ref = interp_tr1(&tr_det.samples, t_ref);
    assert!(
        v_ref > 0.47,
        "initial captured trap state must be ~0.485 V, got {v_ref:.4}"
    );
    for (dt_s, target_v) in [(0.1e-3, 0.4389), (0.5e-3, 0.2939), (1.0e-3, 0.1779)] {
        let v_meas = interp_tr1(&tr_det.samples, t_ref + dt_s);
        let v_exact_exp = v_ref * (-dt_s / 1.0e-3).exp();
        let rel_exp_err = (v_meas - v_exact_exp).abs() / v_exact_exp;
        assert!(
            rel_exp_err < 1.0e-3,
            "C4 detrapping at +{:.1} ms must match pure exp(-t/tau_em) to < 0.1%: meas={v_meas:.5}, exp={v_exact_exp:.5}, err={rel_exp_err:.3e}",
            dt_s * 1e3
        );
        assert!(
            (v_meas - target_v).abs() < 0.01,
            "Table B5 detrap at +{:.1} ms: got {v_meas:.4} V, expected ~{target_v:.4} V",
            dt_s * 1e3
        );
    }
}

#[test]
fn finite_difference_jacobian_and_charge_conservation_all_features() {
    let t = ThermodynamicTemperature::from_base(300.15);
    let spec = AsmHemtSpec {
        external_terminals: 5,
        rg: 5.0,
        igmod: 1,
        shmod: 1,
        rth0: 40.0,
        cth0: 2e-7,
        trapmod: 2,
        ..AsmHemtSpec::default()
    };
    let model = AsmHemt::new(&spec, t).unwrap();
    let m = model.total_nodes();
    assert_eq!(m, 11);

    // Non-trivial operating state exercising channel, nonlinear access, RG, IGMOD=1, SHMOD=1, TRAPMOD=2.
    // Nodes: 0=D, 1=G, 2=S, 3=B, 4=DT, 5=di, 6=si, 7=gi, 8=tr1, 9=tr2, 10=gnd
    let volts = [6.0, 0.3, 0.0, -0.2, 15.0, 5.4, 0.4, 0.29, 0.18, 0.12, 0.0];
    let mut base_load = DynCompactLoad::zeros(m);
    model.load_into(&volts, &mut base_load).unwrap();
    let i_sum: f64 = base_load.currents.iter().sum();
    let i_scale = base_load
        .currents
        .iter()
        .map(|x| x.abs())
        .fold(1e-12, f64::max);
    assert!(i_sum.abs() <= 1e-12 * i_scale, "KCL violated: {i_sum:.3e}");

    let mut base_q = DynCompactCharge::default();
    model.stored_into(&volts, &mut base_q).unwrap();

    let h = 1e-6;
    let tol = 1e-7;
    for j in 0..m {
        let mut vp = volts;
        let mut vm = volts;
        vp[j] += h;
        vm[j] -= h;

        let lp = model.load(&vp).unwrap();
        let lm = model.load(&vm).unwrap();
        for i in 0..m {
            let fd = (lp.currents[i] - lm.currents[i]) / (2.0 * h);
            let ana = base_load.jacobian[i * m + j];
            let abs_tol =
                tol * ana.abs().max(fd.abs()).max(1e-9) + 1e-13 * base_load.currents[i].abs() / h;
            assert!(
                (ana - fd).abs() <= abs_tol,
                "dI[{i}]/dV[{j}] mismatch: ana={ana:.8e}, fd={fd:.8e}, diff={:.3e}, tol={abs_tol:.3e}",
                (ana - fd).abs()
            );
        }

        let qp = model.stored(&vp).unwrap();
        let qm = model.stored(&vm).unwrap();
        for p in 0..base_q.charges.len() {
            let fd = (qp.charges[p] - qm.charges[p]) / (2.0 * h);
            let ana = base_q.gradient[p * m + j];
            let abs_tol =
                tol * ana.abs().max(fd.abs()).max(1e-18) + 1e-13 * base_q.charges[p].abs() / h;
            assert!(
                (ana - fd).abs() <= abs_tol,
                "dQ[{p}]/dV[{j}] mismatch: ana={ana:.8e}, fd={fd:.8e}, diff={:.3e}, tol={abs_tol:.3e}",
                (ana - fd).abs()
            );
        }
    }
}

#[test]
fn c7_noise_m_scaling_and_full_spice_decks_m_and_z_cards() {
    let t = ThermodynamicTemperature::from_base(300.15);

    // 1. C7: M = 4 flicker & thermal scaling.
    let s1 = AsmHemtSpec {
        external_terminals: 3,
        rsc: 0.0,
        rdc: 0.0,
        ns0accs: 0.0,
        ns0accd: 0.0,
        kf: 1e-22,
        af: 1.3,
        ef: 1.15,
        multiplier: 1.0,
        ..AsmHemtSpec::default()
    };
    let s4 = AsmHemtSpec {
        multiplier: 4.0,
        ..s1
    };
    let m1 = AsmHemt::new(&s1, t).unwrap();
    let m4 = AsmHemt::new(&s4, t).unwrap();
    let n1 = m1.noise_sources(&[5.0, -1.0, 0.0], t);
    let n4 = m4.noise_sources(&[5.0, -1.0, 0.0], t);
    assert!((n4[0].white_psd_a2_per_hz / n1[0].white_psd_a2_per_hz - 4.0).abs() < 1e-12);
    assert!((n4[0].flicker_psd_1hz / n1[0].flicker_psd_1hz - 4.0).abs() < 1e-12);

    // 2. Full RF GaN HEMT amplifier deck across DC, AC, TR-BDF2 TRAN, HB, and `.NOISE`,
    //    exercising `.model ... ganhemt(...)` + 5-pin `Z` card with self-heated `RG` Johnson noise!
    let amp_deck = "\
* ASM-HEMT GaN RF amplifier (5-pin Z card)
VDD vdd 0 12.0
VIN in 0 -2.1
RG_EXT in g 50
RD vdd d 150
CL d 0 1p
Z1 d g 0 0 dt gan_mod W=100u L=0.25u
.model gan_mod ganhemt(VOFF=-3.0 U0=0.15 VSAT=1.5e5 RSC=1.0 RDC=1.0 RG=3.0
+ CGSO=1.5e-10 CGDO=1.5e-10 CDSO=5e-11 SHMOD=1 RTH0=30.0 CTH0=1u KF=1e-22 AF=1.0 EF=1.2)
.end
";
    let opts = NewtonOptions::default();
    let parsed = parse_nonlinear(amp_deck).unwrap();
    let ckt = parsed.build().unwrap();
    let dc = ckt.operating_point(opts).unwrap();
    let vd_dc = dc.voltage("d").unwrap().into_base();
    let dt_dc = dc.voltage("dt").unwrap().into_base();
    assert!(
        (1.0..11.5).contains(&vd_dc) && dt_dc > 0.1,
        "GaN amplifier must bias in active region with positive ΔT: vd={vd_dc:.3}, dt={dt_dc:.3}"
    );

    // AC gain rolloff.
    let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0)));
    let ac = ckt
        .small_signal(opts)
        .unwrap()
        .with_source("VIN", one)
        .unwrap();
    let av_lf = ac
        .solve(Frequency::from_base(1e5))
        .unwrap()
        .voltage("d")
        .unwrap()
        .into_base()
        .norm();
    let av_hf = ac
        .solve(Frequency::from_base(20e9))
        .unwrap()
        .voltage("d")
        .unwrap()
        .into_base()
        .norm();
    assert!(
        av_lf > 1.0 && av_hf < av_lf,
        "GaN HEMT AC gain must exceed 1 at LF and roll off at 20 GHz: lf={av_lf:.3}, hf={av_hf:.3}"
    );

    // TR-BDF2 transient.
    let tran_deck = "\
* ASM-HEMT TR-BDF2 transient (3-pin M card with `hemt` model)
VDD vdd 0 12.0
VIN in 0 PULSE(-2.5 -1.8 1n 1n 1n 5n 15n)
RG_EXT in g 50
RD vdd d 150
CL d 0 1p
M1 d g 0 gan_m W=100u L=0.25u
.model gan_m hemt(VOFF=-3.0 U0=0.15 VSAT=1.5e5 RSC=1.0 RDC=1.0 CGSO=1.5e-10 CGDO=1.5e-10)
.tran 0.5n 5n
.end
";
    let parsed_t = parse_nonlinear(tran_deck).unwrap();
    let tr = parsed_t.build().unwrap().transient(opts).unwrap();
    let vd_start = sample_v(&tr.samples, 0, "d");
    let vd_end = sample_v(&tr.samples, tr.samples.len() - 1, "d");
    assert!(
        vd_end < vd_start - 0.5,
        "GaN HEMT inverting transient must pull drain down: start={vd_start:.3}, end={vd_end:.3}"
    );

    // Harmonic balance.
    let hb = ckt
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(100e6),
                harmonics: 5,
                source: "VIN".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(-2.1),
                    amplitude: ElectricPotential::from_base(0.05),
                    phase: Angle::from_base(0.0),
                },
                max_iterations: 60,
                tolerance: Dimensionless::from_base(1e-10),
            },
            opts,
        )
        .unwrap();
    let h1 = hb.harmonic("d", 1).unwrap().into_base().norm();
    assert!(
        h1 > 1e-2,
        "GaN HEMT HB fundamental must be significant: {h1:.4e}"
    );

    // `.NOISE`: verify `Z1:ch_th`, `Z1:flicker`, `Z1:rd_th`, `Z1:rs_th`, `Z1:rg_th` and 1/f^1.2 slope!
    // Evaluate well below the 5.3 kHz electrothermal pole (RTH0=30, CTH0=1u) so transfer impedance is flat.
    let ns = ac
        .noise_sweep(
            &NoiseSpec {
                output_positive: "d".into(),
                output_negative: None,
                input_source: Some("VIN".into()),
                temperature: t,
            },
            &[Frequency::from_base(1.0), Frequency::from_base(10.0)],
        )
        .unwrap();
    let labels: Vec<&str> = ns.points[0]
        .contributions
        .iter()
        .map(|(l, _)| l.as_str())
        .collect();
    for expected in ["Z1:ch_th", "Z1:flicker", "Z1:rd_th", "Z1:rs_th", "Z1:rg_th"] {
        assert!(
            labels.contains(&expected),
            "missing noise contributor {expected} in {labels:?}"
        );
    }
    let f1 = ns.points[0]
        .contributions
        .iter()
        .find(|(l, _)| l == "Z1:flicker")
        .unwrap()
        .1
        .into_base();
    let f10 = ns.points[1]
        .contributions
        .iter()
        .find(|(l, _)| l == "Z1:flicker")
        .unwrap()
        .1
        .into_base();
    let slope = (f1 / f10).log10() / (10.0_f64 / 1.0).log10();
    assert!(
        (slope - 1.2).abs() < 1e-4,
        "flicker slope must match EF=1.2, got {slope:.6}"
    );

    // 3. 4-pin `M` and `Z` cards + C8 malformed/wrong-kind diagnostics.
    let four_pin_m = "\
VDD d 0 5.0
VG g 0 -1.5
M1 d g 0 0 h4
.model h4 asmhemt(VOFF=-3.0)
.end
";
    let p4m = parse_nonlinear(four_pin_m).unwrap();
    let ckt4m = p4m.build().unwrap();
    let dc4m = ckt4m.operating_point(opts).unwrap();
    assert!(dc4m.devices().find(|(n, _)| *n == "M1").unwrap().1[0].into_base() > 1e-3);

    assert!(parse_nonlinear("Z1 d g s\n.end\n").is_err());
    assert!(parse_nonlinear(".model dmod d(IS=1e-14)\nZ1 d g s dmod\n.end\n").is_err());
}

#[test]
fn limit_exact_preservation_thermal_clamp_and_spec_validation() {
    let t = ThermodynamicTemperature::from_base(300.15);

    // 1. Non-ground-referenced 3-terminal device: exact preservation & re-referencing out[total-1] == 0.
    let m_iso = AsmHemt::new(
        &AsmHemtSpec {
            external_terminals: 3,
            rsc: 0.0,
            rdc: 0.0,
            ns0accs: 0.0,
            ns0accd: 0.0,
            rg: 0.0,
            igmod: 0,
            shmod: 0,
            trapmod: 0,
            ..AsmHemtSpec::default()
        },
        t,
    )
    .unwrap();
    assert!(!m_iso.uses_ground_reference());
    let old = [2.0, -1.5, 0.0];
    let new = [2.0, -1.5, 0.0];
    let mut out = [99.0; 3];
    m_iso.limit(&new, &old, &mut out);
    assert_eq!(out, new, "unchanged step must preserve bits exactly");

    // Large Vds jump triggers clamping and re-references out[total - 1] == 0.0.
    let new_shifted = [25.0, -1.3, 0.5];
    let mut out_shifted = [0.0; 3];
    m_iso.limit(&new_shifted, &old, &mut out_shifted);
    assert_eq!(
        out_shifted[m_iso.total_nodes() - 1],
        0.0,
        "non-gnd limit() must re-reference out[total - 1] == 0.0"
    );
    assert!(
        (out_shifted[0] - out_shifted[2] - (old[0] - old[2])).abs() <= 10.0 + 1e-12,
        "Vds step must be clamped to <= 10 V"
    );

    // 2. Self-heated 5-terminal device: |ΔT| <= 25 K clamp.
    let m_sh = AsmHemt::new(
        &AsmHemtSpec {
            external_terminals: 5,
            shmod: 1,
            rth0: 50.0,
            cth0: 1e-6,
            rsc: 0.0,
            rdc: 0.0,
            ns0accs: 0.0,
            ns0accd: 0.0,
            rg: 0.0,
            ..AsmHemtSpec::default()
        },
        t,
    )
    .unwrap();
    assert!(m_sh.uses_ground_reference());
    assert_eq!(m_sh.total_nodes(), 6);
    let old_sh = [5.0, -1.0, 0.0, 0.0, 10.0, 0.0];
    let new_sh = [5.0, -1.0, 0.0, 0.0, 120.0, 0.0];
    let mut out_sh = [0.0; 6];
    m_sh.limit(&new_sh, &old_sh, &mut out_sh);
    assert!(
        (out_sh[4] - old_sh[4]).abs() <= 25.0 + 1e-12,
        "self-heating step must clamp |ΔT| <= 25 K, got {}",
        out_sh[4] - old_sh[4]
    );

    // 3. Invalid spec validation guards.
    for bad in [
        AsmHemtSpec {
            external_terminals: 2,
            ..AsmHemtSpec::default()
        },
        AsmHemtSpec {
            external_terminals: 6,
            ..AsmHemtSpec::default()
        },
        AsmHemtSpec {
            length: 0.0,
            ..AsmHemtSpec::default()
        },
        AsmHemtSpec {
            width: -1e-6,
            ..AsmHemtSpec::default()
        },
        AsmHemtSpec {
            tbar: 0.0,
            ..AsmHemtSpec::default()
        },
        AsmHemtSpec {
            multiplier: 0.0,
            ..AsmHemtSpec::default()
        },
        AsmHemtSpec {
            trapmod: 3,
            ..AsmHemtSpec::default()
        },
        AsmHemtSpec {
            igmod: 2,
            ..AsmHemtSpec::default()
        },
        AsmHemtSpec {
            shmod: 2,
            ..AsmHemtSpec::default()
        },
        AsmHemtSpec {
            tnom: ThermodynamicTemperature::from_base(0.0),
            ..AsmHemtSpec::default()
        },
    ] {
        assert!(
            AsmHemt::new(&bad, t).is_none(),
            "invalid spec should fail validation: {bad:?}"
        );
    }
}

#[test]
fn parallel_instances_apply_the_hemt_multiplier_once() {
    for (device, model) in [("Z1", "asmhemt"), ("Z1", "ganhemt"), ("M1", "hemt")] {
        let current = |scale: &str| {
            let deck = parse_nonlinear(&format!(
                "VD d 0 5\nVG g 0 -1\n{device} d g 0 h {scale}\n.model h {model}(VOFF=-3)\n.end\n"
            ))
            .unwrap();
            let net = deck.build().unwrap();
            let dc = net.operating_point(deck.options()).unwrap();
            dc.devices().find(|(name, _)| *name == device).unwrap().1[0].into_base()
        };
        let single = current("M=1");
        assert!(single > 0. && single.is_finite());
        // Equal effective widths and lead resistances must give the same DC solve.
        assert_eq!(current("M=4"), current("AREA=4"));
        assert_eq!(current("M=4 AREA=0.25"), single);
    }
}
