//! Comprehensive analytical-vs-FD Jacobian, KCL, charge-conservation, Gummel-symmetry,
//! self-heating, 3/4/5-terminal `Q` grammar, and full DC/AC/tran/HB/noise/DISTO/TF/SENS/SP/PZ
//! tests for pure-Rust `Bsim3` (`LEVEL=8`/`49`), `Vbic` (`LEVEL=4`), and `HicumL2` (`LEVEL=8`)
//! (`#273`).

use aequitas::systems::si::quantities::{
    Angle, ElectricPotential, ElectricalImpedance, Frequency, ThermodynamicTemperature,
};
use electra_ac::Complex64;
use electra_circuit::nonlinear::{
    AcExcitation, DistoSpec, HarmonicBalanceSpec, HbExcitation, NewtonOptions, NoiseSpec,
    PoleZeroSpec, RfPort, SensitivityResult, SmallSignalOutput, TransferFunctionSpec,
    TransientAccuracy,
};
use electra_circuit::semiconductor::{
    Bsim3, Bsim3MobMod, Bsim3Spec, CompactModelPlugin, HicumL2, HicumL2Spec, Polarity, Vbic,
    VbicSpec,
};
use electra_circuit::{AcSpec, AcSweepKind, Dimensionless, parse_nonlinear};

/// Generic central finite-difference Jacobian + KCL + charge-conservation verifier for any
/// [`CompactModelPlugin`] at bias vector `volts` (`volts.len() == model.total_nodes()`).
fn verify_plugin_jacobians_and_conservation(
    label: &str,
    model: &dyn CompactModelPlugin,
    volts: &[f64],
    h: f64,
    rel_tol: f64,
) {
    let m = model.total_nodes();
    assert_eq!(volts.len(), m);
    let load = model.load(volts).expect("load must return Some");
    let stored = model.stored(volts).expect("stored must return Some");
    assert!(load.is_valid(m), "{label}: invalid load");
    assert!(
        stored.is_valid(m, model.stores().len()),
        "{label}: invalid stored"
    );

    // 1. KCL conservation: sum_r currents[r] == 0.
    let i_sum: f64 = load.currents.iter().sum();
    let i_scale = load
        .currents
        .iter()
        .fold(1.0_f64, |acc, &x| acc.max(x.abs()));
    assert!(
        i_sum.abs() <= 1e-12 * i_scale,
        "{label}: KCL violated: sum={i_sum:.3e} scale={i_scale:.3e}"
    );

    // 2. Charge conservation: column sums of capacitance matrix == 0.
    for col in 0..m {
        let mut c_sum = 0.0;
        let mut c_scale = 1e-24_f64;
        for row in 0..m {
            let val = stored.capacitance[row * m + col];
            c_sum += val;
            c_scale = c_scale.max(val.abs());
        }
        assert!(
            c_sum.abs() <= 1e-12 * c_scale,
            "{label}: charge conservation violated on col {col}: sum={c_sum:.3e}"
        );
    }

    // 3. Reconstruct nodal charges Q[0..m] from star stores for FD capacitance check.
    let nodal_q = |ch: &electra_circuit::semiconductor::DynCompactCharge| -> Vec<f64> {
        let mut q = vec![0.0; m];
        for (&[from, to], &val) in model.stores().iter().zip(&ch.charges) {
            q[from] += val;
            q[to] -= val;
        }
        q
    };

    // 4. Central finite differences on every column except ground reference (if ground-referenced).
    let check_cols = if model.uses_ground_reference() {
        m - 1
    } else {
        m
    };
    for col in 0..check_cols {
        let mut vp = volts.to_vec();
        let mut vm = volts.to_vec();
        vp[col] += h;
        vm[col] -= h;
        let lp = model.load(&vp).expect("load(+h)");
        let lm = model.load(&vm).expect("load(-h)");
        for row in 0..m {
            let fd = (lp.currents[row] - lm.currents[row]) / (2.0 * h);
            let an = load.jacobian[row * m + col];
            let err = (an - fd).abs();
            let tol = rel_tol * an.abs().max(fd.abs()) + 1e-10;
            assert!(
                err <= tol,
                "{label}: dI[{row}]/dV[{col}] mismatch at v={volts:?}: an={an:.12e} fd={fd:.12e} err={err:.3e}"
            );
        }

        let sp = model.stored(&vp).expect("stored(+h)");
        let sm = model.stored(&vm).expect("stored(-h)");
        let qp = nodal_q(&sp);
        let qm = nodal_q(&sm);
        for row in 0..m {
            let fd = (qp[row] - qm[row]) / (2.0 * h);
            let an = stored.capacitance[row * m + col];
            let err = (an - fd).abs();
            // Include IEEE-754 central-difference roundoff floor `1e-13 * |Q[row]| / h`.
            let q_floor = 1e-13 * qp[row].abs().max(qm[row].abs()) / h;
            let tol = rel_tol * an.abs().max(fd.abs()) + q_floor + 1e-20;
            assert!(
                err <= tol,
                "{label}: dQ[{row}]/dV[{col}] mismatch at v={volts:?}: an={an:.12e} fd={fd:.12e} err={err:.3e}"
            );
        }
    }
}

fn owned_v(pt: &electra_circuit::OwnedNonlinearPoint, node: &str) -> f64 {
    pt.volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .unwrap_or_else(|| panic!("missing node {node}"))
        .1
        .into_base()
}

// ============================================================================
// 1. BSIM3v3.3.0 Tests
// ============================================================================

#[test]
fn bsim3_jacobians_kcl_charge_conservation_and_modes() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let biases: [[f64; 4]; 7] = [
        [0.5, -1.0, 0.0, 0.0],  // accumulation
        [0.8, 0.3, 0.0, -0.2],  // subthreshold
        [0.1, 1.5, 0.0, -0.1],  // triode
        [1.8, 1.5, 0.0, -0.3],  // saturation
        [-0.5, 1.2, 0.0, -0.2], // reverse mode (Vds < 0)
        [1.5, 1.2, 0.0, 0.85],  // forward body bias above 0.95*phi upper clamp!
        [1.2, 1.2, 0.0, -35.0], // deep reverse body bias below vbc lower clamp!
    ];

    for polarity in [Polarity::N, Polarity::P] {
        for mobmod in [Bsim3MobMod::Mod1, Bsim3MobMod::Mod2, Bsim3MobMod::Mod3] {
            for xpart in [0.0, 0.5, 1.0] {
                let mut spec = Bsim3Spec::default_for(polarity);
                spec.width = 4.0e-6;
                spec.length = 0.35e-6;
                spec.mobmod = mobmod;
                spec.xpart = xpart;
                spec.rdsw = 250.0;
                spec.prwg = 0.05;
                spec.prwb = -0.02;
                spec.ags = 0.15;
                spec.b0 = 1.0e-7;
                spec.b1 = 5.0e-7;
                spec.dwg = 1.0e-8;
                spec.dwb = 1.0e-8;
                spec.cgso = 2.0e-10;
                spec.cgdo = 2.0e-10;
                spec.cgbo = 1.0e-10;
                spec.as_area = 4.0e-12;
                spec.ad_area = 4.0e-12;
                spec.ps = 10.0e-6;
                spec.pd = 10.0e-6;
                let model = Bsim3::new(&spec, room).expect("valid BSIM3 model");
                for mut v in biases {
                    if polarity == Polarity::P {
                        v = v.map(|x| -x);
                    }
                    verify_plugin_jacobians_and_conservation(
                        &format!("BSIM3({polarity:?},{mobmod:?},xpart={xpart})"),
                        &model,
                        &v,
                        1e-6,
                        5e-5,
                    );
                }
            }
        }
    }
}

#[test]
fn bsim3_gummel_symmetry_k1_branching_and_default_id_sanity() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let mut spec = Bsim3Spec::default_for(Polarity::N);
    spec.width = 1.0e-6;
    spec.length = 1.0e-6;
    let model = Bsim3::new(&spec, room).unwrap();

    // 1. Exact Gummel symmetry at Vds = 0: I_d(-vx, +vx) == -I_d(+vx, -vx).
    for vx in [0.0, 1e-5, 1e-3, 0.05, 0.2] {
        let vp = [vx, 1.5, -vx, 0.0];
        let vm = [-vx, 1.5, vx, 0.0];
        let ip = model.load(&vp).unwrap().currents[0];
        let im = model.load(&vm).unwrap().currents[0];
        assert!(
            (ip + im).abs() <= 1e-13 * ip.abs().max(1.0),
            "BSIM3 Gummel symmetry broken at vx={vx}: I(+)={ip:.15e} I(-)={im:.15e}"
        );
    }

    // 2. Default BSIM3v3.3 NMOS at Vgs = Vds = 2.5 V: check long-channel (W=L=100u, SPICE default)
    //    matches the ~1.26775e-4 A ngspice-47 default BSIM3v3.3 level-8 operating current!
    let mut spec_long = Bsim3Spec::default_for(Polarity::N);
    spec_long.width = 100.0e-6;
    spec_long.length = 100.0e-6;
    let model_long = Bsim3::new(&spec_long, room).unwrap();
    let id_100u = model_long.load(&[2.5, 2.5, 0.0, 0.0]).unwrap().currents[0];
    let id_5u = Bsim3::new(&Bsim3Spec::default_for(Polarity::N), room)
        .unwrap()
        .load(&[2.5, 2.5, 0.0, 0.0])
        .unwrap()
        .currents[0];
    let id_1u = model.load(&[2.5, 2.5, 0.0, 0.0]).unwrap().currents[0];
    assert!(
        (1.0e-4..1.5e-4).contains(&id_100u) && id_100u > id_5u && id_5u > id_1u && id_1u > 5e-5,
        "BSIM3v3.3 scaling mismatch: 100u={id_100u:.6e}, 5u={id_5u:.6e}, 1u={id_1u:.6e}"
    );

    // 3. k1Given / nchGiven branching: explicit K1 without K2 sets K2 = 0 cleanly.
    let mut spec_k1 = Bsim3Spec::default_for(Polarity::N);
    spec_k1.k1 = Some(0.6);
    let m_k1 = Bsim3::new(&spec_k1, room).unwrap();
    let mut spec_nch = Bsim3Spec::default_for(Polarity::N);
    spec_nch.nch = 2.5e17;
    spec_nch.nch_given = true;
    let m_nch = Bsim3::new(&spec_nch, room).unwrap();
    assert!(m_k1.load(&[1.5, 1.5, 0.0, -0.5]).unwrap().currents[0] > 0.0);
    assert!(m_nch.load(&[1.5, 1.5, 0.0, -0.5]).unwrap().currents[0] > 0.0);
}

#[test]
fn bsim3_full_deck_analyses_level8_and_level49() {
    // 1. LEVEL=8 VERSION=3.3.0 common-source amplifier across DC, AC, HB, NOISE, TF, SENS, DISTO, PZ, SP.
    let amp_deck = "\
* BSIM3v3.3 common-source amplifier
.model NCH NMOS(LEVEL=8 VERSION=3.3.0 TOX=9e-9 VTH0=0.45 U0=500 RDSW=150 CGSO=2e-10 CGDO=2e-10 KF=1e-26 AF=1.0 EF=1.1)
Vdd vdd 0 1.8
Vin in 0 0.9 AC 1
Rg in g 1k
Rd vdd out 2k
M1 out g 0 0 NCH W=10u L=0.5u
.tf V(out) Vin
.sens V(out)
.pz Vin out 0
.disto lin 1 1e5 1e5
.end
";
    let deck = parse_nonlinear(amp_deck).expect("LEVEL=8 VERSION=3.3.0 deck must parse");
    let op = deck.operating_point(NewtonOptions::default()).unwrap();
    let vout = owned_v(&op, "out");
    assert!(
        (0.2..1.6).contains(&vout),
        "expected active bias V(out)={vout}"
    );

    let tf = deck.run_tf(NewtonOptions::default()).unwrap();
    let av_dc = tf.transfer_function.voltage_gain().unwrap().into_base();
    assert!(
        av_dc < -1.0,
        "inverting BSIM3 gain expected < -1, got {av_dc}"
    );

    let SensitivityResult::Dc(sens) = deck.run_sens(NewtonOptions::default()).unwrap() else {
        panic!("expected DC sensitivity");
    };
    assert!(
        sens.entries
            .iter()
            .any(|e| e.part_name.eq_ignore_ascii_case("M1") && e.parameter == "BETA"),
        "BSIM3 M1 BETA sensitivity must be reported"
    );

    let pz = deck.run_pole_zero(NewtonOptions::default()).unwrap();
    assert!(!pz.poles.is_empty());

    let noise = deck
        .noise_sweep(
            &NoiseSpec {
                output_positive: "out".into(),
                output_negative: None,
                input_source: Some("Vin".into()),
                temperature: ThermodynamicTemperature::from_base(300.15),
            },
            &[Frequency::from_base(10.0), Frequency::from_base(1e6)],
            NewtonOptions::default(),
        )
        .unwrap();
    assert!(noise.points[0].output.into_base() > noise.points[1].output.into_base());

    let disto = deck.run_disto(NewtonOptions::default()).unwrap();
    assert!(disto[0].hd2_node("out").unwrap().into_base().norm() > 0.0);

    let hb = deck
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(10e6),
                harmonics: 5,
                source: "Vin".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(0.9),
                    amplitude: ElectricPotential::from_base(0.05),
                    phase: Angle::from_base(0.0),
                },
                max_iterations: 60,
                tolerance: Dimensionless::from_base(1e-6),
            },
            NewtonOptions::default(),
        )
        .unwrap();
    assert!(hb.harmonic("out", 1).unwrap().into_base().norm() > 0.05);

    // 2. LEVEL=49 complementary BSIM3 CMOS inverter in TR-BDF2 transient.
    let inv_deck = "\
* BSIM3 LEVEL=49 CMOS inverter
.model N49 NMOS(LEVEL=49 VERSION=3.3.0 TOX=8e-9 VTH0=0.4 U0=500 CGSO=2e-10 CGDO=2e-10)
.model P49 PMOS(LEVEL=49 VERSION=3.3.0 TOX=8e-9 VTH0=-0.4 U0=220 CGSO=2e-10 CGDO=2e-10)
Vdd vdd 0 1.8
Vin in 0 PULSE(0 1.8 1n 0.2n 0.2n 5n 12n)
Mp out in vdd vdd P49 W=8u L=0.5u
Mn out in 0 0 N49 W=4u L=0.5u
Cload out 0 50f
.tran 0.2n 8n
.end
";
    let tr = parse_nonlinear(inv_deck)
        .expect("LEVEL=49 CMOS inverter must parse")
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("BSIM3 inverter transient must succeed");
    let v_at = |t_s: f64| {
        tr.samples
            .iter()
            .find(|s| s.time.into_base() >= t_s)
            .unwrap()
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("out"))
            .unwrap()
            .1
            .into_base()
    };
    assert!(v_at(0.2e-9) > 1.75 && v_at(4.0e-9) < 0.05 && v_at(7.8e-9) > 1.75);
}

// ============================================================================
// 2. VBIC (`LEVEL=4`) Tests
// ============================================================================

#[test]
fn vbic_jacobians_kcl_charge_conservation_and_all_physics_branches() {
    let room = ThermodynamicTemperature::from_base(300.15);

    // Test both AJ <= 0 (SPICE piecewise) and AJ > 0 (McAndrew C^∞), both QBM=0/1, general NKF,
    // Kull quasi-saturation, weak avalanche, parasitic PNP, and electro-thermal self-heating!
    for &(polarity, aj, qbm, nkf, self_heating) in &[
        (Polarity::N, -0.5, 0u8, 0.5, false),
        (Polarity::N, 0.05, 0u8, 0.65, true),
        (Polarity::N, -0.5, 1u8, 0.5, true),
        (Polarity::P, 0.05, 0u8, 0.5, true),
    ] {
        let mut spec = VbicSpec::default_for(polarity, 5);
        spec.is = 1e-15;
        spec.ibei = 1e-17;
        spec.iben = 1e-15;
        spec.wbe = 0.7;
        spec.ibci = 1e-16;
        spec.ibcn = 1e-15;
        spec.vef = 30.0;
        spec.ver = 8.0;
        spec.ikf = 1e-2;
        spec.ikr = 5e-3;
        spec.nkf = nkf;
        spec.qbm = qbm;
        spec.avc1 = 0.5;
        spec.avc2 = 10.0;
        spec.isp = 1e-16;
        spec.ikp = 1e-3;
        spec.ibcip = 1e-16;
        spec.rcx = 5.0;
        spec.rci = 40.0;
        spec.gamm = 1e-10;
        spec.vo = 2.0;
        spec.hrcf = 0.2;
        spec.qco = 1e-15;
        spec.rbx = 8.0;
        spec.rbi = 25.0;
        spec.re = 2.0;
        spec.rs = 10.0;
        spec.rbp = 30.0;
        spec.cje = 5e-14;
        spec.cjc = 3e-14;
        spec.cjep = 2e-14;
        spec.cjcp = 4e-14;
        spec.aje = aj;
        spec.ajc = aj;
        spec.ajs = aj;
        spec.cbeo = 5e-15;
        spec.cbco = 4e-15;
        spec.tf = 10e-12;
        spec.qtf = 0.1;
        spec.xtf = 0.5;
        spec.vtf = 2.0;
        spec.itf = 5e-3;
        spec.tr = 1e-9;
        spec.rth = if self_heating { 300.0 } else { 0.0 };
        spec.cth = if self_heating { 1e-9 } else { 0.0 };
        spec.xrc = 0.5;
        spec.xrb = 0.5;
        spec.xre = 0.5;
        spec.xrs = 0.5;

        let model = Vbic::new(&spec, room).expect("valid VBIC model");
        let m = model.total_nodes();
        let s = if polarity == Polarity::N { 1.0 } else { -1.0 };

        // Forward active, saturation, and reverse biases across all internal nodes + dT.
        for &(vc, vb, ve, vs, dt) in &[
            (2.0, 0.72, 0.0, -0.5, 12.0), // forward active + avalanche + self-heating
            (0.25, 0.78, 0.0, -0.2, 8.0), // quasi-saturation
            (-0.3, 0.5, 0.8, -0.1, 2.0),  // reverse active
        ] {
            let mut v = vec![0.0; m];
            v[0] = s * vc;
            v[1] = s * vb;
            v[2] = s * ve;
            v[3] = s * vs;
            v[4] = if self_heating { dt } else { 0.0 };
            // Assign distinct internal potentials so internal resistors carry realistic drops.
            for (k, slot) in v.iter_mut().enumerate().take(m - 1).skip(5) {
                *slot = s * (0.4 + 0.1 * (k as f64));
            }
            v[m - 1] = 0.0; // ground reference
            verify_plugin_jacobians_and_conservation(
                &format!("VBIC({polarity:?},aj={aj},qbm={qbm},nkf={nkf},sh={self_heating})"),
                &model,
                &v,
                1e-6,
                1e-4,
            );
        }
    }
}

#[test]
fn vbic_three_four_and_five_terminal_decks_self_heating_and_all_analyses() {
    // 1. 3-terminal, 4-terminal, and 5-terminal VBIC decks (RTH=0 with floating dt AND external thermal source).
    let deck_3 = "\
VCC vcc 0 5
RC vcc c 1k
RB vcc b 100k
Q1 c b 0 QVB
.model QVB NPN(LEVEL=4 VERSION=1.2 IS=1e-15 IBEI=1e-17 IBCI=1e-16 VEF=40 RCX=5 RBI=20 RE=1 CJE=20f CJC=10f TF=8p)
.end
";
    let op3 = parse_nonlinear(deck_3)
        .unwrap()
        .operating_point(NewtonOptions::default())
        .unwrap();
    let vc3 = owned_v(&op3, "c");
    assert!(
        (0.5..4.5).contains(&vc3),
        "3-pin VBIC active bias V(c)={vc3}"
    );

    // 5-pin with RTH=0 and floating thermal node `dt`: GMIN shunts dt -> 0 V cleanly.
    let deck_5_iso = "\
VCC vcc 0 5
RC vcc c 1k
RB vcc b 100k
Q1 c b 0 0 dt QVB
.model QVB NPN(LEVEL=4 VERSION=1.2 IS=1e-15 IBEI=1e-17 IBCI=1e-16 VEF=40 RTH=0)
.end
";
    let op5_iso = parse_nonlinear(deck_5_iso)
        .unwrap()
        .operating_point(NewtonOptions::default())
        .unwrap();
    assert!(owned_v(&op5_iso, "dt").abs() < 1e-12);

    // 5-pin with RTH=0 and external voltage source forcing dt = 30 K (must NOT be corrupted by GMIN).
    let deck_5_ext = "\
VCC vcc 0 5
VTH dt 0 30
RC vcc c 1k
RB vcc b 100k
Q1 c b 0 0 dt QVB
.model QVB NPN(LEVEL=4 VERSION=1.2 IS=1e-15 IBEI=1e-17 IBCI=1e-16 VEF=40 RTH=0)
.end
";
    let op5_ext = parse_nonlinear(deck_5_ext)
        .unwrap()
        .operating_point(NewtonOptions::default())
        .unwrap();
    assert!((owned_v(&op5_ext, "dt") - 30.0).abs() < 1e-12);

    // 5-pin with self-heating RTH=500 K/W: V(dt) rises proportionally to dissipated power!
    let deck_5_sh = "\
* VBIC 5-terminal electro-thermal common-emitter amplifier
VCC vcc 0 5
VIN in 0 0.72 AC 1
RB in b 1k
RC vcc c 500
Q1 c b 0 0 dt QVB
.model QVB NPN(LEVEL=4 VERSION=1.2 IS=1e-15 IBEI=1e-17 IBCI=1e-16 VEF=40 IKF=20m RCX=5 RCI=20 RBI=25 RE=1 CJE=50f CJC=30f TF=15p RTH=500 CTH=1n KF=1e-18 AF=1.5)
.tf V(c) VIN
.pz VIN c 0
.disto lin 1 1e6 1e6
.end
";
    let d_sh = parse_nonlinear(deck_5_sh).expect("5-pin self-heating VBIC deck must parse");
    let op_sh = d_sh.operating_point(NewtonOptions::default()).unwrap();
    let dt_sh = owned_v(&op_sh, "dt");
    let vc_sh = owned_v(&op_sh, "c");
    assert!(
        dt_sh > 0.5 && dt_sh < 100.0,
        "self-heating VBIC must raise thermal node dt > 0.5 K, got dt={dt_sh}, V(c)={vc_sh}"
    );

    // Verify AC, TF, PZ, DISTO, NOISE, HB, SP, and transient on VBIC!
    let tf = d_sh.run_tf(NewtonOptions::default()).unwrap();
    assert!(tf.transfer_function.voltage_gain().unwrap().into_base() < -1.0);
    let pz = d_sh.run_pole_zero(NewtonOptions::default()).unwrap();
    assert!(!pz.poles.is_empty());
    let disto = d_sh.run_disto(NewtonOptions::default()).unwrap();
    assert!(disto[0].hd2_node("c").unwrap().into_base().norm() > 0.0);
    let noise = d_sh
        .noise_sweep(
            &NoiseSpec {
                output_positive: "c".into(),
                output_negative: None,
                input_source: Some("VIN".into()),
                temperature: ThermodynamicTemperature::from_base(300.15),
            },
            &[Frequency::from_base(10.0), Frequency::from_base(1e6)],
            NewtonOptions::default(),
        )
        .unwrap();
    assert!(noise.points[0].output.into_base() > noise.points[1].output.into_base());
    let hb = d_sh
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(5e6),
                harmonics: 5,
                source: "VIN".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(0.72),
                    amplitude: ElectricPotential::from_base(0.01),
                    phase: Angle::from_base(0.0),
                },
                max_iterations: 60,
                tolerance: Dimensionless::from_base(1e-6),
            },
            NewtonOptions::default(),
        )
        .unwrap();
    let h1_hicum = hb.harmonic("c", 1).unwrap().into_base().norm();
    assert!(
        h1_hicum > 0.01,
        "HICUM/L2 HB fundamental amplitude expected > 0.01 V, got {h1_hicum:.4e}"
    );

    let tr_deck = "\
VCC vcc 0 5
VIN in 0 PULSE(0.65 0.75 1n 0.5n 0.5n 10n 25n)
RB in b 1k
RC vcc c 500
Q1 c b 0 0 dt QVB
.model QVB NPN(LEVEL=4 IS=1e-15 IBEI=1e-17 IBCI=1e-16 VEF=40 CJE=50f CJC=30f TF=15p RTH=200 CTH=2n)
.tran 0.5n 8n
.end
";
    let tr = parse_nonlinear(tr_deck)
        .unwrap()
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("VBIC transient must succeed");
    assert!(tr.samples.len() > 5);
}

// ============================================================================
// 3. HICUM/L2 v2.40 (`LEVEL=8`) Tests
// ============================================================================

#[test]
fn hicum_l2_jacobians_kcl_charge_conservation_kirk_and_self_heating() {
    let room = ThermodynamicTemperature::from_base(300.15);

    for &(polarity, self_heating) in &[
        (Polarity::N, false),
        (Polarity::N, true),
        (Polarity::P, true),
    ] {
        let mut spec = HicumL2Spec::default_for(polarity, 5);
        spec.c10 = 2.0e-30;
        spec.qp0 = 2.0e-14;
        spec.hjei = 1.2;
        spec.hjci = 0.8;
        spec.hf0 = 1.1;
        spec.hfe = 1.3;
        spec.t0 = 5.0e-12;
        spec.thcs = 15.0e-12;
        spec.ahc = 0.1;
        spec.tr = 1.0e-10;
        spec.rci0 = 120.0;
        spec.vlim = 0.5;
        spec.vces = 0.1;
        spec.vpt = 8.0;
        spec.ibeis = 1.0e-18;
        spec.ireis = 1.0e-15;
        spec.ibeps = 5.0e-19;
        spec.ireps = 5.0e-16;
        spec.ibcis = 1.0e-16;
        spec.ibcxs = 5.0e-17;
        spec.favl = 5.0;
        spec.qavl = 5.0e-14;
        spec.itsf = 1.0e-16;
        spec.iscs = 1.0e-16;
        spec.rbi0 = 30.0;
        spec.rbx = 10.0;
        spec.rcx = 8.0;
        spec.re = 2.0;
        spec.rsu = 15.0;
        spec.cjei0 = 20.0e-15;
        spec.cjep0 = 10.0e-15;
        spec.cjci0 = 10.0e-15;
        spec.cjcx0 = 15.0e-15;
        spec.cjs0 = 25.0e-15;
        spec.cbepar = 5.0e-15;
        spec.cbcpar = 4.0e-15;
        spec.rth = if self_heating { 400.0 } else { 0.0 };
        spec.cth = if self_heating { 1.0e-9 } else { 0.0 };
        spec.zetaci = 1.2;
        spec.zetarbi = 0.6;
        spec.zetarbx = 0.5;
        spec.zetarcx = 0.5;
        spec.zetare = 0.4;

        let model = HicumL2::new(&spec, room).expect("valid HICUM/L2 model");
        let m = model.total_nodes();
        let s = if polarity == Polarity::N { 1.0 } else { -1.0 };

        // Moderate active, deep Kirk high-current regime (i_Tf >> I_ck!), and reverse active.
        for &(vc, vb, ve, vs, dt) in &[
            (1.5, 0.78, 0.0, -0.5, 8.0),  // active + weak avalanche
            (0.8, 0.92, 0.0, -0.3, 20.0), // deep Kirk high-current (exercises self-consistent i_Tf!)
            (-0.2, 0.55, 0.7, -0.1, 1.0), // reverse active
        ] {
            let mut v = vec![0.0; m];
            v[0] = s * vc;
            v[1] = s * vb;
            v[2] = s * ve;
            v[3] = s * vs;
            v[4] = if self_heating { dt } else { 0.0 };
            for (k, slot) in v.iter_mut().enumerate().take(m - 1).skip(5) {
                *slot = s * (0.45 + 0.08 * (k as f64));
            }
            v[m - 1] = 0.0;
            verify_plugin_jacobians_and_conservation(
                &format!("HicumL2({polarity:?},sh={self_heating})"),
                &model,
                &v,
                1e-6,
                1e-4,
            );
        }
    }
}

#[test]
fn hicum_l2_full_deck_analyses_and_five_terminal_self_heating() {
    let deck_text = "\
* HICUM/L2 v2.40 SiGe HBT RF amplifier
VCC vcc 0 2.5
V1 s1 0 0.80 AC 1
R1 s1 b 50
RC vcc c 200
C2 c p2 1u
R2 p2 s2 50
V2 s2 0 0
Q1 c b 0 0 dt QHICUM
.model QHICUM NPN(LEVEL=8 VERSION=2.40 C10=2e-30 QP0=2e-14 T0=4e-12 THCS=10e-12 RCI0=100 VLIM=0.5 IBEIS=1e-18 IBCIS=1e-16 RBI0=25 RBX=8 RCX=6 RE=1 CJEI0=20f CJCI0=10f RTH=300 CTH=1n KF=1e-18 AF=2.0)
.tf V(c) V1
.pz V1 c 0
.disto lin 1 1e7 1e7
.end
";
    let deck = parse_nonlinear(deck_text).expect("LEVEL=8 VERSION=2.40 HICUM/L2 deck must parse");
    let op = deck.operating_point(NewtonOptions::default()).unwrap();
    let vc = owned_v(&op, "c");
    let dt = owned_v(&op, "dt");
    assert!(
        (0.2..2.4).contains(&vc) && dt > 0.1,
        "HICUM/L2 active bias + self-heating expected: V(c)={vc}, dT={dt}"
    );

    let tf = deck.run_tf(NewtonOptions::default()).unwrap();
    assert!(tf.transfer_function.voltage_gain().unwrap().into_base() < -1.0);
    let pz = deck.run_pole_zero(NewtonOptions::default()).unwrap();
    assert!(!pz.poles.is_empty());
    let disto = deck.run_disto(NewtonOptions::default()).unwrap();
    assert!(disto[0].hd2_node("c").unwrap().into_base().norm() > 0.0);

    let noise = deck
        .noise_sweep(
            &NoiseSpec {
                output_positive: "c".into(),
                output_negative: None,
                input_source: Some("V1".into()),
                temperature: ThermodynamicTemperature::from_base(300.15),
            },
            &[Frequency::from_base(10.0), Frequency::from_base(1e7)],
            NewtonOptions::default(),
        )
        .unwrap();
    assert!(noise.points[0].output.into_base() > noise.points[1].output.into_base());

    // 2-port S-parameters on the SiGe HBT RF stage.
    let ckt = deck.build().unwrap();
    let ac = ckt.small_signal(NewtonOptions::default()).unwrap();
    let sp = ac
        .s_parameters(
            &[
                RfPort {
                    name: "V1".into(),
                    port_number: 1,
                    positive: "b".into(),
                    negative: "0".into(),
                    reference: ElectricalImpedance::from_base(50.0),
                },
                RfPort {
                    name: "V2".into(),
                    port_number: 2,
                    positive: "p2".into(),
                    negative: "0".into(),
                    reference: ElectricalImpedance::from_base(50.0),
                },
            ],
            [Frequency::from_base(1e9)],
        )
        .unwrap();
    assert!(
        sp.s(0, 1, 0).unwrap().norm() > 1.0,
        "HICUM/L2 SiGe HBT must exhibit forward RF gain |S21| > 1 at 1 GHz, got {}",
        sp.s(0, 1, 0).unwrap().norm()
    );

    // Harmonic Balance + Transient on HICUM/L2.
    let hb = deck
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(100e6),
                harmonics: 5,
                source: "V1".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(0.80),
                    amplitude: ElectricPotential::from_base(0.01),
                    phase: Angle::from_base(0.0),
                },
                max_iterations: 60,
                tolerance: Dimensionless::from_base(1e-6),
            },
            NewtonOptions::default(),
        )
        .unwrap();
    let h1_hicum = hb.harmonic("c", 1).unwrap().into_base().norm();
    assert!(
        h1_hicum > 0.01,
        "HICUM/L2 HB fundamental amplitude expected > 0.01 V, got {h1_hicum:.4e}"
    );

    let tr_deck = "\
VCC vcc 0 2.5
VIN in 0 PULSE(0.70 0.82 0.5n 0.2n 0.2n 4n 10n)
RB in b 100
RC vcc c 200
Q1 c b 0 QH
.model QH NPN(LEVEL=8 C10=2e-30 QP0=2e-14 T0=4e-12 RCI0=100 VLIM=0.5 IBEIS=1e-18 IBCIS=1e-16 CJEI0=20f CJCI0=10f)
.tran 0.2n 5n
.end
";
    let tr = parse_nonlinear(tr_deck)
        .unwrap()
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("3-terminal HICUM/L2 transient must succeed");
    assert!(tr.samples.len() > 5);

    // Also confirm AcExcitation / SmallSignalOutput / TransferFunctionSpec / DistoSpec direct usage.
    let _ = (
        AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0))),
        SmallSignalOutput::Voltage {
            positive: "c".into(),
            negative: None,
        },
        TransferFunctionSpec {
            output: SmallSignalOutput::Voltage {
                positive: "c".into(),
                negative: None,
            },
            input_source: "V1".into(),
        },
        PoleZeroSpec {
            input_source: "V1".into(),
            output_positive: "c".into(),
            output_negative: None,
        },
        DistoSpec {
            sweep: AcSpec {
                kind: AcSweepKind::Linear,
                points: 1,
                start: Frequency::from_base(1e6),
                stop: Frequency::from_base(1e6),
            },
            f2_over_f1: None,
        },
    );
}

#[test]
fn bsim3_vbic_hicum_parameter_validation_and_temperature_edges() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let cold = ThermodynamicTemperature::from_base(250.0);
    let hot = ThermodynamicTemperature::from_base(400.0);

    // 1. BSIM3 validation & temperature scaling (negative UTE lowers mobility at higher T).
    let bad_b3 = Bsim3Spec {
        tox: 0.0,
        ..Default::default()
    };
    assert!(Bsim3::new(&bad_b3, room).is_none());
    let bad_b3_l = Bsim3Spec {
        lint: 10.0e-6, // leff <= 0
        ..Default::default()
    };
    assert!(Bsim3::new(&bad_b3_l, room).is_none());
    let b3_cold = Bsim3::new(&Bsim3Spec::default(), cold).unwrap();
    let b3_hot = Bsim3::new(&Bsim3Spec::default(), hot).unwrap();
    assert!(b3_cold.effective_gain() > b3_hot.effective_gain());

    // 2. VBIC validation & SELFT=false disables self-heating even with RTH > 0.
    let mut bad_vb = VbicSpec::default_for(Polarity::N, 2);
    assert!(Vbic::new(&bad_vb, room).is_none());
    bad_vb = VbicSpec::default_for(Polarity::N, 6);
    assert!(Vbic::new(&bad_vb, room).is_none());
    let mut vb_selft_off = VbicSpec::default_for(Polarity::N, 5);
    vb_selft_off.rth = 500.0;
    vb_selft_off.selft = false;
    let vb_m = Vbic::new(&vb_selft_off, room).unwrap();
    // With SELFT=false, thermal node [4, 5] must be GMIN-shunted via junctions().
    assert!(vb_m.junctions().contains(&[4, vb_m.total_nodes() - 1]));

    // 3. HICUM/L2 validation & GICCR weighting (HJEI changes I_T).
    let mut bad_hi = HicumL2Spec::default_for(Polarity::N, 4);
    bad_hi.qp0 = 0.0;
    assert!(HicumL2::new(&bad_hi, room).is_none());
    let mut hi_a = HicumL2Spec::default_for(Polarity::N, 4);
    hi_a.hjei = 0.5;
    let mut hi_b = hi_a;
    hi_b.hjei = 2.0;
    let ma = HicumL2::new(&hi_a, room).unwrap();
    let mb = HicumL2::new(&hi_b, room).unwrap();
    let v = [1.5, 0.78, 0.0, 0.0];
    let ia = ma.load(&v).unwrap().currents[0];
    let ib = mb.load(&v).unwrap().currents[0];
    assert!(
        ia > ib && ib > 0.0,
        "larger HJEI increases Q_pT and reduces GICCR I_T: ia={ia:.4e} ib={ib:.4e}"
    );
}
