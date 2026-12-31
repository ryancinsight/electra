//! Comprehensive analytical-vs-FD Jacobian, KCL, charge-conservation, Gummel-symmetry,
//! self-heating, 3/4/5-terminal `Q` grammar, and full DC/AC/tran/HB/noise/DISTO/TF/SENS/SP/PZ
//! tests for pure-Rust `Bsim3` (`LEVEL=8`/`49`), `Vbic` (`LEVEL=4`), and `HicumL2` (`LEVEL=8`)
//! (`#273`).

use aequitas::systems::si::quantities::{
    Angle, ElectricPotential, ElectricalImpedance, Frequency, ThermodynamicTemperature, Time,
};
use electra_ac::Complex64;
use electra_circuit::nonlinear::{
    AcExcitation, DistoSpec, HarmonicBalanceSpec, HbExcitation, NewtonOptions, NoiseSpec,
    PoleZeroSpec, RfPort, SensitivityResult, ShootingSpec, SmallSignalOutput, TransferFunctionSpec,
    TransientAccuracy, TwoToneHbSpec,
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
    //    matches the live ngspice-47 default BSIM3v3.3 level-8 operating current (1.93692e-5 A,
    //    with b3temp.c-derived k1/k2 and Vth = 1.60529 V).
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
        ((id_100u - 1.936_92e-5).abs() / 1.936_92e-5) < 1e-3
            && id_100u > id_5u
            && id_5u > id_1u
            && id_1u > 5e-6,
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
    // Live ngspice-47 operating point on this exact deck: V(out) = 1.625385 V.
    assert!(
        (vout - 1.625_385).abs() < 1e-3,
        "expected ngspice-47 active bias V(out)=1.625385 V, got {vout}"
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
    let h1_vbic = hb.harmonic("c", 1).unwrap().into_base().norm();
    assert!(
        h1_vbic > 0.01,
        "VBIC HB fundamental amplitude expected > 0.01 V, got {h1_vbic:.4e}"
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

// ============================================================================
// 4. Physics & Edge-Case Regressions (BSIM3 Charges/k1, VBIC QCO/limit, HICUM
//    Coupled Saturation/Punch-Through/HFC/Area/FLSH, Two-Tone HB & PSS)
// ============================================================================

#[test]
fn bsim3_ward_dutton_40_60_flatband_cgb_and_k1_k2_derivation_regressions() {
    let room = ThermodynamicTemperature::from_base(300.15);

    // 1. Ward-Dutton 40/60 channel charge partition in saturation (XPART = 0.0):
    //    For NMOS in strong inversion saturation (CGSO=CGDO=CGBO=0, AS=AD=0):
    //    Q_d < 0, Q_s < 0, and Q_d / (Q_d + Q_s) == 0.40 (previously had wrong sign +0.075!).
    let mut spec = Bsim3Spec::default_for(Polarity::N);
    spec.width = 10.0e-6;
    spec.length = 10.0e-6;
    spec.xpart = 0.0;
    let m40 = Bsim3::new(&spec, room).unwrap();
    let ch = m40.stored(&[2.5, 2.0, 0.0, 0.0]).unwrap();
    let qd = ch.charges[0];
    let qg = ch.charges[1];
    let qs = ch.charges[2];
    let q_inv = qd + qs;
    assert!(
        qd < 0.0 && qs < 0.0 && qg > 0.0,
        "NMOS saturation must have negative Q_d and Q_s and positive Q_g: Qd={qd:.4e} Qs={qs:.4e} Qg={qg:.4e}"
    );
    let ratio_40 = qd / q_inv;
    assert!(
        (ratio_40 - 0.40).abs() < 0.02,
        "Ward-Dutton XPART=0 must yield Q_d/Q_inv ~ 0.40 in saturation, got {ratio_40:.4}"
    );

    // XPART = 0.6 (> 0.5) follows BSIM3 b3ld.c 0/100 partition (Q_d ~ 0 in saturation).
    spec.xpart = 0.6;
    let m00 = Bsim3::new(&spec, room).unwrap();
    let ch00 = m00.stored(&[2.5, 2.0, 0.0, 0.0]).unwrap();
    let ratio_00 = ch00.charges[0] / (ch00.charges[0] + ch00.charges[2]);
    assert!(
        ratio_00.abs() < 0.03,
        "XPART=0.6 must follow 0/100 partition (Q_d/Q_inv ~ 0), got {ratio_00:.4}"
    );

    // 2. Substrate depletion charge Q_sub0 flatband slope: C_gb = dQ_g/dV_g must stay <= Cox*W*L
    //    (previously divided by k1, giving 1.89x or 10x Cox*W*L!).
    let cox_wl = (3.453_133e-11 / spec.tox) * spec.width * spec.length;
    for k1_val in [0.53, 0.1] {
        let mut s_fb = Bsim3Spec::default_for(Polarity::N);
        s_fb.width = 10.0e-6;
        s_fb.length = 10.0e-6;
        s_fb.k1 = Some(k1_val);
        s_fb.vth0 = Some(0.7);
        let m_fb = Bsim3::new(&s_fb, room).unwrap();
        // Sweep Vgs from accumulation (-2.0 V) through flatband/depletion to subthreshold (0.4 V).
        for i in 0..=24 {
            let vg = -2.0 + 0.1 * (i as f64);
            let st = m_fb.stored(&[0.0, vg, 0.0, 0.0]).unwrap();
            let cgg = st.capacitance[4 + 1]; // dQ_g / dV_g
            assert!(
                cgg > 0.0 && cgg <= 1.05 * cox_wl,
                "k1={k1_val} Vg={vg:.2}: unphysical C_gg={cgg:.4e} exceeds Cox*W*L={cox_wl:.4e}"
            );
        }
    }

    // 3. Explicit VFB without VTH0/NCH/K1 must affect threshold voltage (not be silently ignored).
    let mut s_vfb_a = Bsim3Spec::default_for(Polarity::N);
    s_vfb_a.vfb = -0.6;
    let mut s_vfb_b = Bsim3Spec::default_for(Polarity::N);
    s_vfb_b.vfb = -1.2;
    let id_a = Bsim3::new(&s_vfb_a, room)
        .unwrap()
        .load(&[1.5, 1.5, 0.0, 0.0])
        .unwrap()
        .currents[0];
    let id_b = Bsim3::new(&s_vfb_b, room)
        .unwrap()
        .load(&[1.5, 1.5, 0.0, 0.0])
        .unwrap()
        .currents[0];
    assert!(
        id_b > id_a * 1.5,
        "more negative VFB must lower Vth and raise I_D: id(VFB=-0.6)={id_a:.4e}, id(VFB=-1.2)={id_b:.4e}"
    );

    // 4. Exact b3temp.c k1/k2 derivation from NCH/NSUB/VBX/VBM matches two-region dVth(Vbm).
    let mut s_k = Bsim3Spec::default_for(Polarity::N);
    s_k.nch = 2.0e17;
    s_k.nch_given = true;
    s_k.nsub = 5.0e16;
    s_k.nsub_given = true;
    s_k.vbx = Some(-0.5);
    s_k.vbm = -3.0;
    s_k.vth0 = Some(0.7);
    let m_k = Bsim3::new(&s_k, room).unwrap();
    verify_plugin_jacobians_and_conservation(
        "BSIM3(derived k1/k2)",
        &m_k,
        &[1.5, 1.8, 0.0, -1.5],
        1e-6,
        5e-5,
    );
}

#[test]
fn vbic_qco_node_placement_and_non_gnd_limit_regressions() {
    let room = ThermodynamicTemperature::from_base(300.15);

    // 1. QCO epilayer charge q_co_bx(v_bi - v_cx) must stamp on (bi, cx), NOT (bx, cx)!
    let mut spec = VbicSpec::default_for(Polarity::N, 4);
    spec.rci = 50.0;
    spec.rbi = 40.0;
    spec.gamm = 1e-9;
    spec.qco = 5e-14;
    // Disable all other capacitances to isolate QCO cleanly.
    spec.cje = 0.0;
    spec.cjc = 0.0;
    spec.cjep = 0.0;
    spec.cjcp = 0.0;
    spec.tf = 0.0;
    spec.tr = 0.0;
    let m = Vbic::new(&spec, room).unwrap();
    // 4 external [0=C(cx), 1=B(bx), 2=E(ei), 3=S(si)] + internal [4=ci, 5=bi] -> total=6.
    assert_eq!(m.total_nodes(), 6);
    assert!(!m.uses_ground_reference());
    // Nodes: [0=c/cx, 1=b/bx, 2=e/ei, 3=s/si, 4=ci, 5=bi] (relative to node 5 = bi).
    let volts = [-0.5, 0.1, -0.7, -0.5, -0.4, 0.0];
    let st = m.stored(&volts).unwrap();
    // Node 1 is bx: with no C_bex/C_ov/C_j, Q[bx] and its entire row in capacitance must be 0!
    assert!(
        st.charges[1].abs() < 1e-24,
        "Q_co_bx must NOT place charge on bx (node 1), got Q[bx]={:.4e}",
        st.charges[1]
    );
    for c in 0..6 {
        assert!(
            st.capacitance[6 + c].abs() < 1e-24,
            "dQ[bx]/dV[{c}] must be 0, got {:.4e}",
            st.capacitance[6 + c]
        );
    }
    // And full FD check confirms analytical capacitance matches nodal charges.
    verify_plugin_jacobians_and_conservation("VBIC(QCO isolated)", &m, &volts, 1e-6, 1e-4);

    // 2. Vbic::limit must preserve `out[total - 1] == 0.0` even when idx_bi == total - 1
    //    or idx_ci == total - 1 on a 4-terminal isothermal device!
    let old = [0.0; 6];
    let new = [2.0, 2.0, 0.0, 0.0, 1.5, 0.0];
    let mut out = [0.0; 6];
    m.limit(&new, &old, &mut out);
    assert_eq!(
        out[5], 0.0,
        "non-ground-referenced Vbic::limit must preserve out[total - 1] == 0.0, got {out:?}"
    );
    // Also test idx_ci == total - 1 (rci > 0, rbi = 0, rbp = 0).
    let mut spec_ci = VbicSpec::default_for(Polarity::N, 4);
    spec_ci.rci = 50.0;
    let m_ci = Vbic::new(&spec_ci, room).unwrap();
    assert_eq!(m_ci.total_nodes(), 5);
    let mut out_ci = [0.0; 5];
    m_ci.limit(&[2.0, 3.0, 0.0, 0.0, 0.0], &[0.0; 5], &mut out_ci);
    assert_eq!(
        out_ci[4], 0.0,
        "non-ground-referenced Vbic::limit (idx_ci=last) must preserve out[4] == 0.0, got {out_ci:?}"
    );
}

#[test]
fn hicum_l2_coupled_saturation_punchthrough_hfc_area_and_flsh_regressions() {
    let room = ThermodynamicTemperature::from_base(300.15);

    // 1. Heavy saturation (V_be = 0.85 V, V_bc = 0.80 V, TR = 1e-9) coupled GICCR self-consistency
    //    and exact analytical-vs-FD Jacobian!
    let mut spec = HicumL2Spec::default_for(Polarity::N, 4);
    spec.c10 = 2.0e-30;
    spec.qp0 = 2.0e-14;
    spec.t0 = 5.0e-12;
    spec.thcs = 15.0e-12;
    spec.tr = 1.0e-9;
    spec.rci0 = 120.0;
    spec.hfc = 1.4;
    let m_sat = HicumL2::new(&spec, room).unwrap();
    // V_c = 0.05, V_b = 0.85, V_e = 0.0, V_s = 0.0 -> V_be = 0.85, V_bc = 0.80 (heavy saturation!)
    verify_plugin_jacobians_and_conservation(
        "HicumL2(heavy saturation TR=1n)",
        &m_sat,
        &[0.05, 0.85, 0.0, 0.0],
        1e-6,
        1e-4,
    );

    // 2. Punch-through depletion with small zci=0.1, vptci=1.0 at forward bias V_bc=+2.0 V
    //    (previously produced NaN!) and zci=0.0 (previously divided by zero!).
    let mut spec_pt = HicumL2Spec::default_for(Polarity::N, 4);
    spec_pt.zci = 0.1;
    spec_pt.vdci = 0.7;
    spec_pt.vptci = 1.0;
    spec_pt.cjci0 = 20.0e-15;
    let m_pt = HicumL2::new(&spec_pt, room).unwrap();
    verify_plugin_jacobians_and_conservation(
        "HicumL2(zci=0.1, vptci=1.0, Vbc=+2V)",
        &m_pt,
        &[-1.0, 1.0, 0.0, 0.0],
        1e-6,
        1e-4,
    );
    let mut spec_z0 = HicumL2Spec::default_for(Polarity::N, 4);
    spec_z0.zci = 0.0;
    spec_z0.cjci0 = 20.0e-15;
    let m_z0 = HicumL2::new(&spec_z0, room).unwrap();
    verify_plugin_jacobians_and_conservation(
        "HicumL2(zci=0.0 flat cap)",
        &m_z0,
        &[1.0, 0.75, 0.0, 0.0],
        1e-6,
        1e-4,
    );

    // 3. HFC weights high-current collector storage charge qf_hc (changing HFC changes Kirk I_T).
    let mut s_hfc1 = spec;
    s_hfc1.hfc = 0.2;
    let mut s_hfc2 = spec;
    s_hfc2.hfc = 2.5;
    let i_hfc1 = HicumL2::new(&s_hfc1, room)
        .unwrap()
        .load(&[0.8, 0.92, 0.0, 0.0])
        .unwrap()
        .currents[0];
    let i_hfc2 = HicumL2::new(&s_hfc2, room)
        .unwrap()
        .load(&[0.8, 0.92, 0.0, 0.0])
        .unwrap()
        .currents[0];
    assert!(
        i_hfc1 > i_hfc2 * 1.05,
        "larger HFC must increase Q_pT in Kirk regime and reduce I_T: hfc=0.2 -> {i_hfc1:.4e}, hfc=2.5 -> {i_hfc2:.4e}"
    );

    // 4. Exact area scaling including weak avalanche (I(scale=2) == 2 * I(scale=1)).
    let mut s_a1 = HicumL2Spec::default_for(Polarity::N, 4);
    s_a1.scale = 1.0;
    s_a1.favl = 8.0;
    s_a1.qavl = 5.0e-14;
    s_a1.cjci0 = 10.0e-15;
    let mut s_a2 = s_a1;
    s_a2.scale = 2.0;
    let l1 = HicumL2::new(&s_a1, room)
        .unwrap()
        .load(&[3.0, 0.78, 0.0, 0.0])
        .unwrap();
    let l2 = HicumL2::new(&s_a2, room)
        .unwrap()
        .load(&[3.0, 0.78, 0.0, 0.0])
        .unwrap();
    for k in 0..4 {
        assert!(
            (l2.currents[k] - 2.0 * l1.currents[k]).abs()
                <= 1e-12 * l2.currents[k].abs().max(1e-15),
            "HICUM/L2 avalanche area scaling broken on terminal {k}: I(2)={:.6e} vs 2*I(1)={:.6e}",
            l2.currents[k],
            2.0 * l1.currents[k]
        );
    }

    // 5. HicumL2::limit preserves `out[total - 1] == 0.0` when idx_bi == total - 1.
    let mut s_rbi = HicumL2Spec::default_for(Polarity::N, 4);
    s_rbi.rbi0 = 40.0;
    let m_rbi = HicumL2::new(&s_rbi, room).unwrap();
    assert_eq!(m_rbi.total_nodes(), 5);
    assert!(!m_rbi.uses_ground_reference());
    let mut out_hi = [0.0; 5];
    m_rbi.limit(&[2.0, 3.0, 0.0, 0.0, 0.0], &[0.0; 5], &mut out_hi);
    assert_eq!(
        out_hi[4], 0.0,
        "non-ground-referenced HicumL2::limit must preserve out[4] == 0.0, got {out_hi:?}"
    );

    // 6. Netlist FLSH=0 disables HICUM/L2 self-heating even with RTH=400, and invalid
    //    CAPMOD/QBM/FLSH values are cleanly rejected.
    let flsh0_deck = "\
VCC vcc 0 2.5
VIN in 0 0.80
RB in b 100
RC vcc c 200
Q1 c b 0 0 dt QH
.model QH NPN(LEVEL=8 FLSH=0 RTH=400 CTH=1n C10=2e-30 QP0=2e-14 IBEIS=1e-18 IBCIS=1e-16)
.end
";
    let op_flsh0 = parse_nonlinear(flsh0_deck)
        .unwrap()
        .operating_point(NewtonOptions::default())
        .unwrap();
    assert!(
        owned_v(&op_flsh0, "dt").abs() < 1e-12,
        "FLSH=0 must disable self-heating so floating dt settles at 0 K, got {}",
        owned_v(&op_flsh0, "dt")
    );
    for bad_card in [
        "M1 d g 0 0 M\n.model M NMOS(LEVEL=8 CAPMOD=-1)\n.end\n",
        "Q1 c b 0 Q\n.model Q NPN(LEVEL=4 QBM=-1)\n.end\n",
        "Q1 c b 0 Q\n.model Q NPN(LEVEL=4 QBM=2)\n.end\n",
        "Q1 c b 0 Q\n.model Q NPN(LEVEL=8 FLSH=3)\n.end\n",
    ] {
        assert!(
            parse_nonlinear(bad_card).is_err(),
            "invalid card must be rejected: {bad_card}"
        );
    }
}

#[test]
fn bsim3_vbic_hicum_two_tone_hb_and_shooting_pss() {
    // 1. Two-tone HB intermodulation (IM3) on BSIM3v3.3 common-source amplifier.
    let bsim3_deck = "\
.model NCH NMOS(LEVEL=8 VERSION=3.3.0 TOX=9e-9 VTH0=0.45 U0=500 RDSW=150 CGSO=2e-10 CGDO=2e-10)
Vdd vdd 0 1.8
Vin in 0 0.9
Rg in g 1k
Rd vdd out 2k
M1 out g 0 0 NCH W=10u L=0.5u
.end
";
    let tt_b3 = parse_nonlinear(bsim3_deck)
        .unwrap()
        .two_tone_harmonic_balance(
            &TwoToneHbSpec {
                f1: Frequency::from_base(10e6),
                f2: Frequency::from_base(11e6),
                max_order: 3,
                source: "Vin".into(),
                dc: ElectricPotential::from_base(0.9),
                amp1: ElectricPotential::from_base(0.02),
                amp2: ElectricPotential::from_base(0.02),
                max_iterations: 60,
                tolerance: Dimensionless::from_base(1e-6),
            },
            NewtonOptions::default(),
        )
        .expect("two-tone HB on BSIM3v3.3 must converge");
    assert!(tt_b3.tone("out", 2, -1).unwrap().into_base().norm() > 0.0);

    // 2. Shooting-Newton PSS on VBIC common-emitter periodic amplifier.
    let vbic_pss_deck = "\
VCC vcc 0 5
VIN in 0 SIN(0.71 0.015 10e6)
RB in b 1k
RC vcc c 500
C1 c 0 5p
Q1 c b 0 QVB
.model QVB NPN(LEVEL=4 IS=1e-15 IBEI=1e-17 IBCI=1e-16 VEF=40 CJE=50f CJC=30f TF=15p)
.end
";
    let pss_vbic = parse_nonlinear(vbic_pss_deck)
        .unwrap()
        .shooting_pss(
            &ShootingSpec {
                period: Time::from_base(1.0 / 10e6),
                samples_per_period: 32,
                pre_cycles: 1,
                max_iterations: 20,
                tolerance: Dimensionless::from_base(1e-5),
            },
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .expect("Shooting-Newton PSS on VBIC must converge");
    assert!(pss_vbic.is_stable && pss_vbic.periodicity_error_volts.into_base() < 1e-3);

    // 3. Two-tone HB intermodulation on HICUM/L2 SiGe HBT stage.
    let hicum_deck = "\
VCC vcc 0 2.5
VIN in 0 0.80
RB in b 100
RC vcc c 200
Q1 c b 0 QH
.model QH NPN(LEVEL=8 C10=2e-30 QP0=2e-14 T0=4e-12 THCS=10e-12 RCI0=100 VLIM=0.5 IBEIS=1e-18 IBCIS=1e-16 CJEI0=20f CJCI0=10f)
.end
";
    let tt_hi = parse_nonlinear(hicum_deck)
        .unwrap()
        .two_tone_harmonic_balance(
            &TwoToneHbSpec {
                f1: Frequency::from_base(100e6),
                f2: Frequency::from_base(105e6),
                max_order: 3,
                source: "VIN".into(),
                dc: ElectricPotential::from_base(0.80),
                amp1: ElectricPotential::from_base(0.005),
                amp2: ElectricPotential::from_base(0.005),
                max_iterations: 60,
                tolerance: Dimensionless::from_base(1e-6),
            },
            NewtonOptions::default(),
        )
        .expect("two-tone HB on HICUM/L2 must converge");
    assert!(tt_hi.tone("c", 2, -1).unwrap().into_base().norm() > 0.0);
}

#[test]
fn hicum_l2_forward_depletion_ajei_ajep_temp_scaling_and_self_heating_jacobian() {
    let t_27 = ThermodynamicTemperature::from_base(300.15);
    let t_150 = ThermodynamicTemperature::from_base(423.15);
    let t_250 = ThermodynamicTemperature::from_base(523.15);

    let base_cap_spec = || {
        let mut s = HicumL2Spec::default_for(Polarity::N, 4);
        s.c10 = 1.0e-40;
        s.t0 = 0.0;
        s.thcs = 0.0;
        s.tr = 0.0;
        s.ibeis = 0.0;
        s.ireis = 0.0;
        s.ibeps = 0.0;
        s.ireps = 0.0;
        s.ibcis = 0.0;
        s.ibcxs = 0.0;
        s.iscs = 0.0;
        s.itsf = 0.0;
        s.cjei0 = 0.0;
        s.cjep0 = 0.0;
        s.cjci0 = 0.0;
        s.cjcx0 = 0.0;
        s.cjs0 = 0.0;
        s.vgb = 1.17;
        s
    };

    // 1. Internal B-E depletion capacitance C_jei at V_b = V_c = +1.5 V, V_e = 0 V:
    //    ngspice-47 live values: 250.00 fF at 27 C, 226.22 fF at 150 C (negative dC_max/dT).
    let mut s_jei = base_cap_spec();
    s_jei.cjei0 = 100.0e-15;
    s_jei.vdei = 0.9;
    s_jei.zei = 0.5;
    s_jei.ajei = 2.5;
    let c_jei_27 = HicumL2::new(&s_jei, t_27)
        .unwrap()
        .stored(&[1.5, 1.5, 0.0, 0.0])
        .unwrap()
        .capacitance[5]; // dQ[b]/dV[b] on 4-node [c, b, e, s]
    let c_jei_150 = HicumL2::new(&s_jei, t_150)
        .unwrap()
        .stored(&[1.5, 1.5, 0.0, 0.0])
        .unwrap()
        .capacitance[5];
    assert!(
        c_jei_150 < c_jei_27,
        "AJEI(T) scaling must give negative dC_max/dT: C(27C)={:.3}fF, C(150C)={:.3}fF",
        c_jei_27 * 1e15,
        c_jei_150 * 1e15
    );
    let ngspice_cjei_150 = 226.2165e-15;
    let rel_jei = (c_jei_150 - ngspice_cjei_150).abs() / ngspice_cjei_150;
    assert!(
        rel_jei < 0.015,
        "HICUM C_jei(150C, Vb=1.5V)={:.4} fF vs ngspice-47 {:.4} fF (rel={:.2}%)",
        c_jei_150 * 1e15,
        ngspice_cjei_150 * 1e15,
        rel_jei * 100.0
    );

    // 2. Perimeter B-E depletion capacitance C_jep at 150 C, V_b = +1.5 V:
    //    ngspice-47 live value: 135.73 fF (150.00 fF at 27 C).
    let mut s_jep = base_cap_spec();
    s_jep.cjep0 = 50.0e-15;
    s_jep.vdep = 0.9;
    s_jep.zep = 0.5;
    s_jep.ajep = 3.0;
    let c_jep_150 = HicumL2::new(&s_jep, t_150)
        .unwrap()
        .stored(&[1.5, 1.5, 0.0, 0.0])
        .unwrap()
        .capacitance[5];
    let ngspice_cjep_150 = 135.7299e-15;
    let rel_jep = (c_jep_150 - ngspice_cjep_150).abs() / ngspice_cjep_150;
    assert!(
        rel_jep < 0.015,
        "HICUM C_jep(150C, Vb=1.5V)={:.4} fF vs ngspice-47 {:.4} fF (rel={:.2}%)",
        c_jep_150 * 1e15,
        ngspice_cjep_150 * 1e15,
        rel_jep * 100.0
    );

    // 3. Internal B-C depletion capacitance keeps ajc = 2.4 fixed (increases with T):
    //    ngspice-47 live values: 96.00 fF at 27 C, 114.06 fF at 150 C.
    let mut s_jci = base_cap_spec();
    s_jci.cjci0 = 40.0e-15;
    s_jci.vdci = 0.7;
    s_jci.zci = 0.4;
    let c_jci_27 = HicumL2::new(&s_jci, t_27)
        .unwrap()
        .stored(&[0.0, 1.5, 0.0, 0.0])
        .unwrap()
        .capacitance[5];
    let c_jci_150 = HicumL2::new(&s_jci, t_150)
        .unwrap()
        .stored(&[0.0, 1.5, 0.0, 0.0])
        .unwrap()
        .capacitance[5];
    assert!(c_jci_150 > c_jci_27);
    let ngspice_cjci_150 = 114.0578e-15;
    let rel_jci = (c_jci_150 - ngspice_cjci_150).abs() / ngspice_cjci_150;
    assert!(
        rel_jci < 0.015,
        "HICUM C_jci(150C, Vbc=1.5V)={:.4} fF vs ngspice-47 {:.4} fF (rel={:.2}%)",
        c_jci_150 * 1e15,
        ngspice_cjci_150 * 1e15,
        rel_jci * 100.0
    );

    // 4. Electro-thermal self-heating (5-terminal [C, B, E, S, T], RTH > 0):
    //    dQ/dT through ajei_t / ajep_t Dual6 must match finite differences to < 1e-4.
    let mut s_sh = HicumL2Spec::default_for(Polarity::N, 5);
    s_sh.cjei0 = 100.0e-15;
    s_sh.cjep0 = 50.0e-15;
    s_sh.cjci0 = 40.0e-15;
    s_sh.ajei = 2.5;
    s_sh.ajep = 3.0;
    s_sh.rth = 300.0;
    s_sh.cth = 1.0e-9;
    s_sh.flsh = 1;
    let m_sh = HicumL2::new(&s_sh, t_27).unwrap();
    // 5 external [c, b, e, s, dt] + gnd = 6 nodes; test at forward bias with dT = 80 K.
    verify_plugin_jacobians_and_conservation(
        "HicumL2(self-heating ajei_t/ajep_t forward)",
        &m_sh,
        &[1.8, 1.35, 0.0, 0.0, 80.0, 0.0],
        1e-6,
        1e-4,
    );

    // 5. High-AJEI forward transition (1 - AJEI^(-1/z) > 0.95) matches live ngspice-47 without
    //    distortion from an overly aggressive 0.95 vf_fac clamp:
    //      ZEI=0.5, AJEI=6.0, 27 C, Vb=0.86 V -> 472.70 fF (was +7.34% off with 0.95 clamp)
    //      ZEI=0.5, AJEI=10.0, 27 C, Vb=0.88 V -> 689.77 fF (was +26.56% off with 0.95 clamp)
    for (ajei, vb, ngspice_ff) in [(6.0, 0.86, 472.6960), (10.0, 0.88, 689.7683)] {
        let mut s_hi = base_cap_spec();
        s_hi.cjei0 = 100.0e-15;
        s_hi.vdei = 0.9;
        s_hi.zei = 0.5;
        s_hi.ajei = ajei;
        let c_hi = HicumL2::new(&s_hi, t_27)
            .unwrap()
            .stored(&[vb, vb, 0.0, 0.0])
            .unwrap()
            .capacitance[5]
            * 1e15;
        let rel = (c_hi - ngspice_ff).abs() / ngspice_ff;
        assert!(
            rel < 0.005,
            "HICUM C_jei(AJEI={ajei}, Vb={vb})={c_hi:.3} fF vs ngspice-47 {ngspice_ff:.3} fF (rel={:.2}%)",
            rel * 100.0
        );
    }

    // 6. Smooth C^∞ self-heating dQ/dT across ajei_t = 20^z (formerly a hard 0.95 clamp corner).
    let mut s_sh5 = s_sh;
    s_sh5.ajei = 5.0;
    let m_sh5 = HicumL2::new(&s_sh5, t_27).unwrap();
    verify_plugin_jacobians_and_conservation(
        "HicumL2(self-heating ajei=5.0 across 20^z)",
        &m_sh5,
        &[0.86, 0.86, 0.0, 0.0, 58.0, 0.0],
        1e-6,
        1e-4,
    );

    // 7. Extreme edge case: small zei=0.01 and low ajei=1.2 at 250 C (ajei_t < 1.0) stays finite
    //    with exact analytical Jacobian.
    let mut s_edge = base_cap_spec();
    s_edge.cjei0 = 100.0e-15;
    s_edge.vdei = 0.9;
    s_edge.zei = 0.01;
    s_edge.ajei = 1.2;
    let m_edge = HicumL2::new(&s_edge, t_250).unwrap();
    verify_plugin_jacobians_and_conservation(
        "HicumL2(zei=0.01, ajei=1.2 at 250C)",
        &m_edge,
        &[1.5, 1.5, 0.0, 0.0],
        1e-6,
        1e-4,
    );
}

#[test]
fn hicum_l2_zetabet_flcomp_policy_matches_ngspice47() {
    let t_150 = ThermodynamicTemperature::from_base(423.15);
    let rt = 423.15_f64 / 300.15_f64;
    let expected_ratio = rt.powf(6.0 - 3.5); // ngspice-47 live ratio = 2.3599

    let make_diode_spec = |zetabet: f64| {
        let mut s = HicumL2Spec::default_for(Polarity::N, 4);
        s.c10 = 1.0e-45;
        s.ibeis = 0.0;
        s.ireis = 0.0;
        s.ibeps = 0.0;
        s.ireps = 0.0;
        s.ibcis = 0.0;
        s.ibcxs = 0.0;
        s.iscs = 0.0;
        s.itsf = 0.0;
        s.zetabet = zetabet;
        s
    };

    // Helper: measure diode current ratio I(ZETABET=6.0) / I(ZETABET=3.5) at T=150 C.
    let diode_ratio = |flcomp: f64, configure: fn(&mut HicumL2Spec), v: [f64; 4], term: usize| {
        let mut s35 = make_diode_spec(3.5);
        configure(&mut s35);
        let mut s60 = make_diode_spec(6.0);
        configure(&mut s60);
        let i35 = HicumL2::new(&s35, t_150)
            .unwrap()
            .with_flcomp(flcomp)
            .unwrap()
            .load(&v)
            .unwrap()
            .currents[term]
            .abs();
        let i60 = HicumL2::new(&s60, t_150)
            .unwrap()
            .with_flcomp(flcomp)
            .unwrap()
            .load(&v)
            .unwrap()
            .currents[term]
            .abs();
        i60 / i35
    };

    type DiodeCase = (&'static str, fn(&mut HicumL2Spec), [f64; 4], usize, bool);
    let cases: [DiodeCase; 7] = [
        ("IBEIS", |s| s.ibeis = 1e-18, [0.5, 0.5, 0.0, 0.0], 1, true),
        ("IREIS", |s| s.ireis = 1e-15, [0.5, 0.5, 0.0, 0.0], 1, false),
        ("IBEPS", |s| s.ibeps = 1e-18, [0.5, 0.5, 0.0, 0.0], 1, true),
        ("IREPS", |s| s.ireps = 1e-15, [0.5, 0.5, 0.0, 0.0], 1, false),
        ("IBCIS", |s| s.ibcis = 1e-16, [0.0, 0.5, 0.0, 0.0], 1, false),
        ("IBCXS", |s| s.ibcxs = 1e-16, [0.0, 0.5, 0.0, 0.0], 1, false),
        ("ISCS", |s| s.iscs = 1e-16, [0.0, 0.0, 0.0, 0.5], 3, false),
    ];

    // Under FLCOMP = 0.0 (ngspice default) and FLCOMP = 2.2, ALL diodes ignore ZETABET.
    for flcomp in [0.0, 2.2] {
        for &(name, cfg, v, term, _) in &cases {
            let r = diode_ratio(flcomp, cfg, v, term);
            assert!(
                (r - 1.0).abs() < 1e-12,
                "FLCOMP={flcomp} {name} must ignore ZETABET, got ratio {r}"
            );
        }
    }

    // Under FLCOMP = 2.3 and FLCOMP = 2.4, ONLY IBEIS and IBEPS scale with ZETABET.
    for flcomp in [2.3, 2.4] {
        for &(name, cfg, v, term, uses_zetabet) in &cases {
            let r = diode_ratio(flcomp, cfg, v, term);
            let want = if uses_zetabet { expected_ratio } else { 1.0 };
            assert!(
                (r - want).abs() / want < 1e-12,
                "FLCOMP={flcomp} {name}: got ratio {r:.6}, expected {want:.6}"
            );
        }
    }

    // Invalid negative / non-finite FLCOMP is rejected cleanly.
    let s0 = make_diode_spec(3.5);
    assert!(
        HicumL2::new(&s0, t_150)
            .unwrap()
            .with_flcomp(-0.1)
            .is_none()
    );
    assert!(
        HicumL2::new(&s0, t_150)
            .unwrap()
            .with_flcomp(f64::NAN)
            .is_none()
    );

    // SPICE netlist parses FLCOMP=2.4 and scales IBEIS with ZETABET, while rejecting FLCOMP=-1.
    let run_ib = |flcomp: f64, zetabet: f64| -> f64 {
        let deck = format!(
            "\
.TEMP 150
VC c 0 0.5
VB b 0 0.5
Q1 c b 0 0 QH
.model QH NPN(LEVEL=8 FLCOMP={flcomp} ZETABET={zetabet} C10=1e-45 QP0=2e-14 IBEIS=1e-18 IBCIS=0)
.end
"
        );
        let op = parse_nonlinear(&deck)
            .unwrap()
            .operating_point(NewtonOptions::default())
            .unwrap();
        op.amperes
            .iter()
            .find(|(k, _)| k.eq_ignore_ascii_case("VB"))
            .unwrap()
            .1
            .into_base()
            .abs()
    };
    let ratio_0 = run_ib(0.0, 6.0) / run_ib(0.0, 3.5);
    let ratio_24 = run_ib(2.4, 6.0) / run_ib(2.4, 3.5);
    assert!((ratio_0 - 1.0).abs() < 1e-9, "FLCOMP=0 ratio={ratio_0}");
    assert!(
        (ratio_24 - expected_ratio).abs() / expected_ratio < 1e-6,
        "FLCOMP=2.4 netlist ratio={ratio_24} vs {expected_ratio}"
    );
    assert!(
        parse_nonlinear("Q1 c b 0 Q\n.model Q NPN(LEVEL=8 FLCOMP=-1)\n.end\n").is_err(),
        "negative FLCOMP must be rejected"
    );
}

#[test]
fn bsim3_capmod3_flatband_cv_at_150c_includes_kt1_term() {
    let t_27 = ThermodynamicTemperature::from_base(300.15);
    let t_150 = ThermodynamicTemperature::from_base(423.15);

    let make_spec = |kt1: f64, kt1l: f64| {
        let mut s = Bsim3Spec::default_for(Polarity::N);
        s.capmod = 3;
        s.tox = 9.0e-9;
        s.vth0 = Some(0.45);
        s.nch = 1.7e17;
        s.nch_given = true;
        s.kt1 = kt1;
        s.kt1l = kt1l;
        s.width = 10.0e-6;
        s.length = 1.0e-6;
        s.cgso = 0.0;
        s.cgdo = 0.0;
        s.cgbo = 0.0;
        s.cf = 0.0;
        s.cj = 0.0;
        s.cjsw = 0.0;
        s
    };

    // Nodes: [0=D, 1=G, 2=S, 3=B]; C_gg = dQ[G]/dV[G] = capacitance[1*4 + 1] = capacitance[5].
    let cgg = |spec: &Bsim3Spec, temp: ThermodynamicTemperature, vg: f64| -> f64 {
        Bsim3::new(spec, temp)
            .unwrap()
            .stored(&[0.0, vg, 0.0, 0.0])
            .unwrap()
            .capacitance[5]
    };

    // Live ngspice-47 references (CAPMOD=3, Vg=-1.2 V, W=10u, L=1u, TOX=9n, VTH0=0.45, NCH=1.7e17):
    //   T=27 C:                   28.964 fF
    //   T=150 C, KT1=-0.11 (def): 27.983 fF  (was +3.60% off without kt1_term)
    //   T=150 C, KT1=-0.50:       24.850 fF  (was +15.39% off without kt1_term)
    let s_def = make_spec(-0.11, 0.0);
    let c27 = cgg(&s_def, t_27, -1.2);
    let c150_def = cgg(&s_def, t_150, -1.2);
    let s_strong = make_spec(-0.50, 0.0);
    let c150_strong = cgg(&s_strong, t_150, -1.2);

    assert!(
        (c27 - 28.964e-15).abs() / 28.964e-15 < 0.01,
        "BSIM3 CAPMOD=3 Cgg(27C)={:.3} fF vs ngspice-47 28.964 fF",
        c27 * 1e15
    );
    assert!(
        (c150_def - 27.983e-15).abs() / 27.983e-15 < 0.01,
        "BSIM3 CAPMOD=3 Cgg(150C, KT1=-0.11)={:.3} fF vs ngspice-47 27.983 fF",
        c150_def * 1e15
    );
    assert!(
        (c150_strong - 24.850e-15).abs() / 24.850e-15 < 0.01,
        "BSIM3 CAPMOD=3 Cgg(150C, KT1=-0.50)={:.3} fF vs ngspice-47 24.850 fF",
        c150_strong * 1e15
    );

    // KT1L length-dependent term also shifts vfb_zb at 150 C.
    let s_kt1l = make_spec(-0.11, -0.39e-6); // kt1 + kt1l / 1e-6 = -0.50
    let c150_kt1l = cgg(&s_kt1l, t_150, -1.2);
    assert!(
        (c150_kt1l - c150_strong).abs() / c150_strong < 1e-12,
        "KT1L/Leff must enter vth_zb identically to KT1: {c150_kt1l:.6e} vs {c150_strong:.6e}"
    );

    // Exact analytical-vs-FD Jacobian check at 150 C in accumulation (small nonzero Vds away from
    // the Vds = 0 drain/source swap boundary).
    let m150 = Bsim3::new(&s_strong, t_150).unwrap();
    verify_plugin_jacobians_and_conservation(
        "Bsim3(CAPMOD=3, 150C, KT1=-0.50, accumulation)",
        &m150,
        &[0.05, -1.2, 0.0, 0.0],
        1e-6,
        1e-4,
    );

    // PMOS CAPMOD=3 and CAPMOD=2 at 150 C (live ngspice-47 references, Vg=+1.2 V accumulation,
    // VTH0=-0.45): confirms internal-polarity sign of kt1_term in vth_zb for PMOS as well as NMOS.
    let make_pmos = |capmod: u8, kt1: f64, kt1l: f64| {
        let mut s = make_spec(kt1, kt1l);
        s.polarity = Polarity::P;
        s.capmod = capmod;
        s.vth0 = Some(-0.45);
        s
    };
    for (label, spec, temp, vg, ng_ff) in [
        (
            "PMOS CAPMOD=3 27C KT1=-0.11",
            make_pmos(3, -0.11, 0.0),
            t_27,
            1.2,
            28.9645,
        ),
        (
            "PMOS CAPMOD=3 150C KT1=-0.11",
            make_pmos(3, -0.11, 0.0),
            t_150,
            1.2,
            27.9832,
        ),
        (
            "PMOS CAPMOD=3 150C KT1=-0.50",
            make_pmos(3, -0.50, 0.0),
            t_150,
            1.2,
            24.8498,
        ),
        (
            "PMOS CAPMOD=3 150C KT1L=-0.39u",
            make_pmos(3, -0.11, -0.39e-6),
            t_150,
            1.2,
            24.8498,
        ),
        (
            "PMOS CAPMOD=3 150C KT1=+0.50",
            make_pmos(3, 0.50, 0.0),
            t_150,
            1.2,
            33.1502,
        ),
        (
            "PMOS CAPMOD=2 150C KT1=-0.50",
            make_pmos(2, -0.50, 0.0),
            t_150,
            1.2,
            27.8941,
        ),
    ] {
        let got_ff = cgg(&spec, temp, vg) * 1e15;
        let rel = (got_ff - ng_ff).abs() / ng_ff;
        assert!(
            rel < 0.01,
            "{label}: got {got_ff:.4} fF vs ngspice-47 {ng_ff:.4} fF (rel={:.2}%)",
            rel * 100.0
        );
    }
    let mp150 = Bsim3::new(&make_pmos(3, -0.50, 0.0), t_150).unwrap();
    verify_plugin_jacobians_and_conservation(
        "Bsim3(PMOS CAPMOD=3, 150C, KT1=-0.50, accumulation)",
        &mp150,
        &[-0.05, 1.2, 0.0, 0.0],
        1e-6,
        1e-4,
    );
}
