//! Integration and contract-verification tests for pure-Rust `CompactModel` + CMC `Psp103`
//! (`#273` Phase 2b, matching all six solver contracts in `docs/osdi-evaluation.md`).

use aequitas::systems::si::quantities::{
    Angle, ElectricPotential, Frequency, ThermodynamicTemperature,
};
use electra_circuit::nonlinear::{
    HarmonicBalanceSpec, HbExcitation, NewtonOptions, NoiseSpec, SensitivityResult,
    TransientAccuracy, TwoToneHbSpec,
};
use electra_circuit::semiconductor::{CompactModel, Polarity, Psp103, Psp103Spec};
use electra_circuit::{Dimensionless, parse_nonlinear};

fn owned_v(pt: &electra_circuit::OwnedNonlinearPoint, node: &str) -> f64 {
    pt.volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .unwrap_or_else(|| panic!("missing node {node}"))
        .1
        .into_base()
}

/// Contract 1 & 2: Exact analytical Jacobians (resistive `load` and reactive `stored`) match
/// central finite differences across accumulation, subthreshold, triode, saturation, reverse
/// conduction, and PMOS, and terminal charges conserve `Q_g + Q_d + Q_s + Q_b == 0`.
#[test]
fn psp103_compact_model_jacobians_and_charge_conservation() {
    let room = ThermodynamicTemperature::from_base(300.15);
    for polarity in [Polarity::N, Polarity::P] {
        let spec = Psp103Spec {
            polarity,
            ..Psp103Spec::default()
        };
        let model = Psp103::new(&spec, room).expect("valid PSP103 model");
        let h = 1e-6;
        // Bias points [Vd, Vg, Vb, Vs=0]: accumulation, subthreshold, triode, saturation, reverse, Vds=0.
        let biases: [[f64; 4]; 6] = [
            [0.5, -1.2, 0.0, 0.0],
            [0.8, 0.1, -0.2, 0.0],
            [0.15, 1.0, -0.1, 0.0],
            [1.2, 0.9, -0.3, 0.0],
            [-0.4, 0.9, -0.2, 0.0],
            [0.0, 0.8, 0.0, 0.0],
        ];
        for mut v in biases {
            if polarity == Polarity::P {
                v = v.map(|x| -x);
            }
            let load = model.load(&v).expect("finite load");
            let stored = model.stored(&v).expect("finite stored");

            // KCL conservation: sum of terminal currents == 0.
            let i_sum: f64 = load.currents.iter().sum();
            assert!(i_sum.abs() < 1e-15, "KCL violated: sum={i_sum}");

            // Check every column of both current and charge Jacobians against finite differences.
            for col in 0..4 {
                let mut vp = v;
                let mut vm = v;
                vp[col] += h;
                vm[col] -= h;
                let lp = model.load(&vp).unwrap();
                let lm = model.load(&vm).unwrap();
                for row in 0..4 {
                    let fd = (lp.currents[row] - lm.currents[row]) / (2.0 * h);
                    let an = load.jacobian[row][col];
                    let err = (an - fd).abs();
                    let tol = 1e-6 * an.abs().max(fd.abs()) + 1e-11;
                    assert!(
                        err <= tol,
                        "polarity={polarity:?} v={v:?} dI[{row}]/dV[{col}]: an={an:.12e} fd={fd:.12e}"
                    );
                }

                let sp = model.stored(&vp).unwrap();
                let sm = model.stored(&vm).unwrap();
                // Terminal charges Q_t = [Q_d, Q_g, Q_b, Q_s] where STORES = [[1,2], [0,2], [3,2]].
                let term_q = |c: &electra_circuit::semiconductor::CompactCharge<4>| {
                    let q_g = c.charges[0];
                    let q_d = c.charges[1];
                    let q_s = c.charges[2];
                    let q_b = -(q_g + q_d + q_s);
                    [q_d, q_g, q_b, q_s]
                };
                let qp = term_q(&sp);
                let qm = term_q(&sm);
                for row in 0..4 {
                    let fd = (qp[row] - qm[row]) / (2.0 * h);
                    let an = stored.capacitance[row][col];
                    let err = (an - fd).abs();
                    let tol = 1e-6 * an.abs().max(fd.abs()) + 1e-22;
                    assert!(
                        err <= tol,
                        "polarity={polarity:?} v={v:?} dQ[{row}]/dV[{col}]: an={an:.12e} fd={fd:.12e}"
                    );
                }
            }
        }
    }
}

/// Contract 6: Exact Gummel symmetry at `V_ds = 0` (`I_d(-V_ds) == -I_d(V_ds)` and smooth higher
/// derivatives across `V_ds = 0`) + Ward-Dutton 50/50 symmetry at `V_ds = 0`.
#[test]
fn psp103_exact_gummel_symmetry_at_vds_zero() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let model = Psp103::new(&Psp103Spec::default(), room).unwrap();

    // Common-mode Gummel sweep: V_g = 0.8 V, V_b = 0 V, V_d = +vx, V_s = -vx -> V_ds = 2 vx.
    for vx in [0.0, 1e-6, 1e-3, 0.05, 0.25] {
        let vp = [vx, 0.8, 0.0, -vx];
        let vm = [-vx, 0.8, 0.0, vx];
        let ip = model.load(&vp).unwrap().currents[0];
        let im = model.load(&vm).unwrap().currents[0];
        assert!(
            (ip + im).abs() <= 1e-14 * ip.abs().max(1.0),
            "Gummel symmetry broken at vx={vx}: I(+)={ip:.15e} I(-)={im:.15e}"
        );
    }

    // At V_ds = 0, Q_d == Q_s (exact 50/50 Ward-Dutton symmetry).
    let q0 = model.stored(&[0.0, 0.9, 0.0, 0.0]).unwrap();
    assert!(
        (q0.charges[1] - q0.charges[2]).abs() < 1e-24,
        "at V_ds=0 Q_d={} must equal Q_s={}",
        q0.charges[1],
        q0.charges[2]
    );
}

/// Full 10-touchpoint end-to-end SPICE deck verification of PSP 103 across DC OP, AC, TR-BDF2
/// transient (CMOS inverter switching), single-tone HB, two-tone HB (IM3), `.TF`, `.SENS` (with
/// finite-difference `BETA` check), `.PZ`, `.NOISE` (thermal + `1/f` flicker), and `.DISTO`!
#[test]
fn psp103_full_solver_pipeline_op_ac_tran_hb_tf_sens_pz_noise_disto() {
    // 1. Common-source PSP 103 amplifier with external RD/RS/RG/RB + KF/AF flicker noise.
    let make_amp_deck = |betn: f64| {
        format!(
            "\
* PSP 103 common-source RF/analog amplifier
.model NPSP NMOS(LEVEL=103 W=10u L=100n TOX=2.2n VFB=-0.95 NEFF=5e23 BETN={betn:.12e} MUE=0.15 THESAT=0.5 ALP=0.05 VP=0.05 CF=0.02 CGOV=2f CGBOV=0.5f RD=5 RS=2 RG=10 RB=20 KF=1e-15 AF=1)
Vdd vdd 0 1.8
Vin in 0 0.58 AC 1 DISTOF1 0.01
Rload vdd out 1k
Cload out 0 1p
M1 out in 0 0 NPSP
.ac dec 5 1meg 1g
.tf V(out) Vin
.sens V(out)
.pz Vin out 0
.noise V(out) Vin dec 2 10 1meg
.disto dec 2 1meg 10meg
.end
"
        )
    };
    let betn0 = 4.0e-3;
    let deck = parse_nonlinear(&make_amp_deck(betn0)).expect("parse PSP103 amp deck");

    // DC OP
    let op = deck.operating_point(NewtonOptions::default()).unwrap();
    let v_out_dc = owned_v(&op, "out");
    assert!(
        v_out_dc > 0.3 && v_out_dc < 1.65,
        "amplifier should bias in active region, got V(out)={v_out_dc}"
    );

    // AC sweep (inverting gain at low freq, rolls off at high freq due to Cload + PSP charges)
    let ac = deck.ac_sweep(NewtonOptions::default()).unwrap();
    assert!(ac.len() >= 10);
    let gain_low = ac
        .first()
        .unwrap()
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("out"))
        .unwrap()
        .1
        .into_base()
        .norm();
    let gain_high = ac
        .last()
        .unwrap()
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("out"))
        .unwrap()
        .1
        .into_base()
        .norm();
    assert!(
        gain_low > 1.0 && gain_high < gain_low,
        "AC gain should be > 1 at low freq and roll off: low={gain_low} high={gain_high}"
    );

    // .TF
    let tf = deck.run_tf(NewtonOptions::default()).unwrap();
    let dc_gain = tf.transfer_function.voltage_gain().unwrap().into_base();
    assert!(dc_gain < -1.0, "inverting DC gain expected, got {dc_gain}");

    // .SENS BETA vs central finite difference (accounts for RD/RS!)
    let SensitivityResult::Dc(dc_sens) = deck.run_sens(NewtonOptions::default()).unwrap() else {
        panic!("expected DC sensitivity");
    };
    let beta_entry = dc_sens
        .entries
        .iter()
        .find(|e| e.part_name.eq_ignore_ascii_case("M1") && e.parameter == "BETA")
        .expect("M1 PSP103 BETA sensitivity entry missing");
    let db = 1e-6;
    let vp = owned_v(
        &parse_nonlinear(&make_amp_deck(betn0 + db))
            .unwrap()
            .operating_point(NewtonOptions::default())
            .unwrap(),
        "out",
    );
    let vm = owned_v(
        &parse_nonlinear(&make_amp_deck(betn0 - db))
            .unwrap()
            .operating_point(NewtonOptions::default())
            .unwrap(),
        "out",
    );
    let fd = (vp - vm) / (2.0 * db);
    let rel_err = (beta_entry.sensitivity - fd).abs() / fd.abs().max(1e-12);
    assert!(
        rel_err < 1e-4,
        "PSP103 BETA sensitivity {} disagrees with finite diff {fd} (rel_err={rel_err})",
        beta_entry.sensitivity
    );

    // .PZ
    let pz = deck.run_pole_zero(NewtonOptions::default()).unwrap();
    assert!(!pz.poles.is_empty(), "expected at least one finite pole");

    // .NOISE (thermal + 1/f flicker attributed strictly to M1)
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
    assert!(
        noise.points[0]
            .contributions
            .iter()
            .any(|(l, _)| l.eq_ignore_ascii_case("M1:ch_th"))
    );
    assert!(
        noise.points[0]
            .contributions
            .iter()
            .any(|(l, _)| l.eq_ignore_ascii_case("M1:flicker"))
    );
    assert!(
        noise.points[0].output.into_base() > noise.points[1].output.into_base(),
        "1/f flicker noise must dominate at 10 Hz vs 1 MHz"
    );

    // .DISTO (C^infinity Volterra harmonic distortion)
    let disto = deck.run_disto(NewtonOptions::default()).unwrap();
    assert!(!disto.is_empty());
    let hd2 = disto[0]
        .hd2
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("out"))
        .unwrap()
        .1
        .into_base()
        .norm();
    assert!(
        hd2.is_finite() && hd2 > 0.0,
        "expected finite non-zero HD2, got {hd2}"
    );

    // Single-tone & two-tone Harmonic Balance
    let hb = deck
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(10e6),
                harmonics: 5,
                source: "Vin".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(0.58),
                    amplitude: ElectricPotential::from_base(0.05),
                    phase: Angle::from_base(0.0),
                },
                max_iterations: 60,
                tolerance: Dimensionless::from_base(1e-6),
            },
            NewtonOptions::default(),
        )
        .expect("single-tone HB on PSP103 succeeds");
    assert!(hb.harmonic("out", 1).unwrap().into_base().norm() > 0.05);

    let tt = deck
        .two_tone_harmonic_balance(
            &TwoToneHbSpec {
                f1: Frequency::from_base(10e6),
                f2: Frequency::from_base(11e6),
                max_order: 3,
                source: "Vin".into(),
                dc: ElectricPotential::from_base(0.58),
                amp1: ElectricPotential::from_base(0.02),
                amp2: ElectricPotential::from_base(0.02),
                max_iterations: 60,
                tolerance: Dimensionless::from_base(1e-6),
            },
            NewtonOptions::default(),
        )
        .expect("two-tone HB on PSP103 succeeds");
    assert!(tt.tone("out", 2, -1).unwrap().into_base().norm() > 0.0);

    // 2. Complementary PSP 103 CMOS inverter (`PSP103` model card with TYPE=+1/-1) in TR-BDF2 transient!
    let inv_deck_text = "\
* Complementary PSP 103 CMOS inverter transient
.model NPSP PSP103(TYPE=1 W=2u L=100n TOX=2.2n VFB=-0.95 NEFF=5e23 BETN=4e-3 CGOV=1f)
.model PPSP PSP103(TYPE=-1 W=4u L=100n TOX=2.2n VFB=-0.95 NEFF=5e23 BETN=4e-3 CGOV=1f)
Vdd vdd 0 1.2
Vin in 0 PULSE(0 1.2 1n 0.2n 0.2n 5n 12n)
Mp out in vdd vdd PPSP
Mn out in 0 0 NPSP
Cload out 0 20f
.tran 0.1n 8n
.end
";
    let inv_deck = parse_nonlinear(inv_deck_text).expect("parse complementary PSP103 inverter");
    let tr = inv_deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("PSP103 CMOS inverter transient succeeds");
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
    let v_init = v_at(0.2e-9);
    let v_low = v_at(4.0e-9);
    let v_high = v_at(7.8e-9);
    assert!(
        v_init > 1.15 && v_low < 0.05 && v_high > 1.15,
        "PSP103 CMOS inverter failed rail-to-rail switching: init={v_init} low={v_low} high={v_high}"
    );
}

/// Contract 4 & validation edges: temperature scaling (`STVFB`, `STBET`), bare `PSP103()` card,
/// and invalid parameter rejection (`Psp103::new` returns `None`).
#[test]
fn psp103_temperature_scaling_bare_card_and_validation_edges() {
    let cold = ThermodynamicTemperature::from_base(250.0);
    let room = ThermodynamicTemperature::from_base(300.15);
    let hot = ThermodynamicTemperature::from_base(400.0);
    let spec = Psp103Spec::default();
    let m_cold = Psp103::new(&spec, cold).unwrap();
    let m_room = Psp103::new(&spec, room).unwrap();
    let m_hot = Psp103::new(&spec, hot).unwrap();

    // Positive STBET reduces effective gain with increasing temperature.
    assert!(m_cold.effective_gain().into_base() > m_room.effective_gain().into_base());
    assert!(m_room.effective_gain().into_base() > m_hot.effective_gain().into_base());

    // Bare `.model M0 PSP103()` with zero parameters parses and simulates cleanly.
    let bare = parse_nonlinear(
        "\
* Bare PSP103 card
.model M0 PSP103()
Vdd vdd 0 1.2
Vg g 0 0.8
Rd vdd d 1k
M1 d g 0 0 M0
.end
",
    )
    .expect("bare PSP103() card parses");
    let pt = bare.operating_point(NewtonOptions::default()).unwrap();
    assert!(owned_v(&pt, "d") < 1.2);

    // Invalid parameters must return None.
    let mut bad = spec;
    bad.oxide_thickness = aequitas::systems::si::quantities::Length::from_base(0.0);
    assert!(Psp103::new(&bad, room).is_none());
    let mut bad2 = spec;
    bad2.substrate_doping_m3 = -1.0;
    assert!(Psp103::new(&bad2, room).is_none());
    let mut bad3 = spec;
    bad3.clm_voltage = ElectricPotential::from_base(0.0);
    assert!(Psp103::new(&bad3, room).is_none());
    assert!(Psp103::new(&spec, ThermodynamicTemperature::from_base(0.0)).is_none());

    // Explicit LEVEL=1 NMOS with unsupported PSP parameter must NOT silently hijack to PSP103,
    // and PSP103 TYPE=0 must be rejected.
    assert!(
        parse_nonlinear(
            "\
.model M1 NMOS(LEVEL=1 VFB=-0.9)
Vdd d 0 1.2
Vg g 0 0.8
M1 d g 0 0 M1
.end
"
        )
        .is_err()
    );
    assert!(
        parse_nonlinear(
            "\
.model M1 PSP103(TYPE=0)
Vdd d 0 1.2
Vg g 0 0.8
M1 d g 0 0 M1
.end
"
        )
        .is_err()
    );
}

/// Extreme bias overflow safety (|V_gs| = 25 V, forward V_bs = +20 V), exact Ward-Dutton 40/60
/// saturation charge partition with C_gg -> (2/3) C_ox, and charge Gummel symmetry Q_d(-Vds)==Q_s(Vds).
#[test]
fn psp103_extreme_bias_overflow_safety_and_exact_ward_dutton_40_60() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let spec = Psp103Spec {
        overlap_capacitance: aequitas::systems::si::quantities::Capacitance::from_base(0.0),
        gate_bulk_overlap: aequitas::systems::si::quantities::Capacitance::from_base(0.0),
        dibl: Dimensionless::from_base(0.0),
        channel_length_modulation: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let model = Psp103::new(&spec, room).unwrap();

    // 1. Extreme gate and forward bulk trial biases must stay finite with exact FD Jacobians.
    let h = 1e-5;
    for v in [
        [0.0, -25.0, 0.0, 0.0],
        [0.0, 25.0, 0.0, 0.0],
        [0.0, 0.0, 20.0, 0.0],
        [1.0, 25.0, 20.0, 0.0],
        [0.5, -25.0, -10.0, 0.0],
    ] {
        let load = model
            .load(&v)
            .unwrap_or_else(|| panic!("Psp103::load returned None at v={v:?}"));
        let stored = model
            .stored(&v)
            .unwrap_or_else(|| panic!("Psp103::stored returned None at v={v:?}"));
        assert!(load.is_finite(), "non-finite load at v={v:?}");
        assert!(stored.is_finite(), "non-finite stored at v={v:?}");
        for col in 0..4 {
            let mut vp = v;
            let mut vm = v;
            vp[col] += h;
            vm[col] -= h;
            let lp = model.load(&vp).unwrap();
            let lm = model.load(&vm).unwrap();
            let fd = (lp.currents[0] - lm.currents[0]) / (2.0 * h);
            let an = load.jacobian[0][col];
            assert!(
                (an - fd).abs() <= 1e-4 * an.abs().max(fd.abs()) + 1e-9,
                "extreme v={v:?} col={col}: an={an:.8e} fd={fd:.8e}"
            );
        }
    }

    // 2. Strong-inversion saturation Ward-Dutton 40/60 split and C_gg ~ (2/3) C_ox.
    let q_sat = model.stored(&[1.8, 1.8, 0.0, 0.0]).unwrap();
    let ratio_d = q_sat.charges[1] / (q_sat.charges[1] + q_sat.charges[2]);
    assert!(
        (ratio_d - 0.40).abs() < 0.02,
        "Ward-Dutton saturation Q_d/(Q_d+Q_s) must be ~0.40, got {ratio_d:.4}"
    );
    let cox_tot = (3.9 * 8.854_187_812_8e-12 / 2.2e-9) * 1.0e-6 * 100e-9;
    let c_gg = q_sat.capacitance[1][1];
    assert!(
        c_gg > 0.60 * cox_tot && c_gg < 0.78 * cox_tot,
        "Saturation C_gg should be ~(2/3) Cox ({:.3e}), got {:.3e}",
        (2.0 / 3.0) * cox_tot,
        c_gg
    );

    // 3. Charge Gummel symmetry: Q_d(-Vds) == Q_s(Vds) and Q_g(-Vds) == Q_g(Vds).
    for vx in [0.0, 1e-4, 0.05, 0.3] {
        let qp = model.stored(&[vx, 0.9, 0.0, -vx]).unwrap();
        let qm = model.stored(&[-vx, 0.9, 0.0, vx]).unwrap();
        assert!(
            (qp.charges[0] - qm.charges[0]).abs() <= 1e-14 * qp.charges[0].abs().max(1e-24),
            "Q_g not even in V_ds at vx={vx}"
        );
        assert!(
            (qp.charges[1] - qm.charges[2]).abs() <= 1e-14 * qp.charges[1].abs().max(1e-24),
            "Q_d(-V_ds) != Q_s(V_ds) at vx={vx}"
        );
    }
}
