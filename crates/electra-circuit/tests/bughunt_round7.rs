//! Round-7 bug hunt regression tests for `electra-circuit` (`R7-1`, `R7-2`, `R7-3`, `R7-6`,
//! `R7-8`, `R7-16`, `R7-17`, `R7-18`, `R7-19`, plus minor AC sensitivity fix).

use aequitas::systems::si::quantities::{Angle, MagneticFlux, ThermodynamicTemperature};
use electra_ac::{Complex64, Frequency};
use electra_circuit::components::ElectromechanicalRelay;
use electra_circuit::nonlinear::{
    AcExcitation, HarmonicBalanceSpec, HbExcitation, InitialConditions, NewtonOptions, NoisePoint,
    NoiseSpec, NonlinearCircuit, PoleZeroSpec, SensitivityResult, SmallSignalOutput,
    TransientAccuracy, TwoToneHbSpec,
};
use electra_circuit::quantum::{DcSquid, JosephsonJunction, JosephsonSpec, SquidSpec};
use electra_circuit::{
    BehavioralExpr, Capacitance, Dimensionless, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Inductance, Time, TranSpec, parse, parse_nonlinear,
};

fn owned_voltage(pt: &electra_circuit::OwnedNonlinearPoint, node: &str) -> f64 {
    pt.volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .unwrap_or_else(|| panic!("missing node {node}"))
        .1
        .into_base()
}

fn sample_voltage(sample: &electra_circuit::TranSample, node: &str) -> f64 {
    sample
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .unwrap_or_else(|| panic!("missing node {node}"))
        .1
        .into_base()
}

/// R7-16 (#364): `noise.rs` must attribute BJT, MOSFET, and EKV MOSFET noise (and `1/f` flicker
/// noise lookup) to each device's actual name rather than zeroed `.at == 0` (device 0).
#[test]
fn r7_16_noise_attributes_bjt_mosfet_ekv_and_flicker_correctly() {
    let deck_text = "\
* Multi-device noise attribution test
.model DMOD D(IS=1e-14 N=1)
.model QMOD NPN(IS=1e-15 BF=100 RB=50 KF=1e-14 AF=1)
.model MMOD NMOS(LEVEL=1 VTO=0.7 KP=2e-3 KF=1e-15 AF=1)
.model EMOD NMOS(LEVEL=55 VTO=0.5 KP=2e-3 KF=1e-15 AF=1)
Vdd vdd 0 5
Vin in 0 0.72 AC 1
* Put D1 first so device index 0 is D1 (distinct from Q1, M1, M2).
Rd vdd da 1k
D1 da 0 DMOD
* BJT stage Q1
Rb in b1 10k
Rc vdd c1 1k
Q1 c1 b1 0 QMOD
* Level-1 MOSFET stage M1
Vg1 g1 0 2.0
Rd1 vdd d1 1k
M1 d1 g1 0 0 MMOD W=10u L=1u
* EKV MOSFET stage M2
Vg2 g2 0 1.8
Rd2 vdd d2 1k
M2 d2 g2 0 0 EMOD W=10u L=1u
* Sum outputs weakly into node out so every device contributes to V(out) noise.
Rs1 c1 out 100k
Rs2 d1 out 100k
Rs3 d2 out 100k
Rload out 0 100k
.end
";
    let deck = parse_nonlinear(deck_text).expect("parse multi-device deck");
    let spec = NoiseSpec {
        output_positive: "out".into(),
        output_negative: None,
        input_source: Some("Vin".into()),
        temperature: ThermodynamicTemperature::from_base(300.15),
    };
    let f_low = Frequency::from_base(10.0);
    let f_high = Frequency::from_base(1e6);
    let summary = deck
        .noise_sweep(&spec, &[f_low, f_high], NewtonOptions::default())
        .expect("noise sweep succeeds");
    assert_eq!(summary.points.len(), 2);

    let pt_low = &summary.points[0];
    let pt_high = &summary.points[1];
    let names_low: Vec<&str> = pt_low
        .contributions
        .iter()
        .map(|(l, _)| l.as_str())
        .collect();

    for expected in [
        "Q1:ic_shot",
        "Q1:flicker",
        "M1:ch_th",
        "M1:flicker",
        "M2:ch_th",
        "M2:flicker",
    ] {
        assert!(
            names_low.iter().any(|l| l.eq_ignore_ascii_case(expected)),
            "missing {expected} in {names_low:?}"
        );
    }
    // None of Q1/M1/M2 noise labels should be misattributed to device 0 (`D1`).
    assert!(
        !names_low
            .iter()
            .any(|l| l.eq_ignore_ascii_case("D1:ic_shot")
                || l.eq_ignore_ascii_case("D1:ch_th")
                || l.eq_ignore_ascii_case("D1:flicker")),
        "BJT/MOSFET/EKV noise leaked onto device 0 (D1): {names_low:?}"
    );
    // Flicker noise at 10 Hz must exceed high-frequency 1 MHz noise by ~1e5x.
    let flicker_at = |pt: &NoisePoint, label: &str| {
        pt.contributions
            .iter()
            .find(|(l, _)| l.eq_ignore_ascii_case(label))
            .map(|(_, v)| v.into_base())
            .unwrap_or(0.0)
    };
    for label in ["Q1:flicker", "M1:flicker", "M2:flicker"] {
        let low = flicker_at(pt_low, label);
        let high = flicker_at(pt_high, label);
        assert!(low > 0.0 && high > 0.0, "{label}: low={low} high={high}");
        let ratio = low / high;
        assert!(
            (ratio - 1e5).abs() / 1e5 < 1e-6,
            "{label} must scale strictly as 1/f: ratio={ratio}"
        );
    }
}

/// R7-17 (#366): Symmetric `DcSquid` with `0 < beta_L < 2/pi` must return `ic1 + ic2` (not `0 A`)
/// and finite inductance at integer flux quanta `Phi_ext = n * Phi_0`.
#[test]
fn r7_17_dc_squid_symmetric_small_beta_l_integer_flux_quanta() {
    const PHI_0: f64 = 2.067_833_848e-15;
    let ic = 10e-6; // 10 uA per junction -> I_c_max = 20 uA
    let j = JosephsonJunction::new(JosephsonSpec {
        critical_current: ElectricCurrent::from_base(ic),
        shunt_resistance: ElectricalImpedance::from_base(10.0),
        capacitance: Capacitance::from_base(50e-15),
    })
    .unwrap();
    // beta_L = 2 L I_c / Phi_0 = 0.2 < 2/pi ≈ 0.6366 -> L = 0.2 * Phi_0 / (2 * ic)
    let l_loop = 0.2 * PHI_0 / (2.0 * ic);
    for n in [0.0, 1.0, 2.0, -1.0] {
        let squid = DcSquid::new(SquidSpec {
            junction_1: j,
            junction_2: j,
            loop_inductance: Inductance::from_base(l_loop),
            external_flux: MagneticFlux::from_base(n * PHI_0),
        })
        .unwrap();
        let ic_eff = squid.effective_critical_current().into_base();
        assert!(
            (ic_eff - 2.0 * ic).abs() < 1e-12,
            "at Phi_ext={n}*Phi_0 expected 2*Ic={} got {ic_eff}",
            2.0 * ic
        );
        let l_eff = squid.effective_inductance().into_base();
        assert!(
            l_eff.is_finite() && l_eff > 0.0,
            "at Phi_ext={n}*Phi_0 expected finite positive inductance, got {l_eff}"
        );
    }
}

/// R7-18 (#365): `F`/`H` sensing an inductor sees its current and no other branch, and `F`/`H`
/// sensing a voltage source placed *after* an inductor keeps the exact branch slot.
#[test]
fn r7_18_f_h_sense_the_named_inductor_and_post_inductor_vsource_slot_preserved() {
    for (card, want) in [("F1 out 0 L1 2", -10.), ("H1 out 0 L1 10", 5.)] {
        let deck = format!("V1 in 0 5\nL1 in mid 1m\nR1 mid 0 10\n{card}\nR2 out 0 10\n.end\n");
        let deck = parse_nonlinear(&deck).unwrap();
        let dc = deck.operating_point(NewtonOptions::default()).unwrap();
        // The inductor carries 0.5 A.
        let found = owned_voltage(&dc, "out");
        assert!((found - want).abs() < 1e-6, "{card}: {found}");
    }

    // Valid: L1 appears BEFORE Vsense, and F1 senses Vsense!
    let good = "\
* Inductor before sensed voltage source
L1 a b 1m
R1 a b 1k
V1 a 0 10
Vsense b c 0
Rload c 0 10
F1 out 0 Vsense 2
Rout out 0 5
.tran 1u 10u
.end
";
    let deck = parse_nonlinear(good).expect("parse valid F sensing Vsense after L1");
    let dc = deck.operating_point(NewtonOptions::default()).unwrap();
    // At DC, L1 shorts a-b -> V(b)=10V, I(Vsense)=10V/10ohm=1A, I(F1)=2A out->0 -> V(out)=-10V.
    let v_out_dc = owned_voltage(&dc, "out");
    assert!(
        (v_out_dc + 10.0).abs() < 1e-6,
        "DC V(out) should be -10 V, got {v_out_dc}"
    );
    let tr = deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("transient with L1 before sensed Vsense must succeed without panic");
    let v_out_tr = sample_voltage(tr.samples.last().unwrap(), "out");
    assert!(
        (v_out_tr + 10.0).abs() < 1e-4,
        "transient V(out) should stay -10 V, got {v_out_tr}"
    );
}

/// R7-19 (#366): `ElectromechanicalRelay::stamp` must sense coil current via `V(coil_p, mid)`
/// instead of total coil voltage `V(coil_p, coil_n)`, preserving coil `L_c/R_c` pull-in delay.
#[test]
fn r7_19_electromechanical_relay_respects_coil_inductance_delay() {
    // Coil step: 0V -> 12V at t = 1us; R_c = 100 ohm, L_c = 10 mH -> tau = 100 us.
    // Steady current = 120 mA, pull_in = 60 mA -> switches at t ≈ 1us + 69.3 us ≈ 70 us.
    let base = parse(
        "\
Vcoil cp 0 PULSE(0 12 1u 100n 100n 1m 2m)
Vload src 0 10
Rload src com 100
",
    )
    .unwrap();
    let mut net = NonlinearCircuit::new(base);
    let relay = ElectromechanicalRelay {
        coil_r: ElectricalImpedance::from_base(100.0),
        coil_l: Inductance::from_base(10e-3),
        pull_in_current: ElectricCurrent::from_base(0.06),
        contact_r_on: ElectricalImpedance::from_base(1.0),
        contact_r_off: ElectricalImpedance::from_base(1e6),
    };
    relay
        .stamp(&mut net, "K1", ["cp", "0"], ["com", "0"])
        .unwrap();

    let tr = net
        .transient_within(
            TranSpec {
                step: Time::from_base(5e-6),
                stop: Time::from_base(400e-6),
                start: Time::from_base(0.0),
                max_step: Some(Time::from_base(5e-6)),
            },
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .expect("relay transient succeeds");

    // At t ≈ 10 us (9 us after step, I_coil ≈ 10 mA << 60 mA), contact must still be OPEN
    // so V(com) ≈ 10 V. (Buggy code sensed V(cp, 0) = 12 V and closed immediately at t = 1.1 us!)
    let early = tr
        .samples
        .iter()
        .find(|s| s.time.into_base() >= 10e-6)
        .unwrap();
    let v_com_early = sample_voltage(early, "com");
    assert!(
        v_com_early > 9.0,
        "relay contact closed prematurely (bypassed L_c): V(com) at 10us = {v_com_early}"
    );

    // At t = 400 us (I_coil ≈ 118 mA >> 60 mA), contact must be CLOSED so V(com) ≈ 0.1 V.
    let late = tr.samples.last().unwrap();
    let v_com_late = sample_voltage(late, "com");
    assert!(
        v_com_late < 0.5,
        "relay contact failed to close after coil energized: V(com) at 400us = {v_com_late}"
    );
}

/// R7-1 (#364): Single-tone HB evaluates behavioral `time` at `at / (n * f0)`, while two-tone HB
/// fails closed when a behavioral source uses scalar `time`.
#[test]
fn r7_1_hb_behavioral_time_single_tone_and_two_tone_reject() {
    let deck_text = "\
* Behavioral time-dependent voltage source in HB
V0 dummy 0 0
Rd dummy 0 1k
B1 out 0 V=sin(2*3.141592653589793*1000*time)
R1 out 0 1k
.end
";
    let deck = parse_nonlinear(deck_text).expect("parse behavioral time deck");
    let hb = deck
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(1000.0),
                harmonics: 5,
                source: "V0".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(0.0),
                    amplitude: ElectricPotential::from_base(0.0),
                    phase: Angle::from_base(0.0),
                },
                max_iterations: 50,
                tolerance: Dimensionless::from_base(1e-6),
            },
            NewtonOptions::default(),
        )
        .expect("single-tone HB with periodic behavioral time succeeds");
    let v1_peak = hb.harmonic("out", 1).unwrap().into_base().norm();
    assert!(
        (v1_peak - 1.0).abs() < 1e-4,
        "single-tone HB must evaluate behavioral time across the period: got V1={v1_peak}"
    );

    let tt = deck.two_tone_harmonic_balance(
        &TwoToneHbSpec {
            f1: Frequency::from_base(1000.0),
            f2: Frequency::from_base(1100.0),
            max_order: 2,
            source: "V0".into(),
            dc: ElectricPotential::from_base(0.0),
            amp1: ElectricPotential::from_base(0.0),
            amp2: ElectricPotential::from_base(0.0),
            max_iterations: 50,
            tolerance: Dimensionless::from_base(1e-6),
        },
        NewtonOptions::default(),
    );
    assert!(
        tt.is_err(),
        "two-tone HB must fail closed on behavioral sources that reference scalar `time`"
    );
}

/// R7-2 (#364): `two_tone_harmonic_balance`, `pole_zero`/`run_pole_zero`, and `noise_sweep`/
/// `run_noise` must enforce `self.charged()?` when unsupported charge parameters (e.g., BJT `CJS`)
/// are present in the deck.
#[test]
fn r7_2_deck_charged_guard_enforced_on_two_tone_hb_pz_and_noise() {
    let deck_text = "\
* BJT deck with unsupported substrate capacitance CJS (triggers uncharged guard)
.model QUN NPN(IS=1e-15 BF=100 CJS=2p)
Vcc vcc 0 5
Vin in 0 0.72 AC 1
Rb in b 10k
Rc vcc c 1k
Q1 c b 0 QUN
.pz in 0 c 0 VOL PZ
.noise V(c) Vin dec 2 100 1k
.end
";
    let deck = parse_nonlinear(deck_text).expect("parse deck with uncharged CJS");
    // DC operating point is allowed, reactive analyses must fail closed via `charged()`.
    assert!(deck.operating_point(NewtonOptions::default()).is_ok());

    assert!(
        deck.two_tone_harmonic_balance(
            &TwoToneHbSpec {
                f1: Frequency::from_base(1e3),
                f2: Frequency::from_base(1.1e3),
                max_order: 2,
                source: "Vin".into(),
                dc: ElectricPotential::from_base(0.72),
                amp1: ElectricPotential::from_base(1e-3),
                amp2: ElectricPotential::from_base(1e-3),
                max_iterations: 50,
                tolerance: Dimensionless::from_base(1e-6),
            },
            NewtonOptions::default(),
        )
        .is_err(),
        "two_tone_harmonic_balance must reject uncharged parameters"
    );
    assert!(
        deck.run_pole_zero(NewtonOptions::default()).is_err(),
        "run_pole_zero must reject uncharged parameters"
    );
    assert!(
        deck.pole_zero(
            &PoleZeroSpec {
                input_source: "Vin".into(),
                output_positive: "c".into(),
                output_negative: None,
            },
            NewtonOptions::default(),
        )
        .is_err(),
        "pole_zero must reject uncharged parameters"
    );
    assert!(
        deck.run_noise(NewtonOptions::default()).is_err(),
        "run_noise must reject uncharged parameters"
    );
    assert!(
        deck.noise_sweep(
            &NoiseSpec {
                output_positive: "c".into(),
                output_negative: None,
                input_source: Some("Vin".into()),
                temperature: ThermodynamicTemperature::from_base(300.15),
            },
            &[Frequency::from_base(1e3)],
            NewtonOptions::default(),
        )
        .is_err(),
        "noise_sweep must reject uncharged parameters"
    );
}

/// R7-3 (#364): `SmallSignal::mosfet_dc_beta_terms` must include `power_mosfets` (VDMOS) with
/// exact `RD`/`RS` accounting via inner channel nodes `[d_in, s_in]`.
#[test]
fn r7_3_vdmos_dc_beta_sensitivity_matches_finite_difference() {
    let make_deck = |kp: f64| {
        format!(
            "\
* VDMOS common-source amplifier with non-zero RD and RS
.model M1MOD VDMOS(VTO=2.0 KP={kp:.12e} RD=2.0 RS=5.0 LAMBDA=0.01)
Vdd vdd 0 12
Vg g 0 4.0
Rload vdd d 20
M1 d g 0 M1MOD
.sens V(d)
.end
"
        )
    };
    let kp0 = 4.0;
    let dkp = 1e-4;
    let deck0 = parse_nonlinear(&make_deck(kp0)).unwrap();
    let sens = deck0.run_sens(NewtonOptions::default()).unwrap();
    let SensitivityResult::Dc(dc_sens) = sens else {
        panic!("expected DC sensitivity");
    };
    let entry = dc_sens
        .entries
        .iter()
        .find(|e| e.part_name.eq_ignore_ascii_case("M1") && e.parameter == "BETA")
        .expect("VDMOS M1 must report a BETA DC sensitivity entry");

    let pt_plus = parse_nonlinear(&make_deck(kp0 + dkp))
        .unwrap()
        .operating_point(NewtonOptions::default())
        .unwrap();
    let v_plus = owned_voltage(&pt_plus, "d");
    let pt_minus = parse_nonlinear(&make_deck(kp0 - dkp))
        .unwrap()
        .operating_point(NewtonOptions::default())
        .unwrap();
    let v_minus = owned_voltage(&pt_minus, "d");
    let fd = (v_plus - v_minus) / (2.0 * dkp);
    let rel_err = (entry.sensitivity - fd).abs() / fd.abs().max(1e-12);
    assert!(
        rel_err < 1e-4,
        "VDMOS BETA sensitivity {} disagrees with finite difference {fd} (rel_err={rel_err})",
        entry.sensitivity
    );
}

/// R7-6 (#364): `behavioral_voltage` (via `reserve_behavioral_voltage`) solves cleanly when
/// added to a grounded circuit (switches constraints to `Constraints::General`).
#[test]
fn r7_6_behavioral_voltage_on_grounded_circuit_solves_cleanly() {
    let base = parse("V1 in 0 5\nR1 in 0 1k\nR2 out 0 1k\n").unwrap();
    let mut net = NonlinearCircuit::new(base);
    net.behavioral_voltage(
        "B1",
        ["out", "0"],
        BehavioralExpr::parse("2 * V(in)").unwrap(),
    )
    .unwrap();
    let pt = net.operating_point(NewtonOptions::default()).unwrap();
    assert!((pt.voltage("out").unwrap().into_base() - 10.0).abs() < 1e-6);
}

/// R7-8 (#365): Conflicting/duplicate `.ic V(node)` must fail closed, and series inductors must
/// not make internal nodes singular during `.ic` DC solve.
#[test]
fn r7_8_ic_conflicting_clamps_rejected_and_series_inductors_nonsingular() {
    let spec = TranSpec {
        step: Time::from_base(1e-6),
        stop: Time::from_base(10e-6),
        start: Time::from_base(0.0),
        max_step: None,
    };

    // (a) Conflicting .ic V(in)=1.0 against ideal Vin=5.0 must error.
    let base_conflict = parse("Vin in 0 5\nR1 in out 1k\nC1 out 0 1u\n").unwrap();
    let net_conflict = NonlinearCircuit::new(base_conflict);
    let ic_conflict =
        InitialConditions::default().with_node_voltage("in", ElectricPotential::from_base(1.0));
    assert!(
        net_conflict
            .transient_with_ic(
                spec,
                &ic_conflict,
                NewtonOptions::default(),
                TransientAccuracy::default()
            )
            .is_err(),
        "conflicting .ic V(in)=1V against ideal Vin=5V must fail closed"
    );

    // (b) Duplicate conflicting .ic V(out)=1.0 V(out)=3.0 must error.
    let ic_dup = InitialConditions::default()
        .with_node_voltage("out", ElectricPotential::from_base(1.0))
        .with_node_voltage("out", ElectricPotential::from_base(3.0));
    assert!(
        net_conflict
            .transient_with_ic(
                spec,
                &ic_dup,
                NewtonOptions::default(),
                TransientAccuracy::default()
            )
            .is_err(),
        "duplicate conflicting .ic V(out) must fail closed"
    );

    // (c) Series inductors L1 + L2 with .ic V(out)=5.0 must solve without singular `mid` node.
    let base_series =
        parse("Vin in 0 0\nR1 in a 10\nL1 a mid 1m\nL2 mid out 1m\nC1 out 0 1u\n").unwrap();
    let net_series = NonlinearCircuit::new(base_series);
    let ic_cap =
        InitialConditions::default().with_node_voltage("out", ElectricPotential::from_base(5.0));
    let tr = net_series
        .transient_with_ic(
            spec,
            &ic_cap,
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .expect("series inductors with .ic V(out) must not fail with singular mid node");
    let v0 = sample_voltage(&tr.samples[0], "out");
    assert!((v0 - 5.0).abs() < 1e-4, "expected t=0 V(out)=5V, got {v0}");

    // (d) Series inductors with matching .ic I(L1)=I(L2)=0.5A succeed; conflicting currents fail.
    let ic_match = InitialConditions::default()
        .with_inductor_current("L1", ElectricCurrent::from_base(0.5))
        .with_inductor_current("L2", ElectricCurrent::from_base(0.5));
    assert!(
        net_series
            .transient_with_ic(
                spec,
                &ic_match,
                NewtonOptions::default(),
                TransientAccuracy::default()
            )
            .is_ok(),
        "matching .ic currents on series inductors must succeed"
    );
    let ic_mismatch = InitialConditions::default()
        .with_inductor_current("L1", ElectricCurrent::from_base(0.5))
        .with_inductor_current("L2", ElectricCurrent::from_base(1.0));
    assert!(
        net_series
            .transient_with_ic(
                spec,
                &ic_mismatch,
                NewtonOptions::default(),
                TransientAccuracy::default()
            )
            .is_err(),
        "conflicting .ic currents on series inductors must fail closed"
    );

    // Multi-node DC island between two .ic inductors (L1 - Rser - L2): balanced currents must
    // succeed with V(mid1) - V(mid2) = I * Rser, while conflicting currents must fail KCL even
    // when an internal capacitor spans mid1..mid2!
    let balanced_island = parse_nonlinear(
        "\
* Balanced multi-node island between two .ic inductors
V1 in 0 5
L1 in mid1 1m
Rser mid1 mid2 10
L2 mid2 out 1m
Rload out 0 10
.ic I(L1)=1 I(L2)=1
.tran 10u 100u
.end
",
    )
    .unwrap();
    let tr_island = balanced_island
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("balanced .ic I(L1)=I(L2)=1 across Rser must succeed");
    let v_m1 = tr_island.samples[0]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("mid1"))
        .unwrap()
        .1
        .into_base();
    let v_m2 = tr_island.samples[0]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("mid2"))
        .unwrap()
        .1
        .into_base();
    assert!(
        v_m1.abs() < 1e3 && v_m2.abs() < 1e3 && ((v_m1 - v_m2) - 10.0).abs() < 1e-4,
        "balanced island drop must be 10 V, got mid1={v_m1} mid2={v_m2}"
    );

    let conflicting_island = parse_nonlinear(
        "\
* Conflicting .ic across multi-node island with internal capacitor
V1 in 0 5
L1 in mid1 1m
Rser mid1 mid2 10
Cint mid1 mid2 1u
L2 mid2 out 1m
Rload out 0 10
.ic I(L1)=1 I(L2)=2
.tran 10u 100u
.end
",
    )
    .unwrap();
    assert!(
        conflicting_island
            .transient(NewtonOptions::default(), TransientAccuracy::default())
            .is_err(),
        "conflicting .ic I(L1)=1 vs I(L2)=2 across multi-node island must fail KCL"
    );

    // Boundary-crossing capacitor to ground allows I(L1) != I(L2) (capacitor absorbs difference).
    let cap_backed_island = parse_nonlinear(
        "\
* Capacitor to ground on island absorbs I(L1) - I(L2)
V1 in 0 5
L1 in mid1 1m
Rser mid1 mid2 10
Cshunt mid2 0 1u
L2 mid2 out 1m
Rload out 0 10
.ic I(L1)=1 I(L2)=2
.tran 10u 100u
.end
",
    )
    .unwrap();
    assert!(
        cap_backed_island
            .transient(NewtonOptions::default(), TransientAccuracy::default())
            .is_ok(),
        "boundary-crossing capacitor to ground must permit I(L1) != I(L2)"
    );
}

/// Minor (#364): When nominal AC output magnitude is 0.0 (balanced bridge), `mag_sensitivity`
/// uses `dv.norm()` (non-negative) rather than `dv.re` (which can be negative).
#[test]
fn minor_ac_sens_zero_magnitude_uses_norm() {
    let base = parse(
        "\
Vin in 0 0
R1 in a 1k
R2 a 0 1k
R3 in b 1k
R4 b 0 1k
",
    )
    .unwrap();
    let net = NonlinearCircuit::new(base);
    let ac = net
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "Vin",
            AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0))),
        )
        .unwrap();
    let pts = ac
        .ac_sensitivity(
            &SmallSignalOutput::Voltage {
                positive: "a".into(),
                negative: Some("b".into()),
            },
            [Frequency::from_base(1000.0)],
        )
        .unwrap();
    assert!(pts[0].output_phasor.norm() < 1e-12);
    for e in &pts[0].entries {
        assert!(
            (e.mag_sensitivity - e.sensitivity.norm()).abs() < 1e-12,
            "{}: mag_sensitivity={} != |dv|={}",
            e.part_name,
            e.mag_sensitivity,
            e.sensitivity.norm()
        );
        assert!(e.mag_sensitivity >= 0.0);
    }
}
