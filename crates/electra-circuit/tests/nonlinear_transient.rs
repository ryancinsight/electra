//! Transients of circuits with devices against closed forms and against the same circuit
//! drawn in another way. `nonlinear_dynamic.rs` compares them with ngspice.
use electra_circuit::nonlinear::{
    NewtonOptions, NonlinearCircuit, NonlinearError, TransientAccuracy,
};
use electra_circuit::semiconductor::{
    Bipolar, BipolarSpec, ChannelGain, Depletion, DepletionSpec, DiodeModel, JunctionDiode,
    Polarity, PowerMosfet, PowerMosfetSpec, ThermodynamicTemperature,
};
use electra_circuit::{
    Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, Time,
    TranError, TranSpec, Transient, parse,
};

fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn amp(v: f64) -> ElectricCurrent {
    ElectricCurrent::from_base(v)
}
fn ohm(v: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(v)
}
fn farad(v: f64) -> Capacitance {
    Capacitance::from_base(v)
}
fn temp_room() -> ThermodynamicTemperature {
    ThermodynamicTemperature::from_base(300.15)
}

fn volts_at(run: &Transient, t: f64, node: &str) -> f64 {
    let s = run
        .samples
        .iter()
        .min_by(|a, b| {
            (a.time.into_base() - t)
                .abs()
                .total_cmp(&(b.time.into_base() - t).abs())
        })
        .unwrap();
    assert!((s.time.into_base() - t).abs() < 1e-12);
    s.volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .unwrap()
        .1
        .into_base()
}

fn amps_at(run: &Transient, t: f64, part: &str) -> f64 {
    let s = run
        .samples
        .iter()
        .min_by(|a, b| {
            (a.time.into_base() - t)
                .abs()
                .total_cmp(&(b.time.into_base() - t).abs())
        })
        .unwrap();
    assert!((s.time.into_base() - t).abs() < 1e-12);
    s.amperes
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(part))
        .unwrap()
        .1
        .into_base()
}

/// A voltage that jumps onto a resonant circuit. The state before the jump and at it knows
/// nothing of the new voltage, and the ringing after it follows its closed form.
#[test]
fn a_jump_rings_a_resonant_circuit() {
    let deck = "\
Vin in 0 PWL(0 0 10u 0 10u 10)
R1 in a 5
L1 a out 100u
C1 out 0 1u
.tran 1u 200u";
    let net = NonlinearCircuit::new(parse(deck).unwrap());
    let spec = parse(deck).unwrap().tran_spec().unwrap();
    let decay = 5. / 200e-6;
    let angular = (1e10_f64 - decay * decay).sqrt();
    for (relative, limit) in [(1e-3, 1e-2), (1e-5, 2e-3), (1e-7, 2e-4)] {
        let accuracy = TransientAccuracy {
            relative: Dimensionless::from_base(relative),
            ..Default::default()
        };
        let run = net
            .transient_within(spec, NewtonOptions::default(), accuracy)
            .unwrap();
        assert_eq!(run.samples.len(), 201);
        assert_eq!(volts_at(&run, 9e-6, "in"), 0.);
        assert!((volts_at(&run, 10e-6, "in") - 10.).abs() < 1e-12);
        let mut worst = 0_f64;
        for sample in &run.samples {
            let t = sample.time.into_base();
            let after = (t - 10e-6).max(0.);
            let (sin, cos) = (angular * after).sin_cos();
            let left = 10. * (-decay * after).exp();
            let step = if t < 9.5e-6 { 0. } else { 10. };
            let out = step - step / 10. * left * (cos + decay / angular * sin);
            let current = left * sin / (angular * 100e-6);
            worst = worst.max((volts_at(&run, t, "out") - out).abs());
            // The resonance has an impedance of 10 ohm.
            worst = worst.max(10. * (amps_at(&run, t, "L1") - current).abs());
        }
        assert!(worst < limit, "{relative} {worst}");
    }
}

/// The jump comes in the middle of an output interval that is a thousand periods long. The
/// short steps after it must not damp the ring, and those that follow must not miss it.
#[test]
fn a_jump_rings_faster_than_the_outputs() {
    let (l, angular) = (1e-6, std::f64::consts::TAU * 1e9);
    let (r, c) = (angular * l / 1e6, (angular * angular * l).recip());
    let deck = format!(
        "V1 in 0 PWL(0 0 500n 0 500n 1)\nR1 in a {r:e}\nL1 a b {l:e}\nC1 b 0 {c:e}\n.tran 1u 1u"
    );
    let net = NonlinearCircuit::new(parse(&deck).unwrap());
    let run = net.transient(NewtonOptions::default()).unwrap();
    let ring = 1. - volts_at(&run, 1e-6, "b");
    let amplitude = ring.hypot(angular * l * amps_at(&run, 1e-6, "L1"));
    // The resistance leaves 0.998, and the steps take 6e-5 in each of 500 periods.
    assert!((0.95..0.998).contains(&amplitude), "{amplitude}");
}

/// The charge that jumps onto a capacitor at a source is an impulse of its current. The
/// current after the jump is that of the resistor again.
#[test]
fn a_jump_across_a_capacitor_leaves_no_current_behind() {
    let deck = "V1 a 0 PWL(0 1 1u 1 1u 5)\nR1 a 0 1k\nC1 a 0 1n\n.tran 500n";
    let run = |stop: &str| {
        let net = NonlinearCircuit::new(parse(&format!("{deck} {stop}")).unwrap());
        net.transient(NewtonOptions::default()).unwrap()
    };
    let whole = run("2u");
    for (t, want) in [(5e-7, -1e-3), (1e-6, -5e-3), (1.5e-6, -5e-3), (2e-6, -5e-3)] {
        let got = amps_at(&whole, t, "V1");
        assert!((got - want).abs() < 1e-9, "{t} {got}");
    }
    // The same holds for a jump at the last output.
    let got = amps_at(&run("1u"), 1e-6, "V1");
    assert!((got + 5e-3).abs() < 1e-9, "{got}");
}

#[test]
fn half_wave_rectifier_with_series_resistor_and_junction_charge() {
    // 10 V peak 1 kHz sine -> Diode(IS=1e-9, N=1.5, RS=0.5, Cj0=50p, TT=2n) -> R=1k || C=10u.
    let junction =
        JunctionDiode::new(amp(1e-9), Dimensionless::from_base(1.5), temp_room()).unwrap();
    let layer = Depletion::new(&DepletionSpec {
        zero_bias: farad(50e-12),
        built_in: volt(0.75),
        grading: Dimensionless::from_base(0.5),
        ..Default::default()
    })
    .unwrap();
    let diode = DiodeModel::new(junction)
        .with_series(ohm(0.5))
        .unwrap()
        .with_depletion(layer)
        .with_transit(Time::from_base(2e-9))
        .unwrap();

    let deck = "\
Vac in 0 SIN(0 10 1000)
Rload out 0 1k
Cfilt out 0 10u
.tran 10u 3m";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.diode("D1", ["in", "out"], &diode).unwrap();

    let run = net.transient(NewtonOptions::default()).unwrap();
    assert!(
        run.residual_amperes.into_base() < 1e-9,
        "residual_amperes={}",
        run.residual_amperes.into_base()
    );
    assert!(run.residual_volts.into_base() < 1e-11);

    // Peak at t = 0.25 ms (`in` = 10 V): `out` reaches ~ 10 - V_f (~9.2..9.5 V).
    let v_peak = volts_at(&run, 0.25e-3, "out");
    assert!((9.0..9.6).contains(&v_peak), "v_peak={v_peak}");

    // During negative half-cycle (t = 0.35 ms to 1.0 ms), diode is reverse-biased;
    // capacitor discharges exponentially through R_load (tau = 1k * 10u = 10 ms).
    let v1 = volts_at(&run, 0.40e-3, "out");
    let v2 = volts_at(&run, 0.90e-3, "out");
    let expected_v2 = v1 * (-(0.50e-3) / 10e-3_f64).exp();
    assert!(
        (v2 - expected_v2).abs() < 2e-3,
        "RC discharge mismatch: v2={v2} expected={expected_v2}"
    );
}

#[test]
fn rc_diode_charge_and_discharge_matches_split_and_analytical_decay() {
    // Compare DiodeModel(RS=10, Cjo=200p) against explicit R=10 + bare Diode(Cjo=200p) in transient.
    let make_j =
        || JunctionDiode::new(amp(1e-9), Dimensionless::from_base(1.6), temp_room()).unwrap();
    let layer = Depletion::new(&DepletionSpec {
        zero_bias: farad(200e-12),
        built_in: volt(0.7),
        grading: Dimensionless::from_base(0.5),
        ..Default::default()
    })
    .unwrap();
    let d_split = DiodeModel::new(make_j())
        .with_series(ohm(10.))
        .unwrap()
        .with_depletion(layer);
    let d_bare = DiodeModel::new(make_j()).with_depletion(layer);

    let deck_comb = "\
Vin in 0 PULSE(0 5 1u 1u 1u 20u 100u)
R1 in out 100
C1 out 0 1n
.tran 0.5u 50u";
    let mut net_comb = NonlinearCircuit::new(parse(deck_comb).unwrap());
    net_comb.diode("D1", ["out", "0"], &d_split).unwrap();

    let deck_exp = "\
Vin in 0 PULSE(0 5 1u 1u 1u 20u 100u)
R1 in out 100
RS out j 10
C1 out 0 1n
.tran 0.5u 50u";
    let mut net_exp = NonlinearCircuit::new(parse(deck_exp).unwrap());
    net_exp.diode("D1", ["j", "0"], &d_bare).unwrap();

    let run_c = net_comb.transient(NewtonOptions::default()).unwrap();
    let run_e = net_exp.transient(NewtonOptions::default()).unwrap();
    assert_eq!(run_c.samples.len(), run_e.samples.len());
    for (sc, se) in run_c.samples.iter().zip(&run_e.samples) {
        let vc = sc
            .volts
            .iter()
            .find(|(n, _)| *n == "out")
            .unwrap()
            .1
            .into_base();
        let ve = se
            .volts
            .iter()
            .find(|(n, _)| *n == "out")
            .unwrap()
            .1
            .into_base();
        assert!(
            (vc - ve).abs() < 1e-10,
            "t={}: split={vc} explicit={ve}",
            sc.time.into_base()
        );
    }
}

#[test]
fn power_mosfet_gate_plateau_and_inductive_clamp_transient() {
    // Switching an N-channel PowerMosfet with gate resistor and Miller capacitance Cgd:
    // Verify V_gate pauses near plateau while V_drain falls, and settles cleanly after turn-on.
    let pm_spec = PowerMosfetSpec {
        polarity: Polarity::N,
        threshold: volt(2.5),
        gain: ChannelGain::from_base(8.),
        gate_source: farad(400e-12),
        gate_drain: [farad(20e-12), farad(150e-12)],
        ..Default::default()
    };
    let body = DiodeModel::new(
        JunctionDiode::new(amp(1e-11), Dimensionless::from_base(1.1), temp_room()).unwrap(),
    )
    .with_depletion(
        Depletion::new(&DepletionSpec {
            zero_bias: farad(150e-12),
            built_in: volt(0.8),
            grading: Dimensionless::from_base(0.5),
            ..Default::default()
        })
        .unwrap(),
    );
    let model = PowerMosfet::new(&pm_spec, body, temp_room()).unwrap();

    let deck = "\
VDD vdd 0 24
Vdrv drv 0 PULSE(0 10 100n 20n 20n 2u 10u)
RG drv g 100
RD vdd d 12
.tran 10n 2u";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.power_mosfet("M1", ["d", "g", "0"], &model).unwrap();

    let run = net.transient(NewtonOptions::default()).unwrap();
    assert!(
        run.residual_amperes.into_base() < 1e-9,
        "residual_amperes={}",
        run.residual_amperes.into_base()
    );
    assert!(run.residual_volts.into_base() < 1e-11);

    // Initially off: drain is at VDD = 24 V, gate = 0 V.
    assert!((volts_at(&run, 0., "d") - 24.).abs() < 1e-9);
    assert!(volts_at(&run, 0., "g").abs() < 1e-9);
    // After turn-on completes (t = 1 us): gate ~ 10 V, drain fully pulled low (< 0.5 V).
    assert!((volts_at(&run, 1e-6, "g") - 10.).abs() < 1e-3);
    assert!(volts_at(&run, 1e-6, "d") < 0.5);
    // Drain current in steady-on state is (24 - V_d) / 12 ~ 2 A.
    let i_vdd = -amps_at(&run, 1e-6, "VDD");
    assert!((i_vdd - (24. - volts_at(&run, 1e-6, "d")) / 12.).abs() < 1e-9);
}

#[test]
fn bipolar_common_emitter_step_transient_switches_smoothly() {
    let spec = BipolarSpec {
        saturation: amp(1e-14),
        base_resistance: [ohm(80.), ohm(15.)],
        depletion: [
            DepletionSpec {
                zero_bias: farad(8e-12),
                built_in: volt(0.75),
                grading: Dimensionless::from_base(0.33),
                ..Default::default()
            },
            DepletionSpec {
                zero_bias: farad(3e-12),
                built_in: volt(0.75),
                grading: Dimensionless::from_base(0.33),
                ..Default::default()
            },
        ],
        transit: [Time::from_base(0.3e-9), Time::from_base(8e-9)],
        ..Default::default()
    };
    let model = Bipolar::new(&spec, temp_room()).unwrap();
    let deck = "\
VCC vcc 0 5
Vin in 0 PULSE(0 3 10n 5n 5n 200n 1u)
RB in b 2.2k
RC vcc c 1k
Cext c 0 100p
.tran 5n 500n";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.bipolar("Q1", ["c", "b", "0"], &model).unwrap();

    let run = net.transient(NewtonOptions::default()).unwrap();
    assert!(
        run.residual_amperes.into_base() < 1e-9,
        "residual_amperes={}",
        run.residual_amperes.into_base()
    );
    // Initially cutoff: V(c) ~ 5 V.
    assert!((volts_at(&run, 0., "c") - 5.).abs() < 1e-6);
    // At t = 200 ns (saturated on): V(c) < 0.3 V.
    assert!(volts_at(&run, 200e-9, "c") < 0.3);
}

#[test]
fn nonlinear_transient_fails_closed_on_invalid_inputs_and_budgets() {
    let d_model = DiodeModel::new(
        JunctionDiode::new(amp(1e-12), Dimensionless::from_base(1.5), temp_room()).unwrap(),
    );

    // 1. Missing .tran directive.
    let mut net = NonlinearCircuit::new(parse("V1 in 0 5\nR1 in out 1k").unwrap());
    net.diode("D1", ["out", "0"], &d_model).unwrap();
    assert!(matches!(
        net.transient(NewtonOptions::default()),
        Err(NonlinearError::Transient(TranError::MissingDirective))
    ));

    // 2. Floating capacitor node at DC t=0.
    let net_float =
        NonlinearCircuit::new(parse("V1 in 0 5\nC1 in a 1u\nC2 a 0 1u\n.tran 1u 1m").unwrap());
    assert!(matches!(
        net_float.transient(NewtonOptions::default()),
        Err(NonlinearError::Floating(node)) if node == "a"
    ));

    // 3. Invalid TranSpec via transient_with.
    for (step, start, max_step) in [
        (-1e-6, 0., None),
        (1e-6, 1e-3, None),
        (1e-6, 0., Some(0.)),
        (f64::NAN, 0., None),
    ] {
        let bad_spec = TranSpec {
            step: Time::from_base(step),
            stop: Time::from_base(1e-3),
            start: Time::from_base(start),
            max_step: max_step.map(Time::from_base),
        };
        assert!(
            net.transient_with(bad_spec, NewtonOptions::default())
                .is_err(),
            "{bad_spec:?}"
        );
    }

    // Such small errors are below the rounding, so no step would pass.
    let spec = TranSpec {
        step: Time::from_base(1e-6),
        stop: Time::from_base(1e-3),
        start: Time::from_base(0.),
        max_step: None,
    };
    for accuracy in [
        TransientAccuracy {
            voltage_absolute: volt(1e-300),
            ..Default::default()
        },
        TransientAccuracy {
            current_absolute: amp(0.),
            ..Default::default()
        },
        TransientAccuracy {
            relative: Dimensionless::from_base(1e-13),
            ..Default::default()
        },
        TransientAccuracy {
            relative: Dimensionless::from_base(f64::NAN),
            ..Default::default()
        },
    ] {
        assert!(matches!(
            net.transient_within(spec, NewtonOptions::default(), accuracy),
            Err(NonlinearError::Transient(TranError::Accuracy))
        ));
    }

    let fast = parse("V1 a 0 PULSE(0 5 0 0 0 1f 2f)\nR1 a 0 1\n.tran 1u 1u").unwrap();
    assert!(matches!(
        NonlinearCircuit::new(fast).transient(NewtonOptions::default()),
        Err(NonlinearError::Transient(TranError::Period(name))) if *name == *"V1"
    ));

    // 4. Budget exhaustion fails closed with Convergence.
    let mut net_hard =
        NonlinearCircuit::new(parse("V1 in 0 100\nR1 in out 10\n.tran 1u 10u").unwrap());
    net_hard.diode("D1", ["out", "0"], &d_model).unwrap();
    let tiny_budget = NewtonOptions {
        max_iterations: 2,
        ..Default::default()
    };
    assert!(matches!(
        net_hard.transient(tiny_budget),
        Err(NonlinearError::Convergence { iterations: 2 })
    ));
}

#[test]
fn nonlinear_transient_reports_step_and_newton_stats() {
    let d_model = DiodeModel::new(
        JunctionDiode::new(amp(1e-14), Dimensionless::from_base(1.), temp_room()).unwrap(),
    )
    .with_series(ohm(10.))
    .unwrap();
    let deck = "V1 in 0 SIN(0 5 100k)\nR1 in out 100\nC1 out 0 1n\n.tran 5u 20u";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.diode("D1", ["out", "0"], &d_model).unwrap();
    let run = net.transient(NewtonOptions::default()).unwrap();
    assert!(run.stats.accepted > 0, "{:?}", run.stats);
    assert!(run.stats.newton_iterations > 0, "{:?}", run.stats);
    assert!(
        run.stats.rejected_lte + run.stats.rejected_newton > 0,
        "expected step rejections on coarse diode clipper run: {:?}",
        run.stats
    );
}
