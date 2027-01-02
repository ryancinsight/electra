//! Lines and measured n-ports in noise, harmonic balance, transfer function, sensitivity and
//! distortion analyses.
use aequitas::systems::si::constants::BOLTZMANN_CONSTANT;
use aequitas::systems::si::quantities::Angle;
use electra_ac::touchstone::Touchstone2P;
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{
    AcExcitation, HarmonicBalancePoint, HarmonicBalanceSpec, HbExcitation, NewtonOptions,
    NoiseSpec, NonlinearCircuit, SensitivityResult, TouchstoneNPortSpec, TransientAccuracy,
    TwoToneHbSpec,
};
use electra_circuit::semiconductor::ThermodynamicTemperature;
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, NonlinearDeck, parse,
    parse_nonlinear,
};
use std::f64::consts::TAU;

const WARM: f64 = 300.;

/// Noise of `out` and what an equilibrium at one temperature asks for, `4 k T Re Z`.
fn noise_and_equilibrium(net: &NonlinearCircuit<'_>, hertz: f64) -> (f64, f64, Vec<String>) {
    let frequency = Frequency::from_base(hertz);
    let spec = NoiseSpec {
        output_positive: "out".into(),
        output_negative: None,
        input_source: None,
        temperature: ThermodynamicTemperature::from_base(WARM),
    };
    let signal = net.small_signal(NewtonOptions::default()).unwrap();
    let noise = signal.noise_sweep(&spec, &[frequency]).unwrap();
    let point = &noise.points[0];
    let amount = ElectricCurrent::from_base(Complex64::new(1., 0.));
    let signal = signal
        .with_source("I1", AcExcitation::Current(amount))
        .unwrap();
    let response = signal.solve(frequency).unwrap();
    let ohms = response.voltage("out").unwrap().into_base().re;
    let boltzmann = BOLTZMANN_CONSTANT.as_base();
    let names = point.contributions.iter().map(|(name, _)| name.clone());
    (
        point.output.into_base(),
        4. * boltzmann * WARM * ohms,
        names.collect(),
    )
}

#[test]
fn warm_lines_have_the_noise_of_an_equilibrium() {
    // A lossy line, one without losses and one between floating ends.
    let deck = parse_nonlinear(
        "* lines\n.model lossy LTRA(R=12 L=250n G=2m C=100p LEN=1.5)\n\
         .model cable LTRA(R=3 L=400n G=0 C=90p LEN=4)\n\
         I1 0 out 0\nRs a 0 20\nO1 a 0 b 0 lossy\nC1 b 0 10p\nT1 b 0 c 0 Z0=75 TD=3n\n\
         R2 c d 7\nO2 d 0 out e cable\nR3 e 0 30\n.end",
    )
    .unwrap();
    let net = deck.build().unwrap();
    for hertz in [0., 1e3, 3e6, 41e6, 1.3e9] {
        let (found, want, names) = noise_and_equilibrium(&net, hertz);
        assert!((found / want - 1.).abs() < 1e-9, "{hertz}: {found} {want}");
        assert!(
            names.iter().any(|name| name.eq_ignore_ascii_case("O1:th")),
            "{names:?}"
        );
        assert!(
            !names
                .iter()
                .any(|name| name.contains('#') || name.starts_with('T'))
        );
    }
}

/// Waves that pass from the first to the second port only, as in an isolator, and a little back
/// into the first.
fn isolator() -> TouchstoneNPortSpec {
    let value = |re, im| Complex64::new(re, im);
    let matrix = |turn: f64| {
        [
            [value(0.1, 0.05 * turn), value(0., 0.)],
            [value(0.7, -0.4 * turn), value(0.2, 0.)],
        ]
    };
    let points =
        [(0., 0.), (1e5, 1.), (1e9, 1.)].map(|(at, turn)| (Frequency::from_base(at), matrix(turn)));
    let data = Touchstone2P {
        reference: ElectricalImpedance::from_base(50.),
        points: points.to_vec(),
    };
    TouchstoneNPortSpec::from_2p(data).unwrap()
}

#[test]
fn warm_ports_have_the_noise_of_an_equilibrium() {
    let circuit =
        parse("* port\nI1 0 out 0\nR1 in 0 20\nR2 out 0 220\nC1 out in 3p\n.end").unwrap();
    let mut net = NonlinearCircuit::new(circuit);
    net.touchstone_nport("N1", &[("in", "0"), ("out", "0")], isolator())
        .unwrap();
    for hertz in [1e6, 2e8] {
        let (found, want, names) = noise_and_equilibrium(&net, hertz);
        assert!((found / want - 1.).abs() < 1e-9, "{hertz}: {found} {want}");
        assert!(names.iter().any(|name| name == "N1:th"), "{names:?}");
    }
}

fn deck(text: &str) -> NonlinearDeck {
    parse_nonlinear(text).unwrap()
}

#[test]
fn direct_currents_pass_lines() {
    // 12 Ω/m over 1.5 m without shunt losses is a resistor of 18 Ω.
    let line = deck(
        "* line\n.model lossy LTRA(R=12 L=250n G=0 C=100p LEN=1.5)\nV1 a 0 1\nR1 a b 10\n\
         O1 b 0 c 0 lossy\nT1 c 0 out 0 Z0=50 TD=2n\nR2 out 0 72\n.tf V(out) V1\n.sens V(out)\n.end",
    );
    let found = line.run_tf(NewtonOptions::default()).unwrap();
    let gain = found.transfer_function.voltage_gain().unwrap().into_base();
    assert!((gain - 0.72).abs() < 1e-12, "{gain}");
    assert!((found.input_resistance.into_base() - 100.).abs() < 1e-9);
    assert!((found.output_resistance.into_base() - 20.16).abs() < 1e-9);
    let SensitivityResult::Dc(found) = line.run_sens(NewtonOptions::default()).unwrap() else {
        panic!("no direct currents");
    };
    let of = |name: &str| {
        let entry = found
            .entries
            .iter()
            .find(|entry| entry.part_name.eq_ignore_ascii_case(name));
        entry.unwrap().sensitivity
    };
    assert!((of("R1") + 0.0072).abs() < 1e-12);
    assert!((of("R2") - 0.0028).abs() < 1e-12);
}

#[test]
fn sensitivities_beside_a_line_are_slopes() {
    let text = |ohms: f64, farads: f64| {
        format!(
            "* slopes\n.model lossy LTRA(R=12 L=250n G=2m C=100p LEN=1.5)\nV1 a 0 DC 0 AC 1\n\
             R1 a b {ohms:e}\nO1 b 0 c 0 lossy\nC1 c 0 {farads:e}\nT1 c 0 out 0 Z0=75 TD=3n\n\
             R2 out 0 33\n.sens V(out) AC lin 1 47meg 47meg\n.end"
        )
    };
    let run = |ohms, farads| {
        let run = deck(&text(ohms, farads)).run_sens(NewtonOptions::default());
        let SensitivityResult::Ac(points) = run.unwrap() else {
            panic!("no alternating currents");
        };
        points.into_iter().next().unwrap()
    };
    let (ohms, farads, part) = (40., 20e-12, 1e-4);
    let found = run(ohms, farads);
    let rise = |high: Complex64, low: Complex64, of: f64| (high - low) / (2. * part * of);
    let of = |r, c| run(r, c).output_phasor;
    let slopes = [
        (
            "R1",
            rise(
                of(ohms * (1. + part), farads),
                of(ohms * (1. - part), farads),
                ohms,
            ),
        ),
        (
            "C1",
            rise(
                of(ohms, farads * (1. + part)),
                of(ohms, farads * (1. - part)),
                farads,
            ),
        ),
    ];
    for (name, want) in slopes {
        let entry = found
            .entries
            .iter()
            .find(|entry| entry.part_name.eq_ignore_ascii_case(name));
        let error = (entry.unwrap().sensitivity - want).norm() / want.norm();
        assert!(error < 1e-7, "{name} {error}");
    }
}

#[test]
fn a_matched_line_delays_every_product_of_a_diode() {
    // Seen from the diode, a matched line is the source behind its resistance, later by 3.7 ns.
    let text = |line: &str| {
        format!(
            "* products\n.model D1 D(IS=1e-12 CJO=2p TT=1n)\nV1 a 0 DC 0.6 AC 1 DISTOF1 1m DISTOF2 1m\n\
             R1 a in 50\n{line}\nD1 out 0 D1\n.disto lin 1 31meg 31meg 1.3\n.end"
        )
    };
    let run = |line: &str| {
        let points = deck(&text(line))
            .run_disto(NewtonOptions::default())
            .unwrap();
        points.into_iter().next().unwrap()
    };
    let with = run("T1 in 0 out 0 Z0=50 TD=3.7n");
    let without = run("V2 in out 0");
    let value = |found: Option<ElectricPotential<Complex64>>| found.unwrap().into_base();
    // The products at differences are reported at positive frequencies.
    let products = [
        (
            1.,
            value(with.fundamental_node("out")),
            value(without.fundamental_node("out")),
        ),
        (
            2.,
            value(with.hd2_node("out")),
            value(without.hd2_node("out")),
        ),
        (
            3.,
            value(with.hd3_node("out")),
            value(without.hd3_node("out")),
        ),
        (
            2.3,
            value(with.sim2_node("out")),
            value(without.sim2_node("out")),
        ),
        (
            0.3,
            value(with.dim2_node("out")),
            value(without.dim2_node("out")),
        ),
        (
            0.7,
            value(with.dim3_node("out")),
            value(without.dim3_node("out")),
        ),
    ];
    for (times, found, plain) in products {
        let want = plain * Complex64::from_polar(1., -TAU * times * 31e6 * 3.7e-9);
        assert!(plain.norm() > 0.);
        assert!(
            (found - want).norm() < 1e-6 * want.norm(),
            "{times}: {found} {want}"
        );
    }
}

/// A diode at the end of `middle`, which leads from `in` to `out`, behind 50 Ω.
fn rectifier(middle: &str) -> NonlinearDeck {
    deck(&format!(
        "* rectifier\n.model D1 D(IS=1e-12 CJO=2p TT=1n)\nV1 a 0 0\nR1 a in 50\n{middle}\n\
         D1 out 0 D1\nR2 out 0 400\n.end"
    ))
}

const PLAIN: &str = "V2 in out 0";

fn one_tone(net: &NonlinearCircuit<'_>, harmonics: usize, phase: f64) -> HarmonicBalancePoint {
    let spec = HarmonicBalanceSpec {
        fundamental: Frequency::from_base(20e6),
        harmonics,
        source: "V1".into(),
        excitation: HbExcitation::Voltage {
            dc: ElectricPotential::from_base(0.3),
            amplitude: ElectricPotential::from_base(1.),
            phase: Angle::from_base(phase),
        },
        max_iterations: 200,
        tolerance: Dimensionless::from_base(1e-10),
    };
    net.harmonic_balance(&spec, NewtonOptions::default())
        .unwrap()
}

#[test]
fn a_matched_line_delays_every_harmonic() {
    let plain = rectifier(PLAIN);
    let line = rectifier("T1 in 0 out 0 Z0=50 TD=3.7n");
    // The same line between ends that do not share the reference.
    let apart = rectifier("T1 in 0 up down Z0=50 TD=3.7n\nV2 up out 0\nV3 down 0 0");
    let plain = one_tone(&plain.build().unwrap(), 12, 0.4);
    for line in [line, apart] {
        let found = one_tone(&line.build().unwrap(), 12, 0.4);
        for k in 0..=12 {
            let [found, plain] = [&found, &plain].map(|point| point.harmonic("out", k).unwrap());
            let turn = -TAU * 20e6 * 3.7e-9 * k as f64;
            let want = plain.into_base() * Complex64::from_polar(1., turn);
            assert!(
                (found.into_base() - want).norm() < 1e-8,
                "{k}: {found:?} {want}"
            );
        }
    }
}

#[test]
fn a_line_with_losses_has_the_harmonics_of_its_transient() {
    let text = "* losses\n.model lossy LTRA(R=12 L=250n G=0 C=100p LEN=1.5)\n\
                .model D1 D(IS=1e-12 CJO=2p)\nV1 a 0 SIN(0.3 1 20meg)\nR1 a in 20\n\
                O1 in 0 out 0 lossy\nD1 out 0 D1\nR2 out 0 400\n.tran 0.5n 400n\n.end";
    let run = deck(text).transient(NewtonOptions::default(), TransientAccuracy::default());
    let run = run.unwrap();
    // One period of 100 samples at the end.
    let samples = &run.samples[run.samples.len() - 100..];
    let text = text.replace("SIN(0.3 1 20meg)", "0");
    let found = one_tone(&deck(&text).build().unwrap(), 20, -TAU / 4.);
    for k in 0..=3 {
        let sum: Complex64 = samples
            .iter()
            .map(|sample| {
                let volts = sample.volts.get("out").unwrap().into_base();
                let angle = -TAU * 20e6 * k as f64 * sample.time.into_base();
                Complex64::from_polar(volts, angle)
            })
            .sum();
        let want = sum * if k == 0 { 0.01 } else { 0.02 };
        let found = found.harmonic("out", k).unwrap().into_base();
        assert!((found - want).norm() < 2e-3, "{k}: {found} {want}");
    }
}

#[test]
fn a_matched_line_delays_both_tones_and_their_differences() {
    let run = |middle: &str| {
        let spec = TwoToneHbSpec {
            source: "V1".into(),
            f1: Frequency::from_base(20e6),
            f2: Frequency::from_base(33e6),
            max_order: 5,
            dc: ElectricPotential::from_base(0.3),
            amp1: ElectricPotential::from_base(0.3),
            amp2: ElectricPotential::from_base(0.2),
            max_iterations: 200,
            tolerance: Dimensionless::from_base(1e-10),
        };
        let deck = rectifier(middle);
        let net = deck.build().unwrap();
        net.two_tone_harmonic_balance(&spec, NewtonOptions::default())
            .unwrap()
    };
    let (plain, found) = (run(PLAIN), run("T1 in 0 out 0 Z0=50 TD=3.7n"));
    for (a, b) in [
        (0, 0),
        (1, 0),
        (0, 1),
        (1, -1),
        (2, -1),
        (2, 1),
        (1, -2),
        (3, -2),
    ] {
        let [found, plain] = [&found, &plain].map(|point| point.tone("out", a, b).unwrap());
        let hertz = f64::from(a) * 20e6 + f64::from(b) * 33e6;
        let want = plain.into_base() * Complex64::from_polar(1., -TAU * hertz * 3.7e-9);
        assert!(
            (found.into_base() - want).norm() < 1e-8,
            "{a} {b}: {found:?} {want}"
        );
    }
}

#[test]
fn a_measured_pad_is_its_resistors_to_every_harmonic() {
    // A pad of 6 dB for 50 Ω: two resistors of 50/3 Ω in series and 200/3 Ω between them.
    let pad = rectifier(
        "R3 in m 16.666666666666668\nR4 m out 16.666666666666668\nR5 m 0 66.66666666666667",
    );
    let want = one_tone(&pad.build().unwrap(), 12, 0.4);
    let circuit = rectifier("R3 in 0 1g\nR4 out 0 1g");
    let mut net = circuit.build().unwrap();
    let [none, half] = [0., 0.5].map(|re| Complex64::new(re, 0.));
    let points = [0., 1e9].map(|at| (Frequency::from_base(at), [[none, half], [half, none]]));
    let data = Touchstone2P {
        reference: ElectricalImpedance::from_base(50.),
        points: points.to_vec(),
    };
    let spec = TouchstoneNPortSpec::from_2p(data).unwrap();
    net.touchstone_nport("N1", &[("in", "0"), ("out", "0")], spec)
        .unwrap();
    let found = one_tone(&net, 12, 0.4);
    for k in 0..=12 {
        let [found, want] =
            [&found, &want].map(|point| point.harmonic("out", k).unwrap().into_base());
        assert!((found - want).norm() < 1e-7, "{k}: {found} {want}");
    }
}
