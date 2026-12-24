//! Transfer curves of circuits with diodes and transistors against ngspice 42.
//!
//! The linear cards come from the decks in `examples/nonlinear` that also write the
//! references, so both programs solve the same circuit.
use electra_circuit::nonlinear::{NewtonOptions, NonlinearCircuit, NonlinearError};
use electra_circuit::semiconductor::{
    Bipolar, BipolarSpec, ChannelGain, DiodeModel, JunctionDiode, Mosfet, MosfetSpec, PerVolt,
    Polarity, PowerMosfet, PowerMosfetSpec, SaturationLaw,
};
use electra_circuit::{
    Circuit, ElectricConductance, LinearSweep, MnaError, SourceValue, SweepRange, parse,
};
mod ngspice;
use ngspice::{ampere, kelvin, number, ohm, volt};

/// Default transistor whose data hold at the temperature that ngspice sees as 27 °C.
fn room() -> BipolarSpec {
    BipolarSpec {
        law: SaturationLaw {
            reference: kelvin(27.),
            ..SaturationLaw::silicon()
        },
        ..Default::default()
    }
}

/// Linear parts of an ngspice deck, with its sweep.
fn linear(deck: &str) -> Circuit {
    let cards = deck.lines().skip(1).filter(|line| {
        let kind = line.as_bytes().first().map(u8::to_ascii_uppercase);
        kind.is_some_and(|kind| b"RVIE".contains(&kind))
    });
    let sweep = deck.lines().find(|line| line.starts_with("dc ")).unwrap();
    parse(&format!(
        "{}\n.{sweep}",
        cards.collect::<Vec<_>>().join("\n")
    ))
    .unwrap()
}

/// Run the sweep of a deck and return the largest difference for each column. A column is
/// the voltage of a node or the current of a source.
fn compare<const N: usize>(
    net: &NonlinearCircuit,
    leakage: f64,
    reference: &str,
    columns: [&str; N],
) -> [f64; N] {
    let options = NewtonOptions {
        leakage: ElectricConductance::from_base(leakage),
        ..Default::default()
    };
    let mut sweep = net.dc_sweep(options).unwrap();
    let mut worst = [0_f64; N];
    let mut points = reference.lines();
    let mut iterations = 0;
    while let Some(sample) = sweep.next_point().unwrap() {
        let row: Vec<f64> = points
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        let applied = match sample.excitation {
            SourceValue::Voltage(v) => v.into_base(),
            SourceValue::Current(i) => i.into_base(),
        };
        assert!((applied - row[0]).abs() < 1e-9, "{applied} {}", row[0]);
        let point = sample.result;
        iterations += point.linear.iterations;
        for ((worst, column), want) in worst.iter_mut().zip(columns).zip(&row[1..]) {
            let got = point.voltage(column).map_or_else(
                || {
                    let mut currents = point.linear.probes.amperes.iter();
                    currents
                        .find(|(name, _)| *name == column)
                        .unwrap()
                        .1
                        .into_base()
                },
                |v| v.into_base(),
            );
            *worst = worst.max((got - want).abs());
        }
    }
    assert!(points.next().is_none());
    println!("largest differences {worst:?} with {iterations} iterations");
    worst
}

macro_rules! deck {
    ($name:literal, $kind:literal) => {
        include_str!(concat!("../../../examples/nonlinear/", $name, $kind))
    };
}

fn below<const N: usize>(worst: [f64; N], limits: [f64; N]) {
    for (worst, limit) in worst.into_iter().zip(limits) {
        assert!(worst < limit, "{worst} {limit}");
    }
}

#[test]
fn two_stage_amplifier() {
    let small = BipolarSpec {
        saturation: ampere(6.7e-15),
        gain: [number(416.), number(0.74)],
        emission: [number(1.01), number(1.)],
        early: [volt(74.), volt(20.)],
        knee: [ampere(67e-3), ampere(0.1)],
        leakage: [ampere(6.7e-15), ampere(2e-12)],
        leakage_emission: [number(1.26), number(1.9)],
        base_resistance: [ohm(30.), ohm(8.)],
        collector_resistance: ohm(1.),
        emitter_resistance: ohm(0.2),
        ..room()
    };
    let large = BipolarSpec {
        polarity: Polarity::P,
        saturation: ampere(1.4e-15),
        gain: [number(200.), number(4.98)],
        early: [volt(116.), volt(30.)],
        knee: [ampere(80e-3), ampere(f64::INFINITY)],
        leakage: [ampere(1e-15), ampere(0.)],
        leakage_emission: [number(1.36), number(2.)],
        base_resistance: [ohm(10.), ohm(3.)],
        crowding: ampere(50e-6),
        collector_resistance: ohm(2.5),
        emitter_resistance: ohm(0.1),
        ..room()
    };
    let [small, large] = [small, large].map(|spec| Bipolar::new(&spec, kelvin(27.)).unwrap());
    let mut net = NonlinearCircuit::new(linear(deck!("amplifier", ".cir")));
    net.bipolar("Q1", ["mid", "base", "lead"], &small).unwrap();
    net.bipolar("Q2", ["out", "mid", "top"], &large).unwrap();
    let columns = ["base", "lead", "mid", "top", "out", "VCC"];
    let worst = compare(&net, 1e-15, deck!("amplifier", ".dat"), columns);
    below(worst, [1e-9, 1e-9, 1e-8, 1e-8, 1e-8, 1e-11]);

    // The currents of the devices balance at their nodes.
    let point = net.operating_point(NewtonOptions::default()).unwrap();
    let [collector, base, emitter] = point.device("q1").unwrap() else {
        panic!("three terminals");
    };
    let sum = (*collector + *base + *emitter).into_base();
    assert!(sum.abs() < 1e-15);
    let load = point.voltage("out").unwrap().into_base() / 1500.;
    assert!((point.device("Q2").unwrap()[0].into_base() + load).abs() < 1e-11);
    assert_eq!(point.devices().count(), 2);
    assert!(point.voltage("Q1#base").is_some());
}

#[test]
fn differential_pair() {
    let n = BipolarSpec {
        saturation: ampere(1e-15),
        gain: [number(150.), number(2.)],
        early: [volt(90.), volt(f64::INFINITY)],
        knee: [ampere(20e-3), ampere(f64::INFINITY)],
        base_resistance: [ohm(100.); 2],
        emitter_resistance: ohm(1.),
        ..room()
    };
    let p = BipolarSpec {
        polarity: Polarity::P,
        saturation: ampere(8e-16),
        gain: [number(70.), number(3.)],
        early: [volt(50.), volt(f64::INFINITY)],
        knee: [ampere(8e-3), ampere(f64::INFINITY)],
        collector_resistance: ohm(20.),
        ..room()
    };
    let [n, p] = [n, p].map(|spec| Bipolar::new(&spec, kelvin(27.)).unwrap());
    let mut net = NonlinearCircuit::new(linear(deck!("differential", ".cir")));
    for (name, nodes, model) in [
        ("Q1", ["left", "plus", "tail"], &n),
        ("Q2", ["out", "0", "tail"], &n),
        ("Q3", ["left", "left", "supply"], &p),
        ("Q4", ["out", "left", "supply"], &p),
        ("Q5", ["tail", "ref", "under"], &n),
        ("Q6", ["ref", "ref", "under"], &n),
    ] {
        net.bipolar(name, nodes, model).unwrap();
    }
    let worst = compare(
        &net,
        1e-15,
        deck!("differential", ".dat"),
        ["tail", "out", "VCC"],
    );
    below(worst, [1e-8, 1e-6, 1e-11]);
}

#[test]
fn inverter() {
    let n = MosfetSpec {
        threshold: volt(0.8),
        gain: ChannelGain::from_base(180e-6),
        modulation: PerVolt::from_base(0.05),
        body: volt(0.16),
        surface: volt(0.7),
        junctions: [ampere(1e-15); 2],
        reference: kelvin(27.),
        ..Default::default()
    };
    let p = MosfetSpec {
        polarity: Polarity::P,
        threshold: volt(0.9),
        gain: ChannelGain::from_base(175e-6),
        modulation: PerVolt::from_base(0.07),
        body: volt(0.25),
        ..n
    };
    let [n, p] = [n, p].map(|spec| Mosfet::new(&spec, kelvin(27.)).unwrap());
    let mut net = NonlinearCircuit::new(linear(deck!("inverter", ".cir")));
    net.mosfet("M1", ["out", "in", "0", "0"], &n).unwrap();
    net.mosfet("M2", ["out", "in", "supply", "supply"], &p)
        .unwrap();
    let worst = compare(&net, 1e-12, deck!("inverter", ".dat"), ["out", "VDD"]);
    below(worst, [1e-6, 1e-10]);
}

fn silicon(saturation: f64, emission: f64) -> JunctionDiode {
    JunctionDiode::new(ampere(saturation), number(emission), kelvin(27.)).unwrap()
}

#[test]
fn diode_bridge() {
    let model = DiodeModel::new(silicon(5e-9, 1.8))
        .with_series(ohm(0.03))
        .unwrap();
    let mut net = NonlinearCircuit::new(linear(deck!("bridge", ".cir")));
    for (name, nodes) in [
        ("D1", ["a", "p"]),
        ("D2", ["0", "p"]),
        ("D3", ["m", "a"]),
        ("D4", ["m", "0"]),
    ] {
        net.diode(name, nodes, &model).unwrap();
    }
    let worst = compare(&net, 1e-12, deck!("bridge", ".dat"), ["p", "m", "VS"]);
    below(worst, [1e-7, 1e-7, 1e-8]);
}

#[test]
fn breakdown_regulator() {
    let zener = silicon(1e-14, 1.1).with_breakdown(volt(5.6), ampere(5e-3), number(1.5));
    let zener = DiodeModel::new(zener.unwrap())
        .with_series(ohm(4.))
        .unwrap();
    let spec = BipolarSpec {
        saturation: ampere(5e-14),
        gain: [number(90.), number(1.)],
        early: [volt(60.), volt(f64::INFINITY)],
        knee: [ampere(1.), ampere(f64::INFINITY)],
        base_resistance: [ohm(5.); 2],
        emitter_resistance: ohm(0.05),
        ..room()
    };
    let follower = Bipolar::new(&spec, kelvin(27.)).unwrap();
    let mut net = NonlinearCircuit::new(linear(deck!("regulator", ".cir")));
    net.diode("D1", ["0", "ref"], &zener).unwrap();
    net.bipolar("Q1", ["in", "ref", "out"], &follower).unwrap();
    let worst = compare(
        &net,
        1e-15,
        deck!("regulator", ".dat"),
        ["ref", "out", "VIN"],
    );
    below(worst, [1e-8, 1e-8, 1e-9]);
}

/// Breakdown diodes far beyond their voltage behind small resistors. The slope of the ideal
/// breakdown current leaves the range of numbers on the way to these solutions.
#[test]
fn breakdown_diodes_behind_small_resistors() {
    for (breakdown, series) in [(3.3, 2.), (5.1, 10.), (12., 0.5)] {
        let part = silicon(1e-14, 1.).with_breakdown(volt(breakdown), ampere(5e-3), number(1.));
        let zener = DiodeModel::new(part.unwrap())
            .with_series(ohm(series))
            .unwrap();
        for resistance in [0.1, 1., 47.] {
            let deck = format!("VIN in 0 0\nR1 in a {resistance}");
            let mut net = NonlinearCircuit::new(parse(&deck).unwrap());
            net.diode("D1", ["0", "a"], &zener).unwrap();
            for step in 0..200 {
                // Every point starts from rest.
                let supply = breakdown + 0.253 * f64::from(step);
                let range = LinearSweep {
                    start: volt(supply),
                    stop: volt(supply),
                    step: volt(1.),
                };
                let mut sweep = net
                    .sweep_source("VIN", SweepRange::Voltage(range), NewtonOptions::default())
                    .unwrap();
                let point = match sweep.next_point() {
                    Ok(point) => point.unwrap().result,
                    Err(error) => panic!("{breakdown} {resistance}: {error}"),
                };
                let across = point.voltage("a").unwrap().into_base();
                let current = (supply - across) / resistance;
                let ideal = across - series * current;
                assert!(
                    current >= 0. && ideal < breakdown + 0.3,
                    "{supply} {across}"
                );
            }
        }
    }
}

#[test]
fn half_bridge_in_both_directions() {
    let spec = PowerMosfetSpec {
        threshold: volt(3.1),
        gain: ChannelGain::from_base(45.),
        modulation: PerVolt::from_base(0.015),
        mobility: PerVolt::from_base(0.03),
        triode: number(0.7),
        transition: volt(0.12),
        drain_resistance: ohm(6e-3),
        source_resistance: ohm(2e-3),
        reference: kelvin(27.),
        ..Default::default()
    };
    let body = DiodeModel::new(silicon(4e-12, 1.08))
        .with_series(ohm(3e-3))
        .unwrap();
    let part = PowerMosfet::new(&spec, body, kelvin(27.)).unwrap();
    let mut net = NonlinearCircuit::new(linear(deck!("half-bridge", ".cir")));
    net.power_mosfet("M1", ["bus", "g1", "out"], &part).unwrap();
    net.power_mosfet("M2", ["out", "g2", "0"], &part).unwrap();
    let worst = compare(&net, 1e-12, deck!("half-bridge", ".dat"), ["out", "VBUS"]);
    below(worst, [1e-8, 1e-8]);
}

#[test]
fn logarithmic_amplifier() {
    let spec = BipolarSpec {
        saturation: ampere(2e-14),
        gain: [number(200.), number(1.)],
        leakage: [ampere(1e-14), ampere(0.)],
        emitter_resistance: ohm(0.5),
        ..room()
    };
    let model = Bipolar::new(&spec, kelvin(27.)).unwrap();
    let mut net = NonlinearCircuit::new(linear(deck!("logarithm", ".cir")));
    net.bipolar("Q1", ["sum", "0", "load"], &model).unwrap();
    let worst = compare(&net, 1e-12, deck!("logarithm", ".dat"), ["out", "sum"]);
    below(worst, [1e-8, 1e-10]);
}

/// Operating points that Newton's method reaches from rest, with a solution known in
/// closed form or by the balance of currents.
#[test]
fn hard_starts_converge() {
    // 200 ideal junctions in series share the voltage.
    let ideal = DiodeModel::new(silicon(1e-14, 1.));
    let mut chain = NonlinearCircuit::new(parse("V1 a 0 165\nR1 a n0 1k").unwrap());
    for k in 0..200 {
        let next = if k == 199 {
            "0".to_owned()
        } else {
            format!("n{}", k + 1)
        };
        chain
            .diode(&format!("D{k}"), [&format!("n{k}"), &next], &ideal)
            .unwrap();
    }
    let point = chain.operating_point(NewtonOptions::default()).unwrap();
    let top = point.voltage("n0").unwrap().into_base();
    let current = (165. - top) / 1e3;
    let each = ideal.at(volt(top / 200.)).unwrap().current.into_base();
    assert!((each / current - 1.).abs() < 1e-8);
    assert!((point.voltage("N100").unwrap().into_base() / top - 0.5).abs() < 1e-9);

    // A thousand amperes into an ideal junction, and a nanoampere.
    for current in [1e3, 1e-9] {
        let mut net =
            NonlinearCircuit::new(parse(&format!("I1 0 a {current}\nR1 a 0 1g")).unwrap());
        net.diode("D1", ["a", "0"], &ideal).unwrap();
        let point = net.operating_point(NewtonOptions::default()).unwrap();
        let v = point.voltage("a").unwrap().into_base();
        let sum = ideal.at(volt(v)).unwrap().current.into_base() + v * 1.001e-9;
        assert!((sum / current - 1.).abs() < 1e-9, "{current}");
    }

    // Far below the current tolerance the voltage still settles.
    for current in [1e-13, 1e-15] {
        let mut net = NonlinearCircuit::new(parse(&format!("I1 0 a {current}")).unwrap());
        let small = DiodeModel::new(silicon(1e-18, 1.));
        net.diode("D1", ["a", "0"], &small).unwrap();
        let bare = NewtonOptions {
            leakage: ElectricConductance::from_base(0.),
            ..Default::default()
        };
        let v = net.operating_point(bare).unwrap().voltage("a").unwrap();
        let got = small.at(v).unwrap().current.into_base();
        assert!((got / current - 1.).abs() < 1e-9, "{current} {got}");
    }

    // Two junctions block each other. Their leakage defines the node between them.
    let mut blocked = NonlinearCircuit::new(parse("V1 a 0 5").unwrap());
    blocked.diode("D1", ["m", "a"], &ideal).unwrap();
    blocked.diode("D2", ["m", "0"], &ideal).unwrap();
    let point = blocked.operating_point(NewtonOptions::default()).unwrap();
    let v = point.voltage("m").unwrap().into_base();
    let forward = ideal.at(volt(v)).unwrap().current.into_base() + 1e-12 * v;
    let reverse = 1e-14 + 1e-12 * (5. - v);
    assert!(
        (forward / reverse - 1.).abs() < 1e-3,
        "{v} {forward} {reverse}"
    );
}

/// A latch of two transistors has two stable states. The sweep of its input finds both,
/// with a transition at a different voltage on the way back.
#[test]
fn latch_shows_hysteresis() {
    let model = Bipolar::new(&room(), kelvin(27.)).unwrap();
    let deck = "VCC v 0 5\nVIN in 0 0\nRB in b1 10k\nR1 v c1 2.2k\nR2 v c2 1k\nRF c1 b2 4.7k\nRG b2 0 10k\nRE e 0 220";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.bipolar("Q1", ["c1", "b1", "e"], &model).unwrap();
    net.bipolar("Q2", ["c2", "b2", "e"], &model).unwrap();
    let switches = |from: f64, to: f64, step: f64| {
        let range = LinearSweep {
            start: volt(from),
            stop: volt(to),
            step: volt(step),
        };
        let mut sweep = net
            .sweep_source("VIN", SweepRange::Voltage(range), NewtonOptions::default())
            .unwrap();
        let (mut last, mut at) = (None::<f64>, f64::NAN);
        while let Some(sample) = sweep.next_point().unwrap() {
            let out = sample.result.voltage("c2").unwrap().into_base();
            let SourceValue::Voltage(input) = sample.excitation else {
                panic!("voltage sweep");
            };
            if last.is_some_and(|last| (out - last).abs() > 1.) {
                at = input.into_base();
            }
            last = Some(out);
        }
        at
    };
    let (up, down) = (switches(0., 3., 0.02), switches(3., 0., -0.02));
    assert!(up > 1.4 && up < 2.2, "{up}");
    assert!(down > 0.9 && down < up - 0.1, "{down}");
}

#[test]
fn failures_name_their_cause() {
    let ideal = DiodeModel::new(silicon(1e-14, 1.));
    let net = |deck: &str| NonlinearCircuit::new(parse(deck).unwrap());
    let solve = |net: &NonlinearCircuit| net.operating_point(NewtonOptions::default()).err();

    let mut twice = net("V1 a 0 1\nR1 a b 1k");
    twice.diode("D1", ["b", "0"], &ideal).unwrap();
    for name in ["d1", "r1"] {
        let error = twice.diode(name, ["b", "0"], &ideal).unwrap_err();
        assert_eq!(error.to_string(), format!("duplicate element name {name}"));
    }
    assert!(solve(&twice).is_none());

    // The base of this transistor hangs on the gate of another one.
    let part = Mosfet::new(&MosfetSpec::default(), kelvin(27.)).unwrap();
    let mut open = net("V1 a 0 1");
    open.mosfet("M1", ["a", "gate", "0", "0"], &part).unwrap();
    assert!(matches!(solve(&open), Some(NonlinearError::Floating(node)) if node == "gate"));

    // No finite current satisfies an ideal junction with 30 V across it.
    let mut shorted = net("V1 a 0 30");
    shorted.diode("D1", ["a", "0"], &ideal).unwrap();
    assert!(matches!(
        solve(&shorted),
        Some(NonlinearError::Convergence { .. })
    ));

    // The gain of one leaves the voltage of node b open.
    let mut loose = net("V1 a 0 1\nR1 a c 1k\nE1 b 0 b 0 1\nR2 b 0 1k");
    loose.diode("D1", ["c", "0"], &ideal).unwrap();
    assert!(matches!(
        solve(&loose),
        Some(NonlinearError::Linear(MnaError::RankDeficient))
    ));

    // A sweep names the point that fails, and ends there.
    let range = LinearSweep {
        start: volt(0.),
        stop: volt(40.),
        step: volt(20.),
    };
    let mut sweep = shorted
        .sweep_source("V1", SweepRange::Voltage(range), NewtonOptions::default())
        .unwrap();
    assert!(sweep.next_point().unwrap().is_some());
    let error = sweep.next_point().err().unwrap();
    assert!(
        error.to_string().starts_with("sweep failed at 2.0"),
        "{error}"
    );
    assert!(sweep.next_point().unwrap().is_none());

    let budget = NewtonOptions {
        max_iterations: 2,
        ..Default::default()
    };
    assert!(matches!(
        twice.operating_point(budget),
        Err(NonlinearError::Convergence { iterations: 2 })
    ));
    let invalid = NewtonOptions {
        leakage: ElectricConductance::from_base(-1.),
        ..Default::default()
    };
    assert!(matches!(
        twice.operating_point(invalid),
        Err(NonlinearError::Linear(MnaError::InvalidOptions))
    ));
    assert!(matches!(
        twice.dc_sweep(NewtonOptions::default()),
        Err(NonlinearError::Linear(MnaError::Sweep(_)))
    ));
}
