//! Transients and frequency responses of circuits with charged devices against ngspice 42.
//!
//! The linear cards come from the decks in `examples/nonlinear` that also write the
//! references, so both programs solve the same circuit.
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{
    AcExcitation, NewtonOptions, NonlinearCircuit, NonlinearError, TransientAccuracy,
};
use electra_circuit::semiconductor::{
    Bipolar, BipolarSpec, ChannelGain, Depletion, DepletionSpec, DiodeModel, JunctionDiode, Mosfet,
    MosfetSpec, PerVolt, Polarity, PowerMosfet, PowerMosfetSpec, ThermodynamicTemperature,
};
use electra_circuit::{
    ElectricConductance, ElectricPotential, LinearSweep, SweepRange, TranSpec, Transient, parse,
};
mod ngspice;
use ngspice::{ampere, farad, kelvin, linear, number, ohm, room, rows, second, volt};

macro_rules! deck {
    ($name:literal) => {
        include_str!(concat!("../../../examples/nonlinear/", $name))
    };
}

fn newton(leakage: f64) -> NewtonOptions {
    NewtonOptions {
        leakage: ElectricConductance::from_base(leakage),
        ..Default::default()
    }
}

fn within(relative: f64) -> TransientAccuracy {
    TransientAccuracy {
        relative: number(relative),
        voltage_absolute: volt(1e-2 * relative),
        current_absolute: ampere(1e-5 * relative),
    }
}

/// Voltage of a node or current of a part in every sample.
fn column<'r>(run: &'r Transient, name: &'r str) -> impl Iterator<Item = f64> + 'r {
    run.samples.iter().map(move |sample| {
        let mut volts = sample.volts.iter();
        let found = volts.find(|(label, _)| **label == *name);
        found.map_or_else(
            || {
                let mut amperes = sample.amperes.iter();
                let (_, current) = amperes.find(|(label, _)| **label == *name).unwrap();
                current.into_base()
            },
            |(_, v)| v.into_base(),
        )
    })
}

/// Largest difference of each column to the reference, over the outputs of the reference.
fn compare<const N: usize, const M: usize>(
    net: &NonlinearCircuit,
    leakage: f64,
    accuracy: TransientAccuracy,
    reference: &str,
    columns: [&str; N],
) -> [f64; N] {
    let reference: Vec<[f64; M]> = rows(reference).collect();
    let spec = TranSpec {
        step: electra_circuit::Time::from_base(reference[1][0]),
        stop: electra_circuit::Time::from_base(reference[reference.len() - 1][0]),
        start: electra_circuit::Time::from_base(0.),
        max_step: None,
    };
    let run = net
        .transient_within(spec, newton(leakage), accuracy)
        .unwrap();
    assert_eq!(run.samples.len(), reference.len());
    let mut at = 1;
    let worst = columns.map(|name| {
        let pairs = column(&run, name).zip(&reference);
        at += 1;
        pairs.fold(0_f64, |worst, (got, row)| {
            worst.max((got - row[at - 1]).abs())
        })
    });
    println!("largest differences {worst:?}");
    worst
}

fn below<const N: usize>(worst: [f64; N], limits: [f64; N]) {
    for (worst, limit) in worst.into_iter().zip(limits) {
        assert!(worst < limit, "{worst} {limit}");
    }
}

fn layer(zero_bias: f64, built_in: f64, grading: f64) -> DepletionSpec {
    DepletionSpec {
        zero_bias: farad(zero_bias),
        built_in: volt(built_in),
        grading: number(grading),
        forward: number(0.5),
    }
}

fn diode(
    [saturation, emission]: [f64; 2],
    series: f64,
    depletion: DepletionSpec,
    transit: f64,
) -> DiodeModel {
    let junction = JunctionDiode::new(ampere(saturation), number(emission), kelvin(27.)).unwrap();
    DiodeModel::new(junction)
        .with_series(ohm(series))
        .unwrap()
        .with_depletion(Depletion::new(&depletion).unwrap())
        .with_transit(second(transit))
        .unwrap()
}

#[test]
fn rectifier() {
    let part = diode([2e-9, 1.7], 0.05, layer(300e-12, 0.7, 0.45), 200e-9);
    let mut net = NonlinearCircuit::new(linear(deck!("rectifier.cir")));
    net.diode("D1", ["a", "out"], &part).unwrap();
    let columns = ["a", "out", "VIN"];
    let reference = deck!("rectifier.dat");
    let worst = compare::<3, 4>(&net, 1e-12, Default::default(), reference, columns);
    below(worst, [1e-3, 1e-3, 5e-4]);
    let worst = compare::<3, 4>(&net, 1e-12, within(1e-7), reference, columns);
    below(worst, [1e-5, 1e-5, 5e-6]);
}

fn emitter() -> Bipolar {
    let spec = BipolarSpec {
        saturation: ampere(6.7e-15),
        gain: [number(300.), number(0.74)],
        emission: [number(1.01), number(1.)],
        early: [volt(74.), volt(20.)],
        knee: [ampere(67e-3), ampere(0.1)],
        leakage: [ampere(6.7e-15), ampere(2e-12)],
        leakage_emission: [number(1.26), number(1.9)],
        base_resistance: [ohm(30.); 2],
        collector_resistance: ohm(1.),
        emitter_resistance: ohm(0.2),
        depletion: [layer(8e-12, 0.75, 0.33), layer(4e-12, 0.6, 0.35)],
        inner_collector: number(0.6),
        transit: [second(300e-12), second(60e-9)],
        transit_growth: number(4.),
        transit_voltage: volt(3.),
        transit_current: ampere(50e-3),
        ..room()
    };
    Bipolar::new(&spec, kelvin(27.)).unwrap()
}

#[test]
fn emitter_stage_at_a_pulse() {
    let part = emitter();
    let mut net = NonlinearCircuit::new(linear(deck!("emitter.cir")));
    net.bipolar("Q1", ["out", "base", "lead"], &part).unwrap();
    let columns = ["base", "lead", "out", "VCC"];
    let reference = deck!("emitter-pulse.dat");
    let worst = compare::<4, 5>(&net, 1e-15, Default::default(), reference, columns);
    below(worst, [2e-5, 1e-7, 4e-3, 2e-6]);
    let worst = compare::<4, 5>(&net, 1e-15, within(1e-7), reference, columns);
    below(worst, [1e-6, 1e-8, 1e-4, 1e-7]);
}

/// Charging a capacitor of 1 µF in steps of a nanosecond takes currents of thousands of
/// ampere in the equations, whose rounding is above the least current that counts.
#[test]
fn emitter_stage_in_short_steps() {
    let part = emitter();
    let mut net = NonlinearCircuit::new(linear(deck!("emitter.cir")));
    net.bipolar("Q1", ["out", "base", "lead"], &part).unwrap();
    let spec = TranSpec {
        step: electra_circuit::Time::from_base(20e-9),
        stop: electra_circuit::Time::from_base(2e-6),
        start: electra_circuit::Time::from_base(1.5e-6),
        max_step: Some(electra_circuit::Time::from_base(1.25e-9)),
    };
    let run = net.transient_with(spec, newton(1e-15)).unwrap();
    assert_eq!(run.samples.len(), 26);
    assert_eq!(run.step.into_base(), 1.25e-9);
}

/// Largest relative difference of the phasors at nodes to pairs of columns.
fn respond<const N: usize, const M: usize>(
    net: &NonlinearCircuit,
    leakage: f64,
    reference: &str,
    nodes: [&str; N],
) -> f64 {
    let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1., 0.)));
    let ac = net.small_signal(newton(leakage)).unwrap();
    let ac = ac.with_source("VIN", one).unwrap();
    let reference: Vec<[f64; M]> = rows(reference).collect();
    let points = ac.sweep(reference.iter().map(|row| Frequency::from_base(row[0])));
    let mut worst = 0_f64;
    for (point, row) in points.unwrap().iter().zip(&reference) {
        for (node, want) in nodes.iter().zip(row[1..].chunks(2)) {
            let want = Complex64::new(want[0], want[1]);
            let got = point.voltage(node).unwrap().into_base();
            worst = worst.max((got - want).norm() / want.norm().max(1e-6));
        }
    }
    println!("largest difference {worst:e}");
    worst
}

#[test]
fn emitter_stage_over_frequency() {
    let part = emitter();
    let mut net = NonlinearCircuit::new(linear(deck!("emitter.cir")));
    net.bipolar("Q1", ["out", "base", "lead"], &part).unwrap();
    let nodes = ["out", "base", "lead"];
    assert!(respond::<3, 7>(&net, 1e-15, deck!("emitter-ac.dat"), nodes) < 1e-8);
}

/// The channel and the charges lie behind the drift and source resistance, and the body
/// diode with its charge behind its own.
#[test]
fn source_stage_over_frequency() {
    let t = kelvin(27.);
    let body = diode([1e-11, 1.1], 2., layer(800e-12, 0.8, 0.5), 80e-9);
    let spec = PowerMosfetSpec {
        threshold: volt(3.),
        gain: ChannelGain::from_base(2.),
        triode: number(0.8),
        modulation: PerVolt::from_base(0.01),
        mobility: PerVolt::from_base(0.03),
        drain_resistance: ohm(1.),
        source_resistance: ohm(0.5),
        transition: volt(0.1),
        gate_source: farad(1e-9),
        gate_drain: [farad(50e-12), farad(1e-9)],
        gate_drain_slope: PerVolt::from_base(0.4),
        reference: t,
        ..Default::default()
    };
    let part = PowerMosfet::new(&spec, body, t).unwrap();
    let mut net = NonlinearCircuit::new(linear(deck!("source.cir")));
    net.power_mosfet("M1", ["drain", "gate", "0"], &part)
        .unwrap();
    let worst = respond::<2, 5>(&net, 1e-12, deck!("source-ac.dat"), ["drain", "gate"]);
    assert!(worst < 1e-8, "{worst}");
}

#[test]
fn inverter() {
    let small = MosfetSpec {
        threshold: volt(0.8),
        gain: ChannelGain::from_base(300e-6),
        modulation: PerVolt::from_base(0.02),
        body: volt(0.16),
        surface: volt(0.65),
        junctions: [ampere(1e-15); 2],
        reference: kelvin(27.),
        ..Default::default()
    };
    let large = MosfetSpec {
        polarity: Polarity::P,
        threshold: volt(0.9),
        gain: ChannelGain::from_base(250e-6),
        modulation: PerVolt::from_base(0.03),
        body: volt(0.25),
        ..small
    };
    let [small, large] = [small, large].map(|s| Mosfet::new(&s, kelvin(27.)).unwrap());
    let mut net = NonlinearCircuit::new(linear(deck!("inverter-pulse.cir")));
    net.mosfet("MN", ["out", "gate", "0", "0"], &small).unwrap();
    net.mosfet("MP", ["out", "gate", "supply", "supply"], &large)
        .unwrap();
    let columns = ["gate", "out", "VDD"];
    let reference = deck!("inverter-pulse.dat");
    let worst = compare::<3, 4>(&net, 1e-15, Default::default(), reference, columns);
    below(worst, [2e-5, 4e-3, 2e-6]);
    let worst = compare::<3, 4>(&net, 1e-15, within(1e-7), reference, columns);
    below(worst, [2e-7, 5e-5, 5e-8]);
}

/// Both diodes and the transistor of `examples/nonlinear/clamp.cir`.
fn switch(polarity: Polarity, t: ThermodynamicTemperature) -> (DiodeModel, PowerMosfet) {
    let fast = diode([10e-9, 1.8], 10e-3, layer(1e-9, 0.7, 0.45), 30e-9);
    let body = diode([10e-12, 1.1], 6e-3, layer(1.2e-9, 0.8, 0.5), 80e-9);
    let spec = PowerMosfetSpec {
        polarity,
        threshold: volt(3.),
        gain: ChannelGain::from_base(40.),
        triode: number(0.8),
        modulation: PerVolt::from_base(0.01),
        mobility: PerVolt::from_base(0.03),
        drain_resistance: ohm(8e-3),
        source_resistance: ohm(3e-3),
        transition: volt(0.1),
        gate_source: farad(2e-9),
        gate_drain: [farad(60e-12), farad(2e-9)],
        gate_drain_slope: PerVolt::from_base(0.4),
        reference: t,
        ..Default::default()
    };
    (fast, PowerMosfet::new(&spec, body, t).unwrap())
}

/// The transistor turns off into the freewheeling diode and on again while the diode
/// still stores its charge, so the diode recovers.
#[test]
fn inductive_load() {
    let (fast, part) = switch(Polarity::N, kelvin(27.));
    let mut net = NonlinearCircuit::new(linear(deck!("clamp.cir")));
    net.diode("D1", ["tap", "top"], &fast).unwrap();
    net.power_mosfet("M1", ["tap", "gate", "0"], &part).unwrap();
    let columns = ["gate", "tap", "top", "LL", "LD"];
    let reference = deck!("clamp.dat");
    let worst = compare::<5, 6>(&net, 1e-12, Default::default(), reference, columns);
    below(worst, [0.05, 1., 1., 2e-4, 0.15]);
    let worst = compare::<5, 6>(&net, 1e-12, within(1e-7), reference, columns);
    below(worst, [1e-3, 2e-2, 2e-2, 5e-6, 3e-3]);
}

/// The same circuit with a P-channel part and every voltage reversed.
#[test]
fn inductive_load_in_the_mirror() {
    let deck = "\
VDD supply 0 48
VG drive 0 PULSE(0 12 100n 10n 10n 700n 3u)
RG drive gate 10
LL supply tap 20u
M tap gate 0
D tap supply";
    let spec = TranSpec {
        step: electra_circuit::Time::from_base(20e-9),
        stop: electra_circuit::Time::from_base(1.4e-6),
        start: electra_circuit::Time::from_base(0.),
        max_step: None,
    };
    let runs = [(Polarity::N, 1.), (Polarity::P, -1.)].map(|(polarity, sign)| {
        let (fast, part) = switch(polarity, kelvin(27.));
        let deck = if sign > 0. {
            deck.to_owned()
        } else {
            deck.replace("48", "-48").replace("(0 12", "(0 -12")
        };
        let cards = deck.lines().filter(|l| !l.starts_with(['M', 'D']));
        let cards: Vec<&str> = cards.collect();
        let mut net = NonlinearCircuit::new(parse(&cards.join("\n")).unwrap());
        let ends = if sign > 0. {
            ["tap", "supply"]
        } else {
            ["supply", "tap"]
        };
        net.diode("D1", ends, &fast).unwrap();
        net.power_mosfet("M1", ["tap", "gate", "0"], &part).unwrap();
        let run = net
            .transient_within(spec, NewtonOptions::default(), within(1e-6))
            .unwrap();
        column(&run, "tap").map(|v| sign * v).collect::<Vec<_>>()
    });
    assert_eq!(runs[0].len(), 71);
    assert!(runs[0][30] < 0.1 && runs[0][60] > 48.);
    for (n, p) in runs[0].iter().zip(&runs[1]) {
        assert!((n - p).abs() < 1e-3, "{n} {p}");
    }
}

/// A charge that a source puts on a junction and takes off again leaves nothing behind, with
/// steps far longer than the edges of the capacitance.
#[test]
fn a_junction_keeps_the_charge_that_it_gets() {
    let part = diode([1e-18, 1.], 0., layer(100e-12, 0.7, 0.5), 0.);
    let deck =
        "I1 0 a PWL(0 0 20n 0 21n 0.1 30n 0.1 31n 0 70n 0 71n -0.1 80n -0.1 81n 0)\n.tran 10n 100n";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.diode("D1", ["0", "a"], &part).unwrap();
    let run = net.transient(newton(0.)).unwrap();
    let volts: Vec<f64> = column(&run, "a").collect();
    for v in &volts[4..=7] {
        let charge = -part.charge(volt(-v)).unwrap().charge.into_base();
        assert!((charge - 1e-9).abs() < 1e-15, "{charge}");
        assert!((v - 45.7).abs() < 0.1, "{v}");
    }
    for v in volts[..2].iter().chain(&volts[9..]) {
        assert!(v.abs() < 1e-5, "{v}");
    }
}

/// Only resistors of 10 MΩ hold this transistor. In the short steps after the jump the
/// rounding of its gate charge, taken as a current into them, would be volts.
#[test]
fn a_large_gate_on_high_resistances() {
    let body = diode([1e-12, 1.1], 0., layer(0., 1., 0.5), 0.);
    let spec = PowerMosfetSpec {
        threshold: volt(3.),
        gain: ChannelGain::from_base(20.),
        gate_source: farad(20e-9),
        gate_drain: [farad(0.6e-9), farad(20e-9)],
        gate_drain_slope: PerVolt::from_base(0.4),
        drain_resistance: ohm(5e-3),
        source_resistance: ohm(2e-3),
        ..Default::default()
    };
    let part = PowerMosfet::new(&spec, body, kelvin(27.)).unwrap();
    let deck = "\
V1 a 0 PULSE(0 5 250n 0 0 1 2)
R1 a b 1
C1 b 0 1p
VG p 0 SIN(10 5 1MEG)
RG p g 10MEG
VD q 0 5
RD q d 10MEG
RS s 0 10MEG
.tran 100n 500n";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.power_mosfet("M1", ["d", "g", "s"], &part).unwrap();
    let run = net.transient(NewtonOptions::default()).unwrap();
    // The channel conducts and the charge hardly changes, so the three terminals move
    // together. The sum of the currents in the resistors is zero.
    let nodes = column(&run, "p")
        .zip(column(&run, "g"))
        .zip(column(&run, "s"));
    for ((p, g), s) in nodes {
        assert!((g - s - 7.5).abs() < 1e-4, "{g} {s}");
        assert!((s - (p - 2.5) / 3.).abs() < 1e-4, "{p} {s}");
    }
    let last = |name| column(&run, name).last().unwrap();
    assert!((last("b") - 5.).abs() < 1e-6);
}

/// The gate of a transistor whose drain is its source is a capacitor on two resistors. A
/// random circuit with one lost its solution after a jump at a fine accuracy.
#[test]
fn a_gate_as_a_capacitor_at_a_fine_accuracy() {
    let body = diode([1e-12, 1.1], 0., layer(40e-12, 1., 0.5), 0.);
    let spec = PowerMosfetSpec {
        threshold: volt(1.7),
        gain: ChannelGain::from_base(2.),
        gate_source: farad(3e-9),
        gate_drain: [farad(70e-12), farad(1.1e-9)],
        gate_drain_slope: PerVolt::from_base(0.2),
        drain_resistance: ohm(10e-3),
        source_resistance: ohm(10e-3),
        ..Default::default()
    };
    let part = PowerMosfet::new(&spec, body, kelvin(27.)).unwrap();
    let deck = "\
V1 a 0 PULSE(-10.4 -6.8 100n 0 0 300n 700n)
R1 s a 3k
RG g 0 154k
.tran 20n 400n";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.power_mosfet("M1", ["s", "g", "s"], &part).unwrap();
    let spec = parse(deck).unwrap().tran_spec().unwrap();
    let run = net
        .transient_within(spec, NewtonOptions::default(), within(1e-7))
        .unwrap();
    // 4 nF take the jump of 3.6 V through both resistors.
    let charged = 3.6 * 154. / 157.;
    let gate = column(&run, "g").nth(6).unwrap();
    assert!((gate - charged).abs() < 1e-3, "{gate}");
}

/// Without any charge the state of a latch jumps while its input creeps. It does so at the
/// threshold of the transfer curve.
#[test]
fn a_latch_without_charges_jumps_at_its_threshold() {
    let model = Bipolar::new(&room(), kelvin(27.)).unwrap();
    let deck = "\
VCC v 0 5
VIN in 0 PWL(0 0 1m 3 2m 0)
RB in b1 10k
R1 v c1 2.2k
R2 v c2 1k
RF c1 b2 4.7k
RG b2 0 10k
RE e 0 220
.tran 10u 2m";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.bipolar("Q1", ["c1", "b1", "e"], &model).unwrap();
    net.bipolar("Q2", ["c2", "b2", "e"], &model).unwrap();
    let jump = |out: &[f64], input: &[f64]| {
        let at = out.windows(2).position(|w| (w[1] - w[0]).abs() > 1.);
        input[at.unwrap() + 1]
    };
    let run = net.transient(NewtonOptions::default()).unwrap();
    let (out, input): (Vec<_>, Vec<_>) = column(&run, "c2").zip(column(&run, "in")).unzip();
    let up = LinearSweep {
        start: volt(0.),
        stop: volt(3.),
        step: volt(0.03),
    };
    let down = LinearSweep {
        start: volt(3.),
        stop: volt(0.),
        step: volt(-0.03),
    };
    for (range, half) in [(up, 0..101), (down, 100..201)] {
        let range = SweepRange::Voltage(range);
        let mut sweep = net
            .sweep_source("VIN", range, NewtonOptions::default())
            .unwrap();
        let mut curve = Vec::new();
        while let Some(sample) = sweep.next_point().unwrap() {
            let volts = |node| sample.result.voltage(node).unwrap().into_base();
            curve.push((volts("c2"), volts("in")));
        }
        let (static_out, static_in): (Vec<_>, Vec<_>) = curve.into_iter().unzip();
        let want = jump(&static_out, &static_in);
        let got = jump(&out[half.clone()], &input[half]);
        assert!((got - want).abs() < 0.04, "{got} {want}");
    }
}

/// An ideal junction across a source has no finite current far above its forward voltage.
#[test]
fn a_failure_names_its_time() {
    let part = diode([1e-12, 1.], 0., layer(10e-12, 0.7, 0.5), 0.);
    let deck = "V1 a 0 PULSE(0 100 1u 1u)\n.tran 1u 10u";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.diode("D1", ["a", "0"], &part).unwrap();
    let error = net.transient(NewtonOptions::default()).unwrap_err();
    let NonlinearError::Instant(t, cause) = &error else {
        panic!("{error}");
    };
    assert!((1e-6..1.3e-6).contains(&t.into_base()), "{error}");
    assert!(
        matches!(**cause, NonlinearError::Convergence { .. }),
        "{error}"
    );
    assert!(
        error
            .to_string()
            .starts_with("transient failed at 0.000001"),
        "{error}"
    );
}
