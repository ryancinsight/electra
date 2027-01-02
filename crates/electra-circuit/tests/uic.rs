//! `IC=` on parts and `uic` on `.tran`: transients that start without an operating point.
use electra_ac::touchstone::Touchstone2P;
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{
    InitialConditions, NewtonOptions, NonlinearCircuit, TouchstoneNPortSpec, TransientAccuracy,
};
use electra_circuit::semiconductor::{ThermodynamicTemperature, VaCompactPlugin};
use electra_circuit::{
    ElectricPotential, ElectricalImpedance, Transient, parse, parse_nonlinear, run_control,
};
use std::sync::Arc;

fn run(deck: &str) -> Transient {
    let deck = format!("* uic\n{deck}\n.end\n");
    let deck = parse_nonlinear(&deck).unwrap_or_else(|e| panic!("{e}\n{deck}"));
    let accuracy = TransientAccuracy::LINEAR;
    deck.transient(NewtonOptions::default(), accuracy).unwrap()
}

/// Largest difference between a voltage of a run and a function of the time.
fn off(run: &Transient, node: &str, exact: impl Fn(f64) -> f64) -> f64 {
    assert!(run.samples.len() > 50);
    assert_eq!(run.samples[0].time.into_base(), 0.);
    let off = run.samples.iter().map(|sample| {
        let time = sample.time.into_base();
        (sample.volts.get(node).unwrap().into_base() - exact(time)).abs()
    });
    off.fold(0., f64::max)
}

#[test]
fn a_capacitor_discharges_from_its_voltage() {
    let run = run("C1 a 0 1n IC=5\nR1 a 0 1k\n.tran 10n 2u uic");
    assert!(off(&run, "a", |t| 5. * (-t / 1e-6).exp()) < 1e-5);
}

#[test]
fn without_a_value_it_charges_from_zero() {
    let run = run("V1 in 0 3\nR1 in a 1k\nC1 a 0 1n\n.tran 10n 2u uic");
    assert!(off(&run, "a", |t| 3. * (1. - (-t / 1e-6).exp())) < 1e-5);
}

/// The voltage of an inductor just after the start is that of its current in the resistor.
#[test]
fn an_inductor_starts_with_its_current() {
    let run = run("L1 a 0 1m IC=2m\nR1 a 0 1k\n.tran 10n 2u UIC");
    assert!(off(&run, "a", |t| -2. * (-t / 1e-6).exp()) < 1e-5);
}

#[test]
fn a_tank_rings_from_both_values() {
    let run = run("L1 a 0 1m IC=1m\nC1 a 0 1n IC=1\n.tran 20n 20u uic");
    let omega = 1e6;
    let exact = |t: f64| (omega * t).cos() - (omega * t).sin();
    assert!(off(&run, "a", exact) < 2e-3);
}

/// 4 nC and no charge on 1 nF and 3 nF in parallel make 1 V.
#[test]
fn capacitors_in_parallel_share_their_charge() {
    let run = run("C1 a 0 1n IC=4\nC2 a 0 3n\nR1 a 0 1k\n.tran 40n 8u uic");
    assert!(off(&run, "a", |t| (-t / 4e-6).exp()) < 1e-5);
}

/// 4 uVs and no flux in 1 mH and 3 mH in series make 1 mA.
#[test]
fn inductors_in_series_share_their_flux() {
    let run = run("L1 0 b 1m IC=4m\nL2 b a 3m\nR1 a 0 1k\n.tran 40n 8u uic");
    assert!(off(&run, "a", |t| (-t / 4e-6).exp()) < 1e-5);
}

/// The source holds its voltage at once and only the other capacitor keeps its charge.
#[test]
fn a_source_goes_before_the_capacitor_beside_it() {
    let run = run("V1 in 0 3\nC1 in 0 1n IC=1\nR1 in a 1k\nC2 a 0 1n IC=1\n.tran 10n 2u uic");
    assert!(off(&run, "in", |_| 3.) < 1e-9);
    assert!(off(&run, "a", |t| 3. - 2. * (-t / 1e-6).exp()) < 1e-5);
}

#[test]
fn ic_gives_the_voltages_between_nodes() {
    let run = run("C1 a b 1n\nR1 a b 1k\nR2 b 0 1k\n.ic V(a)=5 V(b)=2\n.tran 10n 2u uic");
    assert!(off(&run, "a", |t| 3. * (-t / 1e-6).exp()) < 1e-5);
}

/// The value of the part comes before that of its nodes, as in ngspice.
#[test]
fn the_part_goes_before_ic() {
    let run = run("C1 a 0 1n IC=5\nR1 a 0 1k\n.ic V(a)=2\n.tran 10n 2u uic");
    assert!(off(&run, "a", |t| 5. * (-t / 1e-6).exp()) < 1e-5);
}

#[test]
fn values_in_subcircuits_and_parameters_count() {
    let run = run(
        ".param v=5\n.subckt cell p\nC1 p 0 1n IC={v}\nR1 p 0 1k\n.ends\nX1 a cell\n.tran 10n 2u uic",
    );
    assert!(off(&run, "a", |t| 5. * (-t / 1e-6).exp()) < 1e-5);
}

/// A matched source sees the line as its impedance, and the end moves after the delay.
#[test]
fn a_line_starts_without_waves() {
    let run = run("V1 in 0 2\nR1 in a 50\nT1 a 0 b 0 Z0=50 TD=100n\nR2 b 0 50\n.tran 1n 300n uic");
    assert!(off(&run, "a", |_| 1.) < 1e-5);
    let late = |t: f64| if t < 99.9e-9 { 0. } else { 1. };
    let step = |t: f64| (t - 100e-9).abs() < 1.5e-9;
    for sample in run.samples.iter().filter(|s| !step(s.time.into_base())) {
        let volts = sample.volts.get("b").unwrap().into_base();
        assert!((volts - late(sample.time.into_base())).abs() < 1e-5);
    }
}

/// The gate has no charge at the start, so its resistor carries a current although none
/// flows at rest.
#[test]
fn a_gate_charges_from_zero() {
    let run = run(
        ".model M NMOS(VTO=1 KP=1m)\nV1 in 0 5\nR1 in g 1k\nCg g 0 1n\nM1 d g 0 0 M\nVd vd 0 5\nRd vd d 1k\n.tran 10n 2u uic",
    );
    assert!(off(&run, "g", |t| 5. * (1. - (-t / 1e-6).exp())) < 1e-5);
    let drain = |at: usize| run.samples[at].volts.get("d").unwrap().into_base();
    assert!((drain(0) - 5.).abs() < 1e-6 && drain(run.samples.len() - 1) < 2.);
}

#[test]
fn values_that_have_no_effect_are_refused() {
    let deck = "* uic\nC1 a 0 1n IC=5\nR1 a 0 1k\n.tran 10n 2u\n.end\n";
    let deck = parse_nonlinear(deck).unwrap();
    let error = deck.transient(NewtonOptions::default(), TransientAccuracy::LINEAR);
    let message = error.unwrap_err().to_string();
    assert!(message.contains("uic"), "{message}");
    for card in ["R1 a 0 1k IC=1", "C1 a 0 1n IC=1 IC=2", "L1 a 0 1n IC=x"] {
        let deck = format!("* uic\nR2 a 0 1\n{card}\n.tran 10n 2u uic\n.end\n");
        assert!(parse_nonlinear(&deck).is_err(), "{card}");
    }
}

/// Rows of the output of ngspice, and those of `deck` at the same times with these columns.
fn beside_ngspice(deck: &str, data: &str, columns: &[&str]) -> Vec<(Vec<f64>, Vec<f64>)> {
    // ngspice needs its steps bounded for these digits.
    let deck = deck
        .replace(" 0 0.05n uic", " uic")
        .replace(" 0 0.005n uic", " uic");
    let deck = parse_nonlinear(&deck).unwrap();
    let run = deck.transient(NewtonOptions::default(), TransientAccuracy::LINEAR);
    let run = run.unwrap();
    let rows = data.lines().filter_map(|line| {
        let row: Result<Vec<f64>, _> = line.split_whitespace().map(str::parse).collect();
        row.ok().filter(|row| !row.is_empty())
    });
    let value = |at: usize, column: &str| {
        let sample = &run.samples[at];
        match sample.volts.get(column) {
            Some(volts) => volts.into_base(),
            None => sample.amperes.get(column).unwrap().into_base(),
        }
    };
    rows.map(|row| {
        let time = if row[0] >= 1. { 1e-9 * row[0] } else { row[0] };
        let at = run
            .samples
            .partition_point(|sample| sample.time.into_base() < time - 1e-13);
        assert!(
            (run.samples[at].time.into_base() - time).abs() < 1e-13,
            "{time}"
        );
        (
            row,
            columns.iter().map(|column| value(at, column)).collect(),
        )
    })
    .collect()
}

/// A p-i-n diode that turns off at 200 A/us from 10 A.
#[test]
fn a_diode_recovers_as_in_ngspice() {
    let rows = beside_ngspice(
        include_str!("../../../examples/semiconductor/recovery.cir"),
        include_str!("../../../examples/semiconductor/recovery.dat"),
        &["L1"],
    );
    let worst = rows
        .iter()
        .map(|(row, own)| (row[1] - own[0]).abs())
        .fold(0., f64::max);
    assert!(rows.len() > 15 && worst < 2e-3, "{worst}");
}

#[test]
fn a_pulser_starts_as_in_ngspice() {
    let rows = beside_ngspice(
        include_str!("../../../examples/switched/limited-pulser.cir"),
        include_str!("../../../examples/switched/limited-pulser.dat"),
        &["out", "plate", "Ls", "Lp1"],
    );
    let mut worst = [0_f64; 4];
    for (row, own) in &rows {
        for (k, worst) in worst.iter_mut().enumerate() {
            *worst = worst.max((row[k + 1] - own[k]).abs());
        }
    }
    assert!(
        rows.len() > 50 && worst[0].max(worst[1]) < 2e-2,
        "{worst:?}"
    );
    assert!(worst[2].max(worst[3]) < 1e-3, "{worst:?}");
}

/// Each `tran` command of a script says itself what it starts from.
#[test]
fn a_command_starts_without_operating_point_too() {
    let report = run_control(
        "* uic\nV1 in 0 3\nR1 in a 1k\nC1 a 0 1n\n.control\ntran 10n 2u uic\ntran 10n 2u\n.endc\n",
    )
    .unwrap();
    let first = |at: usize| {
        let volts = &report.tran_results[at].samples[0].volts;
        volts.get("a").unwrap().into_base()
    };
    assert!(first(0).abs() < 1e-6 && (first(1) - 3.).abs() < 1e-6);
}

#[test]
fn outputs_can_begin_later() {
    let run = run("C1 a 0 1n IC=5\nR1 a 0 1k\n.tran 10n 2u 1u uic");
    let sample = &run.samples[0];
    assert!((sample.time.into_base() - 1e-6).abs() < 1e-15);
    let volts = sample.volts.get("a").unwrap().into_base();
    assert!((volts - 5. * (-1_f64).exp()).abs() < 1e-5);
}

/// Each winding starts with its own current, and both keep the flux that they share.
#[test]
fn coupled_windings_start_with_their_currents() {
    let run = run(
        "L1 a 0 1m IC=1m\nL2 b 0 1m IC=-1m\nK1 L1 L2 0.5\nR1 a 0 1k\nR2 b 0 1k\n.tran 5n 1u uic",
    );
    // Opposite currents see half of the inductance.
    assert!(off(&run, "a", |t| -(-t / 0.5e-6).exp()) < 1e-5);
    assert!(off(&run, "b", |t| (-t / 0.5e-6).exp()) < 1e-5);
}

/// A measured pad that halves the wave between two capacitors without charge.
#[test]
fn a_measured_pad_starts_without_waves() {
    let [none, half] = [0., 0.5].map(|re| Complex64::new(re, 0.));
    let points =
        [0., 1e8, 3e8, 1e9].map(|at| (Frequency::from_base(at), [[none, half], [half, none]]));
    let data = Touchstone2P {
        reference: ElectricalImpedance::from_base(50.),
        points: points.to_vec(),
    };
    let deck = "* pad\nV1 in 0 2\nR1 in a 50\nR2 b 0 50\nC2 b 0 1n\n.tran 1n 200n\n.end\n";
    let linear = parse(deck).unwrap();
    let spec = linear.tran_spec().unwrap();
    let mut net = NonlinearCircuit::new(linear);
    let pad = TouchstoneNPortSpec::from_2p(data).unwrap();
    net.touchstone_nport("N1", &[("a", "0"), ("b", "0")], pad)
        .unwrap();
    let start = InitialConditions::default()
        .without_operating_point()
        .with_capacitor_voltage("C2", ElectricPotential::from_base(1.));
    let options = NewtonOptions::default();
    let run = net.transient_with_ic(spec, &start, options, TransientAccuracy::LINEAR);
    // The pad sends 0.5 V into 25 ohm.
    let exact = |t: f64| 0.5 + 0.5 * (-t / 25e-9).exp();
    assert!(off(&run.unwrap(), "b", exact) < 1e-4);
}

/// The charges behind the series resistances of a device start with the voltages of its leads.
#[test]
fn charges_inside_devices_start_from_the_leads() {
    let cards = "Vcc c 0 5\nRb b 0 100k\nQ1 c b 0 Q\n.ic v(b)=0.6 v(c)=5\n.tran 1n 2u uic";
    let model = "NPN(IS=1e-15 BF=100 RB=1k CJE=100p CJC=10p)";
    let gummel = run(&format!(".model Q {model}\n{cards}"));
    let first = gummel.samples[0].volts.get("b").unwrap().into_base();
    // The base resistance and that to the reference divide the voltage of the charge.
    assert!((first - 0.6 * 100. / 101.).abs() < 2e-2, "{first}");
    // A name with the sign of inner nodes does not make a node one.
    let named = run("C0 in 0 1u IC=5\nR1 in x#1 1k\nC1 x#1 0 1n\n.ic v(in)=5\n.tran 10n 1u uic");
    let first = named.samples[0].volts.get("x#1").unwrap().into_base();
    assert!(first.abs() < 1e-3, "{first}");
}

/// What the deck gives also reaches a run that is set up in Rust.
#[test]
fn the_conditions_of_a_deck_have_its_values() {
    let deck =
        "* c\nC1 a 0 1n IC=5\nL1 a b 1u IC=1m\nR1 b 0 1k\n.ic I(L1)=3\n.tran 1n 9n uic\n.end";
    let deck = parse_nonlinear(deck).unwrap();
    let ic = deck.initial_conditions();
    assert!(ic.no_operating_point && ic.capacitor_voltages.len() == 1);
    assert_eq!(ic.inductor_currents.len(), 1);
    assert_eq!(ic.inductor_currents[0].1.into_base(), 1e-3);
}

/// The channel comes before the leads among the paths of this model, but does not conduct yet.
#[test]
fn an_inner_node_goes_with_its_lead_and_not_the_channel() {
    let run = run(
        ".model f nmos(LEVEL=72 SHMOD=1 RTH0=1000 CTH0=1e-9 RD=100 RS=100 CJS=1p CJD=1p)\n\
         M1 d g s 0 f L=30n NFIN=10\nRd d 0 1k\nRg g 0 1k\nRs s 0 1k\n.ic v(d)=1\n.tran 10p 1n uic",
    );
    let [drain, source] = ["d", "s"].map(|node| run.samples[0].volts.get(node).unwrap());
    let [drain, source] = [drain, source].map(|volts| volts.into_base());
    assert!(
        (drain - 1. / 1.1).abs() < 1e-2 && source.abs() < 1e-2,
        "{drain} {source}"
    );
}

/// Run `deck` with a Verilog-A module `m(a, c)` between `a` and the reference, from `.ic V(a)=1`.
fn module(contributions: &str, deck: &str) -> Transient {
    let source = format!(
        "module m(a, c);\n inout a, c;\n electrical a, c, ai;\n analog begin\n{contributions}\n end\nendmodule\n"
    );
    let warm = ThermodynamicTemperature::from_base(300.15);
    let model = VaCompactPlugin::from_source(&source, warm, &[]).unwrap();
    let linear = parse(&format!("* va\n{deck}\n.end\n")).unwrap();
    let spec = linear.tran_spec().unwrap();
    let mut net = NonlinearCircuit::new(linear);
    net.compact_model("U1", &["a", "0"], Arc::new(model))
        .unwrap();
    let start = InitialConditions::default()
        .without_operating_point()
        .with_node_voltage("a", ElectricPotential::from_base(1.));
    let options = NewtonOptions::default();
    let run = net.transient_with_ic(spec, &start, options, TransientAccuracy::LINEAR);
    run.unwrap()
}

/// The order in which a module states its branches does not matter.
#[test]
fn a_module_starts_with_the_charge_of_its_lead() {
    let lead = "I(a, ai) <+ V(a, ai) / 100;";
    let inner = "I(ai, c) <+ V(ai, c) / 1e5 + ddt(1n * V(ai, c));";
    for both in [[lead, inner], [inner, lead]] {
        let run = module(&both.concat(), "R1 a 0 1k\n.tran 10n 2u");
        // 1 nF behind 100 ohm discharges into 1 kohm and 100 kohm.
        let tau = 1e-9 / (1. / 1100. + 1e-5);
        assert!(off(&run, "a", |t| (-t / tau).exp() / 1.1) < 1e-5);
    }
}

/// The current inside a module starts from zero, whatever its voltage.
#[test]
fn a_module_with_an_inductance_starts_without_a_current() {
    let branch = "V(a, c) <+ 25.0 * I(a, c) + ddt(10u * I(a, c)); I(a, ai) <+ V(a, ai) / 1.0;";
    let run = module(branch, "V1 in 0 5\nR1 in a 100\n.tran 1n 400n");
    let settled = 5. * 25. / 125.;
    let exact = |t: f64| settled + (5. - settled) * (-t * 125. / 10e-6).exp();
    assert!(off(&run, "a", exact) < 1e-4);
}
