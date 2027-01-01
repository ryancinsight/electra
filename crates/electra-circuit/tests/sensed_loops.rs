//! Starts of transients with loops of inductors whose currents controlled sources sense.
use electra_circuit::nonlinear::{InitialConditions, NonlinearCircuit, TransientAccuracy};
use electra_circuit::semiconductor::{DiodeModel, JunctionDiode, ThermodynamicTemperature};
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, TranSpec, Transient, parse,
};
use std::fmt::Write;

static APART: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

fn with_diode(
    deck: &str,
    spec: TranSpec,
    accuracy: TransientAccuracy,
) -> Result<Transient, electra_circuit::nonlinear::NonlinearError> {
    let room = ThermodynamicTemperature::from_base(300.15);
    let one = Dimensionless::from_base(1.);
    let junction = JunctionDiode::new(ElectricCurrent::from_base(1e-14), one, room).unwrap();
    let model = DiodeModel::new(junction);
    let mut circuit = NonlinearCircuit::new(parse(&format!("R9999 99 0 1k\n{deck}")).unwrap());
    circuit.diode("D9999", ["99", "0"], &model).unwrap();
    circuit.transient_within(spec, Default::default(), accuracy)
}

/// Largest difference of the samples of both solvers over their largest value, or which of them has none.
fn compare(deck: &str) -> Result<f64, [Option<String>; 2]> {
    let accuracy = TransientAccuracy {
        voltage_absolute: ElectricPotential::from_base(1e-10),
        current_absolute: ElectricCurrent::from_base(1e-13),
        ..TransientAccuracy::LINEAR
    };
    let linear = parse(deck).unwrap();
    let other = NonlinearCircuit::new(parse(deck).unwrap());
    let spec = linear.tran_spec().unwrap();
    let other = other.transient_within(spec, Default::default(), accuracy);
    // A diode apart from the circuit keeps the linear solver from helping with the start.
    let apart = with_diode(deck, spec, accuracy);
    if other.is_ok() && apart.is_err() {
        APART.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }
    if let (Ok(a), Ok(b)) = (&other, &apart) {
        for (a, b) in a.samples.iter().zip(&b.samples) {
            for (name, value) in &a.amperes {
                let other = b.amperes.get(name).unwrap();
                let error = (value - other).into_base().abs();
                assert!(
                    error < 1e-4 * (1. + value.into_base().abs()),
                    "{name}\n{deck}"
                );
            }
        }
    }
    let runs = (linear.transient_within(accuracy), other);
    match runs {
        (Ok(a), Ok(b)) => {
            let pairs = a.samples.iter().zip(&b.samples);
            let all = pairs.flat_map(|(a, b)| {
                let volts = a.volts.iter().zip(&b.volts);
                let volts = volts.map(|(a, b)| (a.1.into_base(), b.1.into_base()));
                let amperes = a.amperes.iter().zip(&b.amperes);
                volts.chain(amperes.map(|(a, b)| (a.1.into_base(), b.1.into_base())))
            });
            let (mut most, mut largest) = (0_f64, 0_f64);
            for (a, b) in all {
                most = most.max((a - b).abs());
                largest = largest.max(a.abs());
            }
            Ok(if most == 0. { 0. } else { most / largest })
        }
        (a, b) => Err([
            a.err().map(|e| e.to_string()),
            b.err().map(|e| e.to_string()),
        ]),
    }
}

#[test]
fn a_source_that_senses_an_inductor_of_its_loop_has_a_start() {
    let deck = "L0 0 2 1.5u\nL1 1 0 4.7u\nF2 0 1 L1 1\nL3 1 2 1.7u\nR4 1 2 4.1\nL5 0 1 3.3u\n\
                R1 1 0 1k\nR2 2 0 1k\n.tran 10n 50n\n.end";
    assert_eq!(compare(deck), Ok(0.));
    let fed = deck.replace("R1 1 0 1k", "R1 1 0 1k\nI1 0 1 PULSE(0.5 2 5n 1n 1n 20n 1)");
    let difference = compare(&fed).unwrap();
    assert!(difference < 1e-4, "{difference}");
}

/// Random circuits of inductors and resistors at which sources sense the inductors, compared with
/// the linear solver, which finds its start by steps from zero.
#[test]
fn random_sensed_loops_start_like_the_linear_solver() {
    let mut state = 0x5DEE_CE66_D1CE_1234_u64;
    let mut below = |n: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % n
    };
    let mut both = 0;
    for trial in 0..3000 {
        let mut deck = String::new();
        let nodes = 2 + below(2);
        let count = 3 + below(4);
        let pair = |below: &mut dyn FnMut(u64) -> u64| {
            let a = below(nodes + 1);
            (a, (a + 1 + below(nodes)) % (nodes + 1))
        };
        for at in 0..count {
            let (a, b) = pair(&mut below);
            writeln!(deck, "L{at} {a} {b} {}u", 1 + below(9)).unwrap();
        }
        for at in 0..1 + below(2) {
            let (a, b) = pair(&mut below);
            let gain = ["1", "-1", "0.5", "-0.7", "2"][below(5) as usize];
            let kind = if below(4) == 0 { "H" } else { "F" };
            writeln!(deck, "{kind}{at} {a} {b} L{} {gain}", below(count)).unwrap();
        }
        for node in 1..=nodes {
            writeln!(deck, "R{node} {node} 0 {}", 1 + below(50)).unwrap();
        }
        let (a, b) = pair(&mut below);
        writeln!(
            deck,
            "I9 {a} {b} PULSE(1 2 20n 5n 5n 30n 1)\n.tran 10n 100n\n.end"
        )
        .unwrap();
        match compare(&deck) {
            Ok(difference) => {
                both += 1;
                assert!(difference < 1e-4, "trial {trial}: {difference}\n{deck}");
            }
            Err([None, Some(error)]) => {
                panic!("{trial} {error}\n{deck}");
            }
            Err(_) => {}
        }
    }
    let apart = APART.load(std::sync::atomic::Ordering::Relaxed);
    // A source of voltage in one loop that senses another one can need more than opened inductors.
    assert!(both > 2500 && apart < 5, "{both} {apart}");
}

/// Inductors with given currents are open from the beginning.
#[test]
fn a_given_current_starts_a_sensed_loop() {
    let deck = "L0 0 2 1.5u\nL1 1 0 4.7u\nF2 0 1 L1 1\nL3 1 2 1.7u\nR4 1 2 4.1\nL5 0 1 3.3u\n\
                R1 1 0 1k\nR2 2 0 1k\nI1 0 1 1\n.tran 10n 50n\n.end";
    let circuit = NonlinearCircuit::new(parse(deck).unwrap());
    let spec = parse(deck).unwrap().tran_spec().unwrap();
    for name in ["L0", "L1", "L3", "L5"] {
        let value = ElectricCurrent::from_base(0.3);
        let ic = InitialConditions::default().with_inductor_current(name, value);
        let run = circuit
            .transient_with_ic(spec, &ic, Default::default(), TransientAccuracy::LINEAR)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        let first = run.samples[0].amperes.get(name).unwrap();
        assert!((first - value).into_base().abs() < 1e-9, "{name} {first:?}");
    }
}

/// Many loops, and a large circuit that has no start for another reason, take little time.
#[test]
fn the_search_for_a_start_is_short() {
    let mut deck = String::from("L0 1 0 1u\nL1 1 0 2u\nF0 0 1 L1 1\nR0 1 0 1k\n");
    for at in 2..80 {
        writeln!(
            deck,
            "V{at} p{at} 0 0\nLA{at} p{at} q{at} 1u\nLB{at} p{at} q{at} 1u"
        )
        .unwrap();
        writeln!(deck, "Rq{at} q{at} 0 1").unwrap();
    }
    deck += ".tran 10n 50n\n.end";
    let spec = parse(&deck).unwrap().tran_spec().unwrap();
    let start = std::time::Instant::now();
    with_diode(&deck, spec, TransientAccuracy::default()).unwrap();
    let mut ladder = String::from("V1 n0 0 1\nLX n0 0 1u\nF1 n1 0 LX 0.1\n");
    for at in 0..1900 {
        writeln!(ladder, "R{at} n{at} n{} 1\nC{at} n{} 0 1p", at + 1, at + 1).unwrap();
    }
    ladder += ".tran 10n 50n\n.end";
    with_diode(&ladder, spec, TransientAccuracy::default()).unwrap_err();
    assert!(start.elapsed().as_secs() < 5, "{:?}", start.elapsed());
}
