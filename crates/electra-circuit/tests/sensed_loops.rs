//! Starts of transients with loops of inductors whose currents controlled sources sense.
use electra_circuit::nonlinear::{NonlinearCircuit, TransientAccuracy};
use electra_circuit::{ElectricCurrent, ElectricPotential, parse};
use std::fmt::Write;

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
    let runs = (
        linear.transient_within(accuracy),
        other.transient_within(spec, Default::default(), accuracy),
    );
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
    assert!(both > 2500, "{both}");
}
