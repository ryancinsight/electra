//! Large feedback circuits far from singular pass the rank check; a cancelled one does not.
use electra_circuit::{MnaError, direct::SparseLu, parse};
use std::fmt::Write;

/// A resistor mesh in which each node drives itself through a buffer of the given gain.
fn mesh(n: usize, gain: f64) -> String {
    let mut deck = String::from("Vs n0_0 0 5\n");
    for i in 0..n {
        for j in 0..n {
            if i + 1 < n {
                let r = 1 + (7 * i + 3 * j) % 12;
                writeln!(deck, "Rx{i}_{j} n{i}_{j} n{}_{j} {r}", i + 1).unwrap();
            }
            if j + 1 < n {
                let r = 1 + (5 * i + 11 * j) % 12;
                writeln!(deck, "Ry{i}_{j} n{i}_{j} n{i}_{} {r}", j + 1).unwrap();
            }
            writeln!(deck, "E{i}_{j} e{i}_{j} 0 n{i}_{j} 0 {gain}").unwrap();
            writeln!(deck, "Rf{i}_{j} e{i}_{j} n{i}_{j} 50").unwrap();
        }
    }
    deck
}

#[test]
fn many_feedback_loops_do_not_look_singular() {
    for n in [6, 20, 40] {
        let circuit = parse(&mesh(n, 2.)).unwrap();
        let point = circuit
            .operating_point_direct::<SparseLu>(Default::default())
            .unwrap();
        // The buffers return (2 - 1) v / 50 into each node, which the source balances.
        let volts: f64 = point
            .probes
            .volts
            .iter()
            .filter(|(name, _)| name.starts_with('n'))
            .map(|(_, v)| v.into_base())
            .sum();
        let source = point.probes.amperes[0].1.into_base();
        assert!((source - volts / 50.).abs() < 1e-9 * (1. + source.abs()));
    }
}

#[test]
fn a_loop_that_cancels_its_own_load_is_rejected() {
    // A buffer of gain 1 + 50 / 100 feeds back exactly what the 100 ohm load takes.
    let deck = "I1 0 a 1\nR1 a 0 100\nE1 e 0 a 0 1.5\nRf e a 50";
    assert!(matches!(
        parse(deck)
            .unwrap()
            .operating_point_direct::<SparseLu>(Default::default()),
        Err(MnaError::RankDeficient)
    ));
}

#[test]
fn a_small_link_beside_a_large_leak_is_accepted() {
    // E1 only makes the rank check run. The current source puts 1 V on the leak.
    let deck = "I1 0 a 1e-9\nR1 a b 1e-3\nR2 b 0 1e9\nV2 c 0 1\nE1 d 0 c 0 2\nR3 d 0 10";
    let circuit = parse(deck).unwrap();
    let point = circuit
        .operating_point_direct::<SparseLu>(Default::default())
        .unwrap();
    let volts = |name| {
        let found = point.probes.volts.iter().find(|(n, _)| *n == name);
        found.unwrap().1.into_base()
    };
    assert!((volts("b") - 1.).abs() < 1e-3);
    assert!((volts("d") - 2.).abs() < 1e-12);
}

#[test]
fn a_cascade_of_high_gain_stages_is_accepted() {
    let mut deck = String::from("V1 n0 0 1e-24\n");
    for k in 0..8 {
        writeln!(deck, "E{k} e{k} 0 n{k} 0 1000").unwrap();
        writeln!(deck, "Ra{k} e{k} n{} 1k\nRb{k} n{} 0 1k", k + 1, k + 1).unwrap();
    }
    let circuit = parse(&deck).unwrap();
    let point = circuit
        .operating_point_direct::<SparseLu>(Default::default())
        .unwrap();
    let last = point.probes.volts.iter().find(|(n, _)| *n == "n8").unwrap();
    assert!((last.1.into_base() / (1e-24 * 500_f64.powi(8)) - 1.).abs() < 1e-9);
}
