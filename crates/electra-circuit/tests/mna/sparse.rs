//! First-party sparse factor on circuits that stall the iterative solvers.
use electra_circuit::{ElectricCurrent, MnaError, MnaOptions, direct::SparseLu, parse};
use std::fmt::Write;

/// Rail of `n` taps fed through `feed` ohms. Each tap draws the same current.
fn rail(n: usize, feed: f64) -> (String, Vec<f64>) {
    let (segment, load, mut volts) = (0.0048, 0.0247, 2.33);
    let mut deck = String::from("Vs rail 0 2.33\n");
    let mut from = String::from("rail");
    let mut expected = Vec::new();
    for k in 0..n {
        let ohms = if k == 0 { feed } else { segment };
        writeln!(deck, "R{k} {from} n{k} {ohms}\nI{k} n{k} 0 {load}").unwrap();
        volts -= load * (n - k) as f64 * ohms;
        expected.push(volts);
        from = format!("n{k}");
    }
    (deck, expected)
}

#[test]
fn long_rails_match_the_ladder_sum() {
    for (n, feed) in [(24, 1.), (200, 1e-3), (200, 1.), (5000, 1.)] {
        let (deck, expected) = rail(n, feed);
        let circuit = parse(&deck).unwrap();
        let scale = expected.iter().fold(1_f64, |m, v| m.max(v.abs()));
        // A node voltage rounds to about scale * EPSILON, which is this much
        // current through one segment. No solver can balance a node below it.
        let rounding = 8. * scale * f64::EPSILON / 0.0048;
        let limits = MnaOptions {
            current_absolute: ElectricCurrent::from_base(rounding.max(1e-12)),
            ..Default::default()
        };
        let point = circuit.operating_point_direct::<SparseLu>(limits).unwrap();
        for (k, want) in expected.iter().enumerate() {
            let (name, got) = point.probes.volts[k + 2];
            assert_eq!(name, format!("n{k}"));
            assert!((got.into_base() - want).abs() < 1e-9 * scale, "{n} {k}");
        }
    }
}

#[test]
fn mesh_matches_the_iterative_solver() {
    let mut deck = String::from("Vs n0_0 0 10\nRg n11_11 0 3\n");
    for i in 0..12 {
        for j in 0..12 {
            let ohms = 1. + ((7 * i + 13 * j) % 11) as f64;
            if i < 11 {
                writeln!(deck, "Rv{i}_{j} n{i}_{j} n{}_{j} {ohms}", i + 1).unwrap();
            }
            if j < 11 {
                writeln!(deck, "Rh{i}_{j} n{i}_{j} n{i}_{} {}", j + 1, 12. - ohms).unwrap();
            }
        }
    }
    let circuit = parse(&deck).unwrap();
    let direct = circuit
        .operating_point_direct::<SparseLu>(Default::default())
        .unwrap();
    let krylov = circuit.operating_point_mna(Default::default()).unwrap();
    for ((name, a), (_, b)) in direct.probes.volts.iter().zip(&krylov.probes.volts) {
        assert!((a.into_base() - b.into_base()).abs() < 1e-8, "{name}");
    }
}

#[test]
fn zero_diagonals_and_feedback_need_off_diagonal_pivots() {
    // The six-device pivot reproducer of docs/pivoted-direct.md.
    let circuit = parse(
        "Vleft a mid -5\nVright b mid 2\nRleft 0 a 4\nRright 0 b 8\nRmid mid a 128\nRtap tap a 128",
    )
    .unwrap();
    let point = circuit
        .operating_point_direct::<SparseLu>(Default::default())
        .unwrap();
    for (name, want) in [
        ("a", -7. / 3.),
        ("tap", -7. / 3.),
        ("mid", 8. / 3.),
        ("b", 14. / 3.),
    ] {
        let got = point
            .probes
            .volts
            .iter()
            .find(|(n, _)| *n == name)
            .unwrap()
            .1;
        assert!((got.into_base() - want).abs() < 1e-12, "{name}");
    }
}

#[test]
fn singular_feedback_is_reported() {
    // The transconductance cancels the load conductance.
    let circuit = parse("G1 n 0 n 0 -0.5\nR1 n 0 2\nI1 0 n 1").unwrap();
    assert!(matches!(
        circuit.operating_point_direct::<SparseLu>(Default::default()),
        Err(MnaError::RankDeficient)
    ));
}

#[test]
fn sweep_reuses_the_factor() {
    let circuit = parse("Vs a 0 1\nR1 a b 1k\nR2 b 0 2k\n.dc Vs 0 3 1.5").unwrap();
    let mut sweep = circuit
        .dc_sweep_direct::<SparseLu>(Default::default())
        .unwrap();
    for want in [0., 1., 2.] {
        let sample = sweep.next_point().unwrap().unwrap();
        assert!((sample.result.probes.volts[2].1.into_base() - want).abs() < 1e-14);
    }
    assert!(sweep.next_point().unwrap().is_none());
}

#[test]
fn hub_with_many_loads_matches_the_parallel_sum() {
    // Each leaf puts 110 ohm across the hub.
    let n = 20_000;
    let mut deck = String::from("Vs s 0 5\nRf s hub 0.01\n");
    for k in 0..n {
        writeln!(deck, "Ra{k} hub l{k} 10\nRb{k} l{k} 0 100").unwrap();
    }
    let circuit = parse(&deck).unwrap();
    // The hub sums 20,000 branch currents, so its balance has a higher rounding floor.
    let limits = MnaOptions {
        current_absolute: ElectricCurrent::from_base(1e-9),
        ..Default::default()
    };
    let point = circuit.operating_point_direct::<SparseLu>(limits).unwrap();
    let load = 110. / f64::from(n);
    let hub = 5. * load / (load + 0.01);
    let find = |name: &str| {
        let found = point.probes.volts.iter().find(|(n, _)| *n == name);
        found.unwrap().1.into_base()
    };
    assert!((find("hub") - hub).abs() < 1e-11);
    assert!((find("l19999") - hub / 1.1).abs() < 1e-11);
}
