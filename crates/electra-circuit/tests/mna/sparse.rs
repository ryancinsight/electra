//! First-party sparse factor on circuits that stall the iterative solvers.
use electra_circuit::{
    Dimensionless, ElectricCurrent, MnaError, MnaOptions, SolveOptions, direct::SparseLu, parse,
};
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
        let point = circuit
            .operating_point_direct::<SparseLu>(Default::default())
            .unwrap();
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

/// Decks with conductances over many decades, their node voltages and one branch
/// current from exact rational arithmetic. The iterative solvers fail on all but the last,
/// which the reduced solver accepts with an error of 15 uV.
#[test]
fn wide_conductance_spreads_match_exact_arithmetic() {
    let cases: [(&str, &[f64], (&str, f64)); 4] = [
        (
            "R0 1 0 2.91meg\nR1 2 0 82.86k\nR2 1 0 6.14\nR3 2 1 33.41k\nV4 1 0 15.85\n\
             H5 1 2 V4 2.18meg\nE6 0 2 1 2 -27.05",
            &[15.85, 15.2849376114082],
            ("V4", 2.5920293054669744e-7),
        ),
        (
            "R0 1 0 14.17k\nR1 2 1 20.06k\nR2 3 2 92.78\nR3 4 1 64.31k\nR4 3 2 19.64k\n\
             R5 0 4 97.49meg\nR6 4 1 91.53meg\nI7 2 0 69.37\nI8 2 0 23.67m\nV9 4 2 -88.15m",
            &[
                -983011.2736021497,
                -2043576.7458254567,
                -2043576.7458254567,
                -2043576.8339754567,
            ],
            ("V9", 16.524005382686585),
        ),
        (
            "R0 1 0 35.84\nR1 2 0 30.9k\nR2 3 2 4.62k\nR3 4 3 86.18\nR4 5 2 2.26m\nR5 6 4 81.9m\n\
             R6 0 3 15.93\nI7 0 3 75.97\nI8 1 4 87.22u\nV9 5 6 -65.49m",
            &[
                -0.0031259648,
                1206.2190292454823,
                1209.5816425169987,
                1206.2877432784205,
                1206.2191158224125,
                1206.2846058224125,
            ],
            ("R4", 0.03830837616823064),
        ),
        (
            "R0 1 0 78.04m\nR1 2 1 15.14meg\nR2 3 1 26.28k\nR3 4 0 68.19meg\nR4 5 3 35.93m\n\
             R5 6 3 42.21m\nR6 7 2 18.75meg\nR7 6 5 85.09k\nR8 0 5 75.34\nV9 2 3 -24.13m",
            &[
                -1.240227648403479e-10,
                -0.024129880211029738,
                1.1978897026051876e-7,
                0.,
                1.1973186959343685e-7,
                1.1978897023219324e-7,
                -0.024129880211029738,
            ],
            ("R4", -1.5892197907572275e-9),
        ),
    ];
    for (deck, volts, (branch, current)) in cases {
        let circuit = parse(deck).unwrap();
        let point = circuit
            .operating_point_direct::<SparseLu>(Default::default())
            .unwrap();
        let find =
            |list: &[(&str, f64)], name: &str| list.iter().find(|entry| entry.0 == name).unwrap().1;
        let nodes: Vec<_> = point
            .probes
            .volts
            .iter()
            .map(|v| (v.0, v.1.into_base()))
            .collect();
        for (k, want) in volts.iter().enumerate() {
            let got = find(&nodes, &(k + 1).to_string());
            assert!((got - want).abs() <= 1e-10 * want.abs(), "{got} for {want}");
        }
        let currents: Vec<_> = point
            .probes
            .amperes
            .iter()
            .map(|i| (i.0, i.1.into_base()))
            .collect();
        let got = find(&currents, branch);
        assert!((got / current - 1.).abs() < 1e-10, "{got} for {current}");
    }
}

/// No current can flow to ground here, so node 1 is at exactly 0 V. A large current runs in
/// the loop beside it. Any mismatch between the two rows of `R3` would lift the node.
#[test]
fn a_large_loop_current_does_not_leak_into_a_high_impedance_node() {
    let deck = "R0 1 0 33.18g\nR1 2 1 16.63\nR2 3 1 54.46m\nR3 4 3 39.64u\nV4 3 4 59.4m";
    let circuit = parse(deck).unwrap();
    let point = circuit
        .operating_point_direct::<SparseLu>(Default::default())
        .unwrap();
    for (name, volts) in &point.probes.volts {
        let want = if *name == "4" { -0.0594 } else { 0. };
        let got = volts.into_base();
        assert!((got - want).abs() < 1e-15, "{name} {got}");
    }
}

/// A cube of resistors fills in until the rest is dense.
#[test]
fn cube_matches_the_iterative_solver() {
    let n = 9;
    let mut deck = String::from("Vs n0_0_0 0 10\n");
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let here = format!("{i}_{j}_{k}");
                writeln!(deck, "Rg{here} n{here} 0 1k").unwrap();
                let next = [(i + 1, j, k), (i, j + 1, k), (i, j, k + 1)];
                for (axis, (a, b, c)) in next.into_iter().enumerate() {
                    if a.max(b).max(c) < n {
                        let ohms = 1 + (7 * i + 13 * j + 5 * k + axis) % 11;
                        writeln!(deck, "R{axis}_{here} n{here} n{a}_{b}_{c} {ohms}").unwrap();
                    }
                }
            }
        }
    }
    let circuit = parse(&deck).unwrap();
    let direct = circuit
        .operating_point_direct::<SparseLu>(Default::default())
        .unwrap();
    let tight = SolveOptions {
        absolute: ElectricCurrent::from_base(1e-13),
        relative: Dimensionless::from_base(1e-13),
        ..Default::default()
    };
    let reduced = circuit.operating_point(tight).unwrap();
    for (a, b) in direct.probes.volts.iter().zip(&reduced.volts) {
        assert_eq!(a.0, b.0);
        assert!((a.1.into_base() - b.1.into_base()).abs() < 1e-9, "{}", a.0);
    }
}

/// Voltage sources controlled from nodes inside a mesh, each loaded back into the mesh.
#[test]
fn amplifiers_inside_a_mesh_hold_their_gain() {
    let n = 24;
    let mut deck = String::from("Vs n0_0 0 5\n");
    for i in 0..n {
        for j in 0..n {
            writeln!(deck, "Rg{i}_{j} n{i}_{j} 0 1k").unwrap();
            for (axis, (a, b)) in [(i + 1, j), (i, j + 1)].into_iter().enumerate() {
                if a < n && b < n {
                    let ohms = 1 + (7 * i + 13 * j + axis) % 11;
                    writeln!(deck, "R{axis}_{i}_{j} n{i}_{j} n{a}_{b} {ohms}").unwrap();
                }
            }
            if (i + 3 * j) % 17 == 5 {
                writeln!(deck, "E{i}_{j} o{i}_{j} 0 n{i}_{j} 0 -0.5").unwrap();
                writeln!(deck, "Ro{i}_{j} o{i}_{j} n{j}_{i} 220").unwrap();
            }
        }
    }
    let circuit = parse(&deck).unwrap();
    // The solver itself checks the current balance of every node.
    let point = circuit
        .operating_point_direct::<SparseLu>(Default::default())
        .unwrap();
    let volts = &point.probes.volts;
    let find = |name: &str| volts.iter().find(|v| v.0 == name).unwrap().1.into_base();
    let outputs = volts.iter().filter(|v| v.0.starts_with('o'));
    let mut count = 0;
    for (name, output) in outputs {
        let input = find(&name.replacen('o', "n", 1));
        assert!((output.into_base() + 0.5 * input).abs() < 1e-12, "{name}");
        count += 1;
    }
    assert!(count > 20);
}
