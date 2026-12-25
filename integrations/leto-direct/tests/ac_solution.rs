//! End-to-end comparisons with independent passive circuit solutions.
use electra_ac::{
    Capacitance, Complex64, ElectricConductance, ElectricalImpedance, Frequency, RcLadder, Stage,
};
use electra_circuit::parse_ac;
use electra_leto_direct::ac::solve;
use std::{f64::consts::TAU, path::Path, process::Command};

fn near(actual: Complex64, expected: Complex64) {
    let d = actual - expected;
    assert!(
        d.re.hypot(d.im) < 2e-12 * expected.re.hypot(expected.im).max(1e-15),
        "{actual:?} vs {expected:?}"
    );
}

#[test]
fn cli_solves_bridge_with_analytical_voltages_and_currents() {
    let out = Command::new(env!("CARGO_BIN_EXE_electra-ac-solve"))
        .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/ac-bridge.cir"))
        .arg(TAU.recip().to_string())
        .output()
        .unwrap();
    assert!(out.status.success(), "{:?}", out.stderr);
    let csv = String::from_utf8(out.stdout).unwrap();
    let v = |node: &str| {
        let row = csv
            .lines()
            .find(|s| s.split(',').next() == Some(node))
            .unwrap();
        let mut fields = row.split(',').skip(1);
        Complex64::new(
            fields.next().unwrap().parse().unwrap(),
            fields.next().unwrap().parse().unwrap(),
        )
    };
    let a = v("\"a\"");
    let b = v("\"b\"");
    let den = Complex64::new(6., 5.);
    near(a, Complex64::new(3., 2.) / den);
    near(b, Complex64::new(2., 2.) / den);
    near(
        Complex64::new(0., 1.) * (a - b),
        Complex64::new(0., 1.) / den,
    );
}

#[test]
fn two_pole_ladder_agrees_at_dc_and_across_frequency() {
    let deck = parse_ac("V1 in 0 AC 1\nR1 in a 1k\nC1 a 0 1u\nR2 a b 1k\nC2 b 0 1u").unwrap();
    let cells = [Stage::new(
        ElectricalImpedance::from_base(1000.),
        Capacitance::from_base(1e-6),
        ElectricConductance::default(),
    )
    .unwrap(); 2];
    let ladder = RcLadder::new(&cells).unwrap();
    for hz in [0., 0.01, 1., 100., 1000., 10000.] {
        let f = Frequency::from_base(hz);
        let point = solve(&deck, f).unwrap();
        near(
            point.volts[3].into_base(),
            ladder.at(f).unwrap().gain.into_base(),
        );
        assert!(point.residual.into_base() < 1e-15);
    }
}

#[test]
fn inductive_divider_and_fully_prescribed_deck() {
    let f = Frequency::from_base(TAU.recip());
    let deck = parse_ac("V1 in 0 AC 1 90\nR1 in out 1\nL1 out 0 1").unwrap();
    near(
        solve(&deck, f).unwrap().volts[2].into_base(),
        Complex64::new(-0.5, 0.5),
    );
    let fixed = parse_ac("V1 in 0 AC 2\nR1 in 0 1").unwrap();
    near(
        solve(&fixed, f).unwrap().volts[1].into_base(),
        Complex64::from(2.),
    );
}

#[test]
fn rejects_unanchored_resonant_and_oversize_systems() {
    let f = Frequency::from_base(TAU.recip());
    for text in ["R1 a b 1\nR2 b c 3\nR3 c a 7", "C1 n 0 1\nL1 n 0 1"] {
        assert!(solve(&parse_ac(text).unwrap(), f).is_err());
    }
    let mut text = String::new();
    // A wide circulant exceeds the banded storage budget.
    for i in 0..130 {
        for step in 1..=33 {
            text.push_str(&format!("R{i}_{step} n{i} n{} 1\n", (i + step) % 130));
        }
    }
    text.push_str("Rground n0 0 1");
    assert!(
        solve(&parse_ac(&text).unwrap(), f)
            .err()
            .unwrap()
            .to_string()
            .contains("irreducible AC core")
    );
}

#[test]
fn separate_rows_can_have_extremely_different_admittance_scales() {
    let deck = parse_ac("V1 in 0 AC 1\nR1 in a 1e150\nR2 a 0 1e150\nR3 in b 1e-150\nR4 b 0 1e-150")
        .unwrap();
    let point = solve(&deck, Frequency::from_base(1.)).unwrap();
    near(point.volts[2].into_base(), Complex64::from(0.5));
    near(point.volts[3].into_base(), Complex64::from(0.5));
}

/// Current through one branch, by its source line.
fn current(deck: &electra_circuit::AcDeck, f: Frequency, line: usize) -> Complex64 {
    let point = solve(deck, f).unwrap();
    let mut found = None;
    point
        .branch_currents(deck, f, |at, _, amps| {
            if at == line {
                found = Some(amps.into_base());
            }
        })
        .unwrap();
    found.unwrap()
}

/// The bridging 1 F capacitor takes 0.2 A at a drop of 0.3 nV at 100 MHz, while its ends stand
/// at 0.4 V. One number for each voltage cannot hold that drop.
#[test]
fn bridge_currents_are_exact_from_1_hz_to_100_mhz() {
    let text = include_str!("../../../examples/ac-bridge.cir");
    let deck = parse_ac(text).unwrap();
    let bridge = 1 + text.lines().position(|l| l.starts_with("Cbridge")).unwrap();
    for step in 0..=80 {
        let hz = 10_f64.powf(0.1 * f64::from(step));
        let f = Frequency::from_base(hz);
        let y = Complex64::new(0., TAU * hz);
        let den = Complex64::from(6.) + y * 5.;
        let point = solve(&deck, f).unwrap_or_else(|e| panic!("{hz} Hz: {e}"));
        assert!(
            point.residual.into_base() < 1e-13,
            "{hz} Hz {:?}",
            point.residual
        );
        for (name, expected) in [("a", y * 2. + 3.), ("b", y * 2. + 2.)] {
            let node = deck.nodes().iter().position(|n| n == name).unwrap();
            near(point.volts[node].into_base(), expected / den);
        }
        near(current(&deck, f, bridge), y / den);
    }
}

#[test]
fn a_drop_below_the_rounding_of_the_supply_keeps_its_current() {
    let deck = parse_ac("V1 in 0 AC 1\nR1 in out 1e-18\nR2 out 0 1").unwrap();
    let f = Frequency::from_base(1.);
    near(current(&deck, f, 2), Complex64::from(1.));
    near(current(&deck, f, 3), Complex64::from(1.));
}

/// More than 128 nodes use the tree and the band solver. A stiff link in either loses its
/// drop in the same way.
#[test]
fn large_components_refine_stiff_links_too() {
    for ring in [false, true] {
        let mut text = String::from("V1 in 0 AC 1\nCstiff in n0 1\n");
        for i in 0..200 {
            text.push_str(&format!("R{i} n{i} n{} 1\nG{i} n{i} 0 1k\n", i + 1).replace("G", "Rg"));
        }
        if ring {
            text.push_str("Rclose n200 n0 1\n");
        }
        let deck = parse_ac(&text).unwrap();
        for hz in [1., 1e4, 1e8] {
            let f = Frequency::from_base(hz);
            let point = solve(&deck, f).unwrap_or_else(|e| panic!("{ring} {hz} Hz: {e}"));
            assert!(
                point.residual.into_base() < 1e-14,
                "{ring} {hz} {:?}",
                point.residual
            );
            // The link carries what all the loads together take.
            let (mut link, mut loads) = (Complex64::default(), Complex64::default());
            point
                .branch_currents(&deck, f, |line, [from, to], amps| {
                    let amps = amps.into_base();
                    if line == 2 {
                        link = amps;
                    } else if to == 0 {
                        loads += amps;
                    } else {
                        assert_ne!(from, 0);
                    }
                })
                .unwrap();
            near(link, loads);
        }
    }
}

/// The first voltages miss the balance of a node with a very small current. The correction
/// repairs them, so the check comes after it. The references have 50 digits before rounding.
#[test]
fn the_balance_of_a_small_node_is_checked_after_the_correction() {
    let deck = parse_ac(
        "V in 0 AC 1\nL1 a 0 8.55176n\nL2 b a 1.19164u\nL3 b 0 27.6348u\nR4 c b 24.9313\n\
         R5 c 0 0.171975m\nC6 d c 1.76646n\nR7 e d 2438.29\nR8 e in 0.432424m",
    )
    .unwrap();
    let point = solve(&deck, Frequency::from_base(499.6e3)).unwrap();
    for (node, re, im) in [
        ("a", 5.024095151193936e-12, 7.16587842768763e-11),
        ("b", 7.051036981766229e-10, 1.0056910205703212e-8),
        ("c", 7.014675890751001e-8, 5.188260998927956e-9),
        ("d", 0.005440679958434629, -0.07355955963207964),
        ("e", 0.9999998236176816, -1.3045582507872088e-8),
    ] {
        let index = deck.nodes().iter().position(|n| n == node).unwrap();
        near(point.volts[index].into_base(), Complex64::new(re, im));
    }
}

/// The voltages fade by a factor of 1,000 in each section. The rest that a correction adds at
/// the far end is below the number range, and the first result must stay.
#[test]
fn a_correction_outside_the_number_range_keeps_the_first_result() {
    use std::fmt::Write;
    let sections = 104;
    let mut text = String::from("V in 0 AC 1\nRlink in a0 10u\nR0 a0 0 1\n");
    for i in 0..sections {
        writeln!(text, "Rs{i} a{i} a{} 1k\nRp{i} a{} 0 1", i + 1, i + 1).unwrap();
    }
    let point = solve(&parse_ac(&text).unwrap(), Frequency::from_base(50.)).unwrap();
    let load = (0..sections).fold(1., |shunt: f64, _| 1. + (1000. + shunt.recip()).recip());
    near(
        point.volts[2].into_base(),
        Complex64::from(1. / (1. + 1e-5 * load)),
    );
}

#[test]
fn original_branch_current_readback_keeps_direction_and_source_line() {
    let deck = parse_ac("V1 in 0 AC 1 90\nR1 in out 1\nL1 out 0 1").unwrap();
    let f = Frequency::from_base(TAU.recip());
    let point = solve(&deck, f).unwrap();
    let mut currents = Vec::new();
    deck.branch_currents(f, &point.volts, |line, ends, amps| {
        currents.push((line, ends, amps.into_base()))
    })
    .unwrap();
    assert_eq!(currents.len(), 2);
    assert_eq!((currents[0].0, currents[0].1), (2, [1, 2]));
    assert_eq!((currents[1].0, currents[1].1), (3, [2, 0]));
    for (_, _, z) in currents {
        near(z, Complex64::new(0.5, 0.5));
    }
}

#[test]
fn solves_many_interleaved_rc_channels_with_shared_drive() {
    let mut text = String::from("V in 0 AC 1\n");
    for i in 0..256 {
        text.push_str(&format!("R{i} in a{i} 1\n"));
    }
    for i in (0..256).rev() {
        text.push_str(&format!("Rs{i} a{i} b{i} 1\nC{i} b{i} 0 1\n"));
    }
    let deck = parse_ac(&text).unwrap();
    let point = solve(&deck, Frequency::from_base(TAU.recip())).unwrap();
    for (label, v) in deck.nodes().iter().zip(point.volts) {
        if label.starts_with('a') {
            near(v.into_base(), Complex64::new(0.6, -0.2));
        }
        if label.starts_with('b') {
            near(v.into_base(), Complex64::new(0.2, -0.4));
        }
    }
}

#[test]
fn a_dc_open_splits_a_chain_that_uses_the_tree_solver_at_ac() {
    let mut text = String::from("V in 0 AC 1\n");
    for i in 0..129 {
        text.push_str(&format!("R{i} in n{i} 1\n"));
        if i > 0 {
            text.push_str(&format!("C{i} n{i} n{} 1\n", i - 1));
        }
    }
    let deck = parse_ac(&text).unwrap();
    assert!(
        solve(&deck, Frequency::from_base(0.)).unwrap().volts[2..]
            .iter()
            .all(|v| v.into_base() == Complex64::from(1.))
    );
    let point = solve(&deck, Frequency::from_base(1.)).unwrap();
    for v in &point.volts[2..] {
        near(v.into_base(), Complex64::from(1.));
    }
}

#[test]
fn large_branched_star_matches_loaded_node_solution() {
    let mut text = String::from("Vdrive drive 0 AC 1\n");
    // Intern a leaf first so traversal starts away from the branching hub.
    for i in 0..200 {
        text.push_str(&format!("R{i} leaf{i} hub 1\nC{i} leaf{i} 0 1\n"));
    }
    text.push_str("Rdrive drive hub 1\n");
    let deck = parse_ac(&text).unwrap();
    let point = solve(&deck, Frequency::from_base(TAU.recip())).unwrap();
    let hub = Complex64::from(1.) / Complex64::new(101., 100.);
    let leaf = hub / Complex64::new(1., 1.);
    for (node, v) in deck.nodes().iter().zip(point.volts) {
        if node.starts_with("leaf") {
            near(v.into_base(), leaf);
        }
        if node == "hub" {
            near(v.into_base(), hub);
        }
    }
}

#[test]
fn resonant_leaf_constraint_is_solved() {
    let mut text = String::from("Vdrive drive 0 AC 1\nRdrive drive n0 1\n");
    for i in 1..129 {
        text.push_str(&format!("R{i} n{} n{i} 1\n", i - 1));
    }
    text.push_str("Cleaf n128 leaf 1\nLleaf leaf 0 1\n");
    let deck = parse_ac(&text).unwrap();
    let point = solve(&deck, Frequency::from_base(TAU.recip())).unwrap();
    for (label, v) in deck.nodes().iter().zip(&point.volts) {
        if label == "leaf" {
            near(v.into_base(), Complex64::new(0., 1. / 129.));
        }
        if label == "n128" {
            assert!(v.into_base().re.hypot(v.into_base().im) < 1e-13);
        }
    }
}

#[test]
fn driven_ring_matches_both_analytical_resistor_arms() {
    let mut text = String::from("Vdrive in 0 AC 1 90\nRsource in n0 1\nRload n128 0 1\n");
    for i in 0..256 {
        text.push_str(&format!("R{i} n{i} n{} 1\n", (i + 1) % 256));
    }
    let deck = parse_ac(&text).unwrap();
    let point = solve(&deck, Frequency::from_base(1.)).unwrap();
    for (name, v) in deck.nodes().iter().zip(point.volts) {
        if let Some(index) = name.strip_prefix('n') {
            let i: usize = index.parse().unwrap();
            let distance = i.min(256 - i) as f64;
            near(
                v.into_base(),
                Complex64::new(0., (65. - distance / 2.) / 66.),
            );
        }
    }
}

#[test]
fn series_reduction_preserves_a_multicycle_pivoted_core() {
    let core = "V1 drive 0 AC 1 90\nRin drive a 4\nRac a c 2\nRbc b c 3\nRad a d 5\nRbd b d 7\nRcd c d 9\nRload b 0 1\nCload d 0 0.1\n";
    let f = Frequency::from_base(0.75);
    let reference = parse_ac(&format!("{core}Rab a b 150")).unwrap();
    let exact = solve(&reference, f).unwrap();
    let voltage = |name: &str| {
        exact.volts[reference.nodes().iter().position(|n| n == name).unwrap()].into_base()
    };
    let mut text = String::from(core);
    let mut last = String::from("a");
    for i in 1..=150 {
        let next = if i == 150 {
            "b".to_owned()
        } else {
            format!("n{i}")
        };
        text.push_str(&format!("Rs{i} {last} {next} 1\n"));
        last = next;
    }
    let deck = parse_ac(&text).unwrap();
    let point = solve(&deck, f).unwrap();
    for (name, v) in deck.nodes().iter().zip(point.volts) {
        let expected = if let Some(n) = name.strip_prefix('n') {
            voltage("a")
                + (voltage("b") - voltage("a")) * Complex64::from(n.parse::<f64>().unwrap() / 150.)
        } else {
            voltage(name)
        };
        near(v.into_base(), expected);
    }
}

#[test]
fn resonant_articulation_separates_forty_pivoted_cores() {
    let mut text = String::from(
        "V1 drive 0 AC 1
Ch hub leaf 1
Lh leaf 0 1
",
    );
    for group in 0..40 {
        text.push_str(&format!(
            "Ra{group} drive n{group}_0 1\nRb{group} hub n{group}_0 1\n"
        ));
        for i in 0..4 {
            for j in i + 1..4 {
                text.push_str(&format!("R{group}_{i}_{j} n{group}_{i} n{group}_{j} 1\n"));
            }
        }
    }
    let deck = parse_ac(&text).unwrap();
    let result = solve(&deck, Frequency::from_base(TAU.recip())).unwrap();
    for (label, v) in deck.nodes().iter().zip(&result.volts) {
        if label.starts_with('n') {
            near(v.into_base(), Complex64::from(0.5));
        }
    }
}

#[test]
fn narrow_circulant_solves_all_alternating_voltages() {
    let mut text = String::from("V1 drive 0 AC 1 90\n");
    for i in 0..130 {
        let terminal = if i % 2 == 0 { "0" } else { "drive" };
        text.push_str(&format!("Rt{i} n{i} {terminal} 1\n"));
        for step in [1, 2] {
            text.push_str(&format!("R{i}_{step} n{i} n{} 1\n", (i + step) % 130));
        }
    }
    let deck = parse_ac(&text).unwrap();
    let point = solve(&deck, Frequency::from_base(1.)).unwrap();
    for (label, v) in deck.nodes().iter().zip(point.volts) {
        if let Some(number) = label.strip_prefix('n') {
            let even = number.parse::<usize>().unwrap() % 2 == 0;
            near(
                v.into_base(),
                Complex64::new(0., if even { 0.4 } else { 0.6 }),
            );
        }
    }
}

#[test]
fn center_seeded_cylinder_recovers_axial_voltage_gradient() {
    // First encounter is at the midpoint, where BFS expands toward both ends.
    let mut text = String::from("V1 drive 0 AC 1 90\nRmid n30_0 n30_1 1\n");
    for ring in 0..61 {
        for sector in 0..20 {
            let node = format!("n{ring}_{sector}");
            if (ring, sector) != (30, 0) {
                text.push_str(&format!(
                    "Rr{ring}_{sector} {node} n{ring}_{} 1\n",
                    (sector + 1) % 20
                ));
            }
            if ring > 0 {
                text.push_str(&format!(
                    "Ra{ring}_{sector} {node} n{}_{sector} 1\n",
                    ring - 1
                ));
            }
            if ring == 0 || ring == 60 {
                let terminal = if ring == 0 { "0" } else { "drive" };
                text.push_str(&format!("Rt{ring}_{sector} {node} {terminal} 1\n"));
            }
        }
    }
    let deck = parse_ac(&text).unwrap();
    let point = solve(&deck, Frequency::from_base(1.)).unwrap();
    let mut checked = 0;
    for (name, voltage) in deck.nodes().iter().zip(point.volts) {
        if let Some(label) = name.strip_prefix('n') {
            let ring: u32 = label.split_once('_').unwrap().0.parse().unwrap();
            near(
                voltage.into_base(),
                Complex64::new(0., f64::from(ring + 1) / 62.),
            );
            checked += 1;
        }
    }
    assert_eq!(checked, 1220);
}

#[test]
fn near_resonant_passive_trees_match_analytical_kcl_across_dense_limit() {
    // Independent two-equation oracle: after eliminating the symmetric
    // resistive leaves analytically, G = 1 + leaves/2000, a = 1/(wL),
    // b = wC, and the free-node KCL equations are
    // (G + jb) * hub - jb * leaf = 0
    // -jb * hub + j(b - a) * leaf = -ja.
    // Solve these without ever dividing by the weak leaf pivot (b - a).
    for (hz, inductance, capacitance, cap_literal) in [
        (1000., 1e-3, 25.33029591058444e-6, "25.33029591058444u"),
        (1000., 1e-3, 25.330296e-6, "25.330296u"),
        (1000., 1e-3, 25.3302958e-6, "25.3302958u"),
        (1000., 1e-3, 50e-6, "50u"),
        (TAU.recip(), 1., 1., "1"),
    ] {
        let f = Frequency::from_base(hz);
        let a = (TAU * hz * inductance).recip();
        let b = TAU * hz * capacitance;
        for leaves in [126, 127, 511] {
            let g = 1. + f64::from(leaves) / 2000.;
            let t = (b - a) * g / b;
            let denominator = a * a + t * t;
            let hub = Complex64::new(a * a / denominator, -a * t / denominator);
            let leaf = Complex64::new(hub.re + hub.im * g / b, hub.im - hub.re * g / b);
            for leaf_first in [false, true] {
                for add_loop in [false, true] {
                    let mut text = String::from("V1 in 0 AC 1\n");
                    let inductor = format!("L1 in leaf {inductance}\n");
                    if leaf_first {
                        text.push_str(&inductor);
                        text.push_str("R0 hub 0 1\n");
                    } else {
                        text.push_str("R0 hub 0 1\n");
                        text.push_str(&inductor);
                    }
                    text.push_str(&format!("C1 hub leaf {cap_literal}\n"));
                    for i in 1..=leaves {
                        text.push_str(&format!("Rn{i} hub n{i} 1k\nRg{i} n{i} 0 1k\n"));
                    }
                    if add_loop {
                        // A symmetric edge forces the general sparse-reduction
                        // route above the dense limit but carries zero current.
                        text.push_str("Rloop n1 n2 1k\n");
                    }
                    let deck = parse_ac(&text).unwrap();
                    let point = solve(&deck, f).unwrap_or_else(|err| {
                        panic!(
                            "hz={hz}, C={cap_literal}, leaves={leaves}, leaf_first={leaf_first}, loop={add_loop}: {err}"
                        )
                    });
                    let voltage = |name: &str| {
                        let i = deck.nodes().iter().position(|node| node == name).unwrap();
                        point.volts[i].into_base()
                    };
                    assert_eq!(voltage("0"), Complex64::default());
                    assert_eq!(voltage("in"), Complex64::from(1.));
                    let actual_hub = voltage("hub");
                    let actual_leaf = voltage("leaf");
                    near(actual_hub, hub);
                    near(actual_leaf, leaf);
                    // Reconstruct physical KCL without the solver's assembly or
                    // residual checker. All quantities here are unscaled SI.
                    let branch_c = Complex64::new(0., b) * (actual_hub - actual_leaf);
                    let branch_l = Complex64::new(0., -a) * (actual_leaf - voltage("in"));
                    let leaf_kcl = branch_l - branch_c;
                    let mut hub_kcl = actual_hub + branch_c;
                    let mut worst = leaf_kcl.re.hypot(leaf_kcl.im);
                    for (name, v) in deck.nodes().iter().zip(&point.volts) {
                        if name.starts_with('n') {
                            let node = v.into_base();
                            near(node, hub * Complex64::from(0.5));
                            let branch = (actual_hub - node) * Complex64::from(1e-3);
                            hub_kcl += branch;
                            let mut node_kcl = node * Complex64::from(1e-3) - branch;
                            if add_loop && name == "n1" {
                                node_kcl += (node - voltage("n2")) * Complex64::from(1e-3);
                            }
                            if add_loop && name == "n2" {
                                node_kcl += (node - voltage("n1")) * Complex64::from(1e-3);
                            }
                            worst = worst.max(node_kcl.re.hypot(node_kcl.im));
                        }
                    }
                    worst = worst.max(hub_kcl.re.hypot(hub_kcl.im));
                    assert!(worst < 1e-12, "independent KCL residual {worst:e} A");
                    assert!(point.residual.into_base() < 1e-12);
                }
            }
        }
    }
}

#[test]
fn distributed_weak_leaf_tree_recovers_identical_loaded_hubs() {
    let inductance: f64 = 1.0101010101010102;
    let a = inductance.recip();
    let delta = 1. - a;
    // Each hub has the same independent two-equation solution, so the
    // inter-hub resistors carry zero current even in the large tree.
    let hub = Complex64::new(a * a, -a * delta);
    let hub = hub / Complex64::from(a * a + delta * delta);
    let leaf = Complex64::new(hub.re + hub.im, hub.im - hub.re);
    let mut text = String::from("Vdrive drive 0 AC 1\n");
    for i in 0..1023 {
        text.push_str(&format!(
            "Rg{i} hub{i} 0 1\nC{i} hub{i} leaf{i} 1\nL{i} drive leaf{i} {inductance}\n"
        ));
        if i > 0 {
            text.push_str(&format!("Rt{i} hub{i} hub{} 1\n", (i - 1) / 2));
        }
    }
    let deck = parse_ac(&text).unwrap();
    let point = solve(&deck, Frequency::from_base(TAU.recip())).unwrap();
    for (name, voltage) in deck.nodes().iter().zip(&point.volts) {
        if name.starts_with("hub") {
            near(voltage.into_base(), hub);
        } else if name.starts_with("leaf") {
            near(voltage.into_base(), leaf);
        }
    }
    assert!(point.residual.into_base() < 1e-12);
}
