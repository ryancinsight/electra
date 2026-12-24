//! C and L cards in DC decks: a capacitor is an open circuit at DC and an
//! inductor an ideal short whose current the MNA solvers report.
use electra_circuit::{direct::SparseLu, parse};
use std::collections::HashMap;

fn probes(text: &str) -> (HashMap<String, f64>, HashMap<String, f64>) {
    let circuit = parse(text).unwrap();
    let point = circuit
        .operating_point_direct::<SparseLu>(Default::default())
        .unwrap();
    let volts = point
        .probes
        .volts
        .into_iter()
        .map(|(n, v)| (n.to_owned(), v.into_base()))
        .collect();
    let amperes = point
        .probes
        .amperes
        .into_iter()
        .map(|(n, i)| (n.to_owned(), i.into_base()))
        .collect();
    (volts, amperes)
}

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-9 * expected.abs().max(1.),
        "{actual} vs {expected}"
    );
}

#[test]
fn burst_rlc_deck_operating_point_is_the_dc_steady_state() {
    // The oracle test's RLC deck: the capacitor blocks DC, so the source
    // delivers nothing and the motional arm sits discharged.
    let (v, i) = probes("Vsrc in 0 50\nRs in x 2\nL1 x a 1.013212\nC1 a b 1e-9\nRm b 0 636.62");
    close(v["in"], 50.);
    close(v["x"], 50.);
    close(v["a"], 50.);
    close(v["b"], 0.);
    close(i["Vsrc"], 0.);
    close(i["L1"], 0.);
    close(i["C1"], 0.);
    close(i["Rm"], 0.);
}

#[test]
fn series_rl_carries_the_resistor_current_at_dc() {
    let (v, i) = probes("V1 a 0 10\nR1 a b 2\nL1 b 0 3");
    close(v["b"], 0.);
    close(i["R1"], 5.);
    close(i["L1"], 5.);
    close(i["V1"], -5.);
}

#[test]
fn capacitor_charges_to_the_open_circuit_voltage_on_both_paths() {
    let text = "V1 a 0 10\nR1 a b 2\nC1 b 0 1u";
    let (v, i) = probes(text);
    close(v["b"], 10.);
    close(i["R1"], 0.);
    close(i["C1"], 0.);
    // The reduced solver agrees: a capacitor alone needs no MNA.
    let circuit = parse(text).unwrap();
    assert!(!circuit.requires_mna());
    let point = circuit.operating_point(Default::default()).unwrap();
    let reduced: HashMap<_, _> = point
        .volts
        .into_iter()
        .map(|(n, v)| (n.to_owned(), v.into_base()))
        .collect();
    close(reduced["b"], 10.);
}

#[test]
fn reduced_solver_refuses_inductors_instead_of_dropping_the_short() {
    let circuit = parse("V1 a 0 10\nR1 a b 2\nL1 b 0 3").unwrap();
    assert!(circuit.requires_mna());
    assert!(circuit.operating_point(Default::default()).is_err());
}

#[test]
fn nonpositive_or_nonfinite_reactive_values_fail_at_parse() {
    for text in [
        "V1 a 0 5\nC1 a 0 0",
        "V1 a 0 5\nC1 a 0 -1u",
        "V1 a 0 5\nL1 a 0 0",
        "V1 a 0 5\nL1 a 0 -3",
    ] {
        assert!(parse(text).is_err(), "{text}");
    }
}

#[test]
fn capacitor_only_node_fails_closed_on_both_paths() {
    let circuit = parse("V1 a 0 5\nR1 a 0 1k\nC1 a c 1u").unwrap();
    assert!(circuit.operating_point(Default::default()).is_err());
    assert!(
        circuit
            .operating_point_direct::<SparseLu>(Default::default())
            .is_err()
    );
}
