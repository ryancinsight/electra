//! C and L cards in DC decks: a capacitor is an open circuit at DC and an
//! inductor an ideal short whose current the MNA solvers report.
use electra_circuit::{
    Dimensionless, ElectricCurrent, MnaError,
    direct::SparseLu,
    nonlinear::NonlinearCircuit,
    parse,
    semiconductor::{DiodeModel, JunctionDiode, ThermodynamicTemperature},
    tolerance::{Spread, Study, StudyError},
};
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

/// The inductor asks for the general solver, which names the open node as the reduced one does.
#[test]
fn an_open_node_beside_an_inductor_is_named() {
    let deck = "V1 in 0 5\nR1 in a 10\nL1 a 0 1m\nC1 a b 1u\nC2 b 0 1u";
    let circuit = parse(deck).unwrap();
    let error = circuit.operating_point_direct::<SparseLu>(Default::default());
    assert!(matches!(error, Err(MnaError::Floating(3))));
}

#[test]
fn a_transient_deck_can_hold_a_loop_of_inductors_without_dc_currents() {
    let deck = "V1 in 0 5\nR1 in a 10\nL1 a 0 1m\nL2 a 0 2m\n.tran 1u 10u";
    let circuit = parse(deck).unwrap();
    let error = circuit.operating_point_direct::<SparseLu>(Default::default());
    assert!(matches!(error, Err(MnaError::RankDeficient)));
    circuit.transient().unwrap();
    // Two sources at one node have no solution over time either.
    assert!(parse(&format!("{deck}\nV2 in 0 5")).is_err());
}

#[test]
fn voltage_and_inductor_loops_are_diagnosed_without_panicking() {
    // Incompatible voltage across an ideal inductor short.
    assert!(parse("V1 a 0 5\nL1 a 0 1m").is_err());
    // Redundant 0 V loop of parallel inductors.
    assert!(parse("V1 in 0 5\nR1 in a 10\nL1 a 0 1m\nL2 a 0 2m").is_err());
}

#[test]
fn nonlinear_and_tolerance_reject_varying_reactive_parts_and_keep_fixed_ones() {
    let model = DiodeModel::new(
        JunctionDiode::new(
            ElectricCurrent::from_base(1e-12),
            Dimensionless::from_base(1.2),
            ThermodynamicTemperature::from_base(300.15),
        )
        .unwrap(),
    );
    let circuit = parse("V1 in 0 5\nR1 in a 1k\nL1 a b 1m\nC1 out 0 1u\nR2 out 0 2k").unwrap();
    let mut nl = NonlinearCircuit::new(circuit);
    nl.diode("D1", ["b", "out"], &model).unwrap();
    let point = nl.operating_point(Default::default()).unwrap();
    let v = |name: &str| {
        point
            .linear
            .probes
            .volts
            .iter()
            .find(|(n, _)| *n == name)
            .unwrap()
            .1
            .into_base()
    };
    let (v_a, v_b, v_out) = (v("a"), v("b"), v("out"));
    assert!((v_a - v_b).abs() < 1e-12);
    assert!(v_b > v_out && v_out > 0., "{v_b} vs {v_out}");

    let mut study = Study::new(&nl, Default::default());
    assert!(matches!(
        study.vary(&["C1"], Dimensionless::from_base(0.1), Spread::Uniform),
        Err(StudyError::Tolerance(_))
    ));
    assert!(matches!(
        study.vary(&["L1"], Dimensionless::from_base(0.1), Spread::Uniform),
        Err(StudyError::Tolerance(_))
    ));
    study
        .vary(
            &["R1", "R2"],
            Dimensionless::from_base(0.05),
            Spread::Uniform,
        )
        .unwrap();
    let vout = study.voltage("out").unwrap();
    let il1 = study.current("L1").unwrap();
    let ic1 = study.current("C1").unwrap();
    let corners = study.corners().unwrap();
    let [lo, hi] = corners.range(vout);
    assert!(lo < hi);
    let [ilo, ihi] = corners.range(il1);
    assert!(ilo.into_base() > 0. && ihi > ilo);
    let [clo, chi] = corners.range(ic1);
    assert_eq!(clo.into_base(), 0.);
    assert_eq!(chi.into_base(), 0.);
    // Sensitivities exist cleanly even with C and L in the circuit.
    let sens = study.sensitivity(il1).unwrap();
    assert!(
        sens.iter()
            .any(|s| s.part == "R1" && s.change.into_base() < 0.)
    );
    assert!(
        sens.iter()
            .any(|s| s.part == "C1" && s.change.into_base() == 0.)
    );
    assert!(
        sens.iter()
            .any(|s| s.part == "L1" && s.change.into_base() == 0.)
    );
}
