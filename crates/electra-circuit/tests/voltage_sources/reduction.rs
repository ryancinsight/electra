use super::near;
use electra_circuit::{
    ElectricConductance, ElectricCurrent, ElectricPotential, SolveError, SolveOptions, parse,
};
use electra_network::{Branch, solve};

#[test]
fn original_kcl_is_met_and_a_short_budget_reports_its_imbalance() {
    // In the original circuit all resistor currents are zero. In reduced coordinates
    // the equivalent excitation is -1000 A at z and +3000 A at x.
    let c = parse("Vbias bias 0 1000\nRz z 0 1\nVcell x y 1000\nRx x bias 1\nRy y 0 1\nRyz y z 1")
        .unwrap();
    let edges = [(0, 1), (0, 2), (0, 2), (1, 2)].map(|(from, to)| Branch {
        from,
        to,
        conductance: ElectricConductance::from_base(1.),
    });
    let reduced = solve(
        &[Some(ElectricPotential::default()), None, None],
        &[0., -1000., 3000.].map(ElectricCurrent::from_base),
        &edges,
        Default::default(),
    )
    .unwrap();
    let budget = SolveOptions {
        max_sweeps: reduced.sweeps - 1,
        ..Default::default()
    };
    assert!(
        matches!(c.operating_point(budget),Err(SolveError::NoConvergence {sweeps,max_residual})
        if sweeps==reduced.sweeps - 1 && max_residual.into_base()>1e-12)
    );
    let full = c.operating_point(Default::default()).unwrap();
    assert!(full.sweeps >= reduced.sweeps);
    for &(_, i) in &full.amperes {
        near(i, 0.);
    }
    assert!(full.residual_amperes.into_base() <= 1.01e-12);
}

/// The drop across a stiff resistor can be below the rounding of its two voltages, and the
/// equivalent excitation of a source next to it is rounded too. The references are exact
/// rational solutions of the decks.
#[test]
fn stiff_resistors_keep_their_currents() {
    let grounded = "V1 a 0 1000\nR1 a b 1k\nR2 b c 10u\nR3 c 0 1k";
    let floating = "R0 1 0 35.84\nR1 2 0 30.9k\nR2 3 2 4.62k\nR3 4 3 86.18\nR4 5 2 2.26m\n\
         R5 6 4 81.9m\nR6 0 3 15.93\nI7 0 3 75.97\nI8 1 4 87.22u\nV9 5 6 -65.49m";
    let exact: [&[f64]; 2] = [
        &[-0.4999999975, 0.4999999975, 0.4999999975, 0.4999999975],
        &[
            -8.722e-05,
            0.039036214538688746,
            0.0007278383704581029,
            -0.038221156168230644,
            0.03830837616823064,
            -0.03830837616823064,
            -75.93105100546131,
            75.97,
            8.722e-05,
            -0.03830837616823064,
        ],
    ];
    for (deck, exact) in [grounded, floating].into_iter().zip(exact) {
        let circuit = parse(deck).unwrap();
        let result = circuit.operating_point(Default::default()).unwrap();
        for (&(name, current), &expected) in result.amperes.iter().zip(exact) {
            let error = (current.into_base() - expected).abs();
            // The accepted imbalance at a node is 1e-10 of its currents, up to 76 A here.
            assert!(error < 1e-8 * expected.abs().max(1.), "{name} {current:?}");
        }
        near(result.volts[0].1, 0.);
    }
}
