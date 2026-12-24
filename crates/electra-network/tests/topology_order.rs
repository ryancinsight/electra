//! Fixed terms and free neighbours must retain input order through topology preparation.
use aequitas::systems::si::quantities::{ElectricConductance, ElectricCurrent, ElectricPotential};
use electra_network::{Branch, Error, PreparedNetwork};

fn branch(
    from: usize,
    to: usize,
) -> Branch<aequitas::systems::si::dimensions::ElectricConductance> {
    Branch {
        from,
        to,
        conductance: ElectricConductance::from_base(1.),
    }
}

#[test]
fn cancellation_preserves_boundary_order_across_orientations_and_reuse() {
    let mut fixed =
        [Some(1e16), None, Some(-1e16), Some(1.)].map(|v| v.map(ElectricPotential::from_base));
    let edges = [branch(1, 0), branch(2, 1), branch(1, 3), branch(0, 3)];
    let injections = [ElectricCurrent::default(); 4];
    let mut network = PreparedNetwork::new(&fixed, &edges).unwrap();
    for last in [1., -2.] {
        fixed[3] = Some(ElectricPotential::from_base(last));
        let point = network
            .solve(&fixed, &injections, Default::default())
            .unwrap();
        assert_eq!(
            point.potentials[1].into_base().to_bits(),
            (last / 3.).to_bits()
        );
        assert_eq!(point.reactions[1].into_base().to_bits(), 0_f64.to_bits());
    }
}

#[test]
fn disconnected_parallel_edges_report_lowest_unanchored_node() {
    let fixed =
        [None, None, Some(1.), None, None, None].map(|v| v.map(ElectricPotential::from_base));
    let edges = [
        branch(1, 4),
        branch(3, 2),
        branch(5, 0),
        branch(0, 3),
        branch(3, 2),
        branch(4, 1),
    ];
    assert!(matches!(
        PreparedNetwork::<_, _, aequitas::systems::si::dimensions::ElectricCurrent>::new(
            &fixed, &edges
        ),
        Err(Error::Floating(1))
    ));
}

#[test]
fn exhausted_budget_reports_largest_physical_imbalance() {
    use electra_network::SolveOptions;
    let fixed = [Some(0.), None, None, None, Some(0.)].map(|v| v.map(ElectricPotential::from_base));
    let edges = [branch(0, 1), branch(1, 2), branch(2, 3), branch(3, 4)];
    let inj = [0., 1., 1., 8., 0.].map(ElectricCurrent::from_base);
    let mut network = PreparedNetwork::new(&fixed, &edges).unwrap();
    let error = network
        .solve(
            &fixed,
            &inj,
            SolveOptions {
                max_sweeps: 1,
                ..Default::default()
            },
        )
        .unwrap_err();
    // By hand: one sweep in each direction gives z = (1.96875, 2.9375, 4.375) V, which drives
    // (1, -0.46875, 5.8125) A. The step along z is (inj·z)/(z·Az).
    let step = 39.90625 / 26.021484375;
    let expected = 1. + 0.46875 * step;
    assert!(
        matches!(error, Error::NoConvergence { sweeps: 1, max_residual }
            if (max_residual.into_base() - expected).abs() < 1e-14),
        "{error:?} {expected}"
    );
}

#[test]
fn cancelling_fixed_currents_still_report_overflow_in_the_physical_scale() {
    let fixed = [
        Some(0.),
        None,
        None,
        None,
        Some(0.),
        Some(1e308),
        Some(-1e308),
    ]
    .map(|v| v.map(ElectricPotential::from_base));
    let edges = [
        branch(0, 1),
        branch(1, 2),
        branch(2, 3),
        branch(3, 4),
        branch(4, 5),
        branch(4, 6),
    ];
    let inj = [0., 1., 1., 8., 0., 0., 0.].map(ElectricCurrent::from_base);
    let mut network = PreparedNetwork::new(&fixed, &edges).unwrap();
    assert_eq!(
        network.solve(&fixed, &inj, Default::default()).unwrap_err(),
        Error::Arithmetic
    );
}

#[test]
fn csr_fill_keeps_free_neighbours_in_branch_order() {
    use electra_network::SolveOptions;
    let fixed = [Some(0.), None, None, None, None].map(|v| v.map(ElectricPotential::from_base));
    let edges = [
        branch(1, 0),
        branch(0, 2),
        branch(0, 3),
        branch(4, 1),
        branch(3, 4),
        branch(4, 2),
    ];
    let inj = [0., 2e16, 2., -2e16, 0.].map(ElectricCurrent::from_base);
    let mut network = PreparedNetwork::new(&fixed, &edges).unwrap();
    // Observe the first iterate. Node 4 receives 1e16, -1e16, 1 in that order.
    let options = SolveOptions {
        absolute: ElectricCurrent::from_base(f64::MAX),
        max_sweeps: 1,
        ..Default::default()
    };
    let point = network.solve(&fixed, &inj, options).unwrap();
    assert_eq!(
        point.potentials[4].into_base().to_bits(),
        (1_f64 / 3.).to_bits()
    );
}
