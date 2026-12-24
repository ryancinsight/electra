//! Conservation, boundary elimination and failure contracts.
use aequitas::systems::si::{
    dimensions,
    quantities::{
        ElectricConductance, ElectricCurrent, ElectricPotential, HydraulicConductance, Pressure,
        VolumetricFlowRate,
    },
};
use electra_network::{Branch, Error, SolveOptions, solve};

#[test]
fn monomorphized_stamps_eliminate_either_boundary() {
    let branch = Branch {
        from: 4,
        to: 7,
        conductance: ElectricConductance::from_base(2.0_f32),
    };
    for (fixed, expected_matrix, expected_rhs) in [
        (
            [None, None],
            vec![(4, 4, 2.), (4, 7, -2.), (7, 7, 2.), (7, 4, -2.)],
            vec![],
        ),
        ([Some(3.), None], vec![(7, 7, 2.)], vec![(7, 6.)]),
        ([None, Some(-4.)], vec![(4, 4, 2.)], vec![(4, -8.)]),
        ([Some(3.), Some(-4.)], vec![], vec![]),
    ] {
        let (mut matrix, mut rhs) = (vec![], vec![]);
        branch.stamp(
            fixed.map(|v| v.map(ElectricPotential::from_base)),
            |i, j, g| matrix.push((i, j, g.into_base())),
            |i, q| rhs.push((i, ElectricCurrent::<f32>::into_base(q))),
        );
        assert_eq!(matrix, expected_matrix);
        assert_eq!(rhs, expected_rhs);
    }
}

#[test]
fn hydraulic_network_with_a_flow_source_and_two_pressure_boundaries() {
    // Pressure in Pa, conductance in m³/(s·Pa), injections in m³/s.
    let branches = [
        Branch {
            from: 0,
            to: 1,
            conductance: HydraulicConductance::from_base(2e-9),
        },
        Branch {
            from: 1,
            to: 2,
            conductance: HydraulicConductance::from_base(1e-9),
        },
    ];
    let point = solve(
        &[Some(100.), None, Some(10.)].map(|p| p.map(Pressure::from_base)),
        &[0., 3e-9, 0.].map(VolumetricFlowRate::from_base),
        &branches,
        Default::default(),
    )
    .unwrap();
    assert!((point.potentials[1].into_base() - 71.).abs() < 1e-12);
    assert!((point.reactions[0].into_base() - 58e-9).abs() < 1e-20);
    assert!((point.reactions[2].into_base() + 61e-9).abs() < 1e-20);
}

#[test]
fn floating_islands_invalid_branches_and_overflow_are_errors() {
    let branch = |a, b, g| Branch {
        from: a,
        to: b,
        conductance: ElectricConductance::from_base(g),
    };
    let fixed = [Some(ElectricPotential::default()), None, None];
    let run = |edges: &[Branch<dimensions::ElectricConductance>]| {
        solve(
            &fixed,
            &[ElectricCurrent::default(); 3],
            edges,
            Default::default(),
        )
        .unwrap_err()
    };
    assert!(matches!(run(&[branch(1, 2, 1.)]), Error::Floating(_)));
    for edge in [
        branch(1, 1, 1.),
        branch(0, 3, 1.),
        branch(0, 1, 0.),
        branch(0, 1, f64::NAN),
    ] {
        assert_eq!(run(&[edge]), Error::InvalidBranch(0));
    }
    assert_eq!(
        run(&[
            branch(0, 1, f64::MAX),
            branch(0, 1, f64::MAX),
            branch(1, 2, 1.)
        ]),
        Error::Arithmetic
    );
}

#[test]
fn a_finite_iterate_is_insufficient_without_conservation() {
    let branch = |from, to| Branch {
        from,
        to,
        conductance: ElectricConductance::from_base(1.),
    };
    let err = solve(
        &[Some(1.), None, None, Some(0.)].map(|v| v.map(ElectricPotential::from_base)),
        &[ElectricCurrent::default(); 4],
        &[branch(0, 1), branch(1, 2), branch(2, 3)],
        SolveOptions {
            max_sweeps: 1,
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(
        matches!(err,Error::NoConvergence { sweeps:1,max_residual } if max_residual > ElectricCurrent::default())
    );
}

#[test]
fn disconnected_but_individually_referenced_components_are_defined() {
    let r = solve(
        &[Some(2.), None, Some(-3.), None].map(|v| v.map(ElectricPotential::from_base)),
        &[0., 0.5, 0., -0.25].map(ElectricCurrent::from_base),
        &[
            Branch {
                from: 0,
                to: 1,
                conductance: ElectricConductance::from_base(1.),
            },
            Branch {
                from: 2,
                to: 3,
                conductance: ElectricConductance::from_base(2.),
            },
        ],
        Default::default(),
    )
    .unwrap();
    assert_eq!(
        r.potentials,
        [2., 2.5, -3., -3.125].map(ElectricPotential::from_base)
    );
    assert_eq!(
        r.reactions,
        [-0.5, 0., 0.25, 0.].map(ElectricCurrent::from_base)
    );
}

#[test]
fn prepared_topology_rejects_mask_changes_and_recovers_from_failures() {
    use electra_network::PreparedNetwork;
    let edges: Vec<_> = (0..3)
        .map(|i| Branch {
            from: i,
            to: i + 1,
            conductance: ElectricConductance::from_base(1.0),
        })
        .collect();
    let mut fixed = [Some(1.), None, None, Some(0.5)].map(|v| v.map(ElectricPotential::from_base));
    let inj = [0., 0.25, -0.125, 0.].map(ElectricCurrent::from_base);
    let mut prepared = PreparedNetwork::new(&fixed, &edges).unwrap();
    let bad_budget = SolveOptions {
        max_sweeps: 1,
        ..Default::default()
    };
    assert!(matches!(
        prepared.solve(&fixed, &inj, bad_budget),
        Err(Error::NoConvergence { .. })
    ));
    fixed.swap(0, 1);
    assert!(matches!(
        prepared.solve(&fixed, &inj, Default::default()),
        Err(Error::InvalidInput)
    ));
    fixed.swap(0, 1);
    assert!(matches!(
        prepared.solve(&fixed, &inj[..3], Default::default()),
        Err(Error::InvalidInput)
    ));
    for change in [3.0, -1.0, 0.0] {
        fixed[3] = Some(ElectricPotential::from_base(change));
        let p = prepared.solve(&fixed, &inj, Default::default()).unwrap();
        let q = solve(&fixed, &inj, &edges, Default::default()).unwrap();
        assert_eq!(p.potentials, q.potentials);
        assert_eq!(p.reactions, q.reactions);
        assert_eq!(p.sweeps, q.sweeps);
        assert_eq!(p.max_residual, q.max_residual);
    }
}

#[test]
fn extra_conservation_checks_can_reject_a_candidate_without_poisoning_the_workspace() {
    let fixed = [Some(ElectricPotential::default()), None];
    let edges = [Branch {
        from: 0,
        to: 1,
        conductance: ElectricConductance::from_base(1.0),
    }];
    let rhs = [ElectricCurrent::default(); 2];
    let mut network = electra_network::PreparedNetwork::new(&fixed, &edges).unwrap();
    for invalid in [f64::NAN, -1.0, f64::INFINITY] {
        assert!(matches!(
            network.solve_checked(&fixed, &rhs, Default::default(), |_| Ok(Some(
                ElectricCurrent::from_base(invalid)
            ))),
            Err(Error::Arithmetic)
        ));
    }
    let point = network
        .solve_checked(&fixed, &rhs, Default::default(), |p| {
            Ok((p.sweeps == 1).then_some(ElectricCurrent::from_base(1.0)))
        })
        .unwrap();
    assert_eq!(point.sweeps, 2);
    assert_eq!(
        network
            .solve(&fixed, &rhs, Default::default())
            .unwrap()
            .sweeps,
        1
    );
}

#[test]
fn independent_network_preserves_physical_and_callback_residuals() {
    let fixed = [Some(1e16), None].map(|v| v.map(ElectricPotential::from_base));
    let edges = [Branch {
        from: 1,
        to: 0,
        conductance: ElectricConductance::from_base(1.0),
    }];
    let rhs = [0.0, 1.0].map(ElectricCurrent::from_base);
    let mut network = electra_network::PreparedNetwork::new(&fixed, &edges).unwrap();
    let strict = SolveOptions {
        absolute: ElectricCurrent::default(),
        relative: Default::default(),
        max_sweeps: 32,
    };
    // The rounded free potential equals its prescribed neighbour, so no
    // branch flux can balance the 1 A injection.
    assert!(matches!(
        network.solve_checked(&fixed, &rhs, strict, |_| panic!("physical check failed")),
        Err(Error::NoConvergence { sweeps: 32, max_residual })
            if max_residual.into_base() == 1.0
    ));

    let options = SolveOptions {
        absolute: ElectricCurrent::from_base(1.0),
        max_sweeps: 3,
        ..strict
    };
    let mut calls = 0;
    let mut check = |p: &electra_network::OperatingPoint<
        dimensions::ElectricPotential,
        dimensions::ElectricCurrent,
    >| {
        calls += 1;
        assert_eq!(p.sweeps, calls);
        assert_eq!(p.max_residual.into_base(), 1.0);
        assert_eq!(p.potentials, [1e16; 2].map(ElectricPotential::from_base));
        assert_eq!(p.reactions, [ElectricCurrent::default(); 2]);
        Ok(Some(ElectricCurrent::from_base(p.sweeps as f64 + 2.0)))
    };
    assert!(matches!(
        network.solve_checked(&fixed, &rhs, options, &mut check),
        Err(Error::NoConvergence { sweeps: 3, max_residual })
            if max_residual.into_base() == 5.0
    ));
    assert_eq!(calls, 3);

    let mut calls = 0;
    let point = network
        .solve_checked(&fixed, &rhs, options, |p| {
            calls += 1;
            assert_eq!(p.sweeps, calls);
            assert_eq!(p.max_residual.into_base(), 1.0);
            Ok((calls < 3).then_some(ElectricCurrent::from_base(7.0)))
        })
        .unwrap();
    assert_eq!(point.sweeps, 3);
    assert_eq!(point.max_residual.into_base(), 1.0);
    assert_eq!(calls, 3);

    assert!(matches!(
        network.solve_checked(&fixed, &rhs, options, |p| {
            let residual = if p.sweeps == 1 { 2.0 } else { f64::NAN };
            Ok(Some(ElectricCurrent::from_base(residual)))
        }),
        Err(Error::Arithmetic)
    ));
    assert_eq!(network.solve(&fixed, &rhs, options).unwrap().sweeps, 1);
}

#[test]
fn independent_rhs_is_refilled_after_reusing_conservation_storage() {
    let fixed = |a, b| [Some(a), None, Some(b)].map(|v| v.map(ElectricPotential::from_base));
    let edges = [(0, 1, 2.0), (1, 2, 1.0), (2, 0, 1.0)].map(|(from, to, g)| Branch {
        from,
        to,
        conductance: ElectricConductance::from_base(g),
    });
    let mut network = electra_network::PreparedNetwork::new(&fixed(2.0, -1.0), &edges).unwrap();
    let injections = [ElectricCurrent::default(); 3];
    let point = network
        .solve(&fixed(2.0, -1.0), &injections, Default::default())
        .unwrap();
    assert_eq!(point.potentials[1].into_base(), 1.0);
    assert_eq!(
        point.reactions,
        [5.0, 0.0, -5.0].map(ElectricCurrent::from_base)
    );

    for (a, b) in [(f64::MAX, 0.0), (f64::MAX / 2.0, -f64::MAX / 2.0)] {
        assert!(matches!(
            network.solve(&fixed(a, b), &injections, Default::default()),
            Err(Error::Arithmetic)
        ));
    }

    let point = network
        .solve(
            &fixed(3.0, -2.0),
            &[1.0, 2.0, -1.0].map(ElectricCurrent::from_base),
            Default::default(),
        )
        .unwrap();
    assert_eq!(point.potentials[1].into_base(), 2.0);
    assert_eq!(
        point.reactions,
        [6.0, 0.0, -8.0].map(ElectricCurrent::from_base)
    );
    assert_eq!(point.max_residual.into_base(), 0.0);
    assert_eq!(point.sweeps, 1);
}

fn conductor(from: usize, to: usize, g: f64) -> Branch<dimensions::ElectricConductance> {
    Branch {
        from,
        to,
        conductance: ElectricConductance::from_base(g),
    }
}

/// Copper is hard for relaxation: strong branches and a single feed. Before conjugate
/// gradients, 100,000 sweeps were not enough for either network.
#[test]
fn a_long_rail_and_a_plane_converge_to_their_exact_potentials() {
    // 400 segments of 5 mΩ with 1 mA drawn at each tap.
    let taps = 400;
    let edges: Vec<_> = (0..taps).map(|i| conductor(i, i + 1, 200.)).collect();
    let mut fixed = vec![None; taps + 1];
    fixed[0] = Some(ElectricPotential::from_base(5.));
    let loads = vec![ElectricCurrent::from_base(-1e-3); taps + 1];
    let point = solve(&fixed, &loads, &edges, Default::default()).unwrap();
    for (k, v) in point.potentials.iter().enumerate() {
        let current_segments = (k * taps - k * k.saturating_sub(1) / 2) as f64;
        let exact = 5. - 1e-3 / 200. * current_segments;
        assert!((v.into_base() - exact).abs() < 1e-11, "{k} {v:?} {exact}");
    }
    assert!(point.sweeps < taps, "{}", point.sweeps);
    let feed = point.reactions[0].into_base();
    assert!((feed - 1e-3 * (taps + 1) as f64).abs() < 1e-9, "{feed}");

    // A 32 × 32 sheet of 0.5 mΩ squares fed at one corner, 1 mA drawn at every node. The
    // drops at the other corners come from a dense solve refined in extended precision.
    let side = 32;
    let mut edges = Vec::new();
    for y in 0..side {
        for x in 0..side {
            let node = y * side + x;
            if x + 1 < side {
                edges.push(conductor(node, node + 1, 2_000.));
            }
            if y + 1 < side {
                edges.push(conductor(node, node + side, 2_000.));
            }
        }
    }
    let mut fixed = vec![None; side * side];
    fixed[0] = Some(ElectricPotential::from_base(5.));
    let loads = vec![ElectricCurrent::from_base(-1e-3); side * side];
    let point = solve(&fixed, &loads, &edges, Default::default()).unwrap();
    for (corner, exact) in [
        (side - 1, 1.092_932_052_107_262e-3),
        (side * (side - 1), 1.092_932_052_107_262e-3),
        (side * side - 1, 1.149_514_296_935_331e-3),
    ] {
        let drop = 5. - point.potentials[corner].into_base();
        assert!((drop / exact - 1.).abs() < 1e-10, "{corner} {drop:e}");
    }
}

#[test]
fn a_caller_can_ask_a_coupled_network_for_a_smaller_residual() {
    let edges: Vec<_> = (0..40)
        .map(|i| conductor(i, i + 1, 1. + i as f64))
        .collect();
    let mut fixed = vec![None; 41];
    fixed[0] = Some(ElectricPotential::from_base(1.));
    let loads = vec![ElectricCurrent::from_base(0.01); 41];
    let mut network = electra_network::PreparedNetwork::new(&fixed, &edges).unwrap();
    let loose = SolveOptions {
        absolute: ElectricCurrent::from_base(1e-3),
        ..Default::default()
    };
    let first = network.solve(&fixed, &loads, loose).unwrap().sweeps;
    let strict = network
        .solve_checked(&fixed, &loads, loose, |point| {
            let worst = point.max_residual;
            Ok((worst.into_base() > 1e-13).then_some(worst))
        })
        .unwrap();
    assert!(strict.sweeps > first && strict.max_residual.into_base() <= 1e-13);
    // A demand that rounding cannot meet ends without using up the budget.
    let refused =
        network.solve_checked(&fixed, &loads, loose, |point| Ok(Some(point.max_residual)));
    assert!(matches!(refused, Err(Error::NoConvergence { sweeps, .. }) if sweeps < 10_000));
}
