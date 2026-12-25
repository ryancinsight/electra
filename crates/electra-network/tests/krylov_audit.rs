//! Black-box audit of `PreparedNetwork::solve_checked`, `Krylov` correction,
//! extreme stiffness, zero-injection circuits, `max_sweeps` exhaustion, and
//! buffer-reuse invariants under `unsafe_code = "forbid"`.
//!
//! Note on P7 heap-allocation checks: `[workspace.lints.rust]` enforces
//! `unsafe_code = "forbid"`, which applies to integration tests via
//! `[lints] workspace = true` in `Cargo.toml`. Consequently, `#[global_allocator]`
//! (`unsafe impl GlobalAlloc`) cannot be compiled inside workspace tests without
//! relaxing `unsafe_code = "forbid"`. Inside workspace tests we verify buffer
//! pointer and capacity invariance across repeated solves; full process-tree
//! heap allocation counts are measured externally by `scripts/allocation_resource.py`
//! (Valgrind DHAT) or in standalone non-workspace crates (`integrations/leto-direct`).

use aequitas::systems::si::{
    dimensions,
    quantities::{Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential},
};
use electra_network::{Branch, Error, OperatingPoint, PreparedNetwork, Solution, SolveOptions};

fn conductor(from: usize, to: usize, siemens: f64) -> Branch<dimensions::ElectricConductance> {
    Branch {
        from,
        to,
        conductance: ElectricConductance::from_base(siemens),
    }
}

fn node_residual(
    solution: &Solution<'_, dimensions::ElectricPotential, dimensions::ElectricCurrent>,
    branches: &[Branch<dimensions::ElectricConductance>],
    injections: &[ElectricCurrent],
    node: usize,
) -> (f64, f64) {
    let mut net = -injections[node].into_base();
    let mut scale = net.abs();
    for edge in branches {
        let flux = (edge.conductance * solution.drop(edge.from, edge.to)).into_base();
        if edge.from == node {
            net += flux;
            scale += flux.abs();
        } else if edge.to == node {
            net -= flux;
            scale += flux.abs();
        }
    }
    (net.abs(), scale)
}

fn assert_conservation(
    network: &PreparedNetwork<
        '_,
        dimensions::ElectricPotential,
        dimensions::ElectricConductance,
        dimensions::ElectricCurrent,
    >,
    fixed: &[Option<ElectricPotential>],
    branches: &[Branch<dimensions::ElectricConductance>],
    injections: &[ElectricCurrent],
    options: SolveOptions<dimensions::ElectricCurrent>,
) {
    let solution = network.solution();
    for (node, prescribed) in fixed.iter().enumerate() {
        if prescribed.is_none() {
            let (residual, scale) = node_residual(&solution, branches, injections, node);
            let limit = options.absolute.into_base() + options.relative.into_base() * scale;
            assert!(
                residual <= limit,
                "free node {node} violated KCL: residual={residual:e} > limit={limit:e} (scale={scale:e})"
            );
        }
    }
    let total_reaction: f64 = solution.point.reactions.iter().map(|i| i.into_base()).sum();
    let total_injection: f64 = injections.iter().map(|i| i.into_base()).sum();
    let total_scale: f64 = solution
        .point
        .reactions
        .iter()
        .chain(injections.iter())
        .map(|i| i.into_base().abs())
        .sum();
    let global_imbalance = (total_reaction + total_injection).abs();
    let global_limit = fixed.len() as f64
        * (options.absolute.into_base() + options.relative.into_base() * total_scale);
    assert!(
        global_imbalance <= global_limit,
        "global balance failed: |reactions+injections|={global_imbalance:e} > {global_limit:e}"
    );
}

#[test]
fn extreme_stiffness_ratio_1e12_converges_and_refines_with_solve_checked() {
    // Mix 1 uOhm (1e6 S) and 1 MOhm (1e-6 S) branches: 1e12 conductance dynamic range.
    // 0 (fixed 5 V) --[1e6 S]-- 1 --[1e-6 S]-- 2 --[1e6 S]-- 3 --[1e-6 S]-- 4 (fixed 0 V)
    // plus cross-links 1--3 (1e-3 S) and 2--4 (1e3 S) to couple all free nodes.
    let branches = [
        conductor(0, 1, 1e6),
        conductor(1, 2, 1e-6),
        conductor(2, 3, 1e6),
        conductor(3, 4, 1e-6),
        conductor(1, 3, 1e-3),
        conductor(2, 4, 1e3),
    ];
    let fixed =
        [Some(5.0), None, None, None, Some(0.0)].map(|v| v.map(ElectricPotential::from_base));
    let injections = [0.0, 2.5e-3, -1.0e-4, 7.5e-4, 0.0].map(ElectricCurrent::from_base);

    let mut network = PreparedNetwork::new(&fixed, &branches).unwrap();
    let loose = SolveOptions {
        absolute: ElectricCurrent::from_base(1e-3),
        relative: Dimensionless::from_base(1e-3),
        max_sweeps: 10_000,
    };
    let initial_sweeps = network.solve(&fixed, &injections, loose).unwrap().sweeps;
    assert_conservation(&network, &fixed, &branches, &injections, loose);

    // Mirror `dc::Session::reduced`: ask `solve_checked` for a tighter physical residual
    // than the initial loose tolerance (above the ~1e-9 A single-f64 rounding floor of 5 V * 1e6 S).
    let strict_target = 1e-8;
    let strict = SolveOptions {
        absolute: ElectricCurrent::from_base(strict_target),
        relative: Dimensionless::from_base(1e-8),
        max_sweeps: 10_000,
    };
    let refined = network
        .solve_checked(&fixed, &injections, loose, |point| {
            let r = point.max_residual.into_base();
            Ok((r > strict_target).then_some(point.max_residual))
        })
        .unwrap();
    assert!(
        refined.sweeps >= initial_sweeps,
        "refined sweeps ({}) should be >= initial ({initial_sweeps})",
        refined.sweeps
    );
    assert!(
        refined.max_residual.into_base() <= strict_target,
        "residual {:e} exceeded target {strict_target:e}",
        refined.max_residual.into_base()
    );
    assert_conservation(&network, &fixed, &branches, &injections, strict);

    // Asking for a residual below the rounded-potential floor (`5 V * eps * 1e6 S`)
    // stalls cleanly and fails closed without hanging or exhausting 10_000 sweeps.
    let sub_ulp_demand = 1e-13;
    let stalled = network.solve_checked(&fixed, &injections, loose, |point| {
        let r = point.max_residual.into_base();
        Ok((r > sub_ulp_demand).then_some(point.max_residual))
    });
    assert!(matches!(
        stalled,
        Err(Error::NoConvergence { sweeps, .. }) if sweeps < 100
    ));
}

#[test]
fn extreme_stiffness_with_high_offset_preserves_sub_ulp_drops() {
    // 1e8 S beside 1e-4 S (1e12 ratio) on a 1e8 V rail: rounded potentials lose the
    // microvolt drop across the stiff link, so `Solution::drop` must keep KCL exact.
    let branches = [
        conductor(0, 1, 1e8),
        conductor(1, 2, 1e-4),
        conductor(2, 3, 1e8),
        conductor(3, 4, 1e-4),
    ];
    let fixed =
        [Some(1e8), None, None, None, Some(0.0)].map(|v| v.map(ElectricPotential::from_base));
    let injections = [0.0, 1.0e-2, 0.0, -5.0e-3, 0.0].map(ElectricCurrent::from_base);
    let mut network = PreparedNetwork::new(&fixed, &branches).unwrap();
    let options = SolveOptions {
        absolute: ElectricCurrent::from_base(1e-12),
        relative: Dimensionless::from_base(1e-10),
        max_sweeps: 10_000,
    };
    let point = network.solve(&fixed, &injections, options).unwrap();
    assert!(point.sweeps > 0);
    assert!(!network.solution().is_rounded());
    assert_conservation(&network, &fixed, &branches, &injections, options);
}

#[test]
fn zero_injection_circuits_cover_trivial_stiff_and_dead_end_cases() {
    let branches = [
        conductor(0, 1, 1e6),
        conductor(1, 2, 1e-6),
        conductor(2, 3, 1e3),
        conductor(3, 4, 1e-3),
        conductor(2, 5, 1e4),
        conductor(5, 6, 1e-2),
    ];
    let zero_inj = [ElectricCurrent::default(); 7];

    // Case A: zero fixed potentials + zero injections -> exact zero in 1 sweep.
    let zero_fixed = [Some(0.0), None, None, None, Some(0.0), None, None]
        .map(|v| v.map(ElectricPotential::from_base));
    let mut network = PreparedNetwork::new(&zero_fixed, &branches).unwrap();
    let trivial = network
        .solve(&zero_fixed, &zero_inj, SolveOptions::default())
        .unwrap();
    assert_eq!(trivial.sweeps, 1);
    assert_eq!(trivial.max_residual.into_base(), 0.0);
    assert!(trivial.potentials.iter().all(|v| v.into_base() == 0.0));
    assert!(trivial.reactions.iter().all(|i| i.into_base() == 0.0));

    // Case B: nonzero fixed potentials + zero injections + dead-end stub (nodes 5, 6).
    let biased_fixed = [Some(12.0), None, None, None, Some(-3.0), None, None]
        .map(|v| v.map(ElectricPotential::from_base));
    let options = SolveOptions::default();
    let point = network.solve(&biased_fixed, &zero_inj, options).unwrap();
    let v2 = point.potentials[2].into_base();
    assert!((point.potentials[5].into_base() - v2).abs() < 1e-12);
    assert!((point.potentials[6].into_base() - v2).abs() < 1e-12);
    assert!((point.reactions[0].into_base() + point.reactions[4].into_base()).abs() < 1e-12);
    assert_conservation(&network, &biased_fixed, &branches, &zero_inj, options);
}

#[test]
fn max_sweeps_exhaustion_and_multi_round_budget_accounting_fail_closed() {
    // 10-node inhomogeneous ladder that needs > 2 sweeps to satisfy strict KCL.
    let n = 10;
    let branches: Vec<_> = (0..n - 1)
        .map(|i| conductor(i, i + 1, if i % 2 == 0 { 1e3 } else { 1e-1 }))
        .collect();
    let mut fixed = vec![None; n];
    fixed[0] = Some(ElectricPotential::from_base(10.0));
    fixed[n - 1] = Some(ElectricPotential::from_base(0.0));
    let injections: Vec<_> = (0..n)
        .map(|i| {
            ElectricCurrent::from_base(if i == 0 || i == n - 1 {
                0.0
            } else {
                (i as f64) * 0.25
            })
        })
        .collect();

    let mut network = PreparedNetwork::new(&fixed, &branches).unwrap();
    for budget in [1, 2] {
        let err = network
            .solve(
                &fixed,
                &injections,
                SolveOptions {
                    absolute: ElectricCurrent::from_base(1e-12),
                    relative: Dimensionless::from_base(1e-12),
                    max_sweeps: budget,
                },
            )
            .unwrap_err();
        assert!(
            matches!(
                err,
                Error::NoConvergence { sweeps, max_residual }
                if sweeps >= 1 && sweeps <= budget && max_residual.into_base() > 0.0
            ),
            "unexpected outcome for budget={budget}: {err:?}"
        );
    }

    // Unconverged budget must never invoke `solve_checked` callback on non-conservative iterates.
    let mut non_conservative_calls = 0;
    let unconverged_err = network
        .solve_checked(
            &fixed,
            &injections,
            SolveOptions {
                absolute: ElectricCurrent::from_base(1e-14),
                relative: Dimensionless::from_base(1e-14),
                max_sweeps: 3,
            },
            |_| {
                non_conservative_calls += 1;
                Ok(None)
            },
        )
        .unwrap_err();
    assert_eq!(non_conservative_calls, 0);
    assert!(matches!(
        unconverged_err,
        Error::NoConvergence { sweeps: 3, .. }
    ));

    // Mirror `dc::Session::reduced` multi-round `remaining = total_budget - used` and `after(used, err)`.
    fn after(
        used: usize,
        err: Error<dimensions::ElectricCurrent>,
    ) -> Error<dimensions::ElectricCurrent> {
        match err {
            Error::NoConvergence {
                sweeps,
                max_residual,
            } => Error::NoConvergence {
                sweeps: used + sweeps,
                max_residual,
            },
            other => other,
        }
    }

    let total_budget = 25;
    let mut used = 0;
    let mut round_calls = 0;
    let multi_round_err = loop {
        let remaining = SolveOptions {
            absolute: ElectricCurrent::from_base(1e-1),
            relative: Dimensionless::from_base(1e-1),
            max_sweeps: total_budget - used,
        };
        let mut round_sweeps = 0;
        match network.solve_checked(&fixed, &injections, remaining, |p| {
            round_calls += 1;
            round_sweeps = p.sweeps;
            // Reject first round after passing loose tolerance, then fail closed on remaining budget.
            Ok(Some(p.max_residual))
        }) {
            Ok(_) => unreachable!("rejection callback must not accept"),
            Err(err) => {
                if round_sweeps > 0 && used + round_sweeps < total_budget {
                    used += round_sweeps;
                    continue;
                }
                break after(used, err);
            }
        }
    };
    assert!(round_calls > 0);
    assert!(matches!(
        multi_round_err,
        Error::NoConvergence { sweeps, .. } if sweeps <= total_budget
    ));

    // Independent network: `solve_checked` rejection counts up to `max_sweeps` and fails closed.
    let ind_fixed = [Some(1.0), None].map(|v| v.map(ElectricPotential::from_base));
    let ind_branches = [conductor(0, 1, 2.0)];
    let ind_inj = [0.0, 0.5].map(ElectricCurrent::from_base);
    let mut ind = PreparedNetwork::new(&ind_fixed, &ind_branches).unwrap();
    let mut seen_sweeps = Vec::new();
    let ind_err = ind
        .solve_checked(
            &ind_fixed,
            &ind_inj,
            SolveOptions {
                max_sweeps: 4,
                ..Default::default()
            },
            |p| {
                seen_sweeps.push(p.sweeps);
                Ok(Some(ElectricCurrent::from_base(0.25)))
            },
        )
        .unwrap_err();
    assert_eq!(seen_sweeps, [1, 2, 3, 4]);
    assert!(matches!(
        ind_err,
        Error::NoConvergence { sweeps: 4, max_residual } if max_residual.into_base() == 0.25
    ));

    // Full budget solves cleanly afterward (no workspace poisoning).
    let ok = network
        .solve(&fixed, &injections, SolveOptions::default())
        .unwrap();
    assert!(ok.sweeps > 0);
    assert_conservation(
        &network,
        &fixed,
        &branches,
        &injections,
        SolveOptions::default(),
    );
}

#[test]
fn prepared_network_reuses_output_buffers_without_reallocation() {
    let branches = [
        conductor(0, 1, 1e4),
        conductor(1, 2, 1e-2),
        conductor(2, 3, 1e4),
        conductor(3, 4, 1e-2),
        conductor(1, 3, 1.0),
    ];
    let mut fixed =
        [Some(1.0), None, None, None, Some(0.0)].map(|v| v.map(ElectricPotential::from_base));
    let mut injections = [0.0, 1e-3, -2e-3, 5e-4, 0.0].map(ElectricCurrent::from_base);
    let mut network = PreparedNetwork::new(&fixed, &branches).unwrap();

    let first = network
        .solve(&fixed, &injections, SolveOptions::default())
        .unwrap();
    let (pot_ptr, pot_cap, react_ptr, react_cap) = (
        first.potentials.as_ptr() as usize,
        first.potentials.capacity(),
        first.reactions.as_ptr() as usize,
        first.reactions.capacity(),
    );

    let check_stable =
        |point: &OperatingPoint<dimensions::ElectricPotential, dimensions::ElectricCurrent>| {
            assert_eq!(point.potentials.as_ptr() as usize, pot_ptr);
            assert_eq!(point.potentials.capacity(), pot_cap);
            assert_eq!(point.reactions.as_ptr() as usize, react_ptr);
            assert_eq!(point.reactions.capacity(), react_cap);
        };

    for step in 0..500 {
        fixed[0] = Some(ElectricPotential::from_base(1.0 + f64::from(step) * 0.01));
        fixed[4] = Some(ElectricPotential::from_base(-f64::from(step % 7) * 0.1));
        injections[1] = ElectricCurrent::from_base(1e-3 * f64::from((step % 11) + 1));
        injections[2] = ElectricCurrent::from_base(-5e-4 * f64::from((step % 5) + 1));

        let point = network
            .solve(&fixed, &injections, SolveOptions::default())
            .unwrap();
        check_stable(point);

        let checked = network
            .solve_checked(&fixed, &injections, SolveOptions::default(), |p| {
                Ok((p.sweeps == 1).then_some(p.max_residual))
            })
            .unwrap();
        check_stable(checked);
    }

    // Trigger failure modes and verify subsequent solve still uses the exact same buffers.
    assert!(matches!(
        network.solve(
            &fixed,
            &injections,
            SolveOptions {
                max_sweeps: 1,
                ..Default::default()
            }
        ),
        Err(Error::NoConvergence { .. })
    ));
    assert!(matches!(
        network.solve_checked(&fixed, &injections, SolveOptions::default(), |_| {
            Ok(Some(ElectricCurrent::from_base(f64::NAN)))
        }),
        Err(Error::Arithmetic)
    ));
    let recovered = network
        .solve(&fixed, &injections, SolveOptions::default())
        .unwrap();
    check_stable(recovered);
}
