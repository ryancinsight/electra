//! Profile the anchored Gauss–Seidel relaxation solver on a grounded ladder.
//! Mirrors crates/electra-circuit/examples/mna_profile.rs so the two release
//! workloads are measured with the same Instant-based convention. The
//! compiled network reuses its potentials, rhs and scale buffers across
//! points; no allocation occurs inside the solved loop.
//! Usage: relaxation_profile NODES REPEATS
use aequitas::systems::si::quantities::{
    Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential,
};
use electra_network::{Branch, PreparedNetwork, SolveOptions};
use std::{env, fmt::Write, time::Instant};

fn main() {
    let nodes: usize = env::args()
        .nth(1)
        .expect("node count")
        .parse()
        .expect("integer");
    let repeats: usize = env::args()
        .nth(2)
        .expect("repeat count")
        .parse()
        .expect("integer");
    assert!(nodes > 2 && repeats > 0);
    // Grounded ladder: node 0 held at 1 V, final node grounded, unit
    // conductance between neighbours, 1 mA injected at node 1.
    let mut fixed = vec![None; nodes];
    fixed[0] = Some(ElectricPotential::from_base(1.0));
    fixed[nodes - 1] = Some(ElectricPotential::default());
    let mut injections = vec![ElectricCurrent::default(); nodes];
    injections[1] = ElectricCurrent::from_base(1e-3);
    let mut branches = Vec::with_capacity(nodes - 1);
    for i in 0..nodes - 1 {
        branches.push(Branch {
            from: i,
            to: i + 1,
            conductance: ElectricConductance::from_base(1.0),
        });
    }
    let options = SolveOptions {
        // Loose tolerance for profiling: measure kernel throughput, not
        // tight convergence (Gauss-Seidel needs O(n^2) sweeps on a chain).
        absolute: ElectricCurrent::from_base(1e-6),
        relative: Dimensionless::from_base(1e-6),
        max_sweeps: 200_000,
    };
    let mut network = PreparedNetwork::new(&fixed, &branches).expect("network compiles");
    // Warm-up.
    let _ = network.solve(&fixed, &injections, options);
    let start = Instant::now();
    let mut total_sweeps = 0usize;
    for _ in 0..repeats {
        let point = network.solve(&fixed, &injections, options).expect("solves");
        total_sweeps += point.sweeps;
    }
    let elapsed = start.elapsed();
    let per_ms = elapsed.as_secs_f64() / repeats as f64 * 1e3;
    let mut out = String::new();
    writeln!(
        out,
        "relaxation solve: {per_ms:.3} ms per point ({repeats} points, {nodes} nodes, {total_sweeps} total sweeps)"
    )
    .unwrap();
    print!("{out}");
}
