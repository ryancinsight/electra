//! Delays of a circuit with tolerances as the bounds of a delay graph.
use aequitas::systems::si::quantities::{Dimensionless, ElectricPotential, Time};
use electra_circuit::nonlinear::{NewtonOptions, TransientAccuracy};
use electra_circuit::tolerance::{Spread, Study};
use electra_circuit::{
    CrossingEdge, CrossingSpec, TranMeasure, TranSignal, TranSpec, parse_nonlinear,
};
use electra_graph::DelayGraph;

/// A slow buffer `a` that drives two branches `c` and `d`.
const DECK: &str = "* clock tree
V1 in 0 PULSE(0 1 1n 0.1n 0.1n 1 2)
R1 in a 1k
C1 a 0 10p
E2 x 0 a 0 1
R2 x c 1k
C2 c 0 1p
R3 x d 1k
C3 d 0 2p
.tran 0.2n 60n
.end";

#[test]
fn simulated_bounds_hold_the_skew_of_random_samples() {
    let deck = parse_nonlinear(DECK).unwrap();
    let net = deck.build().unwrap();
    let time = |t: f64| Time::from_base(t);
    let spec = TranSpec {
        step: time(0.2e-9),
        stop: time(60e-9),
        start: time(0.),
        max_step: None,
    };
    let part = Dimensionless::from_base;
    let mut study = Study::new(&net, NewtonOptions::default());
    study.vary(&["R1"], part(0.2), Spread::Uniform).unwrap();
    study
        .vary_reactive(&["C1"], part(0.1), Spread::Uniform)
        .unwrap();
    study.vary(&["R2"], part(0.05), Spread::Uniform).unwrap();
    study.vary(&["R3"], part(0.05), Spread::Uniform).unwrap();
    let half = |node: &str| {
        let signal = TranSignal::Voltage(node.into());
        CrossingSpec::voltage(
            signal,
            ElectricPotential::from_base(0.5),
            CrossingEdge::Rise(1),
            None,
        )
    };
    let mut between = |from: &str, to: &str| {
        let name = format!("{from} to {to}");
        study
            .measure_time(TranMeasure::trig_targ(name, half(from), half(to)))
            .unwrap()
    };
    let probes = [between("in", "a"), between("a", "c"), between("a", "d")];
    let skew = between("c", "d");
    let corners = study
        .transient_corners(spec, TransientAccuracy::default())
        .unwrap();

    let mut graph = DelayGraph::new();
    let [input, a, c, d] = ["in", "a", "c", "d"].map(|name| graph.point(name));
    for ((name, from, to), probe) in [("buffer", input, a), ("first", a, c), ("second", a, d)]
        .into_iter()
        .zip(probes)
    {
        graph
            .delay(name, from, to, corners.bounds(probe).unwrap())
            .unwrap();
    }
    let arrivals = graph.arrivals().unwrap();
    let gap = arrivals.gap(c, d);
    assert!(gap.exact);
    let [least, most] = gap.bounds.map(Time::into_base);

    let samples = study
        .transient_monte_carlo(spec, TransientAccuracy::default(), 5, 300)
        .unwrap();
    assert!(samples.failures().is_empty());
    for found in samples.values(skew).map(Time::into_base) {
        assert!(
            (least..=most).contains(&found),
            "{least:e} {found:e} {most:e}"
        );
    }
    // Windows alone would let the buffer be fast and slow at once.
    let [first, second] = [c, d].map(|point| arrivals.window(point).map(Time::into_base));
    let apart = (second[1] - first[0]) - (second[0] - first[1]);
    assert!(2. * (most - least) < apart, "{} {apart}", most - least);
}
