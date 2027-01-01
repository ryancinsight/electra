//! Delay graphs against all corners of their delays.
mod common;

use aequitas::systems::si::quantities::Time;
use common::Coin;
use electra_graph::{DelayError, DelayGraph, Point, Requirement};

const fn s(x: f64) -> Time {
    Time::from_base(x)
}

#[test]
fn the_gap_of_two_events_is_reached_at_a_corner_and_never_passed() {
    let mut coin = Coin(0x9E37_79B9_7F4A_7C15);
    let mut shared = 0;
    for _ in 0..400 {
        let count = 3 + coin.below(5);
        let mut graph = DelayGraph::new();
        let points: Vec<Point> = (0..count).map(|k| graph.point(&k.to_string())).collect();
        let mut arcs = Vec::new();
        for _ in 0..3 + coin.below(8) {
            let to = 1 + coin.below(count - 1);
            let from = coin.below(to);
            let least = coin.below(20) as f64 - 4.;
            let most = least + coin.below(12) as f64;
            arcs.push((from, to, [least, most]));
            graph
                .delay("d", points[from], points[to], [s(least), s(most)])
                .unwrap();
        }
        let arrivals = graph.arrivals().unwrap();
        let (mut windows, mut gaps) = (
            vec![[f64::MAX, f64::MIN]; count],
            vec![[f64::MAX, f64::MIN]; count * count],
        );
        for corner in 0..1_usize << arcs.len() {
            let mut times = vec![0.; count];
            for node in 0..count {
                let into = arcs.iter().enumerate().filter(|(_, arc)| arc.1 == node);
                let sums = into.map(|(at, arc)| times[arc.0] + arc.2[corner >> at & 1]);
                times[node] = sums.reduce(f64::max).unwrap_or(0.);
            }
            for a in 0..count {
                windows[a] = [windows[a][0].min(times[a]), windows[a][1].max(times[a])];
                for b in 0..count {
                    let (gap, time) = (&mut gaps[a * count + b], times[b] - times[a]);
                    *gap = [gap[0].min(time), gap[1].max(time)];
                }
            }
        }
        for a in 0..count {
            assert_eq!(arrivals.window(points[a]).map(Time::into_base), windows[a]);
            assert_eq!(arrivals.critical(points[a]).time.into_base(), windows[a][1]);
            for b in 0..count {
                let gap = arrivals.gap(points[a], points[b]);
                assert!(gap.exact);
                assert_eq!(
                    gap.bounds.map(Time::into_base),
                    gaps[a * count + b],
                    "{arcs:?} {a} {b}"
                );
                let apart = windows[b][1] - windows[a][0];
                shared += usize::from(gaps[a * count + b][1] < apart);
            }
        }
    }
    assert!(shared > 1000, "few paths share delays: {shared}");
}

#[test]
fn requirements_name_their_worst_case() {
    let mut graph = DelayGraph::new();
    let [clock, a, b] = ["clock", "a", "b"].map(|name| graph.point(name));
    graph.delay("to a", clock, a, [s(1.), s(4.)]).unwrap();
    graph.delay("to b", clock, b, [s(6.), s(9.)]).unwrap();
    graph
        .delay("slow way to b", clock, b, [s(2.), s(10.)])
        .unwrap();
    let arrivals = graph.arrivals().unwrap();
    let slack = |requirement| arrivals.check(&requirement).time.into_base();
    // At worst a comes at 4 and b at 6.
    let margin = s(1.5);
    assert_eq!(
        slack(Requirement::After {
            later: b,
            earlier: a,
            margin
        }),
        0.5
    );
    assert_eq!(
        slack(Requirement::After {
            later: a,
            earlier: b,
            margin
        }),
        -10.5
    );
    assert_eq!(
        slack(Requirement::Together {
            points: [a, b],
            limit: s(8.)
        }),
        -1.
    );
    assert_eq!(
        slack(Requirement::Before {
            point: b,
            limit: s(12.)
        }),
        2.
    );
    assert_eq!(arrivals.critical(b).delays, ["slow way to b"]);
    assert_eq!(graph.name(b), "b");
}

#[test]
fn loops_and_wrong_bounds_are_refused() {
    let mut graph = DelayGraph::new();
    let [a, b, c] = ["a", "b", "c"].map(|name| graph.point(name));
    for bounds in [[2., 1.], [f64::NAN, 1.], [0., f64::INFINITY]] {
        let error = graph.delay("x", a, b, bounds.map(s)).unwrap_err();
        assert_eq!(error, DelayError::Bounds("x".into()));
    }
    graph.delay("x", a, b, [s(0.), s(1.)]).unwrap();
    graph.delay("y", b, c, [s(0.), s(1.)]).unwrap();
    graph.delay("z", c, b, [s(0.), s(1.)]).unwrap();
    let Err(DelayError::Loop(names)) = graph.arrivals().map(|_| ()) else {
        panic!("a loop was taken")
    };
    assert!(
        names == ["b", "c", "b"] || names == ["c", "b", "c"],
        "{names:?}"
    );
}

/// A mesh has more paths than can be compared. The bound has to hold all the same.
#[test]
fn very_many_paths_give_a_safe_bound() {
    let mut graph = DelayGraph::new();
    let mut ends = [graph.point("start"); 2];
    let mut coin = Coin(7);
    for stage in 0..40 {
        let next = [0, 1].map(|k| graph.point(&format!("{stage}.{k}")));
        for from in ends {
            for to in next {
                let least = 1. + coin.below(3) as f64;
                graph
                    .delay("d", from, to, [s(least), s(least + 1.)])
                    .unwrap();
            }
        }
        ends = next;
    }
    let arrivals = graph.arrivals().unwrap();
    let gap = arrivals.gap(ends[0], ends[1]);
    let [a, b] = ends.map(|end| arrivals.window(end).map(Time::into_base));
    let bounds = gap.bounds.map(Time::into_base);
    assert!(bounds[0] >= a[0].min(b[0]) - a[1] && bounds[1] <= b[1] - a[0]);
    assert!(bounds[0] <= 0. && bounds[1] >= 0.);
}
