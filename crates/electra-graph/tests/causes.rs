//! Ancestral graphs against the graphs of causes that they stand for.
mod common;

use aequitas::systems::si::quantities::Dimensionless;
use common::Coin;
use electra_graph::{
    CausalGraph, Independence, Mark, MixedGraph, Observations, ObservationsError, Role, discover,
};

/// Random graph with `seen` variables, others that are hidden or selected, and maybe loops.
fn random(coin: &mut Coin, seen: usize, loops: bool) -> CausalGraph {
    let mut graph = CausalGraph::new();
    let extra = coin.below(4);
    let mut roles = vec![Role::Seen; seen];
    for _ in 0..extra {
        let role = if coin.below(3) == 0 {
            Role::Selected
        } else {
            Role::Hidden
        };
        roles.insert(coin.below(roles.len() + 1), role);
    }
    let all: Vec<_> = roles
        .iter()
        .map(|role| graph.variable("v", *role))
        .collect();
    let share = 2 + coin.below(5);
    for a in 0..all.len() {
        for b in a + 1..all.len() {
            if coin.below(share) == 0 {
                graph.cause(all[a], all[b]).unwrap();
            }
            if loops && coin.below(8) == 0 {
                graph.cause(all[b], all[a]).unwrap();
            }
        }
    }
    graph
}

/// All questions of independence among `n` variables.
fn questions(n: usize) -> Vec<(usize, usize, Vec<usize>)> {
    let mut all = Vec::new();
    for a in 0..n {
        for b in a + 1..n {
            let others: Vec<usize> = (0..n).filter(|c| *c != a && *c != b).collect();
            for set in 0..1_usize << others.len() {
                let given = others.iter().enumerate().filter(|(k, _)| set >> k & 1 == 1);
                all.push((a, b, given.map(|(_, c)| *c).collect()));
            }
        }
    }
    all
}

#[test]
fn the_ancestral_graph_has_the_independences_of_the_causes() {
    let mut coin = Coin(0x9E37_79B9_7F4A_7C15);
    for case in 0..1500 {
        let n = 2 + coin.below(4);
        let graph = random(&mut coin, n, case % 2 == 1);
        let projected = graph.project();
        for (a, b, given) in questions(n) {
            assert_eq!(
                projected.separated(a, b, &given),
                graph.independent(a, b, &given),
                "{graph:?} {a} {b} {given:?}"
            );
        }
    }
}

/// Whether the graph is ancestral: no loop, no arrow at a cause, and no arrow at the end of an
/// undirected edge.
fn ancestral(graph: &MixedGraph) -> bool {
    let n = graph.len();
    let directions = graph.directions();
    if directions.order().is_err() {
        return false;
    }
    (0..n).all(|a| {
        let above = directions.ancestors([a]);
        let undirected = graph
            .neighbors(a)
            .any(|b| graph.mark(a, b) == Some(Mark::Tail) && graph.mark(b, a) == Some(Mark::Tail));
        graph.neighbors(a).all(|b| {
            let two =
                graph.mark(a, b) == Some(Mark::Arrow) && graph.mark(b, a) == Some(Mark::Arrow);
            !(two && above[b]) && !(undirected && graph.mark(b, a) == Some(Mark::Arrow))
        })
    })
}

/// Compare the marks that are found with those of all graphs with the same edges: a tail or an
/// arrow has to be in each that has the same independences, and a circle has to differ between
/// two of them. Returns the numbers of circles, arrows and tails.
fn compare(graph: &CausalGraph) -> [usize; 3] {
    const ENDS: [[Mark; 2]; 4] = [
        [Mark::Tail, Mark::Arrow],
        [Mark::Arrow, Mark::Tail],
        [Mark::Arrow, Mark::Arrow],
        [Mark::Tail, Mark::Tail],
    ];
    let projected = graph.project();
    let n = projected.len();
    let questions: Vec<_> = questions(n)
        .into_iter()
        .map(|(a, b, given)| (a, b, graph.independent(a, b, &given), given))
        .collect();
    let edges: Vec<[usize; 2]> = (0..n)
        .flat_map(|a| (a + 1..n).map(move |b| [a, b]))
        .filter(|[a, b]| projected.adjacent(*a, *b))
        .collect();
    // For each pair the marks that occur.
    let mut seen = vec![Vec::new(); n * n];
    for choice in 0..4_usize.pow(edges.len() as u32) {
        let mut other = MixedGraph::new(n);
        for (k, [a, b]) in edges.iter().enumerate() {
            other.join(*a, *b, ENDS[choice >> (2 * k) & 3]);
        }
        let same = ancestral(&other)
            && questions
                .iter()
                .all(|(a, b, truth, given)| other.separated(*a, *b, given) == *truth);
        if same {
            for (at, seen) in seen.iter_mut().enumerate() {
                let mark = other.mark(at / n, at % n);
                if !seen.contains(&mark) {
                    seen.push(mark);
                }
            }
        }
    }
    let found = discover(n, graph, None);
    let mut counts = [0; 3];
    for (at, seen) in seen.iter().enumerate() {
        let expected = match seen[..] {
            [mark] => mark,
            _ => Some(Mark::Circle),
        };
        let mark = found.graph.mark(at / n, at % n);
        assert_eq!(mark, expected, "{graph:?} {at} {:?}", found.graph);
        let kinds = [Mark::Circle, Mark::Arrow, Mark::Tail].into_iter();
        for (count, kind) in counts.iter_mut().zip(kinds) {
            *count += usize::from(mark == Some(kind));
        }
    }
    for (a, b, _, _) in &questions {
        if let Some(given) = found.separator(*a, *b) {
            assert!(graph.independent(*a, *b, given));
        }
    }
    counts
}

#[test]
fn discovery_finds_exactly_what_equivalent_graphs_share() {
    let mut coin = Coin(0x2545_F491_4F6C_DD1D);
    let mut total = [0; 3];
    for case in 0..1200 {
        let graph = random(&mut coin, 4 + case % 2, case % 3 == 2);
        let projected = graph.project();
        let edges = (0..projected.len()).map(|a| projected.neighbors(a).count());
        // More edges have too many graphs to go through.
        if edges.sum::<usize>() <= 12 {
            let counts = compare(&graph);
            total.iter_mut().zip(counts).for_each(|(sum, n)| *sum += n);
        }
    }
    assert!(
        total[0] > 1500 && total[1] > 600 && total[2] > 50,
        "{total:?}"
    );
}

/// Graphs for which one rule or step decides. They were found by a search that left it out.
#[test]
fn rules_that_few_graphs_need() {
    // Variables: seen (o), hidden (h), selected (s).
    let cases: [(&str, &[[usize; 2]]); 5] = [
        // Rule 5, for a cycle that comes from a selection.
        ("ooooos", &[[4, 5], [3, 5], [0, 1], [0, 4], [1, 3]]),
        // Rule 6
        ("oooooos", &[[4, 6], [3, 6], [0, 1], [0, 2], [0, 3], [1, 4]]),
        // Rule 7
        (
            "oooooooss",
            &[
                [0, 7],
                [3, 7],
                [5, 8],
                [1, 8],
                [0, 1],
                [2, 3],
                [2, 4],
                [3, 5],
            ],
        ),
        // Rule 10
        (
            "oooooo",
            &[
                [0, 1],
                [0, 2],
                [0, 4],
                [0, 5],
                [1, 2],
                [1, 4],
                [2, 5],
                [4, 5],
            ],
        ),
        // Conditions that are no neighbors
        (
            "hhhhoooooo",
            &[
                [0, 7],
                [0, 5],
                [1, 7],
                [1, 9],
                [2, 8],
                [2, 6],
                [3, 7],
                [3, 4],
                [4, 9],
                [5, 6],
                [6, 9],
                [7, 8],
            ],
        ),
    ];
    for (roles, causes) in cases {
        let mut graph = CausalGraph::new();
        let variables: Vec<_> = roles
            .chars()
            .map(|role| match role {
                'h' => graph.variable("hidden", Role::Hidden),
                's' => graph.variable("selected", Role::Selected),
                _ => graph.variable("seen", Role::Seen),
            })
            .collect();
        for [from, to] in causes {
            graph.cause(variables[*from], variables[*to]).unwrap();
        }
        compare(&graph);
    }
}

/// With more variables the marks are compared with those of the graph itself.
#[test]
fn larger_graphs_agree_with_their_causes() {
    let mut coin = Coin(99);
    for case in 0..250 {
        let n = 5 + coin.below(3);
        let graph = random(&mut coin, n, case % 2 == 1);
        let (found, projected) = (discover(n, &graph, None).graph, graph.project());
        for a in 0..n {
            for b in 0..n {
                match found.mark(a, b) {
                    Some(Mark::Circle) => assert!(projected.adjacent(a, b)),
                    mark => assert_eq!(mark, projected.mark(a, b), "{graph:?} {a} {b}"),
                }
            }
        }
    }
}

/// The cause is not lost where the marks cannot show it.
#[test]
fn causes_through_a_loop_are_known() {
    let mut graph = CausalGraph::new();
    let a = graph.variable("a", Role::Hidden);
    let [b, c] = ["b", "c"].map(|name| graph.variable(name, Role::Seen));
    for (from, to) in [(b, a), (a, b), (a, c)] {
        graph.cause(from, to).unwrap();
    }
    assert!(graph.acts_on(b, c) && !graph.acts_on(c, b) && !graph.acts_on(b, b));
    assert!(graph.project().adjacent(0, 1));
    assert_eq!(
        discover(2, &graph, None).graph.mark(1, 0),
        Some(Mark::Circle)
    );
}

/// Chain in which each variable depends on the three before it, which has very many paths.
#[test]
fn many_paths_do_not_stop_the_discovery() {
    struct Chain;
    impl Independence for Chain {
        fn independent(&self, a: usize, b: usize, given: &[usize]) -> bool {
            let (low, high) = (a.min(b), a.max(b));
            high - low > 3 && (1..=3).all(|k| given.contains(&(high - k)))
        }
    }
    let found = discover(60, &Chain, Some(3)).graph;
    assert!(
        (0..60).all(|a| (0..60).all(|b| found.adjacent(a, b) == (a != b && a.abs_diff(b) < 4)))
    );
}

/// Normal numbers, from the sum of two squares.
fn normal(coin: &mut Coin) -> f64 {
    let [u, v] = [0; 2].map(|_| (coin.below(1 << 30) as f64 + 0.5) / f64::from(1 << 30));
    (-2. * u.ln()).sqrt() * (std::f64::consts::TAU * v).cos()
}

#[test]
fn samples_show_a_cause_that_was_not_recorded() {
    let mut coin = Coin(12345);
    let mut columns = vec![Vec::new(); 4];
    for _ in 0..4000 {
        let heat = normal(&mut coin);
        let load = normal(&mut coin);
        let droop = 0.8 * load + 0.6 * normal(&mut coin);
        let first = 0.7 * droop + 0.7 * heat + 0.4 * normal(&mut coin);
        let second = 0.9 * heat + 0.4 * normal(&mut coin);
        for (column, x) in columns.iter_mut().zip([load, droop, first, second]) {
            column.push(1e-9 * x + 5.);
        }
    }
    let data = Observations::new(&columns, Dimensionless::from_base(3.5)).unwrap();
    let found = discover(4, &data, None).graph;
    let edges = [[0, 1], [1, 2], [2, 3]];
    for a in 0..4 {
        for b in a + 1..4 {
            assert_eq!(found.adjacent(a, b), edges.contains(&[a, b]), "{a} {b}");
        }
    }
    // Neither the second delay nor the droop depends on the first delay.
    assert_eq!(found.mark(1, 2), Some(Mark::Arrow));
    assert_eq!(found.mark(3, 2), Some(Mark::Arrow));
    // The partial correlation of a chain vanishes, and equals the formula for one condition.
    let r = |a, b| data.partial(a, b, &[]).unwrap();
    let expected = (r(0, 2) - r(0, 1) * r(1, 2))
        / ((1. - r(0, 1) * r(0, 1)) * (1. - r(1, 2) * r(1, 2))).sqrt();
    assert!((data.partial(0, 2, &[1]).unwrap() - expected).abs() < 1e-12);
    assert!(expected.abs() < 0.05);
}

#[test]
fn unusable_samples_are_refused() {
    let threshold = Dimensionless::from_base(3.);
    let ramp: Vec<f64> = (0..10).map(f64::from).collect();
    let refuse = |columns: &[Vec<f64>]| Observations::new(columns, threshold).unwrap_err();
    assert_eq!(
        refuse(&[ramp.clone(), vec![1.; 9]]),
        ObservationsError::Count
    );
    assert_eq!(
        refuse(&[ramp.clone(), vec![0.1; 10]]),
        ObservationsError::Constant(1)
    );
    assert_eq!(
        refuse(&[ramp.clone(), vec![f64::NAN; 10]]),
        ObservationsError::Constant(1)
    );
    let zero = Dimensionless::from_base(0.);
    assert_eq!(
        Observations::new(&[ramp], zero).unwrap_err(),
        ObservationsError::Threshold
    );
}
