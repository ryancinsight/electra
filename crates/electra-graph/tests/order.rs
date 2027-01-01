//! Order of dependencies and blocks.
mod common;

use common::Coin;
use electra_graph::Digraph;

#[test]
fn blocks_are_the_sets_that_reach_each_other_in_order() {
    let mut coin = Coin(0x2545_F491_4F6C_DD1D);
    for _ in 0..2000 {
        let count = 1 + coin.below(8);
        let mut graph = Digraph::new(count);
        for _ in 0..coin.below(14) {
            graph.link(coin.below(count), coin.below(count));
        }
        let to: Vec<Vec<bool>> = (0..count).map(|node| graph.ancestors([node])).collect();
        let blocks = graph.blocks();
        let mut place = vec![usize::MAX; count];
        for (at, block) in blocks.iter().enumerate() {
            for node in block {
                assert_eq!(place[*node], usize::MAX);
                place[*node] = at;
            }
        }
        for a in 0..count {
            for b in 0..count {
                assert_eq!(place[a] == place[b], to[a][b] && to[b][a]);
                assert!(!to[b][a] || place[a] <= place[b]);
            }
        }
        match graph.order() {
            Ok(order) => assert!(blocks.iter().all(|b| b.len() == 1) && order.len() == count),
            Err(cycle) => {
                let next = cycle.iter().cycle().skip(1);
                assert!(
                    cycle
                        .iter()
                        .zip(next)
                        .all(|(a, b)| graph.successors(*a).contains(b))
                );
            }
        }
    }
}

#[test]
fn a_long_chain_needs_no_deep_recursion() {
    let mut graph = Digraph::new(200_000);
    (1..graph.len()).for_each(|k| graph.link(k, k - 1));
    let order = graph.order().unwrap();
    assert!(order.iter().copied().eq((0..200_000).rev()));
}
