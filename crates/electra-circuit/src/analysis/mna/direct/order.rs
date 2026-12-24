//! Minimum degree order of a symmetric graph and the tree of its dense fronts.
//!
//! The graph is kept as cliques ("elements") and remaining edges, so it never grows beyond
//! its first size. Degrees are the upper bounds of Amestoy, Davis and Duff (1996).

/// Fronts with fewer pivots than this may join their parent at the cost of some zeros.
const SMALL: usize = 16;
/// Largest share of explicit zeros that a joined front may hold, as one part in this many.
const ZEROS: usize = 6;
const NONE: u32 = u32::MAX;

/// Nodes eliminated together, and the later nodes that they couple to.
#[derive(Default)]
pub(super) struct Front {
    pub pivots: Vec<u32>,
    pub border: Vec<u32>,
    /// Fronts whose border is absorbed here.
    pub children: Vec<u32>,
    pub parent: Option<u32>,
}
impl Front {
    pub fn order(&self) -> usize {
        self.pivots.len() + self.border.len()
    }
}

struct Graph {
    /// Nodes that each supernode stands for. Zero marks a node that is merged or eliminated.
    weight: Vec<u32>,
    edges: Vec<Vec<u32>>,
    /// Elements next to each node.
    elements: Vec<Vec<u32>>,
    /// Members of the element made by each pivot.
    clique: Vec<Vec<u32>>,
    /// Nodes merged into each supernode, itself first.
    members: Vec<Vec<u32>>,
    degree: Vec<u32>,
}

/// Order the graph and return its fronts, children before parents. `edges` holds each edge
/// from both ends and no loops.
pub(super) fn fronts(edges: Vec<Vec<u32>>) -> Vec<Front> {
    join(eliminate(edges))
}

fn index(at: usize) -> u32 {
    // The caller limits the order to `u32`.
    at as u32
}

fn eliminate(edges: Vec<Vec<u32>>) -> Vec<Front> {
    let n = edges.len();
    let mut graph = Graph {
        weight: vec![1; n],
        elements: vec![Vec::new(); n],
        clique: vec![Vec::new(); n],
        members: (0..n).map(|i| vec![index(i)]).collect(),
        degree: edges.iter().map(|e| index(e.len())).collect(),
        edges,
    };
    // Nodes by degree. An entry is stale when the degree has changed since.
    let mut buckets = vec![Vec::new(); n + 1];
    for (i, &d) in graph.degree.iter().enumerate().rev() {
        buckets[d as usize].push(index(i));
    }
    let mut fronts: Vec<Front> = Vec::new();
    let mut front_of = vec![NONE; n];
    // Marks for membership in the current clique, and the size of each element outside it.
    let mut inside = vec![NONE; n];
    let mut outside = vec![(NONE, 0_u32); n];
    let mut left = n;
    let mut least = 0;
    let mut hashes: Vec<(u64, u32)> = Vec::new();
    while left > 0 {
        let Some(pivot) = buckets[least].pop() else {
            least += 1;
            continue;
        };
        let p = pivot as usize;
        if graph.weight[p] == 0 || graph.degree[p] as usize != least {
            continue;
        }
        let mut front = Front {
            pivots: std::mem::take(&mut graph.members[p]),
            ..Default::default()
        };
        left -= graph.weight[p] as usize;
        graph.weight[p] = 0;
        // The new clique joins the edges and the elements of the pivot.
        inside[p] = pivot;
        let mut clique = Vec::new();
        let mut size = 0;
        let mut take = |nodes: &[u32], weight: &[u32]| {
            for &j in nodes {
                if weight[j as usize] > 0 && inside[j as usize] != pivot {
                    inside[j as usize] = pivot;
                    clique.push(j);
                    size += weight[j as usize];
                }
            }
        };
        take(&std::mem::take(&mut graph.edges[p]), &graph.weight);
        for e in std::mem::take(&mut graph.elements[p]) {
            let nodes = std::mem::take(&mut graph.clique[e as usize]);
            take(&nodes, &graph.weight);
            front.children.push(front_of[e as usize]);
        }
        // Size of every neighbouring element without the new clique.
        for &i in &clique {
            for &e in &graph.elements[i as usize] {
                let nodes = &graph.clique[e as usize];
                if nodes.is_empty() {
                    continue;
                }
                let entry = &mut outside[e as usize];
                if entry.0 != pivot {
                    let total = nodes.iter().map(|&j| graph.weight[j as usize]).sum();
                    *entry = (pivot, total);
                }
                entry.1 -= graph.weight[i as usize];
            }
        }
        hashes.clear();
        for &i in &clique {
            let i = i as usize;
            let weight = graph.weight[i];
            let mut bound = 0_u32;
            let mut hash = 0_u64;
            let clique_of = &mut graph.clique;
            graph.elements[i].retain(|&e| {
                if clique_of[e as usize].is_empty() {
                    return false;
                }
                let rest = outside[e as usize].1;
                if rest == 0 {
                    // The element lies inside the new clique.
                    clique_of[e as usize] = Vec::new();
                    front.children.push(front_of[e as usize]);
                    return false;
                }
                bound += rest;
                hash += u64::from(e);
                true
            });
            graph.edges[i].retain(|&j| {
                let keep = graph.weight[j as usize] > 0 && inside[j as usize] != pivot;
                if keep {
                    bound += graph.weight[j as usize];
                    hash += u64::from(j);
                }
                keep
            });
            if bound == 0 {
                // No other neighbour: the node leaves with the pivot at no cost.
                front.pivots.append(&mut graph.members[i]);
                left -= weight as usize;
                size -= weight;
                graph.weight[i] = 0;
                continue;
            }
            graph.elements[i].push(pivot);
            graph.degree[i] = bound.min(graph.degree[i]);
            hashes.push((hash, index(i)));
        }
        graph.merge(&mut hashes, pivot);
        clique.retain(|&i| graph.weight[i as usize] > 0);
        for &i in &clique {
            let i = i as usize;
            let own = size - graph.weight[i];
            let degree = (graph.degree[i] + own).min(index(left) - graph.weight[i]);
            graph.degree[i] = degree;
            buckets[degree as usize].push(index(i));
            least = least.min(degree as usize);
            front.border.extend_from_slice(&graph.members[i]);
        }
        front_of[p] = index(fronts.len());
        graph.clique[p] = clique;
        fronts.push(front);
    }
    fronts
}

impl Graph {
    /// Merge nodes of the new clique that have the same neighbours.
    fn merge(&mut self, hashes: &mut [(u64, u32)], pivot: u32) {
        hashes.sort_unstable();
        for group in hashes.chunk_by(|a, b| a.0 == b.0) {
            for (at, &(_, i)) in group.iter().enumerate() {
                let i = i as usize;
                if self.weight[i] == 0 || at + 1 == group.len() {
                    continue;
                }
                self.edges[i].sort_unstable();
                self.elements[i].sort_unstable();
                for &(_, j) in &group[at + 1..] {
                    let j = j as usize;
                    if self.weight[j] == 0
                        || self.edges[j].len() != self.edges[i].len()
                        || self.elements[j].len() != self.elements[i].len()
                    {
                        continue;
                    }
                    self.edges[j].sort_unstable();
                    self.elements[j].sort_unstable();
                    if self.edges[i] == self.edges[j] && self.elements[i] == self.elements[j] {
                        self.weight[i] += std::mem::take(&mut self.weight[j]);
                        let mut members = std::mem::take(&mut self.members[j]);
                        self.members[i].append(&mut members);
                        self.edges[j] = Vec::new();
                        self.elements[j] = Vec::new();
                    }
                }
            }
        }
        debug_assert!(self.weight[pivot as usize] == 0);
    }
}

/// Join small fronts to their parents, and return the rest in postorder.
fn join(mut fronts: Vec<Front>) -> Vec<Front> {
    // Zeros above the diagonal that earlier joins have put into each front.
    let mut held = vec![0_usize; fronts.len()];
    for at in 0..fronts.len() {
        // Children come first, so they already have their final size.
        let mut children = std::mem::take(&mut fronts[at].children);
        let mut kept = Vec::with_capacity(children.len());
        // The largest border first: it loses least by joining.
        children.sort_by_key(|&c| (std::cmp::Reverse(fronts[c as usize].border.len()), c));
        for c in children {
            let (child, parent) = (&fronts[c as usize], &fronts[at]);
            let own = child.pivots.len();
            let added = own * (parent.order() - child.border.len());
            // Count all zeros of the joined front. A chain of joins that each add a few
            // would otherwise turn a long narrow network into one dense block.
            let zeros = added + held[c as usize] + held[at];
            let pivots = own + parent.pivots.len();
            let size = pivots * (pivots + 2 * parent.border.len()) / 2;
            let small = own < SMALL || parent.pivots.len() < SMALL;
            if added == 0 || (small && zeros * ZEROS <= size) {
                held[at] = zeros;
                let mut child = std::mem::take(&mut fronts[c as usize]);
                child.pivots.append(&mut fronts[at].pivots);
                fronts[at].pivots = child.pivots;
                kept.append(&mut child.children);
            } else {
                kept.push(c);
            }
        }
        kept.sort_unstable();
        fronts[at].children = kept;
    }
    postorder(fronts)
}

fn postorder(mut fronts: Vec<Front>) -> Vec<Front> {
    let mut has_parent = vec![false; fronts.len()];
    for front in &fronts {
        for &c in &front.children {
            has_parent[c as usize] = true;
        }
    }
    let mut order = Vec::with_capacity(fronts.len());
    let mut position = vec![NONE; fronts.len()];
    let mut stack = Vec::new();
    for root in 0..fronts.len() {
        if has_parent[root] || fronts[root].pivots.is_empty() {
            continue;
        }
        stack.push((root, 0));
        while let Some((at, next)) = stack.pop() {
            if let Some(&c) = fronts[at].children.get(next) {
                stack.push((at, next + 1));
                stack.push((c as usize, 0));
            } else {
                position[at] = index(order.len());
                order.push(at);
            }
        }
    }
    let mut sorted: Vec<Front> = order
        .iter()
        .map(|&at| std::mem::take(&mut fronts[at]))
        .collect();
    for at in 0..sorted.len() {
        for k in 0..sorted[at].children.len() {
            let c = position[sorted[at].children[k] as usize];
            sorted[at].children[k] = c;
            sorted[c as usize].parent = Some(index(at));
        }
    }
    sorted
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grid(n: usize) -> Vec<Vec<u32>> {
        (0..n * n)
            .map(|k| {
                let (i, j) = (k / n, k % n);
                let near = [
                    (i > 0).then(|| k - n),
                    (j > 0).then(|| k - 1),
                    (j + 1 < n).then(|| k + 1),
                    (i + 1 < n).then(|| k + n),
                ];
                near.into_iter().flatten().map(index).collect()
            })
            .collect()
    }

    /// Every node leaves once, every edge lies in a front, and every border is covered by
    /// the parent.
    #[test]
    fn fronts_cover_the_graph() {
        let n = 40;
        let edges = grid(n);
        let fronts = fronts(edges.clone());
        let mut home = vec![NONE; n * n];
        for (at, front) in fronts.iter().enumerate() {
            for &v in &front.pivots {
                assert_eq!(home[v as usize], NONE);
                home[v as usize] = index(at);
            }
        }
        assert!(!home.contains(&NONE));
        for (i, near) in edges.iter().enumerate() {
            for &j in near {
                let front = &fronts[home[i].min(home[j as usize]) as usize];
                for v in [index(i), j] {
                    assert!(front.pivots.contains(&v) || front.border.contains(&v));
                }
            }
        }
        let mut fill = 0;
        for (at, front) in fronts.iter().enumerate() {
            fill += front.pivots.len() * (2 * front.border.len() + front.pivots.len());
            let Some(parent) = front.parent else {
                assert!(front.border.is_empty());
                continue;
            };
            assert!(parent as usize > at);
            let parent = &fronts[parent as usize];
            assert!(parent.children.contains(&index(at)));
            for v in &front.border {
                assert!(parent.pivots.contains(v) || parent.border.contains(v));
            }
        }
        // SuperLU with multiple minimum degree stores 38 thousand on this grid.
        assert!(fill < 45_000, "{fill}");
    }

    /// A strip has small separators, so its fronts must stay small however long it is.
    #[test]
    fn long_strips_keep_small_fronts() {
        let (length, width) = (2000, 5);
        let edges = (0..length * width)
            .map(|k: usize| {
                let across = k % width;
                let near = [
                    k.checked_sub(width),
                    (across > 0).then(|| k - 1),
                    (across + 1 < width).then(|| k + 1),
                    (k + width < length * width).then(|| k + width),
                ];
                near.into_iter().flatten().map(index).collect()
            })
            .collect();
        let fronts = fronts(edges);
        let largest = fronts.iter().map(Front::order).max().unwrap();
        assert!(largest <= 6 * width, "{largest}");
    }
}
