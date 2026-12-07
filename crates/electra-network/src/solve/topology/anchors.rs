//! Check that every free component can reach a prescribed node.
use super::{Boundary, Index, Neighbour, boundary_terms};
use crate::{Branch, solve::Error};

pub(super) fn check<G, F, I: Index>(
    fixed: &[bool],
    branches: &[Branch<G>],
    boundary: &[Boundary<I>],
    offsets: &[I],
    neighbours: &[I::Entry<G>],
) -> Result<(), Error<F>> {
    let mut seen = fixed.to_vec();
    let mut stack = Vec::new();
    for (root, _, _) in boundary_terms(branches, boundary) {
        if seen[root] {
            continue;
        }
        seen[root] = true;
        let mut node = root;
        loop {
            let mut next = None;
            for other in &neighbours[offsets[node].position()..offsets[node + 1].position()] {
                let other = other.node();
                if !seen[other] {
                    seen[other] = true;
                    if let Some(deferred) = next.replace(I::encode(other)) {
                        stack.push(deferred);
                    }
                }
            }
            // Descend into the newest neighbour directly. A single path
            // needs no heap-backed frontier, and branches keep DFS order.
            let Some(next) = next.or_else(|| stack.pop()) else {
                break;
            };
            node = next.position();
        }
    }
    match seen.iter().position(|&found| !found) {
        Some(node) => Err(Error::Floating(node)),
        None => Ok(()),
    }
}
