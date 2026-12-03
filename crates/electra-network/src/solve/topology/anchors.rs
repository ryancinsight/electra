//! Check that every free component can reach a prescribed node.
use super::{Neighbour, free_fixed};
use crate::{Branch, solve::Error};

pub(super) fn check<G, F>(
    fixed: &[bool],
    boundary: &[&Branch<G>],
    offsets: &[usize],
    neighbours: &[impl Neighbour<G>],
) -> Result<(), Error<F>> {
    let mut seen = fixed.to_vec();
    let mut stack = Vec::new();
    for &edge in boundary {
        let (root, _) = free_fixed(edge, fixed);
        if seen[root] {
            continue;
        }
        seen[root] = true;
        stack.push(root);
        while let Some(node) = stack.pop() {
            for other in &neighbours[offsets[node]..offsets[node + 1]] {
                let other = other.node();
                if !seen[other] {
                    seen[other] = true;
                    stack.push(other);
                }
            }
        }
    }
    match seen.iter().position(|&found| !found) {
        Some(node) => Err(Error::Floating(node)),
        None => Ok(()),
    }
}
