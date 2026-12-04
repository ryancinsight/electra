//! Check that every free component can reach a prescribed node.
use super::{Index, Neighbour, free_fixed};
use crate::{Branch, solve::Error};

pub(super) fn check<G, F, I: Index>(
    fixed: &[bool],
    boundary: &[&Branch<G>],
    offsets: &[usize],
    neighbours: &[I::Entry<G>],
) -> Result<(), Error<F>> {
    let mut seen = fixed.to_vec();
    let mut stack = Vec::new();
    for &edge in boundary {
        let (root, _) = free_fixed(edge, fixed);
        if seen[root] {
            continue;
        }
        seen[root] = true;
        stack.push(I::encode(root));
        while let Some(node) = stack.pop() {
            let node = node.position();
            for other in &neighbours[offsets[node]..offsets[node + 1]] {
                let other = other.node();
                if !seen[other] {
                    seen[other] = true;
                    stack.push(I::encode(other));
                }
            }
        }
    }
    match seen.iter().position(|&found| !found) {
        Some(node) => Err(Error::Floating(node)),
        None => Ok(()),
    }
}
