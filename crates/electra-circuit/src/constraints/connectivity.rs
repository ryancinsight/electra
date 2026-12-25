fn root(links: &mut [usize], mut i: usize) -> usize {
    while links[i] != i {
        links[i] = links[links[i]];
        i = links[i];
    }
    i
}

pub(super) fn join(links: &mut [usize], a: usize, b: usize) -> bool {
    let a = root(links, a);
    let b = root(links, b);
    if a == b {
        return false;
    }
    links[b] = a;
    true
}

use crate::{Circuit, Element};

/// A passive/ideal-voltage component needs a route to reference for a unique potential.
/// `links` are further pairs of nodes with a path for current between them.
pub(crate) fn floating_node(c: &Circuit, links: &[[usize; 2]]) -> Option<usize> {
    let mut parents: Vec<_> = (0..c.names.len()).collect();
    for part in &c.parts {
        if !matches!(
            part.element,
            Element::Current { .. } | Element::Capacitor { .. }
        ) {
            join(&mut parents, part.positive, part.negative);
        }
    }
    for &[a, b] in links {
        join(&mut parents, a, b);
    }
    let ground = root(&mut parents, 0);
    (1..c.names.len()).find(|&n| root(&mut parents, n) != ground)
}
