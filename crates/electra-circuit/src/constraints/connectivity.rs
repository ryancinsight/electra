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

/// Groups of the nodes that parts of some kind join.
pub(crate) struct Groups(Vec<usize>);

impl Groups {
    pub fn new(circuit: &Circuit, joins: impl Fn(&Element) -> bool) -> Self {
        let mut groups = Self((0..circuit.names.len()).collect());
        for part in circuit.parts.iter().filter(|part| joins(&part.element)) {
            groups.join(part.positive, part.negative);
        }
        groups
    }

    /// Unite two groups. Returns false if they are one already.
    pub fn join(&mut self, a: usize, b: usize) -> bool {
        join(&mut self.0, a, b)
    }

    /// The node that stands for the group of `node`.
    pub fn of(&mut self, node: usize) -> usize {
        root(&mut self.0, node)
    }
}

/// A passive/ideal-voltage component needs a route to reference for a unique potential.
/// `links` are further pairs of nodes with a path for current between them.
pub(crate) fn floating_node(c: &Circuit, links: &[[usize; 2]]) -> Option<usize> {
    let mut groups = Groups::new(c, |element| {
        !matches!(element, Element::Current { .. } | Element::Capacitor { .. })
    });
    for &[a, b] in links {
        groups.join(a, b);
    }
    let ground = groups.of(0);
    (1..c.names.len()).find(|&n| groups.of(n) != ground)
}
