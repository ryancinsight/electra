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

use crate::{Circuit, Element, Resistor};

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

/// Sets of nodes that only loose parts connect to the rest of a circuit.
#[derive(Default)]
pub(crate) struct Islands {
    /// Number of the island of each node, from one, or zero. Empty without islands.
    of: Vec<u32>,
    /// A node of each island.
    pub nodes: Vec<usize>,
}

impl Islands {
    /// Number of the island of a node, or zero.
    #[inline]
    pub fn of(&self, node: usize) -> usize {
        self.of.get(node).map_or(0, |island| *island as usize)
    }

    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    /// The islands that the branches for which `loose` holds connect to other nodes.
    fn new(c: &Circuit, groups: &mut Groups, loose: &dyn Fn(usize) -> bool) -> Self {
        let count = c.names.len();
        let ground = groups.of(0);
        let crossing = |groups: &mut Groups, branch: &Resistor| {
            [branch.from, branch.to].map(|node| groups.of(node))
        };
        let mut islands = Self::default();
        for (_, branch) in c.branches.iter().enumerate().filter(|(at, _)| loose(*at)) {
            let [a, b] = crossing(groups, branch);
            if a == b {
                continue;
            }
            for group in [a, b] {
                if islands.of.is_empty() {
                    islands.of = vec![0; count];
                }
                if group != ground && islands.of[group] == 0 {
                    islands.nodes.push(group);
                    islands.of[group] = islands.nodes.len() as u32;
                }
            }
        }
        for node in 0..islands.of.len() {
            islands.of[node] = islands.of[groups.of(node)];
        }
        islands
    }
}

/// A passive/ideal-voltage component needs a route to reference for a unique potential.
/// `links` are further pairs of nodes with a path for current between them.
///
/// Gives a node without one, which a controlled source may still hold, and the islands that the
/// branches for which `loose` holds leave.
pub(crate) fn floating_node(
    c: &Circuit,
    links: &[[usize; 2]],
    loose: Option<&dyn Fn(usize) -> bool>,
) -> (Option<usize>, Islands) {
    let mut groups = Groups::new(c, |element| match *element {
        Element::Current { .. } | Element::Capacitor { .. } => false,
        Element::Resistor { branch } => loose.is_none_or(|loose| !loose(branch)),
        // The output current of a source holds no voltage.
        Element::Controlled(law) => loose.is_none() || c.controlled[law].voltage_output(),
        _ => true,
    });
    for &[a, b] in links {
        groups.join(a, b);
    }
    let mut islands = Islands::default();
    if let Some(loose) = loose {
        islands = Islands::new(c, &mut groups, loose);
        for (_, branch) in c.branches.iter().enumerate().filter(|(at, _)| loose(*at)) {
            groups.join(branch.from, branch.to);
        }
    }
    let ground = groups.of(0);
    let floating = (1..c.names.len()).find(|&n| groups.of(n) != ground);
    (floating, islands)
}
