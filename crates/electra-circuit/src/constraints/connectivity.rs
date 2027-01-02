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
        groups.join_parts(circuit, joins);
        groups
    }

    /// Unite the nodes of the parts for which `joins` holds.
    fn join_parts(&mut self, circuit: &Circuit, joins: impl Fn(&Element) -> bool) {
        for part in circuit.parts.iter().filter(|part| joins(&part.element)) {
            self.join(part.positive, part.negative);
        }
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

/// Gives pairs of nodes to what it is called with.
type Pairs<'a> = dyn Fn(&mut dyn FnMut([usize; 2])) + 'a;

/// What islands are to be found by.
pub(crate) struct Loose<'a> {
    /// Whether a branch is one that leaves them.
    pub branch: &'a dyn Fn(usize) -> bool,
    /// Gives the pairs of nodes that devices hold together, by a path or a charge.
    pub inside: &'a Pairs<'a>,
}

/// Sets of several nodes that only loose parts connect to the rest of a circuit.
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

    /// The islands that loose branches connect to other nodes, in `groups` of single nodes.
    fn new(c: &Circuit, groups: &mut Groups, loose: &Loose<'_>) -> Self {
        groups.join_parts(c, |element| match *element {
            Element::Resistor { branch } => !(loose.branch)(branch),
            // The current of a source holds no voltage.
            Element::Controlled(law) => c.controlled[law].voltage_output(),
            Element::Current { .. } | Element::Capacitor { .. } => false,
            _ => true,
        });
        (loose.inside)(&mut |[a, b]| {
            groups.join(a, b);
        });
        // Mark of a group of several nodes before it has a number.
        const SEVERAL: u32 = u32::MAX;
        let count = c.names.len();
        let ground = groups.of(0);
        let mut islands = Self::default();
        let branches = c.branches.iter().enumerate();
        for (_, branch) in branches.filter(|(at, _)| (loose.branch)(*at)) {
            let [a, b] = [branch.from, branch.to].map(|node| groups.of(node));
            if a == b {
                continue;
            }
            for group in [a, b] {
                if islands.of.is_empty() {
                    islands.of = vec![0; count];
                    for node in 0..count {
                        let root = groups.of(node);
                        if root != node {
                            islands.of[root] = SEVERAL;
                        }
                    }
                }
                // The equation of a single node is its own sum.
                if group != ground && islands.of[group] == SEVERAL {
                    islands.nodes.push(group);
                    islands.of[group] = islands.nodes.len() as u32;
                }
            }
        }
        for node in 0..islands.of.len() {
            let island = islands.of[groups.of(node)];
            islands.of[node] = if island == SEVERAL { 0 } else { island };
        }
        islands
    }
}

/// A passive/ideal-voltage component needs a route to reference for a unique potential.
/// `links` are further pairs of nodes with a path for current between them.
///
/// Gives a node without one, which a controlled source may still hold, and the islands.
pub(crate) fn floating_node(
    c: &Circuit,
    links: &[[usize; 2]],
    loose: Option<&Loose<'_>>,
) -> (Option<usize>, Islands) {
    let mut groups = Groups((0..c.names.len()).collect());
    let mut islands = Islands::default();
    if let Some(loose) = loose {
        islands = Islands::new(c, &mut groups, loose);
        let nodes = groups.0.iter_mut().enumerate();
        nodes.for_each(|(node, group)| *group = node);
    }
    groups.join_parts(c, |element| {
        !matches!(element, Element::Current { .. } | Element::Capacitor { .. })
    });
    for &[a, b] in links {
        groups.join(a, b);
    }
    let ground = groups.of(0);
    let floating = (1..c.names.len()).find(|&n| groups.of(n) != ground);
    (floating, islands)
}
