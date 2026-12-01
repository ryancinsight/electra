//! Locate the changing voltage subtree and the first resistor that can read it.
use super::{Circuit, CurrentSum, Element, Forest};
use std::ops::Range;

pub(super) struct Plan {
    pub changed_tree: Range<usize>,
    pub prefix: usize,
    pub rows: Vec<usize>,
    /// Compensated states for the leading rows that can have a prefix or a source bias.
    pub bias: Vec<CurrentSum>,
}
impl Plan {
    pub fn new(c: &Circuit, forest: &Forest, source: usize) -> Self {
        let mut dependent = vec![0u8; c.names.len()];
        let mut start = forest.tree.len();
        let mut end = 0;
        for (index, edge) in forest.tree.iter().enumerate() {
            if edge.source == source || dependent[edge.parent] != 0 {
                dependent[edge.child] = 1;
                start = start.min(index);
                end = index + 1;
            }
        }
        let mut prefix = c
            .branches
            .iter()
            .position(|e| {
                forest.group[e.from] != forest.group[e.to]
                    && (dependent[e.from] | dependent[e.to]) != 0
            })
            .unwrap_or(c.branches.len());
        let mut rows = Vec::new();
        let mut bias = Vec::new();
        if prefix != 0 && prefix < c.branches.len() {
            let flags = &mut dependent[..forest.roots.len()];
            flags.fill(0);
            // Bit 0 marks suffix writes. Bit 1 marks a possible nonzero prefix.
            // A suffix-only row needs its index but no saved accumulator.
            let mut mark = |from: usize, to: usize, flag| {
                let (a, b) = (forest.group[from], forest.group[to]);
                if a != b {
                    flags[a] |= flag;
                    flags[b] |= flag;
                }
            };
            for edge in &c.branches[prefix..] {
                mark(edge.from, edge.to, 1);
            }
            for edge in &c.branches[..prefix] {
                mark(edge.from, edge.to, 2);
            }
            for part in &c.parts {
                if matches!(part.element, Element::Current { .. }) {
                    mark(part.positive, part.negative, 2);
                }
            }
            let count = flags.iter().filter(|f| **f & 1 != 0).count();
            // Restoring these rows should save at least one branch stamp per row.
            if count <= prefix {
                rows.reserve_exact(count);
                let indices = |mask| {
                    flags
                        .iter()
                        .enumerate()
                        .filter_map(move |(row, &f)| (f == mask).then_some(row))
                };
                rows.extend(indices(3));
                bias.resize(rows.len(), CurrentSum::default());
                rows.extend(indices(1));
            } else {
                prefix = 0;
            }
        }
        Self {
            changed_tree: start..end,
            prefix,
            rows,
            bias,
        }
    }
}
