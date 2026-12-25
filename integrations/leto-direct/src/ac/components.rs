//! Independent blocks of the frequency-specific reduced equations.
use electra_circuit::{AcDeck, AcSystem};
use std::error::Error;

/// Free nodes in one run for each block.
pub(super) struct Components {
    nodes: Vec<usize>,
    ends: Vec<usize>,
    /// Position of each free node in its run.
    pub(super) slots: Vec<usize>,
}

impl Components {
    pub(super) fn new(
        deck: &AcDeck,
        system: &AcSystem,
        dense_limit: usize,
    ) -> Result<Self, Box<dyn Error>> {
        let mut slots = vec![usize::MAX; deck.nodes().len()];
        let (mut nodes, mut ends) = (Vec::new(), Vec::new());
        for (seed, fixed) in deck.boundary().iter().enumerate() {
            if fixed.is_some() || slots[seed] != usize::MAX {
                continue;
            }
            let start = nodes.len();
            nodes.push(seed);
            slots[seed] = 0;
            let mut next = start;
            let mut anchored = false;
            while next < nodes.len() {
                let i = nodes[next];
                next += 1;
                anchored |= system.has_boundary_branch(i);
                for (j, _) in system.row(i) {
                    if slots[j] == usize::MAX {
                        slots[j] = nodes.len() - start;
                        nodes.push(j);
                    }
                }
            }
            if !anchored {
                return Err(format!("unanchored AC component at {}", deck.nodes()[seed]).into());
            }
            // Preserve the deck's pivot ordering for the existing dense path.
            // Larger components retain parent-before-child traversal order.
            let block = &mut nodes[start..];
            if block.len() <= dense_limit {
                block.sort_unstable();
                for (slot, &node) in block.iter().enumerate() {
                    slots[node] = slot;
                }
            }
            ends.push(nodes.len());
        }
        Ok(Self { nodes, ends, slots })
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = &[usize]> {
        let mut start = 0;
        self.ends.iter().map(move |&end| {
            let block = &self.nodes[start..end];
            start = end;
            block
        })
    }
}
