//! Reconstruct source-tree potentials and stamp cross-group currents in deck order.
use super::{CurrentSum, Excitation, Forest, voltage};
use crate::{Circuit, ElectricPotential, Resistor, SolveError};
use std::ops::Range;

pub(super) struct Offsets {
    pub(super) values: Vec<ElectricPotential>,
}

impl Offsets {
    pub(super) fn new(nodes: usize) -> Self {
        Self {
            values: vec![ElectricPotential::default(); nodes],
        }
    }

    pub(super) fn update(
        &mut self,
        forest: &Forest,
        c: &Circuit,
        excitation: Excitation,
        edges: Range<usize>,
    ) -> Result<(), SolveError> {
        for edge in &forest.tree[edges] {
            let p = &c.parts[edge.source];
            let offset = self.values[edge.parent]
                + p.step_to(edge.child, voltage(p, edge.source, excitation));
            if !offset.as_base().is_finite() {
                return Err(SolveError::Arithmetic);
            }
            self.values[edge.child] = offset;
        }
        Ok(())
    }

    pub(super) fn stamp(&self, forest: &Forest, branches: &[Resistor], rhs: &mut [CurrentSum]) {
        for edge in branches {
            let (a, b) = (forest.group[edge.from], forest.group[edge.to]);
            if a != b {
                let current = edge.conductance * (self.values[edge.from] - self.values[edge.to]);
                rhs[a].add(-current);
                rhs[b].add(current);
            }
        }
    }
}
