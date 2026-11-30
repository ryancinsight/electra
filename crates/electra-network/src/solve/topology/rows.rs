use super::super::Si;
use crate::{Branch, RelaxationRow};

/// Free–free conductances in input order, plus the free–fixed RHS terms.
pub(in crate::solve) struct Topology<'a, G> {
    pub(in crate::solve) branches: &'a [Branch<G>],
    pub(in crate::solve) fixed: Vec<bool>,
    pub(super) rows: Vec<FreeRow<G>>,
    pub(super) neighbours: Vec<(usize, Si<G>)>,
    pub(super) boundary: Vec<&'a Branch<G>>,
}

pub(super) struct FreeRow<G> {
    pub(super) node: usize,
    pub(super) diagonal: Si<G>,
    pub(super) neighbours: usize,
}

impl<G> Topology<'_, G> {
    pub fn boundary_terms(&self) -> impl Iterator<Item = (usize, usize, Si<G>)> {
        self.boundary.iter().map(|edge| {
            let (row, other) = free_fixed(edge, &self.fixed);
            (row, other, edge.conductance)
        })
    }

    pub fn equations<'s, F>(
        &'s self,
        rhs: &'s [Si<F>],
    ) -> impl Iterator<Item = RelaxationRow<G, F, impl Iterator<Item = (usize, Si<G>)> + 's>> {
        let mut remaining = self.neighbours.as_slice();
        self.rows.iter().map(move |row| {
            let (run, tail) = remaining.split_at(row.neighbours);
            remaining = tail;
            RelaxationRow {
                node: row.node,
                source: rhs[row.node],
                diagonal: row.diagonal,
                neighbours: run.iter().copied(),
            }
        })
    }
}

// A boundary branch has exactly one prescribed endpoint.
pub(super) fn free_fixed<G>(edge: &Branch<G>, fixed: &[bool]) -> (usize, usize) {
    if fixed[edge.from] {
        (edge.to, edge.from)
    } else {
        (edge.from, edge.to)
    }
}
