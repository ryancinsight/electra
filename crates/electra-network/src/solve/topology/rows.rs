use super::{Index, Neighbour, Si};
use crate::{Branch, RelaxationRow, sweep};
use std::ops::{Add, Div, Mul};

/// Free–free conductances in input order, plus the free–fixed RHS terms.
pub(in crate::solve) struct Topology<'a, G> {
    pub(in crate::solve) branches: &'a [Branch<G>],
    pub(in crate::solve) fixed: Vec<bool>,
    pub(super) storage: Storage<G>,
    pub(super) boundary: Vec<&'a Branch<G>>,
}

pub(super) enum Storage<G> {
    Compact(Csr<G, u32>),
    Wide(Csr<G, usize>),
}

pub(super) struct Csr<G, I: Index> {
    pub(super) rows: Vec<FreeRow<G, I>>,
    pub(super) neighbours: Vec<I::Entry<G>>,
}

pub(super) struct FreeRow<G, I> {
    pub(super) node: I,
    pub(super) diagonal: Si<G>,
    pub(super) neighbours: I,
}

impl<G> Topology<'_, G> {
    pub fn boundary_terms(&self) -> impl Iterator<Item = (usize, usize, Si<G>)> {
        self.boundary.iter().map(|edge| {
            let (row, other) = free_fixed(edge, &self.fixed);
            (row, other, edge.conductance)
        })
    }

    pub fn sweep<P, F>(&self, potentials: &mut [Si<P>], rhs: &[Si<F>])
    where
        Si<G>: Mul<Si<P>, Output = Si<F>>,
        Si<F>: Add<Output = Si<F>> + Div<Si<G>, Output = Si<P>>,
    {
        match &self.storage {
            Storage::Compact(csr) => csr.sweep(potentials, rhs),
            Storage::Wide(csr) => csr.sweep(potentials, rhs),
        }
    }
}

impl<G, I: Index> Csr<G, I> {
    fn sweep<P, F>(&self, potentials: &mut [Si<P>], rhs: &[Si<F>])
    where
        Si<G>: Mul<Si<P>, Output = Si<F>>,
        Si<F>: Add<Output = Si<F>> + Div<Si<G>, Output = Si<P>>,
    {
        sweep(potentials, self.equations(rhs));
    }

    fn equations<'s, F>(
        &'s self,
        rhs: &'s [Si<F>],
    ) -> impl Iterator<Item = RelaxationRow<G, F, impl Iterator<Item = (usize, Si<G>)> + 's>> {
        let mut remaining = self.neighbours.as_slice();
        self.rows.iter().map(move |row| {
            let (run, tail) = remaining.split_at(row.neighbours.position());
            remaining = tail;
            let node = row.node.position();
            RelaxationRow {
                node,
                source: rhs[node],
                diagonal: row.diagonal,
                neighbours: run.iter().map(|entry| (entry.node(), entry.conductance())),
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
