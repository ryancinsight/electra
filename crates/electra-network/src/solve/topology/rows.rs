use super::{Index, Neighbour, Si};
use crate::{Branch, RelaxationRow, sweep};
use std::ops::{Add, AddAssign, Div, Mul};

/// Free–free conductances in input order, plus the free–fixed RHS terms.
pub(in crate::solve) struct Topology<'a, G> {
    pub(in crate::solve) branches: &'a [Branch<G>],
    pub(in crate::solve) fixed: Vec<bool>,
    pub(super) storage: Storage<G>,
}

pub(super) enum Storage<G> {
    Compact(Csr<G, u32>),
    Wide(Csr<G, usize>),
}

pub(super) struct Csr<G, I: Index> {
    pub(super) rows: Vec<FreeRow<G, I>>,
    pub(super) neighbours: Vec<I::Entry<G>>,
    pub(super) boundary: Vec<Boundary<I>>,
}

pub(super) struct FreeRow<G, I> {
    pub(super) node: I,
    pub(super) diagonal: Si<G>,
    pub(super) neighbours: I,
}

impl<G> Topology<'_, G> {
    pub fn apply_boundary<P, F>(&self, potentials: &[Si<P>], rhs: &mut [Si<F>])
    where
        Si<G>: Mul<Si<P>, Output = Si<F>>,
        Si<F>: AddAssign,
    {
        match &self.storage {
            Storage::Compact(csr) => csr.apply_boundary(self, potentials, rhs),
            Storage::Wide(csr) => csr.apply_boundary(self, potentials, rhs),
        }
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
    fn apply_boundary<P, F>(&self, graph: &Topology<'_, G>, potentials: &[Si<P>], rhs: &mut [Si<F>])
    where
        Si<G>: Mul<Si<P>, Output = Si<F>>,
        Si<F>: AddAssign,
    {
        for (row, other, g) in boundary_terms(graph.branches, &self.boundary) {
            rhs[row] += g * potentials[other];
        }
    }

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

/// The low bit identifies which endpoint is prescribed.
pub(super) struct Boundary<I>(I);

impl<I: Index> Boundary<I> {
    pub(super) fn new(index: usize, from_is_fixed: bool) -> Self {
        Self(I::encode(index * 2 + usize::from(from_is_fixed)))
    }
}

pub(super) fn boundary_terms<'a, G: 'a, I: Index + 'a>(
    branches: &'a [Branch<G>],
    boundary: &'a [Boundary<I>],
) -> impl Iterator<Item = (usize, usize, Si<G>)> + 'a {
    boundary.iter().map(|term| {
        let encoded = term.0.position();
        let edge = &branches[encoded / 2];
        if encoded & 1 != 0 {
            (edge.to, edge.from, edge.conductance)
        } else {
            (edge.from, edge.to, edge.conductance)
        }
    })
}
