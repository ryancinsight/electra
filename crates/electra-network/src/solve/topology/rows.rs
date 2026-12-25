use super::{Index, Neighbour, Si};
use crate::{Branch, RelaxationRow, relaxation::sweep_with, solve::flush, sweep};
use std::iter::empty;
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
    pub(super) rows: Rows<G, I>,
    pub(super) neighbours: Vec<I::Entry<G>>,
    pub(super) boundary: Vec<Boundary<I>>,
}

pub(super) enum Rows<G, I: Index> {
    Independent(Vec<I::Entry<G>>),
    Coupled(Vec<FreeRow<G, I>>),
}

pub(super) struct FreeRow<G, I> {
    pub(super) node: I,
    pub(super) diagonal: Si<G>,
    pub(super) neighbours: I,
}

fn equation<G, F, N>(
    node: usize,
    diagonal: Si<G>,
    rhs: &[Si<F>],
    neighbours: N,
) -> RelaxationRow<G, F, N> {
    RelaxationRow {
        node,
        source: rhs[node],
        diagonal,
        neighbours,
    }
}

impl<G> Topology<'_, G> {
    pub fn is_independent(&self) -> bool {
        match &self.storage {
            Storage::Compact(csr) => matches!(&csr.rows, Rows::Independent(_)),
            Storage::Wide(csr) => matches!(&csr.rows, Rows::Independent(_)),
        }
    }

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

    /// Sweep the coupled rows from last to first.
    pub fn sweep_back<P, F>(&self, potentials: &mut [Si<P>], rhs: &[Si<F>])
    where
        Si<G>: Mul<Si<P>, Output = Si<F>>,
        Si<F>: Add<Output = Si<F>> + Div<Si<G>, Output = Si<P>>,
    {
        match &self.storage {
            Storage::Compact(csr) => csr.sweep_back(potentials, rhs),
            Storage::Wide(csr) => csr.sweep_back(potentials, rhs),
        }
    }

    /// Net flux that potentials drive out of each free node. Prescribed nodes count as zero,
    /// and their entries are not written.
    pub fn outflow<P, F>(&self, potentials: &[Si<P>], flux: &mut [Si<F>])
    where
        Si<G>: Mul<Si<P>, Output = Si<F>>,
        Si<F>: Add<Output = Si<F>>,
    {
        match &self.storage {
            Storage::Compact(csr) => csr.outflow(potentials, flux),
            Storage::Wide(csr) => csr.outflow(potentials, flux),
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
        match &self.rows {
            // Every neighbour is prescribed and already contributes to the RHS.
            Rows::Independent(rows) => sweep(
                potentials,
                rows.iter()
                    .map(|row| equation(row.node(), row.conductance(), rhs, empty())),
            ),
            Rows::Coupled(rows) => sweep_with(potentials, self.equations(rows, rhs), flush),
        }
    }

    fn coupled(&self) -> &[FreeRow<G, I>] {
        match &self.rows {
            Rows::Coupled(rows) => rows,
            Rows::Independent(_) => &[],
        }
    }

    fn sweep_back<P, F>(&self, potentials: &mut [Si<P>], rhs: &[Si<F>])
    where
        Si<G>: Mul<Si<P>, Output = Si<F>>,
        Si<F>: Add<Output = Si<F>> + Div<Si<G>, Output = Si<P>>,
    {
        let mut remaining = self.neighbours.as_slice();
        let rows = self.coupled().iter().rev().map(|row| {
            let (head, run) = remaining.split_at(remaining.len() - row.neighbours.position());
            remaining = head;
            let terms = run.iter().map(|entry| (entry.node(), entry.conductance()));
            equation(row.node.position(), row.diagonal, rhs, terms)
        });
        sweep_with(potentials, rows, flush);
    }

    fn outflow<P, F>(&self, potentials: &[Si<P>], flux: &mut [Si<F>])
    where
        Si<G>: Mul<Si<P>, Output = Si<F>>,
        Si<F>: Add<Output = Si<F>>,
    {
        if let Rows::Independent(rows) = &self.rows {
            for row in rows {
                flux[row.node()] = row.conductance() * potentials[row.node()];
            }
        }
        let mut remaining = self.neighbours.as_slice();
        for row in self.coupled() {
            let (run, tail) = remaining.split_at(row.neighbours.position());
            remaining = tail;
            let node = row.node.position();
            let inflow = run.iter().fold(Si::default(), |sum, entry| {
                sum + entry.conductance() * potentials[entry.node()]
            });
            let own = row.diagonal * potentials[node];
            flux[node] = Si::from_base(own.as_base() - inflow.as_base());
        }
    }

    fn equations<'s, F>(
        &'s self,
        rows: &'s [FreeRow<G, I>],
        rhs: &'s [Si<F>],
    ) -> impl Iterator<Item = RelaxationRow<G, F, impl Iterator<Item = (usize, Si<G>)> + 's>> {
        let mut remaining = self.neighbours.as_slice();
        rows.iter().map(move |row| {
            let (run, tail) = remaining.split_at(row.neighbours.position());
            remaining = tail;
            equation(
                row.node.position(),
                row.diagonal,
                rhs,
                run.iter().map(|entry| (entry.node(), entry.conductance())),
            )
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
