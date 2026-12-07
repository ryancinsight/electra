//! Compact CSR entries retain both the input order and the conductance bits.
use super::Si;
use crate::csr::{CompactEntry, RowOffset};
use std::marker::PhantomData;

/// One layout choice determines both row counters and adjacency entries.
pub(super) trait Index: RowOffset {
    type Entry<G>: Neighbour<G>;

    fn encode(value: usize) -> Self;
}

impl Index for u32 {
    type Entry<G> = CompactNeighbour<G>;

    fn encode(value: usize) -> Self {
        // Compact storage is selected only when both counts fit in u32.
        value as Self
    }
}

impl Index for usize {
    type Entry<G> = (usize, Si<G>);

    fn encode(value: usize) -> Self {
        value
    }
}

pub(super) trait Neighbour<G>: Sized {
    fn new(node: usize, conductance: Si<G>) -> Self;
    fn node(&self) -> usize;
    fn conductance(&self) -> Si<G>;
}

#[repr(transparent)]
pub(super) struct CompactNeighbour<G> {
    term: CompactEntry,
    dimension: PhantomData<fn() -> G>,
}

impl<G> Neighbour<G> for CompactNeighbour<G> {
    fn new(node: usize, conductance: Si<G>) -> Self {
        Self {
            term: CompactEntry::new(u32::encode(node), conductance.into_base()),
            dimension: PhantomData,
        }
    }

    fn node(&self) -> usize {
        self.term.index().position()
    }

    fn conductance(&self) -> Si<G> {
        Si::from_base(self.term.value())
    }
}

impl<G> Neighbour<G> for (usize, Si<G>) {
    fn new(node: usize, conductance: Si<G>) -> Self {
        (node, conductance)
    }

    fn node(&self) -> usize {
        self.0
    }

    fn conductance(&self) -> Si<G> {
        self.1
    }
}
