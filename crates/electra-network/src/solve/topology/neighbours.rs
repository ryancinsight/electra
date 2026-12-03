//! Compact CSR entries retain both the input order and the conductance bits.
use super::Si;
use std::marker::PhantomData;

/// One layout choice determines both row counters and adjacency entries.
pub(super) trait Index: Copy {
    type Entry<G>: Neighbour<G>;

    fn encode(value: usize) -> Self;
    fn position(self) -> usize;
}

impl Index for u32 {
    type Entry<G> = CompactNeighbour<G>;

    fn encode(value: usize) -> Self {
        // Compact storage is selected only when both counts fit in u32.
        value as Self
    }

    fn position(self) -> usize {
        self as usize
    }
}

impl Index for usize {
    type Entry<G> = (usize, Si<G>);

    fn encode(value: usize) -> Self {
        value
    }

    fn position(self) -> usize {
        self
    }
}

pub(super) trait Neighbour<G>: Sized {
    fn new(node: usize, conductance: Si<G>) -> Self;
    fn node(&self) -> usize;
    fn conductance(&self) -> Si<G>;
}

#[repr(C)]
pub(super) struct CompactNeighbour<G> {
    node: u32,
    conductance: [u8; 8],
    dimension: PhantomData<fn() -> G>,
}

impl<G> Neighbour<G> for CompactNeighbour<G> {
    fn new(node: usize, conductance: Si<G>) -> Self {
        Self {
            node: u32::encode(node),
            conductance: conductance.into_base().to_ne_bytes(),
            dimension: PhantomData,
        }
    }

    fn node(&self) -> usize {
        self.node.position()
    }

    fn conductance(&self) -> Si<G> {
        // Byte storage keeps the entry at 12 bytes without unaligned references.
        Si::from_base(f64::from_ne_bytes(self.conductance))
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
