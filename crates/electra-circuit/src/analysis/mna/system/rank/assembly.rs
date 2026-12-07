//! Two passes place all pre-elimination terms in one contiguous buffer.
use super::super::System;
use super::RankIndex;
use athena_core::LinearOperator;
use electra_network::{IndexedRowCursors, RowOffset};

pub(super) struct SparseRows<I: RankIndex, O: RowOffset> {
    pub offsets: Vec<O>,
    pub data: Vec<I::Coefficient>,
}
impl<I: RankIndex, O: RowOffset> SparseRows<I, O> {
    pub fn new(system: &System) -> Self {
        let dimension = system.dimension();
        let mut offsets = vec![O::ZERO; dimension + 1];
        system.coefficients(|row, _, _| offsets[row + 1] += O::ONE);
        let mut cursors = IndexedRowCursors::from_degrees(&mut offsets);
        let mut data = vec![I::store(0, 0.); cursors.entries()];
        system.coefficients(|row: usize, column, value| {
            data[cursors.next_slot(row)] = I::store(column, value);
        });
        Self { offsets, data }
    }
}
