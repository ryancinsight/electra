//! Two passes place all pre-elimination terms in one contiguous buffer.
use super::super::System;
use super::RankIndex;
use athena_core::LinearOperator;
use electra_network::RowCursors;

pub(super) struct SparseRows<I: RankIndex> {
    pub offsets: Vec<usize>,
    pub data: Vec<I::Coefficient>,
}
impl<I: RankIndex> SparseRows<I> {
    pub fn new(system: &System) -> Self {
        let dimension = system.dimension();
        let mut offsets = vec![0; dimension + 1];
        system.coefficients(|row: usize, _, _| offsets[row + 1] += 1);
        let mut cursors = RowCursors::from_degrees(&mut offsets);
        let mut data = vec![I::store(0, 0.); cursors.entries()];
        system.coefficients(|row: usize, column, value| {
            data[cursors.next_slot(row)] = I::store(column, value);
        });
        Self { offsets, data }
    }
}
