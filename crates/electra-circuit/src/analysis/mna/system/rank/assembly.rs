//! Two passes place all pre-elimination terms in one contiguous buffer.
use super::super::System;
use athena_core::LinearOperator;
use electra_network::RowCursors;

pub(super) struct SparseRows {
    pub offsets: Vec<usize>,
    pub data: Vec<(usize, f64)>,
}
impl SparseRows {
    pub fn new(system: &System) -> Self {
        let dimension = system.dimension();
        let mut offsets = vec![0; dimension + 1];
        system.coefficients(|row: usize, _, _| offsets[row + 1] += 1);
        let mut cursors = RowCursors::from_degrees(&mut offsets);
        let mut data = vec![(0, 0.); cursors.entries()];
        system.coefficients(|row: usize, column, value| {
            data[cursors.next_slot(row)] = (column, value);
        });
        Self { offsets, data }
    }
}
