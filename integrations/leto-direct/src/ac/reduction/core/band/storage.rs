//! The lower band occupies w offsets and pivot fill can occupy 2w upper offsets.
use electra_ac::Complex64;
use std::ops::{Index, IndexMut};

pub(super) struct Matrix {
    entries: Vec<Complex64>,
    width: usize,
    stride: usize,
}

impl Matrix {
    pub(super) fn new(order: usize, width: usize) -> Self {
        let stride = 3 * width + 1;
        Self {
            entries: vec![Complex64::default(); order * stride],
            width,
            stride,
        }
    }

    pub(super) fn len(&self) -> usize {
        self.entries.len()
    }

    /// Entries of a column below the diagonal, down to the edge of the band.
    pub(super) fn below(&self, column: usize) -> impl Iterator<Item = &Complex64> {
        let first = (column + 1) * self.stride + self.width - 1;
        let entries = self.entries.get(first..).unwrap_or_default();
        entries.iter().step_by(self.stride - 1).take(self.width)
    }

    /// Entries of a row after the diagonal, up to the edge of the band.
    pub(super) fn after(&self, row: usize) -> &[Complex64] {
        let end = (row + 1) * self.stride;
        &self.entries[end - 2 * self.width..end]
    }

    /// Subtract a multiple of the row `pivot` from a row below it, after the column `pivot`.
    pub(super) fn subtract(&mut self, pivot: usize, row: usize, factor: Complex64) {
        let (above, rest) = self.entries.split_at_mut(row * self.stride);
        let end = (pivot + 1) * self.stride;
        let first = self.width + 1 - (row - pivot);
        let source = &above[end - 2 * self.width..end];
        for (value, &entry) in rest[first..].iter_mut().zip(source) {
            *value -= factor * entry;
        }
    }

    fn offset(&self, row: usize, column: usize) -> usize {
        debug_assert!(column + self.width >= row && column <= row + 2 * self.width);
        row * self.stride + (column + self.width - row)
    }

    pub(super) fn swap_active(&mut self, k: usize, pivot: usize, end: usize) {
        if pivot != k {
            for j in k..end {
                let a = self.offset(k, j);
                let b = self.offset(pivot, j);
                self.entries.swap(a, b);
            }
        }
    }
}

impl Index<(usize, usize)> for Matrix {
    type Output = Complex64;
    fn index(&self, (row, col): (usize, usize)) -> &Complex64 {
        &self.entries[self.offset(row, col)]
    }
}

impl IndexMut<(usize, usize)> for Matrix {
    fn index_mut(&mut self, (row, col): (usize, usize)) -> &mut Complex64 {
        let offset = self.offset(row, col);
        &mut self.entries[offset]
    }
}
