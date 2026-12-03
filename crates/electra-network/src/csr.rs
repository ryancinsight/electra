//! In-place CSR assembly cursors for branch-ordered sparse kernels.

/// Turn row degrees into write positions and then into CSR row offsets.
///
/// The first element is a zero sentinel. Each following element starts as its
/// row's degree, becomes the next write position, and ends at the next row's
/// start. Callers allocate the entry storage using the total degree.
pub struct RowCursors<'a> {
    offsets: &'a mut [usize],
    entries: usize,
}

impl<'a> RowCursors<'a> {
    /// Convert the row degrees stored after the sentinel into starting positions.
    ///
    /// # Panics
    /// Panics if the zero sentinel is missing or the sum of degrees overflows.
    pub fn from_degrees(offsets: &'a mut [usize]) -> Self {
        assert_eq!(
            offsets.first(),
            Some(&0),
            "CSR offsets require a zero sentinel"
        );
        let mut entries = 0_usize;
        for cursor in &mut offsets[1..] {
            let degree = *cursor;
            *cursor = entries;
            entries = entries
                .checked_add(degree)
                .expect("CSR entry count overflow");
        }
        Self { offsets, entries }
    }

    /// Total number of entries declared by the initial row degrees.
    pub fn entries(&self) -> usize {
        self.entries
    }

    /// Return the next slot in a row and advance that row's write position.
    ///
    /// Call exactly as many times for each row as its initial degree. Insert the
    /// terms in the order that consumers should see them. Panics for an invalid row.
    pub fn next_slot(&mut self, row: usize) -> usize {
        let cursor = &mut self.offsets[1..][row];
        let slot = *cursor;
        *cursor += 1;
        slot
    }

    /// Return the CSR row offsets after every declared slot has been written.
    pub fn finish(self) -> &'a [usize] {
        self.offsets
    }
}

#[cfg(test)]
mod tests {
    use super::RowCursors;

    #[test]
    fn positions_preserve_write_order_across_empty_rows() {
        let mut offsets = [0, 2, 0, 1, 0];
        let mut rows = RowCursors::from_degrees(&mut offsets);
        assert_eq!(rows.entries(), 3);
        assert_eq!(rows.next_slot(0), 0);
        assert_eq!(rows.next_slot(2), 2);
        assert_eq!(rows.next_slot(0), 1);
        assert_eq!(rows.finish(), [0, 2, 2, 3, 3]);
    }
}
