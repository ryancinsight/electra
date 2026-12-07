//! In-place CSR assembly cursors for branch-ordered sparse kernels.

use std::ops::AddAssign;

/// A 32-bit index and an IEEE-754 coefficient in 12 bytes.
///
/// The coefficient is stored as bytes so it retains its exact representation
/// without requiring an unaligned reference. This is an in-memory layout.
#[derive(Clone, Copy)]
#[repr(C)]
pub struct CompactEntry {
    index: u32,
    value: [u8; 8],
}

impl CompactEntry {
    /// Pack an index and a coefficient without changing the coefficient bits.
    #[inline]
    pub const fn new(index: u32, value: f64) -> Self {
        Self {
            index,
            value: value.to_ne_bytes(),
        }
    }

    /// Return the stored index.
    #[inline]
    pub const fn index(self) -> u32 {
        self.index
    }

    /// Return the coefficient with its original bits.
    #[inline]
    pub const fn value(self) -> f64 {
        f64::from_ne_bytes(self.value)
    }
}

pub(crate) trait RowOffset: Copy + PartialEq + AddAssign {
    const ZERO: Self;
    const ONE: Self;

    fn checked_add(self, rhs: Self) -> Option<Self>;
    fn position(self) -> usize;
}

impl RowOffset for u32 {
    const ZERO: Self = 0;
    const ONE: Self = 1;

    fn checked_add(self, rhs: Self) -> Option<Self> {
        self.checked_add(rhs)
    }

    fn position(self) -> usize {
        self as usize
    }
}

impl RowOffset for usize {
    const ZERO: Self = 0;
    const ONE: Self = 1;

    fn checked_add(self, rhs: Self) -> Option<Self> {
        self.checked_add(rhs)
    }

    fn position(self) -> usize {
        self
    }
}

/// Turn row degrees into write positions and then into CSR row offsets.
///
/// The first element is a zero sentinel. Each following element starts as its
/// row's degree, becomes the next write position, and ends at the next row's
/// start. Callers allocate the entry storage using the total degree.
pub struct RowCursors<'a>(Cursors<'a, usize>);

impl<'a> RowCursors<'a> {
    /// Convert the row degrees stored after the sentinel into starting positions.
    ///
    /// # Panics
    /// Panics if the zero sentinel is missing or the sum of degrees overflows.
    pub fn from_degrees(offsets: &'a mut [usize]) -> Self {
        Self(Cursors::from_degrees(offsets))
    }

    /// Total number of entries declared by the initial row degrees.
    pub fn entries(&self) -> usize {
        self.0.entries()
    }

    /// Return the next slot in a row and advance that row's write position.
    ///
    /// Call exactly as many times for each row as its initial degree. Insert the
    /// terms in the order that consumers should see them. Panics for an invalid row.
    pub fn next_slot(&mut self, row: usize) -> usize {
        self.0.next_slot(row)
    }

    /// Return the CSR row offsets after every declared slot has been written.
    pub fn finish(self) -> &'a [usize] {
        self.0.finish()
    }
}

/// Row assembly shared by the compact network and machine-word consumers.
pub(crate) struct Cursors<'a, I> {
    offsets: &'a mut [I],
    entries: I,
}

impl<'a, I: RowOffset> Cursors<'a, I> {
    pub(crate) fn from_degrees(offsets: &'a mut [I]) -> Self {
        assert!(
            offsets.first() == Some(&I::ZERO),
            "CSR offsets require a zero sentinel"
        );
        let mut entries = I::ZERO;
        for cursor in &mut offsets[1..] {
            let degree = *cursor;
            *cursor = entries;
            entries = entries
                .checked_add(degree)
                .expect("CSR entry count overflow");
        }
        Self { offsets, entries }
    }

    pub(crate) fn entries(&self) -> usize {
        self.entries.position()
    }

    pub(crate) fn next_slot(&mut self, row: usize) -> usize {
        let cursor = &mut self.offsets[1..][row];
        let slot = cursor.position();
        *cursor += I::ONE;
        slot
    }

    pub(crate) fn finish(self) -> &'a [I] {
        self.offsets
    }
}

#[cfg(test)]
mod tests {
    use super::{CompactEntry, Cursors, RowCursors};

    #[test]
    fn compact_entry_retains_float_bits_at_full_index_width() {
        assert_eq!(std::mem::size_of::<CompactEntry>(), 12);
        for bits in [
            (-0.0_f64).to_bits(),
            1,
            f64::MAX.to_bits(),
            0x7ff8_0000_0000_1234,
        ] {
            let entry = CompactEntry::new(u32::MAX, f64::from_bits(bits));
            assert_eq!(entry.index(), u32::MAX);
            assert_eq!(entry.value().to_bits(), bits);
        }
    }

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

    #[test]
    fn compact_cursor_reaches_the_largest_representable_end_offset() {
        let mut offsets = [0_u32, u32::MAX - 1, 1];
        let mut rows = Cursors::from_degrees(&mut offsets);
        assert_eq!(rows.entries(), u32::MAX as usize);
        assert_eq!(rows.next_slot(1), (u32::MAX - 1) as usize);
        assert_eq!(offsets[2], u32::MAX);
    }

    #[test]
    #[should_panic(expected = "CSR entry count overflow")]
    fn compact_prefix_sum_rejects_overflow() {
        let mut offsets = [0_u32, u32::MAX, 1];
        Cursors::from_degrees(&mut offsets);
    }
}
