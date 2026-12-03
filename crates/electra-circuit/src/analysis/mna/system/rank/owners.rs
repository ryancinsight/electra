//! A pivot owner is either a row index or the reserved maximum value.
pub(super) trait Owner: Copy + Eq {
    const UNASSIGNED: Self;
    fn index(self) -> usize;
    fn from_index(index: usize) -> Self;
}

impl Owner for u32 {
    const UNASSIGNED: Self = Self::MAX;

    fn index(self) -> usize {
        self as usize
    }

    fn from_index(index: usize) -> Self {
        // The compact path is selected only if the whole dimension fits.
        index as Self
    }
}

impl Owner for usize {
    const UNASSIGNED: Self = Self::MAX;

    fn index(self) -> usize {
        self
    }

    fn from_index(index: usize) -> Self {
        index
    }
}
