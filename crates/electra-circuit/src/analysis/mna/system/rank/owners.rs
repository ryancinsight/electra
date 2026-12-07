//! Select the column representation and pivot owner width together.
use electra_network::CompactEntry;

pub(super) trait RankIndex: Copy + Eq {
    type Coefficient: Copy;
    const UNASSIGNED: Self;

    fn index(self) -> usize;
    fn from_index(index: usize) -> Self;
    fn store(column: usize, value: f64) -> Self::Coefficient;
    fn load(term: Self::Coefficient) -> (usize, f64);
}

impl RankIndex for u32 {
    type Coefficient = CompactEntry;
    const UNASSIGNED: Self = Self::MAX;

    fn index(self) -> usize {
        self as usize
    }

    fn from_index(index: usize) -> Self {
        // The compact path is selected only if the whole dimension fits.
        index as Self
    }

    fn store(column: usize, value: f64) -> Self::Coefficient {
        CompactEntry::new(Self::from_index(column), value)
    }

    fn load(term: Self::Coefficient) -> (usize, f64) {
        (term.index() as usize, term.value())
    }
}

impl RankIndex for usize {
    type Coefficient = (usize, f64);
    const UNASSIGNED: Self = Self::MAX;

    fn index(self) -> usize {
        self
    }

    fn from_index(index: usize) -> Self {
        index
    }

    fn store(column: usize, value: f64) -> Self::Coefficient {
        (column, value)
    }

    fn load(term: Self::Coefficient) -> (usize, f64) {
        term
    }
}
