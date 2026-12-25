//! Matrix rows in one allocation, with 32-bit columns.
use crate::analysis::mna::{MnaError, System};
use athena_core::LinearOperator;
use electra_network::{CompactEntry, IndexedRowCursors};

/// Coefficients by row. The rows hold repeated stamps until they are merged.
#[derive(Clone)]
pub(in crate::analysis) struct Rows {
    /// End of each row in `entries`, after a leading zero.
    ends: Vec<usize>,
    entries: Vec<CompactEntry>,
}

pub(in crate::analysis::mna::direct) fn allocation<T>(_: T) -> MnaError {
    MnaError::Backend("sparse factor allocation failed")
}

/// A vector of `n` copies, or an error when they do not fit in memory.
pub(in crate::analysis::mna::direct) fn filled<T: Clone>(
    n: usize,
    value: T,
) -> Result<Vec<T>, MnaError> {
    let mut values = Vec::new();
    values.try_reserve_exact(n).map_err(allocation)?;
    values.resize(n, value);
    Ok(values)
}

impl Rows {
    /// Additive stamps of a system without its reference, in stamp order within each row.
    pub fn new(system: &System) -> Result<Self, MnaError> {
        let order = system.dimension() - 1;
        let limit = u32::MAX as usize;
        if order > limit {
            return Err(MnaError::DirectOrder { order, limit });
        }
        let mut ends = filled(order + 1, 0_usize)?;
        system.coefficients(|row, _, _| ends[row] += 1);
        let mut cursors = IndexedRowCursors::from_degrees(&mut ends);
        let mut entries = filled(cursors.entries(), CompactEntry::new(0, 0.))?;
        system.coefficients(|row, column, value| {
            entries[cursors.next_slot(row - 1)] = CompactEntry::new((column - 1) as u32, value);
        });
        cursors.finish();
        Ok(Self { ends, entries })
    }

    /// Rows that end in `entries` where `ends` says, after a leading zero.
    pub fn from_parts(ends: Vec<usize>, entries: Vec<CompactEntry>) -> Self {
        debug_assert_eq!(ends.last(), Some(&entries.len()));
        Self { ends, entries }
    }

    pub fn len(&self) -> usize {
        self.ends.len() - 1
    }

    pub fn iter(&self) -> impl Iterator<Item = &[CompactEntry]> {
        let (mut rest, mut start) = (&self.entries[..], 0);
        self.ends[1..].iter().map(move |&end| {
            let (row, after) = rest.split_at(end - start);
            (rest, start) = (after, end);
            row
        })
    }

    /// Subtract the product with `x` from `out`.
    pub fn subtract(&self, x: &[f64], out: &mut [f64]) {
        self.add_multiple(-1., x, out);
    }

    /// Add a multiple of the product with `x` to `out`.
    pub fn add_multiple(&self, factor: f64, x: &[f64], out: &mut [f64]) {
        for (row, out) in self.iter().zip(out) {
            let terms = row.iter().map(|e| e.value() * x[e.index() as usize]);
            *out += factor * terms.sum::<f64>();
        }
    }

    /// Subtract the product with `x` from `out` and add the sizes of its terms to `sizes`.
    pub fn subtract_sized(&self, x: &[f64], out: &mut [f64], sizes: &mut [f64]) {
        for ((row, out), size) in self.iter().zip(out).zip(sizes) {
            for entry in row {
                let term = entry.value() * x[entry.index() as usize];
                *out -= term;
                *size += term.abs();
            }
        }
    }

    pub fn entries(&self) -> &[CompactEntry] {
        &self.entries
    }

    /// Sum repeated coordinates, drop those that cancel exactly, and sort each row by column.
    pub fn merge(&mut self) {
        let (mut start, mut kept) = (0, 0);
        for end in &mut self.ends[1..] {
            let first = kept;
            self.entries[start..*end].sort_unstable_by_key(|entry| entry.index());
            let mut at = start;
            while at < *end {
                let column = self.entries[at].index();
                let mut sum = self.entries[at].value();
                at += 1;
                while at < *end && self.entries[at].index() == column {
                    sum += self.entries[at].value();
                    at += 1;
                }
                if sum != 0. {
                    self.entries[kept] = CompactEntry::new(column, sum);
                    kept += 1;
                }
            }
            debug_assert!(first <= kept && kept <= *end);
            start = *end;
            *end = kept;
        }
        self.entries.truncate(kept);
        self.entries.shrink_to_fit();
    }

    /// Multiply each column by its factor.
    pub fn scale(&mut self, factors: &[f64]) {
        for entry in &mut self.entries {
            let factor = factors[entry.index() as usize];
            *entry = CompactEntry::new(entry.index(), entry.value() * factor);
        }
    }

    #[cfg(test)]
    pub fn from_lists(lists: &[Vec<(usize, f64)>]) -> Self {
        let entry = |&(column, value): &(usize, f64)| CompactEntry::new(column as u32, value);
        let mut ends = vec![0];
        ends.extend(lists.iter().scan(0, |end, row| {
            *end += row.len();
            Some(*end)
        }));
        Self {
            ends,
            entries: lists.iter().flatten().map(entry).collect(),
        }
    }
}
