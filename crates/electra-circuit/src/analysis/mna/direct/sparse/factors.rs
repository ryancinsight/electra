//! Triangular factors in elimination order.
use super::rows::allocation;
use crate::MnaError;

/// One eliminated row and column of the matrix.
pub(in crate::analysis::mna) struct Pivot {
    pub row: u32,
    pub column: u32,
    pub value: f64,
    /// Number of entries of this step in `U` and in `L`.
    pub upper: u32,
    pub lower: u32,
}

/// Indices and coefficients of consecutive steps. Two arrays take 12 bytes for each entry
/// and keep the coefficients aligned.
#[derive(Default)]
pub(in crate::analysis::mna) struct List {
    index: Vec<u32>,
    value: Vec<f64>,
}

/// Entries of one step.
#[derive(Clone, Copy)]
pub(in crate::analysis::mna) struct Entries<'a> {
    index: &'a [u32],
    value: &'a [f64],
}

impl List {
    /// Add `n` entries to be set in any order.
    pub fn grow(&mut self, n: usize) {
        self.index.resize(self.len() + n, 0);
        self.value.resize(self.index.len(), 0.);
    }

    pub fn len(&self) -> usize {
        self.index.len()
    }

    pub fn push(&mut self, index: u32, value: f64) {
        self.index.push(index);
        self.value.push(value);
    }

    pub fn set(&mut self, at: usize, index: u32, value: f64) {
        self.index[at] = index;
        self.value[at] = value;
    }

    fn room(&self) -> usize {
        self.index.capacity().min(self.value.capacity()) - self.len()
    }

    fn try_reserve_exact(&mut self, n: usize) -> Result<(), MnaError> {
        self.index.try_reserve_exact(n).map_err(allocation)?;
        self.value.try_reserve_exact(n).map_err(allocation)
    }

    fn shrink_to_fit(&mut self) {
        self.index.shrink_to_fit();
        self.value.shrink_to_fit();
    }

    pub fn from(&self, start: usize) -> Entries<'_> {
        Entries {
            index: &self.index[start..],
            value: &self.value[start..],
        }
    }
}

impl<'a> Entries<'a> {
    pub fn len(self) -> usize {
        self.index.len()
    }

    pub fn iter(self) -> impl Iterator<Item = (usize, f64)> + 'a {
        let index = self.index.iter().map(|&i| i as usize);
        index.zip(self.value.iter().copied())
    }

    /// Remove and return the first entries.
    fn take(&mut self, count: u32) -> Self {
        let (index, value) = (
            self.index.split_at(count as usize),
            self.value.split_at(count as usize),
        );
        (self.index, self.value) = (index.1, value.1);
        Self {
            index: index.0,
            value: value.0,
        }
    }

    /// Remove and return the last entries.
    fn take_last(&mut self, count: u32) -> Self {
        let left = self.index.len() - count as usize;
        let (index, value) = (self.index.split_at(left), self.value.split_at(left));
        (self.index, self.value) = (index.0, value.0);
        Self {
            index: index.1,
            value: value.1,
        }
    }

    /// Sum of the terms with the values in `x`.
    fn known(self, x: &[f64]) -> f64 {
        self.iter().map(|(at, v)| v * x[at]).sum()
    }

    /// Subtract the multiples of `lead` from `x`.
    fn spread(self, lead: f64, x: &mut [f64]) {
        for (at, v) in self.iter() {
            x[at] -= v * lead;
        }
    }
}

/// Least number of entries reserved in each list of a part that blocks fill.
const PART: usize = 4096;

/// Consecutive steps: those of the sparse elimination, or of some dense blocks.
#[derive(Default)]
pub(in crate::analysis::mna) struct Part {
    pub pivots: Vec<Pivot>,
    /// Entries of each pivot row in columns eliminated later.
    pub upper: List,
    /// Rows updated by each pivot, with their multipliers.
    pub lower: List,
}

impl Part {
    /// Give back the unused capacity.
    pub fn shrink_to_fit(&mut self) {
        self.pivots.shrink_to_fit();
        self.upper.shrink_to_fit();
        self.lower.shrink_to_fit();
    }

    /// The last part, or a new one, with room for a block. Small blocks share a part, so
    /// that thousands of them do not each need their own arrays. Large ones get what they
    /// need and no more, because growth would copy them.
    pub fn with_room(
        parts: &mut Vec<Self>,
        pivots: usize,
        upper: usize,
        lower: usize,
    ) -> Result<&mut Self, MnaError> {
        let fits = |part: &Self| part.upper.room() >= upper && part.lower.room() >= lower;
        if !parts.last().is_some_and(fits) {
            if let Some(last) = parts.last_mut() {
                last.shrink_to_fit();
            }
            let mut part = Self::default();
            part.upper.try_reserve_exact(upper.max(PART))?;
            part.lower.try_reserve_exact(lower.max(PART))?;
            parts.push(part);
        }
        let last = parts.len() - 1;
        let part = &mut parts[last];
        part.pivots.try_reserve(pivots).map_err(allocation)?;
        Ok(part)
    }
}

/// `L` and `U` by elimination step, with the rows and columns of the matrix. Each part owns
/// its arrays, so blocks from several threads join without a copy.
#[derive(Default)]
pub(in crate::analysis::mna) struct Factors {
    pub parts: Vec<Part>,
}

impl Factors {
    /// Number of eliminated rows.
    pub fn order(&self) -> usize {
        self.parts.iter().map(|part| part.pivots.len()).sum()
    }

    /// Pivots with their entries of `U` and `L`.
    pub fn steps(&self) -> impl Iterator<Item = (&Pivot, Entries<'_>, Entries<'_>)> {
        self.parts.iter().flat_map(|part| {
            let (mut upper, mut lower) = (part.upper.from(0), part.lower.from(0));
            let pivots = part.pivots.iter();
            pivots.map(move |p| (p, upper.take(p.upper), lower.take(p.lower)))
        })
    }

    /// `x` with `L U x = b`. Overwrites `b`.
    pub fn solve(&self, b: &mut [f64], x: &mut [f64]) {
        for part in &self.parts {
            let mut lower = part.lower.from(0);
            for p in &part.pivots {
                lower.take(p.lower).spread(b[p.row as usize], b);
            }
        }
        for part in self.parts.iter().rev() {
            let mut upper = part.upper.from(0);
            for p in part.pivots.iter().rev() {
                let known = upper.take_last(p.upper).known(x);
                x[p.column as usize] = (b[p.row as usize] - known) / p.value;
            }
        }
    }

    /// `y` with `transpose(L U) y = c`. Overwrites `c`.
    pub fn solve_transpose(&self, c: &mut [f64], y: &mut [f64]) {
        for part in &self.parts {
            let mut upper = part.upper.from(0);
            for p in &part.pivots {
                let lead = c[p.column as usize] / p.value;
                upper.take(p.upper).spread(lead, c);
                y[p.row as usize] = lead;
            }
        }
        for part in self.parts.iter().rev() {
            let mut lower = part.lower.from(0);
            for p in part.pivots.iter().rev() {
                y[p.row as usize] -= lower.take_last(p.lower).known(y);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_blocks_share_a_part_and_a_large_one_gets_its_exact_size() {
        let mut parts = Vec::new();
        for _ in 0..1000 {
            let part = Part::with_room(&mut parts, 1, 10, 2).unwrap();
            part.upper.grow(10);
            part.lower.grow(2);
        }
        assert_eq!(parts.len(), 1000_usize.div_ceil(PART / 10));
        Part::with_room(&mut parts, 1, 3 * PART, PART).unwrap();
        let [.., full, large] = &parts[..] else {
            panic!("two parts");
        };
        assert_eq!(large.upper.room(), 3 * PART);
        // The part before it has given back its space.
        assert_eq!((full.upper.room(), full.lower.room()), (0, 0));
    }
}
