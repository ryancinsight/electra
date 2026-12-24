//! Triangular factors in elimination order.
use electra_network::CompactEntry;

/// One eliminated row and column.
pub(in crate::analysis::mna) struct Pivot {
    pub row: u32,
    pub column: u32,
    pub value: f64,
    /// Entries of this step in `U` and in `L`.
    upper: u32,
    lower: u32,
}

/// `L` and `U` by elimination step. While they grow, entries name rows and columns of the
/// matrix. After [`Factors::renumber`], a step stands for its pivot's row in `L` and for
/// its pivot's column in `U`, so both solutions work in place on one vector that they
/// cross almost in order.
#[derive(Default)]
pub(in crate::analysis::mna) struct Factors {
    pub pivots: Vec<Pivot>,
    /// Entries of each pivot row in columns eliminated later.
    pub upper: Vec<CompactEntry>,
    /// Rows updated by each pivot, with their multipliers.
    pub lower: Vec<CompactEntry>,
}

fn take<'a>(entries: &mut &'a [CompactEntry], count: u32) -> &'a [CompactEntry] {
    let (first, rest) = entries.split_at(count as usize);
    *entries = rest;
    first
}

fn take_last<'a>(entries: &mut &'a [CompactEntry], count: u32) -> &'a [CompactEntry] {
    let (rest, last) = entries.split_at(entries.len() - count as usize);
    *entries = rest;
    last
}

fn known(entries: &[CompactEntry], x: &[f64]) -> f64 {
    entries
        .iter()
        .map(|e| e.value() * x[e.index() as usize])
        .sum()
}

fn spread(entries: &[CompactEntry], lead: f64, x: &mut [f64]) {
    for e in entries {
        x[e.index() as usize] -= e.value() * lead;
    }
}

fn relabel(entries: &mut Vec<CompactEntry>, steps: &[u32]) {
    for e in entries.iter_mut() {
        *e = CompactEntry::new(steps[e.index() as usize], e.value());
    }
    entries.shrink_to_fit();
}

impl Factors {
    /// Close a step with the last `upper` and `lower` entries.
    pub fn push(&mut self, row: usize, column: u32, value: f64, upper: usize, lower: usize) {
        self.pivots.push(Pivot {
            row: row as u32,
            column,
            value,
            upper: upper as u32,
            lower: lower as u32,
        });
    }

    /// Replace the columns of `U` and the rows of `L` by their steps.
    pub(super) fn renumber(&mut self) {
        let mut steps = vec![0; self.pivots.len()];
        for (step, p) in self.pivots.iter().enumerate() {
            steps[p.column as usize] = step as u32;
        }
        relabel(&mut self.upper, &steps);
        for (step, p) in self.pivots.iter().enumerate() {
            steps[p.row as usize] = step as u32;
        }
        relabel(&mut self.lower, &steps);
    }

    /// Pivots with their entries of `U` and `L`.
    pub fn steps(&self) -> impl Iterator<Item = (&Pivot, &[CompactEntry], &[CompactEntry])> {
        let (mut upper, mut lower) = (&self.upper[..], &self.lower[..]);
        self.pivots
            .iter()
            .map(move |p| (p, take(&mut upper, p.upper), take(&mut lower, p.lower)))
    }

    /// Solve `L U x = b`. `x` holds `b` by pivot row on entry and the solution by pivot
    /// column on return.
    pub fn solve(&self, x: &mut [f64]) {
        let (mut lower, mut upper) = (&self.lower[..], &self.upper[..]);
        for (step, p) in self.pivots.iter().enumerate() {
            let lead = x[step];
            spread(take(&mut lower, p.lower), lead, x);
        }
        for (step, p) in self.pivots.iter().enumerate().rev() {
            x[step] = (x[step] - known(take_last(&mut upper, p.upper), x)) / p.value;
        }
    }

    /// Solve `transpose(L U) y = c`. `y` holds `c` by pivot column on entry and the
    /// solution by pivot row on return.
    pub fn solve_transpose(&self, y: &mut [f64]) {
        let (mut lower, mut upper) = (&self.lower[..], &self.upper[..]);
        for (step, p) in self.pivots.iter().enumerate() {
            let lead = y[step] / p.value;
            spread(take(&mut upper, p.upper), lead, y);
            y[step] = lead;
        }
        for (step, p) in self.pivots.iter().enumerate().rev() {
            y[step] -= known(take_last(&mut lower, p.lower), y);
        }
    }
}
