//! Equations `C x' + G x = s` of a circuit and the factors of its implicit steps.
//!
//! `G` is the normalized system of the DC analyses. A capacitor or an inductor adds its
//! value to `C` in the rows of that system. An unknown is the potential of a node or the
//! current of a branch with a defined voltage; it is stored if `C` has an entry in its
//! column. Rows and columns leave out the reference.
use super::{TranError, scheme::GAMMA, ties::Ties};
use crate::{
    Circuit, Element, MnaError, MnaOptions,
    analysis::mna::{
        System,
        direct::sparse::{Pattern, Replay, Rows},
    },
    constraints::Groups,
};
use std::collections::HashMap;

/// Largest number of factors that are kept. A run mostly returns to a few step sizes.
const KEPT: usize = 8;
/// Relative difference of steps that is rounding of the time.
const ROUNDING: f64 = 1e-9;

struct Factor {
    step: f64,
    lu: Replay,
    /// Factors of the rows and of the columns of the matrix that `lu` holds.
    scales: [Vec<f64>; 2],
    used: u64,
}

impl Factor {
    /// `x` for a right-hand side, which gets the scales of the rows.
    fn solve(&mut self, rhs: &mut [f64], x: &mut [f64]) {
        let [rows, columns] = &self.scales;
        rhs.iter_mut().zip(rows).for_each(|(b, row)| *b *= row);
        self.lu.solve(rhs, x);
        x.iter_mut()
            .zip(columns)
            .for_each(|(x, column)| *x *= column);
    }
}

/// Products with `G`.
///
/// The current of a resistor follows from the difference of its potentials and leaves one node
/// as it enters the other. Products of the conductance with each potential would differ by
/// their rounding, and a small resistance would charge the capacitors beside it with that.
pub(super) struct Conduction {
    /// Nodes of each resistor, and its conductance in the units of their rows. The place of the
    /// reference lies outside.
    resistors: Vec<([usize; 2], [f64; 2])>,
    others: Rows,
}

impl Conduction {
    /// Subtract the product with `x` from `out`.
    pub fn subtract(&self, x: &[f64], out: &mut [f64]) {
        self.others.subtract(x, out);
        for (ends, [a, b]) in &self.resistors {
            let volts = across(*ends, x);
            if let Some(out) = out.get_mut(ends[0]) {
                *out -= a * volts;
            }
            if let Some(out) = out.get_mut(ends[1]) {
                *out += b * volts;
            }
        }
    }

    /// See [`Equations::loose`]. `stored` tells the nodes with capacitors.
    fn covers(&self, stored: &[f64], system: &System) -> bool {
        /// Least ratio of the conductances of a resistor and of those beside it.
        const COVERS: f64 = 1e7;
        let siemens = |(ends, shares): &([usize; 2], [f64; 2])| {
            let end = usize::from(ends[0] >= stored.len());
            shares[end] * system.unit(ends[end] + 1)
        };
        let mut sums = vec![0.; stored.len()];
        for resistor in &self.resistors {
            for end in resistor.0 {
                if let Some(sum) = sums.get_mut(end) {
                    *sum += siemens(resistor);
                }
            }
        }
        self.resistors.iter().any(|resistor| {
            let inner = resistor
                .0
                .iter()
                .all(|end| stored.get(*end).is_some_and(|stored| *stored == 0.));
            let own = siemens(resistor);
            let beside = || resistor.0.iter().map(|end| sums[*end] - own).sum::<f64>();
            inner && own > COVERS * beside() && beside() > 0.
        })
    }

    /// Subtract the product with `x` from `out` and add the sizes of its terms to `sizes`.
    fn subtract_sized(&self, x: &[f64], out: &mut [f64], sizes: &mut [f64]) {
        self.others.subtract_sized(x, out, sizes);
        for (ends, [a, b]) in &self.resistors {
            let volts = across(*ends, x);
            let size: f64 = ends
                .iter()
                .filter_map(|end| x.get(*end))
                .map(|x| x.abs())
                .sum();
            for (end, share) in [(ends[0], -a), (ends[1], *b)] {
                if let (Some(out), Some(sum)) = (out.get_mut(end), sizes.get_mut(end)) {
                    *out += share * volts;
                    *sum += share.abs() * size;
                }
            }
        }
    }
}

pub(super) struct Equations {
    pub conduction: Conduction,
    pub storage: Rows,
    /// One for a stored unknown and zero for any other.
    pub stored: Vec<f64>,
    /// Unknowns whose difference is the voltage of a capacitor or the current of an inductor.
    /// The second one lies outside for the reference and for an inductor.
    pub stores: Vec<[usize; 2]>,
    /// Volt or ampere for one unit of each unknown and of each row.
    pub units: Vec<f64>,
    rows: Vec<f64>,
    /// Number of unknowns that are potentials.
    pub nodes: usize,
    /// Whether rounding of a small resistance covers the conductances beside it in the factors.
    /// Storage at one of its ends would be larger than these in a short step.
    loose: bool,
    /// Whether a capacitor or an inductor can take its rate from a source and not from the
    /// state: a loop of capacitors and voltage sources, or a cut of inductors and current
    /// sources.
    pub implied: bool,
    ties: Ties,
    /// Holds the entries of `G` in the rows and columns of `ties`; those of `C` follow for
    /// each step.
    matrix: Pattern,
    stamps: Vec<f64>,
    /// `C` in the rows and columns of `ties`.
    tied: Rows,
    factors: Vec<Factor>,
    clock: u64,
    /// Scales of the matrix, and scratch space for a scaled right-hand side.
    scales: [Vec<f64>; 2],
    scaled: Vec<f64>,
    /// Remainder of a solution and its correction.
    remainder: [Vec<f64>; 2],
}

/// Visit the entries of `C` by row and column.
fn store(circuit: &Circuit, system: &System, mut emit: impl FnMut(usize, usize, f64)) {
    let nodes = system.node_count() - 1;
    let mut branches = (nodes..).zip(&system.sources).peekable();
    for (index, part) in circuit.parts.iter().enumerate() {
        let branch = branches.next_if(|(_, source)| source.part == index);
        match (part.element, branch) {
            (Element::Capacitor { farads }, _) => {
                let ends = [(part.positive, 1.), (part.negative, -1.)];
                for (row, sign) in ends.into_iter().filter(|end| end.0 != 0) {
                    let share = sign * farads.into_base() / system.unit(row);
                    for (column, sign) in ends.into_iter().filter(|end| end.0 != 0) {
                        emit(row - 1, column - 1, sign * share);
                    }
                }
            }
            (Element::Inductor { henries }, Some((row, source))) => {
                emit(
                    row,
                    row,
                    -henries.into_base() * source.current_unit.into_base(),
                );
            }
            _ => (),
        }
    }
    if circuit.couplings.is_empty() {
        return;
    }
    let places: HashMap<usize, (usize, f64)> = (nodes..)
        .zip(&system.sources)
        .map(|(row, source)| (source.part, (row, source.current_unit.into_base())))
        .collect();
    for (parts, henries) in circuit.mutuals() {
        let [a, b] = parts.map(|part| places[&part]);
        emit(a.0, b.0, -henries * b.1);
        emit(b.0, a.0, -henries * a.1);
    }
}

/// `G` and `C`.
fn split(circuit: &Circuit, system: &System, order: usize) -> Result<(Conduction, Rows), MnaError> {
    let mut conduction = Pattern::new(order, |add| {
        system.other_coefficients(|row, column, _| add(row - 1, column - 1));
    })?;
    system.other_coefficients(|_, _, value| conduction.add(value));
    let mut storage = Pattern::new(order, |add| {
        store(circuit, system, |row, column, _| add(row, column));
    })?;
    store(circuit, system, |_, _, value| storage.add(value));
    // The number of the reference wraps to the largest one. Parallel resistors count as one.
    let mut resistors: Vec<([usize; 2], [f64; 2])> = system
        .resistors()
        .map(
            |([a, b], [at_a, at_b])| match a.wrapping_sub(1) <= b.wrapping_sub(1) {
                true => ([a, b], [at_a, at_b]),
                false => ([b, a], [at_b, at_a]),
            },
        )
        .map(|(ends, shares)| (ends.map(|node| node.wrapping_sub(1)), shares))
        .collect();
    resistors.sort_by_key(|(ends, _)| *ends);
    resistors.dedup_by(|next, first| {
        let same = next.0 == first.0;
        if same {
            (0..2).for_each(|end| first.1[end] += next.1[end]);
        }
        same
    });
    let conduction = Conduction {
        resistors,
        others: conduction.rows()?,
    };
    Ok((conduction, storage.rows()?))
}

impl Equations {
    pub fn new(circuit: &Circuit, system: &System) -> Result<Self, TranError> {
        let nodes = system.node_count() - 1;
        let order = nodes + system.sources.len();
        let (conduction, storage) = split(circuit, system, order)?;
        let ties = Ties::new(circuit, system, order);
        let entries = ties.conduction(system);
        let kept = |row, column| ties.keeps(row) && ties.keeps(column);
        let mut stamps = Vec::new();
        let mut matrix = Pattern::new(order, |add| {
            entries
                .iter()
                .for_each(|&(row, column, _)| add(row, column));
            store(circuit, system, |row, column, value| {
                if kept(row, column) {
                    add(row, column);
                    stamps.push(value);
                }
            });
        })?;
        entries.iter().for_each(|_| matrix.add(0.));
        stamps.iter().for_each(|&value| matrix.add(value));
        let tied = matrix.rows()?;
        matrix.clear();
        entries.iter().for_each(|&(.., value)| matrix.add(value));
        matrix.hold();
        let mut stored = vec![0.; order];
        store(circuit, system, |_, column, _| stored[column] = 1.);
        let mut branches = (nodes..).zip(&system.sources).peekable();
        let mut stores = Vec::new();
        for (index, part) in circuit.parts.iter().enumerate() {
            let branch = branches.next_if(|(_, source)| source.part == index);
            match (part.element, branch) {
                (Element::Capacitor { .. }, _) => {
                    // The number of the reference wraps to the largest one.
                    let ends = [part.positive, part.negative];
                    stores.push(ends.map(|node| node.wrapping_sub(1)));
                }
                (Element::Inductor { .. }, Some((column, _))) => {
                    stores.push([column, usize::MAX]);
                }
                _ => (),
            }
        }
        let loose = conduction.covers(&stored[..nodes], system);
        let branch_units = system.sources.iter().map(|s| s.current_unit.into_base());
        let potential = std::iter::repeat_n(1., nodes);
        let currents = (1..=nodes).map(|node| system.unit(node));
        let drops = (0..system.sources.len()).map(|branch| system.output_weight(branch).recip());
        Ok(Self {
            conduction,
            storage,
            stored,
            stores,
            units: potential.chain(branch_units).collect(),
            rows: currents.chain(drops).collect(),
            nodes,
            loose,
            implied: implied(circuit),
            ties,
            matrix,
            stamps,
            tied,
            factors: Vec::new(),
            clock: 0,
            scales: [vec![1.; order], vec![1.; order]],
            scaled: vec![0.; order],
            remainder: [vec![0.; order], vec![0.; order]],
        })
    }

    pub fn order(&self) -> usize {
        self.stored.len()
    }

    /// Position of the factor for the implicit stages of a step, and the step that it was
    /// made for, which differs from the given one by rounding at most.
    pub fn prepare(&mut self, step: f64) -> Result<(usize, f64), TranError> {
        self.clock += 1;
        let known = |f: &Factor| (f.step - step).abs() <= ROUNDING * step;
        let at = match self.factors.iter().position(known) {
            Some(at) => at,
            None => self.make(step)?,
        };
        let factor = &mut self.factors[at];
        factor.used = self.clock;
        Ok((at, factor.step))
    }

    /// Make the factor for a new step in place of the one that was not used for longest.
    fn make(&mut self, step: f64) -> Result<usize, TranError> {
        self.matrix.restore();
        for value in &self.stamps {
            self.matrix.add(value / (GAMMA * step));
        }
        let [rows, columns] = &mut self.scales;
        self.matrix.balance(rows, columns);
        if self.factors.len() < KEPT {
            let lu = match self.factors.last() {
                Some(other) => other.lu.clone(),
                None => Replay::new(&self.matrix)?,
            };
            self.factors.push(Factor {
                step,
                lu,
                scales: self.scales.clone(),
                used: 0,
            });
        }
        let ages = self.factors.iter().map(|f| f.used).enumerate();
        let at = ages.min_by_key(|age| age.1).map_or(0, |age| age.0);
        let factor = &mut self.factors[at];
        // No step matches until the values are complete.
        factor.step = f64::NAN;
        if !factor.lu.refresh(&self.matrix) {
            factor.lu = Replay::new(&self.matrix)?;
        }
        factor.scales.clone_from(&self.scales);
        factor.step = step;
        Ok(at)
    }

    /// Solve `(G + C / (GAMMA * step)) x = rhs` with a prepared factor.
    pub fn solve(&mut self, factor: usize, rhs: &[f64], x: &mut [f64]) {
        self.scaled.copy_from_slice(rhs);
        self.ties.gather(&mut self.scaled);
        self.factors[factor].solve(&mut self.scaled, x);
        self.ties.spread(x);
    }

    /// Solve for a stage of a step, with a correction where the factors need one.
    pub fn solve_stage(&mut self, factor: usize, rhs: &[f64], x: &mut [f64]) {
        if self.loose {
            self.solve_closely(factor, rhs, x);
        } else {
            self.solve(factor, rhs, x);
        }
    }

    /// Solve as [`Self::solve`] and correct the solution once. Returns whether the correction
    /// was small, so that what is left of the error no longer matters.
    pub fn solve_closely(&mut self, factor: usize, rhs: &[f64], x: &mut [f64]) -> bool {
        /// Largest correction of a potential or current over the largest one of its kind.
        const SMALL: f64 = 1e-4;
        let [rest, change] = &mut self.remainder;
        let factor = &mut self.factors[factor];
        rest.copy_from_slice(rhs);
        self.ties.gather(rest);
        factor.solve(rest, x);
        change.copy_from_slice(x);
        self.ties.spread(change);
        rest.copy_from_slice(rhs);
        self.conduction.subtract(change, rest);
        self.ties.gather(rest);
        let rate = (GAMMA * factor.step).recip();
        self.tied.add_multiple(-rate, x, rest);
        factor.solve(rest, change);
        x.iter_mut().zip(&*change).for_each(|(x, d)| *x += *d);
        let largest = |v: &[f64]| v.iter().fold(0_f64, |most, v| most.max(v.abs()));
        // An unknown kind that does not change holds rounding only, beside the other kind.
        const NOTHING: f64 = 1e-12;
        let small = {
            let all = largest(x);
            let (x, change) = (x.split_at(self.nodes), change.split_at(self.nodes));
            let close = |change: &[f64], x: &[f64]| {
                largest(change) <= (SMALL * largest(x)).max(NOTHING * all)
            };
            close(change.0, x.0) && close(change.1, x.1)
        };
        self.ties.spread(x);
        small
    }

    /// Set `out` to a multiple of `x`, with zero for the unknowns that are not stored.
    pub fn take_stored(&self, out: &mut [f64], factor: f64, x: &[f64]) {
        for ((out, x), stored) in out.iter_mut().zip(x).zip(&self.stored) {
            *out = factor * x * stored;
        }
    }

    /// Add a multiple of the stored unknowns of `x` to `sum`.
    pub fn add_stored(&self, sum: &mut [f64], factor: f64, x: &[f64]) {
        for ((sum, x), stored) in sum.iter_mut().zip(x).zip(&self.stored) {
            *sum += factor * x * stored;
        }
    }

    /// Overwrite `out`, which holds the sources, with what `x` and its slope leave of them.
    /// Returns the largest remainder of a node in ampere and of a branch in volt, and
    /// whether every equation passes. `sizes` is scratch space.
    pub fn balance(
        &self,
        x: &[f64],
        slope: Option<&[f64]>,
        out: &mut [f64],
        sizes: &mut [f64],
        limits: MnaOptions,
    ) -> ([f64; 2], bool) {
        for (size, value) in sizes.iter_mut().zip(&*out) {
            *size = value.abs();
        }
        self.conduction.subtract_sized(x, out, sizes);
        if let Some(slope) = slope {
            self.storage.subtract_sized(slope, out, sizes);
        }
        let absolute = [
            limits.current_absolute.into_base(),
            limits.voltage_absolute.into_base(),
        ];
        let relative = limits.relative.into_base();
        let (mut worst, mut passes) = ([0_f64; 2], true);
        for (row, ((rest, size), unit)) in out.iter().zip(sizes).zip(&self.rows).enumerate() {
            let kind = usize::from(row >= self.nodes);
            let rest = rest.abs() * unit;
            worst[kind] = worst[kind].max(rest);
            passes &= rest <= absolute[kind] + relative * *size * unit;
        }
        (worst, passes)
    }
}

/// Voltage or current of a storing part, from the unknowns.
pub(super) fn across([a, b]: [usize; 2], x: &[f64]) -> f64 {
    x.get(a).unwrap_or(&0.) - x.get(b).unwrap_or(&0.)
}

/// See [`Equations::implied`]. True for every circuit that has such a loop or cut, and for
/// some others.
fn implied(circuit: &Circuit) -> bool {
    // Perfectly coupled windings pass on the rates of sources, too.
    if !circuit.controlled.is_empty() || !circuit.couplings.is_empty() {
        return true;
    }
    let mut loops = Groups::new(circuit, |e| matches!(e, Element::Voltage { .. }));
    let capacitors = circuit
        .parts
        .iter()
        .filter(|p| matches!(p.element, Element::Capacitor { .. }));
    if capacitors
        .map(|p| loops.join(p.positive, p.negative))
        .any(|joined| !joined)
    {
        return true;
    }
    let mut cuts = Groups::new(circuit, |e| {
        !matches!(e, Element::Inductor { .. } | Element::Current { .. })
    });
    (1..circuit.names.len()).any(|node| cuts.join(0, node))
}
