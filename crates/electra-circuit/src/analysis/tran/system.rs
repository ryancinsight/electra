//! Equations `C x' + G x = s` of a circuit and the factors of its implicit steps.
//!
//! `G` is the normalized system of the DC analyses. A capacitor or an inductor adds its
//! value to `C` in the rows of that system. An unknown is the potential of a node or the
//! current of a branch with a defined voltage; it is stored if `C` has an entry in its
//! column. Rows and columns leave out the reference.
use super::{TranError, scheme::GAMMA};
use crate::{
    Circuit, Element, MnaOptions,
    analysis::mna::{
        System,
        direct::sparse::{Pattern, Replay, Rows},
    },
    constraints::Groups,
};

/// Largest number of factors that are kept. A run mostly returns to a few step sizes.
const KEPT: usize = 8;
/// Relative difference of steps that is rounding of the time.
const ROUNDING: f64 = 1e-9;

struct Factor {
    step: f64,
    lu: Replay,
    used: u64,
}

pub(super) struct Equations {
    pub conduction: Rows,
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
    /// Whether a capacitor or an inductor can take its rate from a source and not from the
    /// state: a loop of capacitors and voltage sources, or a cut of inductors and current
    /// sources.
    pub implied: bool,
    /// Holds the entries of `G`; those of `C` follow for each step.
    matrix: Pattern,
    stamps: Vec<f64>,
    factors: Vec<Factor>,
    clock: u64,
    /// Remainder of a solution and its correction.
    remainder: [Vec<f64>; 2],
}

/// Visit the entries of `C` by row and column.
pub(super) fn storage(circuit: &Circuit, system: &System, mut emit: impl FnMut(usize, usize, f64)) {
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
}

impl Equations {
    pub fn new(circuit: &Circuit, system: &System) -> Result<Self, TranError> {
        let nodes = system.node_count() - 1;
        let order = nodes + system.sources.len();
        let mut stamps = Vec::new();
        let mut matrix = Pattern::new(order, |add| {
            system.coefficients(|row, column, _| add(row - 1, column - 1));
            storage(circuit, system, |row, column, value| {
                add(row, column);
                stamps.push(value);
            });
        })?;
        let mut stored = vec![0.; order];
        storage(circuit, system, |_, column, _| stored[column] = 1.);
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
        // `C` alone, then `G` alone, in the same pattern.
        system.coefficients(|_, _, _| matrix.add(0.));
        stamps.iter().for_each(|&value| matrix.add(value));
        let storage = matrix.rows()?;
        matrix.clear();
        system.coefficients(|_, _, value| matrix.add(value));
        matrix.hold();
        let conduction = matrix.rows()?;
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
            implied: implied(circuit),
            matrix,
            stamps,
            factors: Vec::new(),
            clock: 0,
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
        if self.factors.len() < KEPT {
            let lu = match self.factors.last() {
                Some(other) => other.lu.clone(),
                None => Replay::new(&self.matrix)?,
            };
            self.factors.push(Factor { step, lu, used: 0 });
        }
        let ages = self.factors.iter().map(|f| f.used).enumerate();
        let at = ages.min_by_key(|age| age.1).map_or(0, |age| age.0);
        let factor = &mut self.factors[at];
        // No step matches until the values are complete.
        factor.step = f64::NAN;
        if !factor.lu.refresh(&self.matrix) {
            factor.lu = Replay::new(&self.matrix)?;
        }
        factor.step = step;
        Ok(at)
    }

    /// Solve `(G + C / (GAMMA * step)) x = rhs` with a prepared factor.
    pub fn solve(&mut self, factor: usize, rhs: &[f64], x: &mut [f64]) {
        self.factors[factor].lu.solve(rhs, x);
    }

    /// Solve as [`Self::solve`] and correct the solution once. At a step that is short beside
    /// the periods of the circuit, the storage can hide small terms from the factors. Returns
    /// whether the correction was small, so that what is left of the error no longer matters.
    pub fn solve_closely(&mut self, factor: usize, rhs: &[f64], x: &mut [f64]) -> bool {
        /// Largest correction of a potential or current over the largest one of its kind.
        const SMALL: f64 = 1e-4;
        self.solve(factor, rhs, x);
        let [rest, change] = &mut self.remainder;
        rest.copy_from_slice(rhs);
        let Factor { step, lu, .. } = &mut self.factors[factor];
        self.conduction.subtract(x, rest);
        self.storage.add_multiple(-(GAMMA * *step).recip(), x, rest);
        lu.solve(rest, change);
        x.iter_mut().zip(&*change).for_each(|(x, d)| *x += *d);
        let largest = |v: &[f64]| v.iter().fold(0_f64, |most, v| most.max(v.abs()));
        let (x, change) = (x.split_at(self.nodes), change.split_at(self.nodes));
        largest(change.0) <= SMALL * largest(x.0) && largest(change.1) <= SMALL * largest(x.1)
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
    if !circuit.controlled.is_empty() {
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
