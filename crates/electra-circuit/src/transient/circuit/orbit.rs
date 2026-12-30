//! Periodic state of a gate pattern by Newton's method through its events.
use super::{
    CircuitError, CircuitState, Conduction, Element, Interval, Run, SwitchedCircuit, phase::value,
    run::End,
};
use crate::transient::{Time, switched::product};
use aequitas::systems::si::quantities::{Energy, Power};

/// A pattern in its periodic state.
pub struct Orbit<'a, const STATES: usize> {
    intervals: Vec<Interval<'a, STATES>>,
    period: Time,
    closure: f64,
}

impl<'a, const STATES: usize> Orbit<'a, STATES> {
    /// Linear intervals of one period in time order.
    pub fn intervals(&self) -> &[Interval<'a, STATES>] {
        &self.intervals
    }
    /// Length of the pattern.
    pub fn period(&self) -> Time {
        self.period
    }
    /// Change of each state over the period, as a fraction of its largest value;
    /// the largest over the states. A state that holds only the rounding of others counts
    /// as a fraction of 1e-4 of the largest value that the stored energy allows it.
    pub fn closure(&self) -> f64 {
        self.closure
    }
    /// Energy that a part takes up in one period.
    pub fn energy(&self, part: impl Into<Element>) -> Result<Energy, CircuitError> {
        let part = part.into();
        self.intervals
            .iter()
            .try_fold(Energy::default(), |sum, i| Ok(sum + i.energy(part)?))
    }
    /// Mean power that a part takes up.
    pub fn power(&self, part: impl Into<Element>) -> Result<Power, CircuitError> {
        Ok(self.energy(part)? / self.period)
    }
}

pub(super) type Matrix<const N: usize> = [[f64; N]; N];
/// Accepted change over one period, relative to the largest value of each state.
pub(super) const CLOSED: f64 = 1e-9;
/// Change at which the search stops. Below the accepted change it also stops
/// when a step no longer helps.
const EXACT: f64 = 1e-14;
/// Rounding of a state over a period, relative to the largest value that its energy allows.
const ROUNDING: f64 = 1e-13;
/// Rest of a sum, relative to its largest term, that counts as rounding.
const REST: f64 = 1e-9;
/// Change of a state that keeps every change which is only rounding, relative to the largest
/// value that the energy of the circuit allows it, and to the largest term of the sum. The first
/// is the least one, for a pattern with few intervals, see [`rounding`].
const STILL: [f64; 2] = [2e-15, 1e-14];
/// Rounding of one term of the product with a state map.
const TERM: f64 = 4. * f64::EPSILON;
/// Longest step in the same units. A longer one divides by rounding that `REST` missed.
pub(super) const LEAP: f64 = 1e10;
/// Largest number of steps between two enclosing states.
const HALVINGS: usize = 200;
/// Share of the way before a periodic state at which it is tested to be the first one.
const PROBE: f64 = 1e-3;
/// Number of free periods after a step that changes which parts conduct.
const PASSING: u32 = 8;
/// Number of periods in a row that a search runs before it leaps.
const WALK: u32 = 32;
/// How many times as many periods as the state that changes most another one may be carried.
const MORE: f64 = 10.;
/// Number of steps in a row that may bring less than a tenth.
const SHORT: u32 = 8;
/// Largest number of free periods between two Newton steps.
const LONGEST: u64 = 1 << 30;

/// Rounding that the maps of a period leave in a state, relative to its largest value: each of the
/// `intervals` adds `states` terms.
fn rounding(states: usize, intervals: usize) -> f64 {
    TERM * states as f64 * intervals as f64
}

/// Apply `I + m` after `I + delta`.
fn then<const N: usize>(delta: &mut Matrix<N>, m: &Matrix<N>) {
    let cross = product(m, delta);
    for ((total, new), both) in delta
        .as_flattened_mut()
        .iter_mut()
        .zip(m.as_flattened())
        .zip(cross.as_flattened())
    {
        *total += new + both;
    }
}

/// One period: its intervals, end state, sensitivity minus the identity and closure.
pub(super) struct Lap<'a, const N: usize> {
    pub(super) intervals: Vec<Interval<'a, N>>,
    pub(super) end: [f64; N],
    pub(super) delta: Matrix<N>,
    closure: f64,
    /// Largest size of each state, and the size that its rounding follows.
    pub(super) sizes: [[f64; N]; 2],
}

/// The latest laps, to go on from where Newton's step does not help.
#[derive(Default)]
struct History<const N: usize>(Vec<([f64; N], [f64; N])>);

/// Number of laps that are kept.
const LAPS: usize = 8;
/// Relative difference of two changes that says something.
const LIKE: f64 = 1e-6;

impl<const N: usize> History<N> {
    fn push(&mut self, start: &[f64; N], lap: &Lap<'_, N>) {
        if self.0.len() == LAPS {
            self.0.remove(0);
        }
        self.0.push((*start, lap.end));
    }

    /// Start whose change over a period would vanish if it were linear in the starts so far
    /// (Anderson's extrapolation): the combination of the kept laps, with a sum of one, whose
    /// change is the smallest.
    fn ahead(&self, lap: &Lap<'_, N>) -> Option<[f64; N]> {
        let ((start, end), before) = self.0.split_last()?;
        let unit = &lap.sizes[1];
        let change = |x: &[f64; N], y: &[f64; N]| -> [f64; N] {
            std::array::from_fn(|i| (y[i] - x[i]) / unit[i])
        };
        let last = change(start, end);
        // Laps that change alike lead nowhere: what differs between them is only rounding.
        let alike = (LIKE * LIKE * dot(&last, &last)).max(lap.rounding().powi(2));
        let mut rest = last;
        // Changes and ends relative to the last lap, made orthogonal one after the other from
        // the latest on.
        let mut basis: Vec<([f64; N], [f64; N])> = Vec::with_capacity(before.len());
        let mut next = *end;
        for (x, y) in before.iter().rev() {
            let own = change(x, y);
            let mut d: [f64; N] = std::array::from_fn(|i| own[i] - last[i]);
            let mut e: [f64; N] = std::array::from_fn(|i| y[i] - end[i]);
            let whole = dot(&d, &d);
            for (u, v) in &basis {
                let share = dot(&d, u);
                d = std::array::from_fn(|i| d[i] - share * u[i]);
                e = std::array::from_fn(|i| e[i] - share * v[i]);
            }
            let left = dot(&d, &d);
            if left <= (LIKE * LIKE * whole).max(alike) {
                continue;
            }
            let size = left.sqrt();
            let (u, v) = (d.map(|d| d / size), e.map(|e| e / size));
            let share = dot(&rest, &u);
            rest = std::array::from_fn(|i| rest[i] - share * u[i]);
            next = std::array::from_fn(|i| next[i] - share * v[i]);
            basis.push((u, v));
        }
        // A circuit whose stored energy grows for ever has no period, however little a period
        // adds to a large state.
        let within = next.iter().zip(unit).all(|(v, most)| v.abs() <= *most);
        (!basis.is_empty() && within).then_some(next)
    }
}

fn dot<const N: usize>(a: &[f64; N], b: &[f64; N]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// Entry of an elimination with the largest term that added up in it and the rounding that it
/// came with.
#[derive(Clone, Copy, Debug)]
pub(super) struct Entry {
    pub(super) value: f64,
    term: f64,
    noise: f64,
}

impl Entry {
    pub(super) fn new(value: f64, noise: f64) -> Self {
        Self {
            value,
            term: value.abs(),
            noise,
        }
    }
    fn subtract(&mut self, factor: f64, other: &Self) {
        self.value -= factor * other.value;
        self.term = self.term.max((factor * other.term).abs());
        self.noise = self.noise.max((factor * other.noise).abs());
    }
    pub(super) fn scale(&mut self, by: f64) {
        self.value *= by;
        self.term *= by;
        self.noise *= by;
    }
    /// Zero if only the rounding of larger terms is left.
    pub(super) fn size(&self) -> f64 {
        if self.value.abs() <= self.noise.max(REST * self.term) {
            0.
        } else {
            self.value.abs()
        }
    }
}

/// Bring rows of `width` entries, `n` of them coefficients, to steps with complete pivoting.
/// Returns the order of the unknowns and the number of pivots.
fn reduce(rows: &mut [Entry], n: usize, width: usize) -> (Vec<usize>, usize) {
    let count = rows.len() / width;
    let mut order: Vec<usize> = (0..n).collect();
    let mut rank = 0;
    while rank < n.min(count) {
        let mut best = (0., rank, rank);
        for i in rank..count {
            for (j, &column) in order.iter().enumerate().skip(rank) {
                let size = rows[i * width + column].size();
                if size > best.0 {
                    best = (size, i, j);
                }
            }
        }
        let (size, i, j) = best;
        if size == 0. {
            break;
        }
        if i != rank {
            (0..width).for_each(|k| rows.swap(i * width + k, rank * width + k));
        }
        order.swap(rank, j);
        let column = order[rank];
        let (upper, lower) = rows.split_at_mut((rank + 1) * width);
        let pivot = &upper[rank * width..];
        for row in lower.chunks_exact_mut(width) {
            let factor = row[column].value / pivot[column].value;
            if factor != 0. {
                for (entry, above) in row.iter_mut().zip(pivot) {
                    entry.subtract(factor, above);
                }
            }
        }
        rank += 1;
    }
    (order, rank)
}

/// Unknowns of the pivots from reduced rows, for the sums `right` of their rows, into `y`.
fn back(
    rows: &[Entry],
    width: usize,
    order: &[usize],
    rank: usize,
    right: impl Fn(&[Entry]) -> f64,
    y: &mut [f64],
) {
    for k in (0..rank).rev() {
        let row = &rows[k * width..(k + 1) * width];
        let known: f64 = order[k + 1..rank]
            .iter()
            .map(|&j| row[j].value * y[j])
            .sum();
        y[order[k]] = (right(row) - known) / row[order[k]].value;
    }
}

/// Solve rows of `n` unknowns and their right side. An unknown without a pivot keeps its value:
/// its change is zero. Returns the solution and the number of pivots; the rows after them hold
/// what is left of their right sides.
pub(super) fn eliminate(rows: &mut [Entry], n: usize) -> (Vec<f64>, usize) {
    let (order, rank) = reduce(rows, n, n + 1);
    let mut y = vec![0.; n];
    back(rows, n + 1, &order, rank, |row| row[n].value, &mut y);
    (y, rank)
}

/// Sums of the `n` states that no period changes, from the rows of its map less the identity.
fn kept(rows: &[Entry], n: usize, width: usize) -> Vec<Vec<f64>> {
    let mut turned: Vec<Entry> = (0..n * n).map(|k| rows[k % n * width + k / n]).collect();
    let (order, rank) = reduce(&mut turned, n, n);
    order[rank..]
        .iter()
        .map(|&free| {
            let mut y = vec![0.; n];
            y[free] = 1.;
            back(&turned, n, &order, rank, |row| -row[free].value, &mut y);
            y
        })
        .collect()
}

/// Whether the rows left over after elimination hold only rounding on their right side.
pub(super) fn consistent(rows: &[Entry], rank: usize, width: usize, rounding: f64) -> bool {
    let least = STILL[0].max(rounding);
    let still = |b: &Entry| b.value.abs() <= least.max(STILL[1] * b.term);
    rows[rank * width..]
        .chunks_exact(width)
        .all(|row| still(&row[width - 1]))
}

impl<'a, const N: usize> Lap<'a, N> {
    /// The lap as a pattern in its periodic state, reached from `start`.
    pub(super) fn into_orbit(self, start: &[f64; N], period: Time) -> Orbit<'a, N> {
        Orbit {
            closure: self.gap(start),
            intervals: self.intervals,
            period,
        }
    }

    /// Newton's step to the state that comes back after a period, (I - J) dx = x(T) - x(0).
    ///
    /// Some directions keep every change, such as the voltage of a capacitor without a path or
    /// the current of coils across a source, and `I - J` is singular but for its rounding. They
    /// stay where they are if nothing moves them. If something does, no state comes back and
    /// there is no step.
    ///
    /// `rounding` is the part of the largest value that counts as rounding, see [`Self::steps`].
    fn step(&self, start: &[f64; N], rounding: f64) -> Option<[f64; N]> {
        let unit = &self.sizes[1];
        let width = N + 1;
        let mut rows = vec![Entry::new(0., 0.); N * width];
        for (i, row) in rows.chunks_exact_mut(width).enumerate() {
            row[..N].copy_from_slice(&self.row(i, -1., rounding));
            row[N] = Entry::new((self.end[i] - start[i]) / unit[i], 0.);
        }
        self.keep(&mut rows, N, width);
        let (step, rank) = eliminate(&mut rows, N);
        if !consistent(&rows, rank, width, rounding) {
            return None;
        }
        let near = step.iter().all(|s| s.abs() <= LEAP);
        near.then(|| std::array::from_fn(|i| step[i] * unit[i]))
    }

    /// Add an equation for each sum of the states that no period changes, such as the charge of a
    /// node between capacitors. The other equations hold for every value of it, and only one of
    /// the periodic states is the one that the circuit reaches.
    pub(super) fn keep(&self, rows: &mut Vec<Entry>, unknowns: usize, width: usize) {
        for sum in kept(rows, N, width) {
            let first = rows.len();
            rows.resize(first + width, Entry::new(0., 0.));
            let row = &mut rows[first..first + unknowns];
            for (entry, weight) in row.iter_mut().zip(sum) {
                *entry = Entry::new(weight, 0.);
            }
        }
    }

    /// Row `i` of `sign * delta` in units of the largest value of each state. The energy bounds
    /// each map by one in these units, so every entry holds the rounding of terms of that size,
    /// also where they cancel.
    pub(super) fn row(&self, i: usize, sign: f64, rounding: f64) -> [Entry; N] {
        let unit = &self.sizes[1];
        std::array::from_fn(|j| Entry::new(sign * self.delta[i][j] * (unit[j] / unit[i]), rounding))
    }

    /// Newton's steps to try one after the other. The first drops every direction whose change
    /// could be the rounding of all intervals: a charge that comes back each period, but also a
    /// state that settles over some 1e10 periods. The second one takes all changes for real.
    fn steps(&self, start: &[f64; N]) -> [Option<[f64; N]>; 2] {
        [self.rounding(), 0.].map(|rounding| self.step(start, rounding))
    }

    pub(super) fn rounding(&self) -> f64 {
        rounding(N, self.intervals.len())
    }
    /// The jump from `start` to `trial` without what the change over the period does not support.
    /// A state goes the way that it goes by itself, for at most `MORE` times as many periods as
    /// the state that changes most. A store that is full stays full, whatever earlier laps did.
    fn along(&self, start: &[f64; N], trial: [f64; N]) -> [f64; N] {
        let change = |i: usize| self.end[i] - start[i];
        let size = |i: usize| change(i).abs() / self.sizes[1][i];
        let most = (0..N).fold(0, |a, i| if size(i) > size(a) { i } else { a });
        let periods = (trial[most] - start[most]) / change(most);
        std::array::from_fn(|i| {
            let reach = MORE * periods.max(0.) * change(i);
            let way = trial[i] - start[i];
            start[i] + way.clamp(reach.min(0.), reach.max(0.))
        })
    }
    /// Largest change over the period in units of the states of `scale`. The closure is a fraction
    /// of the values of the lap itself, so a steady drift looks smaller the further it has led.
    fn drift(&self, start: &[f64; N], scale: &Self) -> f64 {
        (0..N).fold(0., |most, i| {
            most.max((self.end[i] - start[i]).abs() / scale.sizes[1][i])
        })
    }

    /// Largest change over the period. States of rounding count by the size of the others.
    pub(super) fn gap(&self, start: &[f64; N]) -> f64 {
        let size = |i: usize| self.sizes[0][i].max(ROUNDING / CLOSED * self.sizes[1][i]);
        (0..N)
            .map(|i| (self.end[i] - start[i]).abs() / size(i).max(f64::MIN_POSITIVE))
            .fold(0., f64::max)
    }

    /// Whether a step is so short that the orbit is as close as rounding allows. A state that
    /// should be zero holds the rounding of the others, which can change by its full size from
    /// lap to lap.
    pub(super) fn exhausted(&self, step: &[f64; N]) -> bool {
        let [own, reach] = &self.sizes;
        (0..N).all(|i| step[i].abs() <= (CLOSED * own[i]).max(ROUNDING * reach[i]))
    }

    /// Whether a state at `closure <= CLOSED` is genuinely periodic rather than a slow
    /// constant-rate drift hidden by a large displaced start.
    fn settled_at_closed(&self, start: &[f64; N], steps: &[Option<[f64; N]>; 2]) -> bool {
        steps[1].is_some_and(|step| self.exhausted(&step))
            || (self.closure <= CLOSED
                && (steps[0].is_some() || self.drift(start, self) <= 10. * self.rounding()))
    }
}

impl<const STATES: usize> SwitchedCircuit<STATES> {
    /// Periodic state of a gate pattern, searched from `start` and, if the circuit cannot run
    /// on from there, from rest.
    ///
    /// Each step solves for the start state with the sensitivity of the end state,
    /// including the shift of every diode and current-limit event. Close to the
    /// solution the error squares each step, however slowly the circuit itself
    /// settles. A pattern without a periodic state returns [`CircuitError::Periodic`].
    pub fn periodic(
        &self,
        pattern: &[(Conduction, Time)],
        start: CircuitState<STATES>,
    ) -> Result<Orbit<'_, STATES>, CircuitError> {
        self.run(start)?.periodic(pattern, start)
    }
}

impl<'a, const STATES: usize> Run<'a, STATES> {
    /// [`SwitchedCircuit::periodic`] with the conduction patterns that this run has
    /// prepared. Use one run for a series of gate patterns of one circuit. The run is
    /// left at the end of a period.
    pub fn periodic(
        &mut self,
        pattern: &[(Conduction, Time)],
        start: CircuitState<STATES>,
    ) -> Result<Orbit<'a, STATES>, CircuitError> {
        self.periodic_raw(pattern, start.values)
    }

    pub(super) fn periodic_raw(
        &mut self,
        pattern: &[(Conduction, Time)],
        start: [f64; STATES],
    ) -> Result<Orbit<'a, STATES>, CircuitError> {
        let period = pattern
            .iter()
            .fold(Time::default(), |sum, step| sum + step.1);
        if period.into_base().is_nan() || period.into_base() <= 0. {
            return Err(CircuitError::Periodic);
        }
        // The given start can leave a current without a path that the orbit does not have.
        // Every circuit can start from rest.
        let rest = [0.; STATES];
        let mut rested = start == rest;
        // Refuses a start that is no state at all.
        self.restart_raw(start)?;
        let (mut x, mut lap) = match self.lap(pattern, start) {
            Err(_) if !rested => {
                rested = true;
                (rest, self.lap(pattern, rest)?)
            }
            lap => (start, lap?),
        };
        // Of a state that hardly moves only the rounding would tell a direction.
        if STATES == 1 && !lap.settled_at_closed(&x, &lap.steps(&x)) {
            (x, lap) = self.enclosed(pattern, x, lap)?;
        }
        let mut free: u64 = 1;
        let mut stalled_walks: u32 = 0;
        let mut short = 0;
        let mut history = History::default();
        loop {
            let steps = lap.steps(&x);
            let done_before_newton = steps[1].is_some_and(|step| lap.exhausted(&step))
                || steps[0].is_some_and(|step| lap.exhausted(&step))
                || (steps[0].is_none() && lap.drift(&x, &lap) <= 10. * lap.rounding());
            if lap.closure <= EXACT && done_before_newton {
                break;
            }
            history.push(&x, &lap);
            let mut next = None;
            'steps: for (k, step) in steps.iter().enumerate() {
                let Some(step) = step else { continue };
                if k == 1 && steps[0] == steps[1] {
                    break;
                }
                let mut part = 1.;
                for _ in 0..6 {
                    let trial = std::array::from_fn(|i| x[i] + part * step[i]);
                    let want = if short < SHORT { 1. - 0.3 * part } else { 0.9 };
                    // A trial state far from the orbit may have no solution of its own.
                    if let Ok(l) = self.lap(pattern, trial)
                        && l.closure < want * lap.closure
                        && let Some(((ax, al), bisected)) =
                            self.guard_clamp_overshoot(pattern, (&x, &lap), trial, (trial, l), 1)
                        && (bisected || al.closure < want * lap.closure)
                    {
                        let gain = al.closure / lap.closure;
                        // The next step starts on the other side of the event that made
                        // this one short.
                        short = if bisected || gain < 0.9 { 0 } else { short + 1 };
                        next = Some((ax, al));
                        break 'steps;
                    }
                    part *= 0.5;
                }
            }
            // A diode that conducts for less and less of each period, or not at all beyond a
            // limit, has no slope to go by. The laps so far still show where they lead.
            if next.is_none()
                && let Some(trial) = history.ahead(&lap)
                && let trial = lap.along(&x, trial)
            {
                next = self
                    .jumped(pattern, (&x, &lap), trial, 1, 0.5)
                    .map(|(n, _)| n);
            }
            // After the whole step a diode can conduct for some periods, as when the level that it
            // clamps to has moved. Let that pass before the comparison.
            if next.is_none()
                && let Some(step) = steps[0]
                && let trial = std::array::from_fn(|i| x[i] + step[i])
            {
                next = self
                    .jumped(pattern, (&x, &lap), trial, PASSING, 0.5)
                    .map(|(n, _)| n);
            }
            if let Some(next) = next {
                (x, lap) = next;
                stalled_walks = 0;
                continue;
            }
            // A direction that the first step dropped can still drift.
            if lap.settled_at_closed(&x, &steps) {
                break;
            }
            if free > LONGEST {
                return Err(CircuitError::Periodic);
            }
            // Far from the orbit the events change from lap to lap. Let the circuit settle by
            // itself, longer each time. Steps that only seem to help in between do not
            // shorten it again.
            (x, lap) = match self.drifted(pattern, lap.end, free) {
                Ok((next, completed)) => {
                    if completed {
                        stalled_walks = 0;
                        free = if free < u64::from(WALK) {
                            free.saturating_mul(2)
                        } else {
                            free.saturating_mul(8)
                        };
                    } else {
                        stalled_walks += 1;
                        if stalled_walks > 64 {
                            free = free.saturating_mul(2);
                        }
                    }
                    short = 0;
                    next
                }
                Err(_) if !rested => {
                    rested = true;
                    (rest, self.lap(pattern, rest)?)
                }
                Err(error) => return Err(error),
            };
        }
        Ok(lap.into_orbit(&x, period))
    }

    /// Periodic state that a circuit with one state reaches from `x`, or the closest that was
    /// found.
    ///
    /// Two histories of one state can meet and never cross, so the state after a period rises
    /// with that before it. From a state that moves one way, the circuit then settles at the
    /// first one ahead that does not. Newton's step goes there between a state that moves and one
    /// that does not, and half of the way where it does not help, as at the events of a current
    /// that ends within a dead time.
    ///
    /// Beyond the first there can be more periodic states, such as every voltage of a capacitor
    /// behind a diode that no longer conducts. A trial just before the state that was found tells
    /// whether it is the first. A short stretch of others further back can be missed.
    fn enclosed(
        &mut self,
        pattern: &[(Conduction, Time)],
        mut x: [f64; STATES],
        mut lap: Lap<'a, STATES>,
    ) -> Result<([f64; STATES], Lap<'a, STATES>), CircuitError> {
        let up = lap.end[0] > x[0];
        // The last state that moves, and the first known one that does not.
        let mut near = x[0];
        let mut far: Option<f64> = None;
        let mut reach = 1.;
        let mut last = f64::INFINITY;
        // The closest state that is known to be periodic.
        let mut found = None;
        // Number of periodic states in a row, and whether the last trial was a probe.
        let mut still = 0;
        let mut probe = false;
        for _ in 0..HALVINGS {
            let probed = std::mem::take(&mut probe);
            let next = match (far, &found) {
                // Just before the first periodic state the circuit moves, and straight to it. If
                // it does not, there are others on the way, and half of it can be free of them.
                (Some(far), Some((state, _))) if x == *state => {
                    probe = still == 1;
                    far - if probe { PROBE } else { 0.5 } * (far - near)
                }
                (Some(far), _) => {
                    let newton = lap.step(&x, 0.).map(|step| x[0] + step[0]);
                    let meets = |next: f64| (next - far).abs() <= PROBE * (far - near).abs();
                    if found.is_some() && x[0] == near && newton.is_some_and(meets) {
                        if probed {
                            break;
                        }
                        // From further away it can point beyond an event on the way.
                        probe = true;
                        far - PROBE * (far - near)
                    } else {
                        // Each step has to be shorter than half of the one before.
                        let helps = |next: &f64| {
                            (near.min(far)..near.max(far)).contains(next)
                                && (next - x[0]).abs() < 0.5 * last
                        };
                        newton.filter(helps).unwrap_or(0.5 * (near + far))
                    }
                }
                // Go beyond the solution, further each time. Constant-current stores have zero
                // sensitivity, so fall back to exponential leaps along their one-period change.
                (None, _) => {
                    let drift = lap.end[0] - x[0];
                    if let Some(step) = lap.step(&x, 0.)
                        && step[0] * drift > 0.
                    {
                        let next = x[0] + reach * step[0];
                        reach *= 2.;
                        next
                    } else {
                        if drift == 0. || reach > LEAP {
                            break;
                        }
                        let next = x[0] + reach * drift;
                        reach *= 4.;
                        next
                    }
                }
            };
            if next == near || Some(next) == far {
                break;
            }
            let trial = [next; STATES];
            let new = match self.lap(pattern, trial) {
                Ok(new) => new,
                // Too far for the circuit to run.
                Err(_) if far.is_none() => break,
                Err(error) => return Err(error),
            };
            last = (next - x[0]).abs();
            x = trial;
            let closed = new.closure <= EXACT && new.settled_at_closed(&trial, &new.steps(&trial));
            if !closed && (new.end[0] > next) == up {
                near = next;
            } else {
                far = Some(next);
            }
            if closed {
                still += 1;
                found = Some((x, new));
            } else {
                still = 0;
                lap = new;
            }
        }
        Ok(found.unwrap_or((x, lap)))
    }

    /// Detect when a jump carried one or more moving states into a diode-clamped dead zone
    /// above their free-running level, and bisect back to the clamp boundary so the store lands
    /// at its exact free-running level rather than overshooting.
    ///
    /// Returns `(accepted, bisected)` where `bisected` is true if the jump was clamped back.
    fn guard_clamp_overshoot(
        &mut self,
        pattern: &[(Conduction, Time)],
        (x, lap): (&[f64; STATES], &Lap<'a, STATES>),
        trial: [f64; STATES],
        next: ([f64; STATES], Lap<'a, STATES>),
        periods: u32,
    ) -> Option<(([f64; STATES], Lap<'a, STATES>), bool)> {
        let round = lap.rounding();
        let next_round = next.1.rounding();
        let scale = &lap.sizes[1];
        let change = |start: &[f64; STATES], end: &[f64; STATES], i: usize| {
            (end[i] - start[i]).abs() / scale[i]
        };
        let is_dead_zone = |l: &Lap<'a, STATES>, i: usize, tol: f64| {
            (0..STATES).all(|j| (l.delta[i][j] * (l.sizes[1][j] / l.sizes[1][i])).abs() <= tol)
        };
        let mut resting = [false; STATES];
        let mut max_jump_rel = 0.0_f64;
        let mut any_resting = false;
        for i in 0..STATES {
            let before = change(x, &lap.end, i);
            let after = change(&next.0, &next.1.end, i);
            let jump_rel = (trial[i] - x[i]).abs() / scale[i];
            // A diode-clamped dead zone has zero sensitivity (`delta[i] == 0`), unlike an
            // attracting smooth fixed point whose row has a nonzero restoring slope.
            let dead_zone = is_dead_zone(&next.1, i, 10. * next_round);
            if dead_zone
                && before > 4. * round
                && jump_rel > 0.
                && after <= (10. * round).max(1e-4 * before)
            {
                resting[i] = true;
                max_jump_rel = max_jump_rel.max(jump_rel);
                any_resting = true;
            }
        }
        if !any_resting {
            return Some((next, false));
        }
        // Probe just behind `trial` (at ~1e-8 of the state scale, never 1e-3 of a 300 V jump)
        // using a single period so a point right at the clamp boundary does not settle into the
        // dead zone on period 1 and look overshot on period 2.
        let eps = (1e-8 / max_jump_rel).clamp(1e-11, PROBE);
        let near_x = std::array::from_fn(|i| x[i] + (1. - eps) * (trial[i] - x[i]));
        let near_lap = self.lap(pattern, near_x).ok()?;
        let near_round = near_lap.rounding();
        let mut overshot = [false; STATES];
        let mut any_overshot = false;
        for i in 0..STATES {
            if resting[i] {
                let orig = lap.end[i] - x[i];
                let near_d = near_lap.end[i] - near_x[i];
                let near_dead = is_dead_zone(&near_lap, i, 2. * near_round);
                if near_d * orig < 0. || (near_dead && near_d.abs() / scale[i] <= 4. * round) {
                    overshot[i] = true;
                    any_overshot = true;
                }
            }
        }
        if !any_overshot {
            return Some((next, false));
        }
        // Bisect along `x + t * (trial - x)` to find the exact boundary where the first
        // overshot store enters its dead zone, scaling the tolerance to the jump distance.
        let tol_t = (1e-10 / max_jump_rel).clamp(1e-13, 1e-7);
        let mut lo = 0.0_f64;
        let mut hi = 1.0 - eps;
        for _ in 0..52 {
            if hi - lo <= tol_t {
                break;
            }
            let mid_t = 0.5 * (lo + hi);
            if mid_t == lo || mid_t == hi {
                break;
            }
            let mid = std::array::from_fn(|i| x[i] + mid_t * (trial[i] - x[i]));
            let Ok(mid_lap) = self.lap(pattern, mid) else {
                hi = mid_t;
                continue;
            };
            let mid_round = mid_lap.rounding();
            let stopped = (0..STATES).any(|i| {
                if !overshot[i] {
                    return false;
                }
                let orig = lap.end[i] - x[i];
                let d = mid_lap.end[i] - mid[i];
                let mid_dead = is_dead_zone(&mid_lap, i, 2. * mid_round);
                d * orig < 0. || (mid_dead && d.abs() / scale[i] <= 4. * round)
            });
            if stopped {
                hi = mid_t;
            } else {
                lo = mid_t;
            }
        }
        if lo == 0.0 {
            return None;
        }
        let landed = std::array::from_fn(|i| x[i] + lo * (trial[i] - x[i]));
        let cand = self.settled(pattern, landed, periods.max(2)).ok()?;
        let whole = lap.drift(x, lap);
        if cand.1.drift(&cand.0, lap) > (1. + 1e-6) * whole {
            return None;
        }
        Some((cand, true))
    }

    /// Where a jump from `x` leads after `periods` free ones, if it brings the circuit closer to a
    /// period by the factor `gain`.
    ///
    /// A store that a diode charges stops at a level, and nothing moves it above. A jump beyond
    /// the level finds a periodic state that the circuit does not reach. The change of a state
    /// that ends there does not fall towards it, so it is looked at just before and bisected back
    /// to the clamp level.
    fn jumped(
        &mut self,
        pattern: &[(Conduction, Time)],
        (x, lap): (&[f64; STATES], &Lap<'a, STATES>),
        trial: [f64; STATES],
        periods: u32,
        gain: f64,
    ) -> Option<(([f64; STATES], Lap<'a, STATES>), bool)> {
        let next = self.settled(pattern, trial, periods).ok()?;
        let whole = lap.drift(x, lap);
        let drift_limit = if gain >= 1. {
            (gain + 1e-9) * whole
        } else {
            gain * whole
        };
        // For `gain == 1.` (`drifted` leaps), a store charging from `-300 V` through `0 V`
        // toward `+11.6 V` shrinks `|V|`, which raises relative `closure = |dV| / |V|` even
        // though the actual change `drift` stays constant or falls; gate on `drift` alone there.
        if next.1.drift(&next.0, lap) > drift_limit
            || (gain < 1. && next.1.closure > gain * lap.closure)
        {
            return None;
        }
        let (cand, bisected) =
            self.guard_clamp_overshoot(pattern, (x, lap), trial, next, periods)?;
        if !bisected
            && (cand.1.drift(&cand.0, lap) > drift_limit
                || (gain < 1. && cand.1.closure > gain * lap.closure))
        {
            return None;
        }
        Some((cand, bisected))
    }

    /// About where `periods` free periods lead. A charge that only leakage moves changes by the
    /// same small amount for thousands of periods. Once the rest has settled, a leap along this
    /// change takes the place of most of them, if the circuit is no further from a period after it.
    fn drifted(
        &mut self,
        pattern: &[(Conduction, Time)],
        start: [f64; STATES],
        periods: u64,
    ) -> Result<(([f64; STATES], Lap<'a, STATES>), bool), CircuitError> {
        let first = periods.min(u64::from(WALK)) as u32;
        let (mut x, mut lap) = self.settled(pattern, start, first)?;
        let mut left = periods - u64::from(first);
        let mut leap = left;
        let mut completed = true;
        for _ in 0..32 {
            if left == 0 {
                break;
            }
            leap = leap.min(left);
            if leap > u64::from(PASSING) {
                let round = lap.rounding();
                let drifting: [bool; STATES] = std::array::from_fn(|i| {
                    let row_zero = (0..STATES).all(|j| {
                        (lap.delta[i][j] * (lap.sizes[1][j] / lap.sizes[1][i])).abs() <= 10. * round
                    });
                    let moves = (lap.end[i] - x[i]).abs() / lap.sizes[1][i] > 10. * round;
                    row_zero && moves
                });
                let any_drifting = drifting.iter().any(|&d| d);
                let trial = std::array::from_fn(|i| {
                    if !any_drifting || drifting[i] {
                        x[i] + (leap as f64) * (lap.end[i] - x[i])
                    } else {
                        lap.end[i]
                    }
                });
                if let Some((next, bisected)) = self.jumped(pattern, (&x, &lap), trial, PASSING, 1.)
                {
                    (x, lap) = next;
                    if bisected {
                        break;
                    }
                    left -= leap;
                } else {
                    leap /= 4;
                }
            } else {
                let walk = left.min(u64::from(WALK)) as u32;
                (x, lap) = self.settled(pattern, lap.end, walk)?;
                left -= u64::from(walk);
                if left > u64::from(WALK) {
                    completed = false;
                    break;
                }
                leap = left;
            }
        }
        Ok(((x, lap), completed))
    }

    /// Run `laps` periods from `start`. Returns the last one with its start.
    fn settled(
        &mut self,
        pattern: &[(Conduction, Time)],
        start: [f64; STATES],
        laps: u32,
    ) -> Result<([f64; STATES], Lap<'a, STATES>), CircuitError> {
        self.restart_raw(start)?;
        for _ in 1..laps {
            for (gates, time) in pattern {
                self.advance(gates, *time, |_| {})?;
            }
        }
        let end = self.state().values;
        Ok((end, self.lap(pattern, end)?))
    }

    /// Run the pattern once from `start`.
    fn lap(
        &mut self,
        pattern: &[(Conduction, Time)],
        start: [f64; STATES],
    ) -> Result<Lap<'a, STATES>, CircuitError> {
        self.lap_with(pattern, start, |_, _, _| {})
    }

    /// Run the pattern once from `start`. `each` receives every map that changes a small
    /// deviation of the state, minus the identity, and [`Self::lap`] adds them up. After each
    /// step of the pattern it receives no map, the last interval and the sensitivity to the
    /// start so far.
    pub(super) fn lap_with(
        &mut self,
        pattern: &[(Conduction, Time)],
        start: [f64; STATES],
        mut each: impl FnMut(Option<&Matrix<STATES>>, Option<&Interval<'a, STATES>>, &Matrix<STATES>),
    ) -> Result<Lap<'a, STATES>, CircuitError> {
        self.restart_raw(start)?;
        let mut intervals: Vec<Interval<'a, STATES>> = Vec::new();
        let mut delta: Matrix<STATES> = [[0.; STATES]; STATES];
        let mut largest = start.map(f64::abs);
        let mut widen = |state: &[f64; STATES]| {
            for (size, x) in largest.iter_mut().zip(state) {
                *size = size.max(x.abs());
            }
        };
        // Weights of the event that ended the last interval.
        let mut event: Option<[f64; STATES]> = None;
        for (gates, time) in pattern {
            self.follow::<true>(gates, *time, None, |interval, end, map| {
                if let Some(previous) = intervals.last() {
                    let state = &interval.start.values;
                    widen(state);
                    // An event that comes later by dt keeps the old rate for dt longer.
                    if let Some(weight) = event {
                        let before = previous.phase.mode().rate(state);
                        let after = interval.phase.mode().rate(state);
                        let speed = value(&weight, 0., &before);
                        let terms: f64 =
                            weight.iter().zip(&before).map(|(w, r)| (w * r).abs()).sum();
                        // The output only grazes the level: the shift has no first order.
                        if speed.abs() > 1e-9 * terms {
                            let shift = std::array::from_fn(|i| {
                                std::array::from_fn(|j| (after[i] - before[i]) * weight[j] / speed)
                            });
                            then(&mut delta, &shift);
                            each(Some(&shift), None, &delta);
                        }
                    }
                }
                if let Some(map) = map {
                    then(&mut delta, &map.delta);
                    each(Some(&map.delta), None, &delta);
                }
                event = match end {
                    End::Time => None,
                    End::Event(weight) => Some(weight),
                };
                intervals.push(interval);
            })?;
            each(None, intervals.last(), &delta);
        }
        let end = self.state().values;
        widen(&end);
        let closure = (0..STATES)
            .map(|i| (end[i] - start[i]).abs() / largest[i].max(f64::MIN_POSITIVE))
            .fold(0., f64::max);
        Ok(Lap {
            intervals,
            end,
            delta,
            closure,
            // Far below every real value, and still far from the least number.
            sizes: [largest, self.within_reach().map(|reach| reach.max(1e-280))],
        })
    }
}
