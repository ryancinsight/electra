//! Durations of a switching pattern that meet conditions on the state.
//!
//! A resonant transition, a valley switch or a boosted edge asks for the instants at which
//! a node arrives at a level or a current reaches zero. Such a pattern is a chain of
//! [`LinearMode`]s whose durations are unknown. [`Pattern::solve`] finds them by Newton's
//! method, for a given start state or for the periodic state that belongs to the pattern.
//!
//! The end of an interval moves with its duration at the rate `A x + b`, and the periodic
//! state moves with every duration. Both slopes are exact, so no difference quotient enters
//! and the slopes are returned with the solution. They are what a controller needs to
//! correct the times from a measured miss.
use super::{LinearMode, ModeError, Periodicity, StateMap, Time, switched::dot};
use std::fmt;

/// One interval of a pattern. Its duration is a constant plus shares of the unknowns.
#[derive(Clone, Copy, Debug)]
pub struct Stage<'a, const N: usize, const U: usize> {
    mode: &'a LinearMode<N>,
    constant: f64,
    shares: [f64; U],
    cleared: Option<usize>,
}

impl<'a, const N: usize, const U: usize> Stage<'a, N, U> {
    /// An interval of `constant` plus the sum of `shares[k]` times unknown `k`.
    ///
    /// A hold that fills the rest of a period has the period as its constant and a share of
    /// -1 for every other unknown.
    pub fn new(mode: &'a LinearMode<N>, constant: Time, shares: [f64; U]) -> Self {
        Self {
            mode,
            constant: constant.into_base(),
            shares,
            cleared: None,
        }
    }

    /// An interval of known duration.
    pub fn fixed(mode: &'a LinearMode<N>, duration: Time) -> Self {
        Self::new(mode, duration, [0.; U])
    }

    /// An interval whose duration is unknown `index`.
    ///
    /// # Panics
    /// Panics if `index` is not below `U`.
    pub fn free(mode: &'a LinearMode<N>, index: usize) -> Self {
        let mut shares = [0.; U];
        shares[index] = 1.;
        Self::new(mode, Time::from_base(0.), shares)
    }

    /// Set state `index` to zero at the start of the interval. Use it for the current of an
    /// inductor whose path opens there. The energy it held is lost. A condition at that
    /// boundary, and the state returned for it, see the value before it is cleared.
    /// [`Pattern::solve`] refuses an index that is not below `N`.
    pub fn clearing(mut self, index: usize) -> Self {
        self.cleared = Some(index);
        self
    }

    fn duration(&self, unknowns: &[f64; U]) -> f64 {
        self.constant + dot(&self.shares, unknowns)
    }

    /// Largest duration that counts as zero at these unknowns.
    fn rounding(&self, unknowns: &[f64; U]) -> f64 {
        let terms = self.shares.iter().zip(unknowns).map(|(s, u)| (s * u).abs());
        let whole = unknowns.iter().fold(0_f64, |a, u| a.max(u.abs()));
        64. * f64::EPSILON * terms.fold(self.constant.abs().max(whole), f64::max)
    }

    fn is_valid(&self) -> bool {
        self.constant.is_finite()
            && self.shares.iter().all(|s| s.is_finite())
            && self.cleared.is_none_or(|index| index < N)
    }
}

/// A linear output of the state that must be zero at one boundary of the pattern.
#[derive(Clone, Copy, Debug)]
pub struct Condition<const N: usize> {
    /// Number of intervals before the boundary. Zero is the start of the pattern.
    pub after: usize,
    /// Weight of each state.
    pub weight: [f64; N],
    /// Constant part of the output.
    pub offset: f64,
    /// Size of the output that counts as one in the residual. Choose it near the values that
    /// occur, such as the supply voltage: a condition whose slope is a billion times below
    /// that of another one is taken as constant.
    pub scale: f64,
}

impl<const N: usize> Condition<N> {
    fn value(&self, state: &[f64; N]) -> f64 {
        (dot(&self.weight, state) + self.offset) / self.scale
    }
}

/// Where the pattern starts.
#[derive(Clone, Copy, Debug)]
pub enum Start<const N: usize> {
    /// From this state.
    Given([f64; N]),
    /// From the state that the pattern reproduces.
    Periodic {
        /// Relation between the end and the start.
        periodicity: Periodicity,
        /// States that only add up, such as a charge delivered to a source. They start at
        /// zero and need not return.
        sums: [bool; N],
    },
}

/// Limits of the search.
#[derive(Clone, Copy, Debug)]
pub struct TimingOptions {
    /// Largest residual of a condition at the solution.
    pub tolerance: f64,
    /// Largest number of Newton steps.
    pub iterations: usize,
    /// Largest change of an unknown in one step.
    pub reach: Time,
}

/// Why no times were found.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TimingError {
    /// A pattern without intervals, more conditions than unknowns, a boundary beyond the end,
    /// or a number that is not finite.
    Input,
    /// The start values give an interval a negative duration.
    Duration,
    /// An interval or the periodic state could not be computed.
    Mode(ModeError),
    /// The conditions cannot be moved further by times that are allowed. Holds the largest
    /// residual that is left.
    Stalled(f64),
}

impl fmt::Display for TimingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Input => f.write_str("invalid switching pattern or conditions"),
            Self::Duration => f.write_str("start values give a negative duration"),
            Self::Mode(error) => error.fmt(f),
            Self::Stalled(left) => write!(f, "no switching times found, residual {left:e}"),
        }
    }
}
impl std::error::Error for TimingError {}
impl From<ModeError> for TimingError {
    fn from(error: ModeError) -> Self {
        Self::Mode(error)
    }
}

/// Times that meet the conditions, and the pattern at these times.
#[derive(Clone, Debug)]
pub struct Timed<const N: usize, const U: usize> {
    /// The unknowns.
    pub unknowns: [Time; U],
    /// Duration of every interval.
    pub durations: Vec<Time>,
    /// State at every boundary, the start first. The state after the last interval ends it.
    pub states: Vec<[f64; N]>,
    /// Largest residual of a condition.
    pub residual: f64,
    /// Slope of the residual of each condition with each unknown, in 1/s. For a periodic
    /// start the slope is that of the periodic state.
    pub slopes: Vec<[f64; U]>,
}

impl<const N: usize, const U: usize> Timed<N, U> {
    /// Square sensitivity matrix `S` (`U x U`, in `1/s`) mapping timing-unknown perturbations
    /// to condition-residual changes, ready for [`Correction`](super::circuit::qualify::Correction).
    ///
    /// Returns `None` if `U == 0`, the number of conditions differs from `U`, or any slope is
    /// non-finite.
    #[must_use]
    pub fn effect_matrix(&self) -> Option<[[f64; U]; U]> {
        if U == 0 || self.slopes.len() != U {
            return None;
        }
        if !self
            .slopes
            .iter()
            .all(|row| row.iter().all(|v| v.is_finite()))
        {
            return None;
        }
        Some(std::array::from_fn(|i| self.slopes[i]))
    }
}

/// A chain of intervals with unknown durations.
#[derive(Clone, Copy, Debug)]
pub struct Pattern<'a, const N: usize, const U: usize> {
    /// Intervals in the order of time.
    pub stages: &'a [Stage<'a, N, U>],
    /// Start of the first interval.
    pub start: Start<N>,
}

/// Reusable scratch storage for evaluating a pattern at given durations.
struct Trial<const N: usize> {
    states: Vec<[f64; N]>,
    maps: Vec<StateMap<N>>,
    closure: Option<Factor<N>>,
    residuals: Vec<f64>,
}

impl<const N: usize> Trial<N> {
    fn with_capacity(stage_count: usize, condition_count: usize) -> Self {
        Self {
            states: Vec::with_capacity(stage_count + 1),
            maps: Vec::with_capacity(stage_count),
            closure: None,
            residuals: Vec::with_capacity(condition_count),
        }
    }

    fn largest(&self) -> f64 {
        self.residuals.iter().fold(0_f64, |a, v| a.max(v.abs()))
    }

    /// What a step must lower: the sum of the squares.
    fn merit(&self) -> f64 {
        self.residuals.iter().map(|v| v * v).sum()
    }
}

impl<const N: usize, const U: usize> Pattern<'_, N, U> {
    /// Find the unknowns for which every condition is zero, from the start values `guess`.
    ///
    /// With fewer conditions than unknowns each step is the smallest change of the times that
    /// meets the linearized conditions. No interval gets a negative duration: one that would
    /// is held at zero, and the other times move as close to the conditions as they can.
    /// Conditions that repeat each other are allowed.
    pub fn solve(
        &self,
        conditions: &[Condition<N>],
        guess: [Time; U],
        options: TimingOptions,
    ) -> Result<Timed<N, U>, TimingError> {
        let mut u = guess.map(Time::into_base);
        let reach = options.reach.into_base();
        let valid = !self.stages.is_empty()
            && self.stages.iter().all(Stage::is_valid)
            && conditions.len() <= U
            && u.iter().all(|v| v.is_finite())
            && reach.is_finite()
            && reach > 0.
            && options.tolerance.is_finite()
            && options.tolerance > 0.
            && conditions.iter().all(|c| {
                c.after <= self.stages.len()
                    && c.scale.is_finite()
                    && c.scale != 0.
                    && c.offset.is_finite()
                    && c.weight.iter().all(|w| w.is_finite())
            });
        if !valid {
            return Err(TimingError::Input);
        }
        if self.stages.iter().any(|s| s.duration(&u) < -s.rounding(&u)) {
            return Err(TimingError::Duration);
        }
        let mut trial = Trial::with_capacity(self.stages.len(), conditions.len());
        self.trial_into(conditions, &u, &mut trial)?;
        let mut slopes = vec![[0.; U]; conditions.len()];
        let mut candidate = None;
        for left in (0..=options.iterations).rev() {
            self.slopes_into(conditions, &trial, &mut slopes);
            if trial.largest() <= options.tolerance {
                return Ok(self.timed(u, trial, slopes));
            }
            if left == 0 {
                break;
            }
            let change = self.step(&u, &slopes, &trial.residuals);
            let largest = change.iter().fold(0_f64, |a, v| a.max(v.abs()));
            if largest == 0. || !largest.is_finite() {
                break;
            }
            let candidate_buf = candidate
                .get_or_insert_with(|| Trial::with_capacity(self.stages.len(), conditions.len()));
            let whole = (reach / largest).min(1.);
            let mut part = whole;
            let better = loop {
                let next: [f64; U] = std::array::from_fn(|k| u[k] + part * change[k]);
                if let Some(next) = self.allowed(next, &u)
                    && self.trial_into(conditions, &next, candidate_buf).is_ok()
                    && candidate_buf.merit() < trial.merit()
                {
                    break Some(next);
                }
                part *= 0.5;
                if part < 1e-6 * whole {
                    break None;
                }
            };
            let Some(next) = better else { break };
            u = next;
            std::mem::swap(&mut trial, candidate_buf);
        }
        Err(TimingError::Stalled(trial.largest()))
    }

    /// The part of the way from `from` to `to` on which no interval is negative.
    fn allowed(&self, to: [f64; U], from: &[f64; U]) -> Option<[f64; U]> {
        let mut part = 1_f64;
        for stage in self.stages {
            let (a, b) = (stage.duration(from), stage.duration(&to));
            // A zero interval that is held may move by the rounding of the step.
            if b < -stage.rounding(from).max(stage.rounding(&to)) && b < a {
                part = part.min(a.max(0.) / (a - b));
            }
        }
        (part > 0.).then(|| std::array::from_fn(|k| from[k] + part * (to[k] - from[k])))
    }

    fn trial_into(
        &self,
        conditions: &[Condition<N>],
        u: &[f64; U],
        out: &mut Trial<N>,
    ) -> Result<(), TimingError> {
        out.maps.clear();
        for stage in self.stages {
            // Rounding of a sum of shares may leave a zero interval just below zero.
            let map = stage
                .mode
                .over(Time::from_base(stage.duration(u).max(0.)))?;
            out.maps.push(match stage.cleared {
                Some(index) => clear(index).then(&map),
                None => map,
            });
        }
        let (start, closure) = match self.start {
            Start::Given(state) => (state, None),
            Start::Periodic { periodicity, sums } => {
                let whole = out.maps[1..]
                    .iter()
                    .fold(out.maps[0], |chain, map| chain.then(map));
                let factor = Factor::closure(&whole, periodicity, sums)?;
                (factor.solve(factor.masked(whole.gamma)), Some(factor))
            }
        };
        out.states.clear();
        out.states.push(start);
        for map in &out.maps {
            let next = map.apply(&out.states[out.states.len() - 1])?;
            out.states.push(next);
        }
        out.residuals.clear();
        for c in conditions {
            let r = c.value(&out.states[c.after]);
            if !r.is_finite() {
                return Err(TimingError::Mode(ModeError::Range));
            }
            out.residuals.push(r);
        }
        out.closure = closure;
        Ok(())
    }

    fn slopes_into(&self, conditions: &[Condition<N>], trial: &Trial<N>, slopes: &mut [[f64; U]]) {
        for slope in slopes.iter_mut() {
            *slope = [0.; U];
        }
        for k in 0..U {
            let mut start = [0.; N];
            if let Some(factor) = &trial.closure {
                let end = self.carry(k, start, trial, |_, _| {});
                start = factor.solve(factor.masked(end));
            }
            self.carry(k, start, trial, |boundary, tangent| {
                for (slope, c) in slopes.iter_mut().zip(conditions) {
                    if c.after == boundary {
                        slope[k] = dot(&c.weight, tangent) / c.scale;
                    }
                }
            });
        }
    }

    /// Slope of the states with unknown `k`, handed to `visit` at every boundary.
    fn carry(
        &self,
        k: usize,
        start: [f64; N],
        trial: &Trial<N>,
        mut visit: impl FnMut(usize, &[f64; N]),
    ) -> [f64; N] {
        let mut tangent = start;
        visit(0, &tangent);
        for (i, (stage, map)) in self.stages.iter().zip(&trial.maps).enumerate() {
            let moved: [f64; N] =
                std::array::from_fn(|r| tangent[r] + dot(&map.delta[r], &tangent));
            tangent = moved;
            if stage.shares[k] != 0. {
                let rate = stage.mode.rate(&trial.states[i + 1]);
                for (t, r) in tangent.iter_mut().zip(rate) {
                    *t += stage.shares[k] * r;
                }
            }
            visit(i + 1, &tangent);
        }
        tangent
    }

    /// Smallest change that comes closest to the linearized conditions and shortens no zero
    /// interval.
    fn step(&self, u: &[f64; U], slopes: &[[f64; U]], residuals: &[f64]) -> [f64; U] {
        // Part of a change that counts as rounding.
        const SMALL: f64 = 1e-12;
        let length = |v: &[f64; U]| dot(v, v).sqrt();
        let zero_count = self
            .stages
            .iter()
            .filter(|s| s.duration(u) <= s.rounding(u) && s.shares != [0.; U])
            .count();
        if zero_count == 0 {
            return least_change(slopes, residuals, &[]);
        }
        let along = |share: &[f64; U], change: &[f64; U]| {
            let part = dot(share, change);
            if part.abs() <= SMALL * length(change) {
                0.
            } else {
                part
            }
        };
        // Active set: hold the interval that would shorten most, and release one that would
        // grow if it were free. Since `dot(share, change) < 0` requires `share` outside
        // `span(held)`, `held_len` never exceeds `U`.
        let mut held = [[0.; U]; U];
        let mut held_len = 0usize;
        for _ in 0..4 * (zero_count + 1) {
            let active = &held[..held_len];
            let change = least_change(slopes, residuals, active);
            let worst = self
                .stages
                .iter()
                .filter(|s| s.duration(u) <= s.rounding(u) && s.shares != [0.; U])
                .map(|s| s.shares.map(|v| v / length(&s.shares)))
                .filter(|share| !active.contains(share))
                .min_by(|a, b| along(a, &change).total_cmp(&along(b, &change)));
            if let Some(share) = worst
                && along(&share, &change) < 0.
                && held_len < U
            {
                held[held_len] = share;
                held_len += 1;
                continue;
            }
            let growing = (0..held_len).find(|&j| {
                let mut others = [[0.; U]; U];
                let mut k = 0;
                for (i, &h) in active.iter().enumerate() {
                    if i != j {
                        others[k] = h;
                        k += 1;
                    }
                }
                along(&active[j], &least_change(slopes, residuals, &others[..k])) > 0.
            });
            match growing {
                Some(j) => {
                    held.copy_within((j + 1)..held_len, j);
                    held_len -= 1;
                }
                None => return change,
            }
        }
        // Fallback: freeze all zero-duration share directions (at most `U` independent ones).
        let mut all_held = [[0.; U]; U];
        let mut all_len = 0;
        for s in self
            .stages
            .iter()
            .filter(|s| s.duration(u) <= s.rounding(u) && s.shares != [0.; U])
        {
            if all_len < U {
                all_held[all_len] = s.shares.map(|v| v / length(&s.shares));
                all_len += 1;
            }
        }
        least_change(slopes, residuals, &all_held[..all_len])
    }

    fn timed(&self, u: [f64; U], trial: Trial<N>, slopes: Vec<[f64; U]>) -> Timed<N, U> {
        let residual = trial.largest();
        Timed {
            unknowns: u.map(Time::from_base),
            durations: self
                .stages
                .iter()
                .map(|s| Time::from_base(s.duration(&u).max(0.)))
                .collect(),
            residual,
            states: trial.states,
            slopes,
        }
    }
}

fn clear<const N: usize>(index: usize) -> StateMap<N> {
    let mut delta = [[0.; N]; N];
    delta[index][index] = -1.;
    StateMap {
        delta,
        gamma: [0.; N],
        noise: 0.,
    }
}

/// Factors of the matrix that maps a start state to the miss of its period.
struct Factor<const N: usize> {
    lu: [[f64; N]; N],
    row: [f64; N],
    order: [usize; N],
    sums: [bool; N],
}

impl<const N: usize> Factor<N> {
    /// `s x - M x = g`, with `s` = 1 for a full and -1 for half a period. The matrix is
    /// `s I - M`; a state that only adds up has the row of the identity.
    fn closure(
        map: &StateMap<N>,
        periodicity: Periodicity,
        sums: [bool; N],
    ) -> Result<Self, ModeError> {
        // `s I - M` with `M = I + delta`: the terms of the diagonal add up to `whole` before they
        // cancel.
        let (shift, whole) = match periodicity {
            Periodicity::Full => (0., 1.),
            Periodicity::HalfWave => (-2., 2.),
        };
        let mut lu: [[f64; N]; N] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let unit = f64::from(u8::from(i == j));
                if sums[i] {
                    unit
                } else {
                    shift * unit - map.delta[i][j]
                }
            })
        });
        // Rows mix volts and amperes; each is measured by its largest term. Terms that cancel
        // leave a row of rounding, so they are measured before they are added.
        let mut size: [[f64; N]; N] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let unit = f64::from(u8::from(i == j));
                if sums[i] {
                    unit
                } else {
                    whole * unit + map.delta[i][j].abs()
                }
            })
        });
        let row = size.map(|line| line.iter().fold(0_f64, |a, &v| a.max(v)));
        if row.iter().any(|&v| v == 0. || !v.is_finite()) {
            return Err(ModeError::Singular);
        }
        for ((line, terms), scale) in lu.iter_mut().zip(&mut size).zip(row) {
            for v in line.iter_mut().chain(terms) {
                *v /= scale;
            }
        }
        let column: [f64; N] =
            std::array::from_fn(|j| size.iter().fold(0_f64, |a, line| a.max(line[j])));
        let mut order: [usize; N] = std::array::from_fn(|i| i);
        for k in 0..N {
            let best = (k..N).fold(k, |b, i| {
                if lu[i][k].abs() > lu[b][k].abs() {
                    i
                } else {
                    b
                }
            });
            let pivot = lu[best][k].abs();
            if pivot.is_nan() || pivot <= 4. * map.noise.max(f64::EPSILON) * column[k] {
                return Err(ModeError::Singular);
            }
            lu.swap(k, best);
            order.swap(k, best);
            let (upper, lower) = lu.split_at_mut(k + 1);
            for line in lower {
                line[k] /= upper[k][k];
                for j in k + 1..N {
                    line[j] -= line[k] * upper[k][j];
                }
            }
        }
        Ok(Self {
            lu,
            row,
            order,
            sums,
        })
    }

    fn masked(&self, v: [f64; N]) -> [f64; N] {
        std::array::from_fn(|i| if self.sums[i] { 0. } else { v[i] })
    }

    fn solve(&self, rhs: [f64; N]) -> [f64; N] {
        let mut x: [f64; N] = std::array::from_fn(|i| rhs[self.order[i]] / self.row[self.order[i]]);
        for i in 0..N {
            for j in 0..i {
                x[i] -= self.lu[i][j] * x[j];
            }
        }
        for i in (0..N).rev() {
            for j in i + 1..N {
                x[i] -= self.lu[i][j] * x[j];
            }
            x[i] /= self.lu[i][i];
        }
        x
    }
}

/// Part of `v` that is orthogonal to the unit vectors `basis`, and its length. Two passes keep
/// it orthogonal to rounding.
fn rest<const U: usize>(mut v: [f64; U], basis: &[[f64; U]]) -> ([f64; U], f64) {
    for _ in 0..2 {
        for b in basis {
            let along = dot(b, &v);
            for (a, e) in v.iter_mut().zip(b) {
                *a -= along * e;
            }
        }
    }
    (v, dot(&v, &v).sqrt())
}

/// Shortest `x` that makes `rows x + residuals` smallest and is orthogonal to every vector of
/// `held`. Uses fixed stack storage (`residuals.len() <= U`) for zero heap allocation per step.
fn least_change<const U: usize>(
    rows: &[[f64; U]],
    residuals: &[f64],
    held: &[[f64; U]],
) -> [f64; U] {
    // A vector that keeps less than this part of its length depends on the others.
    const DEPENDENT: f64 = 1e-12;
    // A condition with a slope below this part of the steepest one does not answer to the
    // times: its slope is rounding.
    const FLAT: f64 = 1e-9;

    let m = residuals.len();
    let mut basis = [[0.; U]; U];
    let mut basis_len = 0usize;
    for vector in held {
        let (v, left) = rest(*vector, &basis[..basis_len]);
        if left > DEPENDENT * dot(vector, vector).sqrt() && basis_len < U {
            basis[basis_len] = v.map(|a| a / left);
            basis_len += 1;
        }
    }
    // Directions in which the conditions change, the clearest one first.
    let start = basis_len;
    let steepest = rows.iter().fold(0_f64, |a, r| a.max(dot(r, r).sqrt()));
    let mut open = [([0.; U], 0_f64); U];
    let mut open_len = 0usize;
    for r in rows {
        let length = dot(r, r).sqrt();
        if length > FLAT * steepest && open_len < U {
            open[open_len] = (*r, length);
            open_len += 1;
        }
    }
    while open_len > 0 && basis_len < U {
        let (at, v, left) = open[..open_len]
            .iter()
            .enumerate()
            .map(|(i, (row, length))| {
                let (v, left) = rest(row.map(|a| a / length), &basis[..basis_len]);
                (i, v, left)
            })
            .fold(
                (0, [0.; U], 0.),
                |best, next| if next.2 > best.2 { next } else { best },
            );
        if left <= DEPENDENT {
            break;
        }
        basis[basis_len] = v.map(|a| a / left);
        basis_len += 1;
        open_len -= 1;
        open[at] = open[open_len];
    }

    // Least squares in these directions: orthogonal columns `rows b`, solved from the last.
    let mut columns = [[0.; U]; U];
    let mut upper = [[0.; U]; U];
    let mut goal = [0.; U];
    for (dst, &r) in goal[..m].iter_mut().zip(residuals) {
        *dst = -r;
    }
    let mut along = [0.; U];
    let mut cols_len = 0usize;
    let product = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();

    for b in &basis[start..basis_len] {
        let mut column = [0.; U];
        for (dst, r) in column[..m].iter_mut().zip(rows) {
            *dst = dot(r, b);
        }
        let mut factors = [0.; U];
        for _ in 0..2 {
            for (q, f) in columns[..cols_len].iter().zip(&mut factors[..cols_len]) {
                let c = product(&q[..m], &column[..m]);
                *f += c;
                for (a, &e) in column[..m].iter_mut().zip(&q[..m]) {
                    *a -= c * e;
                }
            }
        }
        let length = product(&column[..m], &column[..m]).sqrt();
        for a in &mut column[..m] {
            *a /= length;
        }
        factors[cols_len] = length;
        let c = product(&column[..m], &goal[..m]);
        for (g, &e) in goal[..m].iter_mut().zip(&column[..m]) {
            *g -= c * e;
        }
        along[cols_len] = c;
        columns[cols_len] = column;
        upper[cols_len] = factors;
        cols_len += 1;
    }

    let mut x = [0.; U];
    for k in (0..cols_len).rev() {
        let c = along[k] / upper[k][k];
        for (i, value) in along.iter_mut().enumerate().take(k) {
            *value -= upper[k][i] * c;
        }
        for (a, e) in x.iter_mut().zip(&basis[start + k]) {
            *a += c * e;
        }
    }
    x
}
