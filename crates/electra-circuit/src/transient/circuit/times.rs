//! Durations of a gate pattern that bring a circuit to wanted levels in its periodic state.
//!
//! [`crate::transient::Pattern`] solves for the durations of linear modes that are written
//! down by hand. Here the modes follow from the circuit, and its diodes, current limits and
//! curved parts change them on the way.
use super::{
    CircuitError, CircuitState, Conduction, Level, Orbit, Run, SwitchedCircuit,
    orbit::{CLOSED, Entry, LEAP, Lap, Matrix, consistent, eliminate},
};
use crate::transient::Time;

/// A level that the circuit has to reach at the end of one step of a pattern.
#[derive(Clone, Copy, Debug)]
pub struct Aim {
    /// Number of steps before the instant, at least one.
    pub after: usize,
    /// Voltage or current at that instant, just before the gates change.
    pub level: Level,
}

/// What [`Run::timed`] looks for.
#[derive(Clone, Copy, Debug)]
pub struct Search<'s, const U: usize> {
    /// Gates of each step with its constant duration.
    pub pattern: &'s [(Conduction, Time)],
    /// Share of each unknown in the duration of each step. A hold that fills the rest of a
    /// period has a share of -1 for each unknown that comes before it.
    pub shares: &'s [[f64; U]],
    /// One level for each unknown.
    pub aims: &'s [Aim; U],
    /// Start values of the unknowns.
    pub guess: [Time; U],
    /// Largest change of an unknown in one step of the search.
    pub reach: Time,
}

/// A pattern whose durations meet their aims in the periodic state.
pub struct TimedOrbit<'a, const STATES: usize, const U: usize> {
    /// The unknowns.
    pub unknowns: [Time; U],
    /// Duration of each step.
    pub durations: Vec<Time>,
    /// The periodic state with these durations.
    pub orbit: Orbit<'a, STATES>,
    /// Largest miss of an aim, relative to the largest value that its parts reach.
    pub residual: f64,
}

/// Newton steps, and restarts from the periodic state of the times found so far.
const STEPS: usize = 60;
const RESTARTS: usize = 3;
/// Number of parts of a step that are tried, each half of the one before.
const HALVINGS: usize = 11;
/// Miss with which a search that rounding has stopped counts as solved.
const NEAR: f64 = 100. * CLOSED;

/// The circuit at the end of one step: state, sensitivity to the start minus the identity and
/// slope with each unknown.
struct Stop<const N: usize, const U: usize> {
    state: [f64; N],
    delta: Matrix<N>,
    columns: [[f64; N]; U],
}

struct Trial<'a, const N: usize, const U: usize> {
    lap: Lap<'a, N>,
    stops: Vec<Stop<N, U>>,
    /// Weights and scaled value of each aim, with its scale.
    aims: [([f64; N], f64, f64); U],
    merit: f64,
}

impl<const N: usize, const U: usize> Trial<'_, N, U> {
    /// Largest of the misses of the aims and of the period from `start`.
    fn missed_by(&self, start: &[f64; N]) -> f64 {
        self.missed().max(self.lap.gap(start))
    }

    fn missed(&self) -> f64 {
        self.aims.iter().fold(0., |a, aim| a.max(aim.1.abs()))
    }

    /// Change of the start state and of the unknowns that closes the period and meets the
    /// aims to first order. Unknowns count in units of `period`.
    fn step(
        &self,
        x: &[f64; N],
        aims: &[Aim; U],
        period: f64,
        rounding: f64,
    ) -> Option<([f64; N], [f64; U])> {
        let unit = &self.lap.sizes[1];
        let last = &self.stops[self.stops.len() - 1];
        let width = N + U + 1;
        let mut rows = vec![Entry::new(0., 0.); (N + U) * width];
        for (i, row) in rows.chunks_exact_mut(width).enumerate() {
            if i < N {
                row[..N].copy_from_slice(&self.lap.row(i, 1., rounding));
                for j in 0..U {
                    row[N + j] = Entry::new(last.columns[j][i] * period / unit[i], rounding);
                }
                row[N + U] = Entry::new((x[i] - self.lap.end[i]) / unit[i], 0.);
            } else {
                let (weight, value, scale) = &self.aims[i - N];
                let stop = &self.stops[aims[i - N].after - 1];
                for j in 0..N {
                    let moved: f64 = (0..N).map(|k| weight[k] * stop.delta[k][j]).sum();
                    row[j] = Entry::new((weight[j] + moved) * unit[j] / scale, rounding);
                }
                for j in 0..U {
                    let moved: f64 = (0..N).map(|k| weight[k] * stop.columns[j][k]).sum();
                    row[N + j] = Entry::new(moved * period / scale, rounding);
                }
                row[N + U] = Entry::new(-value, 0.);
            }
        }
        self.lap.keep(&mut rows, N, width);
        // Each row gets the size of its own equation. A row of the period that holds only the
        // rounding of the states, as of a capacitor without a path, says nothing.
        for row in rows.chunks_exact_mut(width) {
            let size = row[..N + U].iter().fold(0_f64, |a, v| a.max(v.size()));
            if size > 0. {
                row.iter_mut().for_each(|v| v.scale(size.recip()));
            }
        }
        let (y, rank) = eliminate(&mut rows, N + U);
        if !consistent(&rows, rank, width, rounding) {
            return None;
        }
        if !y.iter().all(|s| s.is_finite() && s.abs() <= LEAP) {
            return None;
        }
        Some((
            std::array::from_fn(|i| y[i] * unit[i]),
            std::array::from_fn(|j| y[N + j] * period),
        ))
    }

    /// Whether the full-rank Newton step is small enough that the remaining miss is rounding.
    fn exhausted(&self, x: &[f64; N], aims: &[Aim; U], period: f64) -> bool {
        let Some((dx, du)) = self.step(x, aims, period, 0.) else {
            return false;
        };
        self.lap.exhausted(&dx) && du.iter().all(|d| d.abs() <= CLOSED * period)
    }
}

impl<const U: usize> Search<'_, U> {
    /// Duration of a step. One that is negative by no more than the rounding of its terms is
    /// zero; one that ends before it begins is nothing.
    fn duration(&self, step: usize, unknowns: &[f64; U]) -> Option<f64> {
        let constant = self.pattern[step].1.into_base();
        let (mut sum, mut size) = (constant, constant.abs());
        for (share, unknown) in self.shares[step].iter().zip(unknowns) {
            sum += share * unknown;
            size = size.max((share * unknown).abs());
        }
        (sum >= -64. * f64::EPSILON * size).then(|| sum.max(0.))
    }

    fn period(&self, unknowns: &[f64; U]) -> Option<f64> {
        (0..self.pattern.len()).try_fold(0., |sum, k| Some(sum + self.duration(k, unknowns)?))
    }

    fn is_valid(&self) -> bool {
        self.pattern.len() == self.shares.len()
            && self.shares.as_flattened().iter().all(|s| s.is_finite())
            && self
                .pattern
                .iter()
                .all(|step| step.1.into_base().is_finite())
            && self.guess.iter().all(|u| u.into_base().is_finite())
            && self.reach.into_base() > 0.
            && self
                .aims
                .iter()
                .all(|aim| (1..=self.pattern.len()).contains(&aim.after))
            && self
                .period(&self.guess.map(Time::into_base))
                .is_some_and(|period| period > 0.)
    }

    /// Give the steps the durations of these unknowns. False if a step would end before it
    /// begins or no time is left.
    fn set(&self, unknowns: &[f64; U], steps: &mut [(Conduction, Time)]) -> bool {
        let mut period = 0.;
        for (k, step) in steps.iter_mut().enumerate() {
            let Some(time) = self.duration(k, unknowns) else {
                return false;
            };
            step.1 = Time::from_base(time);
            period += time;
        }
        period > 0.
    }
}

impl<const STATES: usize> SwitchedCircuit<STATES> {
    /// [`Run::timed`] with a run of its own.
    pub fn timed<const U: usize>(
        &self,
        search: &Search<'_, U>,
        start: CircuitState<STATES>,
    ) -> Result<TimedOrbit<'_, STATES, U>, CircuitError> {
        self.run(start)?.timed(search, start)
    }
}

impl<'a, const STATES: usize> Run<'a, STATES> {
    /// Durations of a gate pattern for which every aim is met in the periodic state that
    /// belongs to them, searched from `start` and the guessed times.
    ///
    /// Newton's method solves for the start state and the durations together, so one pass
    /// through the period is enough for each step. The slopes are exact: they contain the
    /// shift of every diode, current limit and curved part that does not only graze its limit,
    /// and the change of the state with the end of each step. A resonant circuit can meet the same aims with several sets of
    /// times. The result follows from the guess, so check it, and take the guess from the
    /// lossless ring or from a neighboring solution.
    ///
    /// Returns [`CircuitError::Aims`] for a search whose parts do not fit each other and
    /// [`CircuitError::Times`] if no times were found.
    pub fn timed<const U: usize>(
        &mut self,
        search: &Search<'_, U>,
        start: CircuitState<STATES>,
    ) -> Result<TimedOrbit<'a, STATES, U>, CircuitError> {
        if !search.is_valid() {
            return Err(CircuitError::Aims);
        }
        let mut u = search.guess.map(Time::into_base);
        let mut x = start.values;
        let mut steps = search.pattern.to_vec();
        let mut best = self.trial(search, &mut steps, &x, &u).ok();
        let mut restarts = 0;
        for _ in 0..STEPS {
            if let Some(trial) = &best {
                if trial.missed_by(&x) <= CLOSED {
                    break;
                }
                if let Some((y, v, new)) = self.improved(search, &mut steps, trial, &x, &u) {
                    (x, u, best) = (y, v, Some(new));
                    continue;
                }
                // Rounding can stop the search just above its goal.
                if trial.missed_by(&x) <= NEAR
                    && search
                        .period(&u)
                        .is_some_and(|period| trial.exhausted(&x, search.aims, period))
                {
                    break;
                }
            }
            // The guess does not run from this state, or the events change from pass to pass:
            // go on from the periodic state of these times.
            if restarts == RESTARTS || !search.set(&u, &mut steps) {
                break;
            }
            restarts += 1;
            let orbit = self
                .periodic_raw(&steps, x)
                .map_err(|_| CircuitError::Times)?;
            x = orbit.intervals().first().map_or(x, |i| i.start.values);
            best = self.trial(search, &mut steps, &x, &u).ok();
        }
        let trial = best.ok_or(CircuitError::Times)?;
        let accepted = trial.missed_by(&x) <= CLOSED
            || (trial.missed_by(&x) <= NEAR
                && search
                    .period(&u)
                    .is_some_and(|period| trial.exhausted(&x, search.aims, period)));
        if !accepted || !search.set(&u, &mut steps) {
            return Err(CircuitError::Times);
        }
        let period = steps.iter().fold(Time::default(), |sum, step| sum + step.1);
        Ok(TimedOrbit {
            unknowns: u.map(Time::from_base),
            durations: steps.into_iter().map(|step| step.1).collect(),
            residual: trial.missed(),
            orbit: trial.lap.into_orbit(&x, period),
        })
    }

    /// The first part of Newton's step that comes closer to the goal.
    fn improved<const U: usize>(
        &mut self,
        search: &Search<'_, U>,
        steps: &mut [(Conduction, Time)],
        trial: &Trial<'a, STATES, U>,
        x: &[f64; STATES],
        u: &[f64; U],
    ) -> Option<([f64; STATES], [f64; U], Trial<'a, STATES, U>)> {
        // First without the directions whose change can be rounding, see `Lap::steps`.
        let period = search.period(u)?;
        let [first, all] =
            [trial.lap.rounding(), 0.].map(|rounding| trial.step(x, search.aims, period, rounding));
        first
            .and_then(|step| self.along(search, steps, trial, x, u, step))
            .or_else(|| {
                all.filter(|step| Some(*step) != first)
                    .and_then(|step| self.along(search, steps, trial, x, u, step))
            })
    }

    fn along<const U: usize>(
        &mut self,
        search: &Search<'_, U>,
        steps: &mut [(Conduction, Time)],
        trial: &Trial<'a, STATES, U>,
        x: &[f64; STATES],
        u: &[f64; U],
        (dx, du): ([f64; STATES], [f64; U]),
    ) -> Option<([f64; STATES], [f64; U], Trial<'a, STATES, U>)> {
        let largest = du.iter().fold(0_f64, |a, v| a.max(v.abs()));
        let mut part = (search.reach.into_base() / largest).min(1.);
        for _ in 0..HALVINGS {
            let y: [f64; STATES] = std::array::from_fn(|i| x[i] + part * dx[i]);
            let v: [f64; U] = std::array::from_fn(|j| u[j] + part * du[j]);
            if let Ok(new) = self.trial(search, steps, &y, &v)
                && new.merit < (1. - 0.1 * part) * trial.merit
            {
                return Some((y, v, new));
            }
            part *= 0.5;
        }
        None
    }

    /// One period from `start` with these unknowns, and what it misses.
    fn trial<const U: usize>(
        &mut self,
        search: &Search<'_, U>,
        steps: &mut [(Conduction, Time)],
        start: &[f64; STATES],
        unknowns: &[f64; U],
    ) -> Result<Trial<'a, STATES, U>, CircuitError> {
        if !search.set(unknowns, steps) {
            return Err(CircuitError::Times);
        }
        let mut stops: Vec<Stop<STATES, U>> = Vec::with_capacity(steps.len());
        let mut columns = [[0.; STATES]; U];
        let mut outputs = [None; U];
        let mut failed = None;
        let lap = self.lap_with(steps, *start, |map, interval, delta| {
            if let Some(map) = map {
                for column in &mut columns {
                    let old = *column;
                    for (value, row) in column.iter_mut().zip(map) {
                        *value += row.iter().zip(&old).map(|(m, c)| m * c).sum::<f64>();
                    }
                }
                return;
            }
            let Some(interval) = interval else { return };
            let state = match interval.state(interval.duration) {
                Ok(state) => state.values,
                Err(error) => {
                    failed = Some(error);
                    return;
                }
            };
            // A step that ends later keeps the old rate for longer.
            let rate = interval.phase.mode().rate(&state);
            for (column, share) in columns.iter_mut().zip(&search.shares[stops.len()]) {
                for (value, rate) in column.iter_mut().zip(&rate) {
                    *value += share * rate;
                }
            }
            for (output, aim) in outputs.iter_mut().zip(search.aims) {
                if aim.after == stops.len() + 1 {
                    match interval.phase.distance(aim.level) {
                        Ok(distance) => *output = Some(distance.parts()),
                        Err(error) => failed = Some(error),
                    }
                }
            }
            stops.push(Stop {
                state,
                delta: *delta,
                columns,
            });
        })?;
        if let Some(error) = failed {
            return Err(error);
        }
        let mut aims = [([0.; STATES], 0., 1.); U];
        for (k, (aim, output)) in aims.iter_mut().zip(&outputs).enumerate() {
            let (weight, offset) = output.ok_or(CircuitError::Times)?;
            let state = &stops[search.aims[k].after - 1].state;
            let sum = |v: &[f64; STATES]| weight.iter().zip(v).map(|(w, x)| w * x).sum::<f64>();
            let size = weight.iter().zip(&lap.sizes[0]).map(|(w, x)| (w * x).abs());
            let scale = size.fold(offset.abs(), f64::max).max(f64::MIN_POSITIVE);
            *aim = (weight, (sum(state) + offset) / scale, scale);
        }
        let closed = (0..STATES).map(|i| {
            let size = lap.sizes[0][i].max(1e-4 * lap.sizes[1][i]);
            ((lap.end[i] - start[i]) / size.max(f64::MIN_POSITIVE)).powi(2)
        });
        let merit = (closed.sum::<f64>() + aims.iter().map(|a| a.1 * a.1).sum::<f64>()).sqrt();
        Ok(Trial {
            lap,
            stops,
            aims,
            merit,
        })
    }
}
