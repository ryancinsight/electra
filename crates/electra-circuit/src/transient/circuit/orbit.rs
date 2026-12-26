//! Periodic state of a gate pattern by Newton's method through its events.
use super::{
    CircuitError, Conduction, Element, Interval, Run, SwitchedCircuit, phase::value, run::End,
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

type Matrix<const N: usize> = [[f64; N]; N];
/// Accepted change over one period, relative to the largest value of each state.
const CLOSED: f64 = 1e-9;
/// Change at which the search stops. Below the accepted change it also stops
/// when a step no longer helps.
const EXACT: f64 = 1e-14;
/// Rounding of a state over a period, relative to the largest value that its energy allows.
const ROUNDING: f64 = 1e-13;
/// Rest of a sum, relative to its largest term, that counts as rounding.
const REST: f64 = 1e-9;
/// Change of a state that keeps every change which is only rounding, relative to the largest
/// value that the energy of the circuit allows it, and to the largest term of the sum.
const STILL: [f64; 2] = [2e-15, 1e-14];
/// Longest step in the same units. A longer one divides by rounding that `REST` missed.
const LEAP: f64 = 1e10;
/// Largest number of steps between two enclosing states.
const HALVINGS: usize = 200;
/// Share of the way before a periodic state at which it is tested to be the first one.
const PROBE: f64 = 1e-3;
/// Largest number of free periods between two Newton steps.
const LONGEST: u32 = 2048;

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
struct Lap<'a, const N: usize> {
    intervals: Vec<Interval<'a, N>>,
    end: [f64; N],
    delta: Matrix<N>,
    closure: f64,
    /// Largest size of each state, and the size that its rounding follows.
    sizes: [[f64; N]; 2],
}

/// Entry of an elimination with the largest term that added up in it.
#[derive(Clone, Copy)]
struct Entry {
    value: f64,
    term: f64,
}

impl Entry {
    fn new(value: f64) -> Self {
        Self {
            value,
            term: value.abs(),
        }
    }
    fn subtract(&mut self, factor: f64, other: &Self) {
        self.value -= factor * other.value;
        self.term = self.term.max((factor * other.term).abs());
    }
    /// Zero if only the rounding of larger terms is left. An entry that is small by itself is
    /// exact.
    fn size(&self) -> f64 {
        if self.value.abs() <= REST * self.term {
            0.
        } else {
            self.value.abs()
        }
    }
}

impl<const N: usize> Lap<'_, N> {
    /// Newton's step to the state that comes back after a period, (I - J) dx = x(T) - x(0).
    ///
    /// Some directions keep every change, such as the voltage of a capacitor without a path or
    /// the current of coils across a source, and `I - J` is singular but for its rounding. They
    /// stay where they are if nothing moves them. If something does, no state comes back and
    /// there is no step.
    fn step(&self, start: &[f64; N]) -> Option<[f64; N]> {
        // The energy bounds each entry of J by one in these units.
        let unit = &self.sizes[1];
        let mut rows: [([Entry; N], Entry); N] = std::array::from_fn(|i| {
            let row = |j: usize| Entry::new(-self.delta[i][j] * (unit[j] / unit[i]));
            let right = Entry::new((self.end[i] - start[i]) / unit[i]);
            (std::array::from_fn(row), right)
        });
        let mut order: [usize; N] = std::array::from_fn(|i| i);
        let mut rank = 0;
        while rank < N {
            let places = (rank..N).flat_map(|i| (rank..N).map(move |j| (i, j)));
            let size = |&(i, j): &(usize, usize)| rows[i].0[order[j]].size();
            let (i, j) = places.max_by(|a, b| size(a).total_cmp(&size(b)))?;
            if size(&(i, j)) == 0. {
                break;
            }
            rows.swap(rank, i);
            order.swap(rank, j);
            let (pivot, right) = rows[rank];
            let column = order[rank];
            for (row, b) in &mut rows[rank + 1..] {
                let factor = row[column].value / pivot[column].value;
                for (entry, above) in row.iter_mut().zip(&pivot) {
                    entry.subtract(factor, above);
                }
                b.subtract(factor, &right);
            }
            rank += 1;
        }
        let still = |b: &Entry| b.value.abs() <= STILL[0].max(STILL[1] * b.term);
        if !rows[rank..].iter().all(|(_, b)| still(b)) {
            return None;
        }
        let mut step = [0.; N];
        for k in (0..rank).rev() {
            let (row, b) = &rows[k];
            let known = order[k + 1..rank].iter().map(|&j| row[j].value * step[j]);
            step[order[k]] = (b.value - known.sum::<f64>()) / row[order[k]].value;
        }
        let near = step.iter().all(|s| s.abs() <= LEAP);
        near.then(|| std::array::from_fn(|i| step[i] * unit[i]))
    }

    /// Largest change over the period. States of rounding count by the size of the others.
    fn gap(&self, start: &[f64; N]) -> f64 {
        let size = |i: usize| self.sizes[0][i].max(ROUNDING / CLOSED * self.sizes[1][i]);
        (0..N)
            .map(|i| (self.end[i] - start[i]).abs() / size(i).max(f64::MIN_POSITIVE))
            .fold(0., f64::max)
    }

    /// Whether a step is so short that the orbit is as close as rounding allows. A state that
    /// should be zero holds the rounding of the others, which can change by its full size from
    /// lap to lap.
    fn exhausted(&self, step: &[f64; N]) -> bool {
        let [own, reach] = &self.sizes;
        (0..N).all(|i| step[i].abs() <= (CLOSED * own[i]).max(ROUNDING * reach[i]))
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
        start: [f64; STATES],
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
        self.restart(start)?;
        let (mut x, mut lap) = match self.lap(pattern, start) {
            Err(_) if !rested => {
                rested = true;
                (rest, self.lap(pattern, rest)?)
            }
            lap => (start, lap?),
        };
        // Of a state that hardly moves only the rounding would tell a direction.
        if STATES == 1 && lap.closure > CLOSED {
            (x, lap) = self.enclosed(pattern, x, lap)?;
        }
        let mut free = 1;
        loop {
            if lap.closure <= EXACT {
                break;
            }
            let mut next = None;
            let step = lap.step(&x);
            if let Some(step) = &step {
                let mut part = 1.;
                for _ in 0..6 {
                    let trial = std::array::from_fn(|i| x[i] + part * step[i]);
                    // A trial state far from the orbit may have no solution of its own.
                    if let Ok(l) = self.lap(pattern, trial)
                        && l.closure < 0.9 * lap.closure
                    {
                        next = Some((trial, l));
                        break;
                    }
                    part *= 0.5;
                }
            }
            if let Some(next) = next {
                (x, lap) = next;
                continue;
            }
            if lap.closure <= CLOSED || step.is_some_and(|step| lap.exhausted(&step)) {
                break;
            }
            if free > LONGEST {
                return Err(CircuitError::Periodic);
            }
            // Far from the orbit the events change from lap to lap. Let the circuit settle by
            // itself, longer each time. Steps that only seem to help in between do not
            // shorten it again.
            (x, lap) = match self.settled(pattern, lap.end, free) {
                Ok(next) => {
                    free *= 2;
                    next
                }
                Err(_) if !rested => {
                    rested = true;
                    (rest, self.lap(pattern, rest)?)
                }
                Err(error) => return Err(error),
            };
        }
        Ok(Orbit {
            closure: lap.gap(&x),
            intervals: lap.intervals,
            period,
        })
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
                    let newton = lap.step(&x).map(|step| x[0] + step[0]);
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
                // Go beyond the solution, further each time. A state that keeps every change has
                // none.
                (None, _) => {
                    let Some(step) = lap.step(&x) else { break };
                    let next = x[0] + reach * step[0];
                    reach *= 2.;
                    next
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
            let closed = new.closure <= EXACT;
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

    /// Run `laps` periods from `start`. Returns the last one with its start.
    fn settled(
        &mut self,
        pattern: &[(Conduction, Time)],
        start: [f64; STATES],
        laps: u32,
    ) -> Result<([f64; STATES], Lap<'a, STATES>), CircuitError> {
        self.restart(start)?;
        for _ in 1..laps {
            for (gates, time) in pattern {
                self.advance(gates, *time, |_| {})?;
            }
        }
        let end = *self.state();
        Ok((end, self.lap(pattern, end)?))
    }

    /// Run the pattern once from `start`.
    fn lap(
        &mut self,
        pattern: &[(Conduction, Time)],
        start: [f64; STATES],
    ) -> Result<Lap<'a, STATES>, CircuitError> {
        self.restart(start)?;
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
                    let state = &interval.start;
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
                        }
                    }
                }
                if let Some(map) = map {
                    then(&mut delta, &map.delta);
                }
                event = match end {
                    End::Time => None,
                    End::Event(weight) => Some(weight),
                };
                intervals.push(interval);
            })?;
        }
        let end = *self.state();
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
