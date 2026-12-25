//! Periodic state of a gate pattern by Newton's method through its events.
use super::{
    CircuitError, Conduction, Element, Interval, Run, SwitchedCircuit, dense::Factor, phase::value,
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
    /// the largest over the states.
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
        let mut free = 1;
        loop {
            if lap.closure <= EXACT {
                break;
            }
            // (I - J) dx = x(T) - x(0), with J - I in `delta`.
            let flat: Vec<f64> = lap.delta.iter().flatten().map(|v| -v).collect();
            let step = Factor::new(flat, STATES).map(|factor| {
                let mut rhs: Vec<[f64; 1]> = (0..STATES).map(|i| [lap.end[i] - x[i]]).collect();
                factor.solve(&mut rhs);
                rhs
            });
            let mut next = None;
            if let Some(step) = step {
                let mut part = 1.;
                for _ in 0..6 {
                    let trial = std::array::from_fn(|i| x[i] + part * step[i][0]);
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
            (x, lap) = match next {
                Some(next) => next,
                None if lap.closure <= CLOSED => break,
                None if free > LONGEST => break,
                // Far from the orbit the events change from lap to lap. Let the
                // circuit settle by itself, longer each time. Steps that only seem to
                // help in between do not shorten it again.
                None => match self.settled(pattern, lap.end, free) {
                    Ok(next) => {
                        free *= 2;
                        next
                    }
                    Err(_) if !rested => {
                        rested = true;
                        (rest, self.lap(pattern, rest)?)
                    }
                    Err(error) => return Err(error),
                },
            };
        }
        if lap.closure > CLOSED {
            return Err(CircuitError::Periodic);
        }
        Ok(Orbit {
            intervals: lap.intervals,
            period,
            closure: lap.closure,
        })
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
        })
    }
}
