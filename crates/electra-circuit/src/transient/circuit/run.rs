//! Follow a switched circuit through the events that it decides itself.
use super::{
    CircuitError, CurrentOutput, Element, Node, Phase, Switch, SwitchedCircuit,
    phase::{Change, Guard, value},
};
use crate::{ElectricCurrent, ElectricPotential, transient::Time};
use aequitas::systems::si::quantities::Energy;

/// State of one switch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SwitchState {
    /// No current.
    Open,
    /// On-resistance.
    Closed,
    /// Held at its limit from the first node to the second.
    Forward,
    /// Held at its limit from the second node to the first.
    Reverse,
}

/// Which switches and diodes conduct. [`SwitchedCircuit::gates`] makes one from
/// the closed switches; the solver finds the diodes and the current limits.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Conduction {
    pub(super) switches: Vec<SwitchState>,
    pub(super) diodes: Vec<bool>,
}

impl Conduction {
    /// State of a switch. A switch of another circuit reads as open.
    pub fn switch(&self, part: Switch) -> SwitchState {
        self.switches
            .get(part.0)
            .copied()
            .unwrap_or(SwitchState::Open)
    }
    /// Whether a diode conducts.
    pub fn diode(&self, part: super::Diode) -> bool {
        self.diodes.get(part.0).copied().unwrap_or(false)
    }
    /// Set a diode, for a phase that the caller defines.
    pub fn set_diode(&mut self, part: super::Diode, on: bool) -> Result<(), CircuitError> {
        *self
            .diodes
            .get_mut(part.0)
            .ok_or(CircuitError::Connection)? = on;
        Ok(())
    }
    fn apply(&mut self, change: Change) {
        match change {
            Change::Diode(k, on) => self.diodes[k] = on,
            Change::Switch(k, state) => self.switches[k] = state,
        }
    }
}

/// One linear phase between two events.
pub struct Interval<'a, const STATES: usize> {
    /// State equations and outputs of the phase.
    pub phase: Phase<'a, STATES>,
    /// State at the start.
    pub start: [f64; STATES],
    /// Length of the interval.
    pub duration: Time,
}
impl<const STATES: usize> Interval<'_, STATES> {
    /// State at `after` from the start of the interval.
    pub fn state(&self, after: Time) -> Result<[f64; STATES], CircuitError> {
        Ok(self.phase.mode().over(after)?.apply(&self.start)?)
    }
    /// Energy that a part takes up during the interval, see [`Phase::energy`].
    pub fn energy(&self, part: impl Into<Element>) -> Result<Energy, CircuitError> {
        self.phase.energy(part, &self.start, self.duration)
    }
}

/// A voltage or current level that can end a step of a pattern.
///
/// ```compile_fail
/// use electra_circuit::{ElectricPotential, transient::circuit::{GROUND, Level, SwitchedNetlist}};
/// let mut net = SwitchedNetlist::new();
/// let top = net.node();
/// let coil = net.inductor(top, GROUND, Default::default()).unwrap();
/// let _ = Level::Current(coil.into(), ElectricPotential::from_base(0.));
/// ```
#[derive(Clone, Copy, Debug)]
pub enum Level {
    /// Voltage of the first node above the second.
    Voltage(Node, Node, ElectricPotential),
    /// Current through a part, positive from its first node to its second.
    Current(Element, ElectricCurrent),
}

/// Relative size below which a guard, a current balance or a rate counts as zero,
/// measured against the largest values seen in the run.
const ZERO: f64 = 1e-10;
/// Widest band around zero that is tried.
const COARSE: f64 = 1e-5;
const MAX_EVENTS: u32 = 100_000;
/// Samples per interval for the size of each state.
const SAMPLES: u32 = 8;

/// How an interval ended.
pub(super) enum End<const N: usize> {
    /// The requested time passed.
    Time,
    /// `weight . x` reached a level, and the conduction changes or the step ends.
    Event([f64; N]),
}

/// Position of a circuit in time.
#[derive(Clone, Copy, Debug)]
pub struct Run<'a, const STATES: usize> {
    circuit: &'a SwitchedCircuit<STATES>,
    state: [f64; STATES],
    /// Largest magnitude of each state so far.
    reach: [f64; STATES],
}

impl<const STATES: usize> SwitchedCircuit<STATES> {
    /// Conduction pattern with the given switches closed, the others open and
    /// every diode blocking. Switches of another circuit are ignored.
    pub fn gates(&self, closed: &[Switch]) -> Conduction {
        let state = |k| {
            if closed.contains(&Switch(k)) {
                SwitchState::Closed
            } else {
                SwitchState::Open
            }
        };
        Conduction {
            switches: (0..self.parts.switches.len()).map(state).collect(),
            diodes: vec![false; self.parts.diodes.len()],
        }
    }

    /// Start a run from a state.
    pub fn run(&self, state: [f64; STATES]) -> Result<Run<'_, STATES>, CircuitError> {
        if !state.iter().all(|v| v.is_finite()) {
            return Err(CircuitError::State);
        }
        Ok(Run {
            circuit: self,
            state,
            reach: state.map(f64::abs),
        })
    }

    /// Run one gate pattern for `duration` and return the final state.
    pub fn advance(
        &self,
        gates: &Conduction,
        state: [f64; STATES],
        duration: Time,
    ) -> Result<[f64; STATES], CircuitError> {
        let mut run = self.run(state)?;
        run.advance(gates, duration, |_| {})?;
        Ok(run.state)
    }
}

/// Size of the terms in `weight . x + offset` for states of size `reach`.
fn size<const N: usize>(weight: &[f64; N], offset: f64, reach: &[f64; N]) -> f64 {
    weight
        .iter()
        .zip(reach)
        .map(|(w, r)| (w * r).abs())
        .sum::<f64>()
        + offset.abs()
}

impl<'a, const STATES: usize> Run<'a, STATES> {
    /// Present state.
    pub fn state(&self) -> &[f64; STATES] {
        &self.state
    }

    /// Hold the gates for `duration`. `each` receives every linear interval.
    pub fn advance(
        &mut self,
        gates: &Conduction,
        duration: Time,
        mut each: impl FnMut(Interval<'a, STATES>),
    ) -> Result<(), CircuitError> {
        self.follow(gates, duration, None, |interval, _| each(interval))
            .map(|_| ())
    }

    /// Hold the gates until the circuit crosses `level`, at most for `within`.
    /// Returns the elapsed time, or `None` when the level was not crossed. A
    /// voltage or current that starts at the level must first leave it.
    pub fn until(
        &mut self,
        gates: &Conduction,
        level: Level,
        within: Time,
        mut each: impl FnMut(Interval<'a, STATES>),
    ) -> Result<Option<Time>, CircuitError> {
        let (time, crossed) =
            self.follow(gates, within, Some(level), |interval, _| each(interval))?;
        Ok(crossed.then_some(time))
    }

    /// Sign of the first term that is not zero among the voltage impulse, the
    /// value and the derivatives of a guard. An interrupted current moves to the
    /// coupled windings at once, so the value is taken after that jump.
    fn sign(
        &self,
        phase: &Phase<'_, STATES>,
        guard: &Guard<STATES>,
        interrupted: bool,
        zero: f64,
    ) -> f64 {
        let decide = |y: f64, scale: f64| {
            if y.abs() > zero * scale {
                y.signum()
            } else {
                0.
            }
        };
        let mut state = self.state;
        if interrupted {
            for (value, change) in state.iter_mut().zip(phase.correction(&self.state)) {
                *value += change;
            }
            let (w, d) = &guard.impulse;
            let sign = {
                let (w_size, d_size) = &guard.impulse_size;
                decide(
                    value(w, *d, &self.state),
                    size(w_size, *d_size, &self.reach),
                )
            };
            if sign != 0. {
                return sign;
            }
        }
        let sign = decide(
            value(&guard.weight, guard.offset, &state),
            size(&guard.size.0, guard.size.1, &self.reach),
        );
        if sign != 0. {
            return sign;
        }
        let (a, b) = phase.mode().equations();
        let mut slope = phase.mode().rate(&state);
        let mut scale: [f64; STATES] = std::array::from_fn(|i| size(&a[i], b[i], &self.reach));
        for _ in 0..=STATES {
            let sign = decide(
                value(&guard.weight, 0., &slope),
                size(&guard.size.0, 0., &scale),
            );
            if sign != 0. {
                return sign;
            }
            slope = std::array::from_fn(|i| value(&a[i], 0., &slope));
            scale = std::array::from_fn(|i| size(&a[i], 0., &scale));
        }
        0.
    }

    /// Diodes and current limits that agree with the state. Changing the first
    /// violated condition each time ends for passive circuits without visiting a
    /// pattern twice (Murty's rule). A repeat therefore means that a condition
    /// sits on its limit within rounding, and the search starts again with a
    /// wider band around zero.
    fn settle(&self, conduction: &mut Conduction) -> Result<Phase<'a, STATES>, CircuitError> {
        let mut zero = ZERO;
        while zero < COARSE {
            let mut seen = vec![conduction.clone()];
            loop {
                let phase = self.circuit.phase(conduction)?;
                let interrupted = phase.excess.iter().any(|(w, d)| {
                    value(w, *d, &self.state).abs() > zero * size(w, *d, &self.reach)
                });
                let wrong = phase
                    .guards()
                    .into_iter()
                    .find(|guard| self.sign(&phase, guard, interrupted, zero) > 0.);
                match wrong {
                    Some(guard) => conduction.apply(guard.change),
                    None if interrupted => return Err(CircuitError::InterruptedCurrent),
                    None => return Ok(phase),
                }
                if seen.contains(conduction) {
                    break;
                }
                seen.push(conduction.clone());
            }
            zero *= 10.;
        }
        Err(CircuitError::Conduction)
    }

    /// Move through `duration` or to the stop level. Reports each interval with
    /// the way it ended, and returns the elapsed time and whether the level stopped it.
    pub(super) fn follow(
        &mut self,
        gates: &Conduction,
        duration: Time,
        stop: Option<Level>,
        mut each: impl FnMut(Interval<'a, STATES>, End<STATES>),
    ) -> Result<(Time, bool), CircuitError> {
        let mut conduction = gates.clone();
        let mut left = duration;
        for _ in 0..MAX_EVENTS {
            let phase = self.settle(&mut conduction)?;
            let change = phase.correction(&self.state);
            let start: [f64; STATES] = std::array::from_fn(|i| self.state[i] + change[i]);
            let mode = phase.mode();
            let ladder = mode.ladder(left)?;
            let find = |weight: &[f64; STATES], offset: f64, within: Time| {
                let metric = &self.circuit.metric;
                mode.passive_crossing(&ladder, metric, &start, weight, offset, within)
            };
            // The first event among the guards and the stop level.
            let mut first: Option<(Time, [f64; STATES])> = None;
            let mut stopped = false;
            for guard in phase.guards() {
                let within = first.map_or(left, |f| f.0);
                if let Some(t) = find(&guard.weight, guard.offset, within)? {
                    first = Some((t, guard.weight));
                }
            }
            if let Some(level) = stop {
                let (weight, offset) = match level {
                    Level::Voltage(a, b, at) => {
                        let out = phase.voltage(a, b)?;
                        (out.weight, out.offset - at.into_base())
                    }
                    Level::Current(part, at) => {
                        let out: CurrentOutput<STATES> = phase.current(part)?;
                        (out.weight, out.offset - at.into_base())
                    }
                };
                let within = first.map_or(left, |f| f.0);
                if let Some(t) = find(&weight, offset, within)? {
                    first = Some((t, weight));
                    stopped = true;
                }
            }
            let time = first.map_or(left, |f| f.0);
            let part = mode.over(time * (1. / f64::from(SAMPLES)))?;
            let mut x = start;
            for _ in 0..SAMPLES {
                // The terms that add up in a state set its rounding error, also
                // when the state itself stays near zero.
                for (i, reach) in self.reach.iter_mut().enumerate() {
                    *reach = reach.max(size(&part.delta[i], part.gamma[i], &x));
                }
                x = part.apply(&x)?;
                for (reach, x) in self.reach.iter_mut().zip(x) {
                    *reach = reach.max(x.abs());
                }
            }
            self.state = mode.over(time)?.apply(&start)?;
            left = Time::from_base((left - time).into_base().max(0.));
            let interval = Interval {
                phase,
                start,
                duration: time,
            };
            match first {
                Some((_, weight)) => each(interval, End::Event(weight)),
                None => {
                    each(interval, End::Time);
                    return Ok((duration, false));
                }
            }
            if stopped {
                return Ok((duration - left, true));
            }
        }
        Err(CircuitError::Events)
    }
}
