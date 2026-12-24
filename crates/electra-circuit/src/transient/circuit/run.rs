//! Follow a switched circuit through the events that it decides itself.
use super::{
    CircuitError, Element, Node, Phase, Switch, SwitchedCircuit,
    phase::{Change, Guard, Sized, value},
};
use crate::{
    ElectricCurrent, ElectricPotential,
    transient::{
        StateMap, Time,
        switched::{Ladder, NOISE},
    },
};
use aequitas::systems::si::quantities::Energy;
use std::sync::Arc;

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
    /// State equations and outputs of the phase. Intervals of a run with the same
    /// conduction share it.
    pub phase: Arc<Phase<'a, STATES>>,
    /// State at the start.
    pub start: [f64; STATES],
    /// Length of the interval.
    pub duration: Time,
}
impl<const STATES: usize> Interval<'_, STATES> {
    /// State at `after` from the start of the interval.
    pub fn state(&self, after: Time) -> Result<[f64; STATES], CircuitError> {
        self.phase.state(&self.start, after)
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

const MAX_EVENTS: u32 = 100_000;
/// Part of the largest inductor current below which a rest that has no path counts
/// as zero.
const LEFT: f64 = 1e-10;
/// Events in a row without any time between them.
const MAX_STALLED: u32 = 64;
/// First stretch of an event search over the last interval, and its growth while
/// nothing happens.
const NEARBY: f64 = 8.;
const WIDER: f64 = 16.;
/// Largest number of conduction patterns that a tie is searched through.
const MAX_PATTERNS: u32 = 4096;

/// How an interval ended.
pub(super) enum End<const N: usize> {
    /// The requested time passed.
    Time,
    /// `weight . x` reached a level, and the conduction changes or the step ends.
    Event([f64; N]),
}

/// Largest number of prepared conduction patterns that a run keeps.
const KEPT: usize = 32;
/// Largest number of durations for which each pattern keeps its state maps. The
/// steps of a gate pattern repeat theirs, the rest of a step after an event does not.
const SPANS: usize = 4;

/// Phases of one circuit that a run prepared, the latest used last. The circuit
/// cannot change while they borrow it, so a phase holds for its pattern as long
/// as it exists.
#[derive(Clone)]
struct Phases<'a, const STATES: usize> {
    circuit: &'a SwitchedCircuit<STATES>,
    known: Vec<Known<'a, STATES>>,
}
#[derive(Clone)]
struct Known<'a, const STATES: usize> {
    conduction: Conduction,
    phase: Prepared<'a, STATES>,
    /// Maps of the phase for the bits of a duration, the latest used last.
    ladders: Vec<(u64, Ladder<STATES>)>,
}
/// A phase, or the reason that the pattern has none.
type Prepared<'a, const STATES: usize> = Result<Arc<Phase<'a, STATES>>, CircuitError>;

impl<'a, const STATES: usize> Phases<'a, STATES> {
    fn known(&mut self, conduction: &Conduction) -> &mut Known<'a, STATES> {
        let found = self.known.iter().rposition(|k| k.conduction == *conduction);
        if let Some(index) = found {
            self.known[index..].rotate_left(1);
        } else {
            if self.known.len() == KEPT {
                self.known.remove(0);
            }
            self.known.push(Known {
                conduction: conduction.clone(),
                phase: self.circuit.phase(conduction).map(Arc::new),
                ladders: Vec::new(),
            });
        }
        let last = self.known.len() - 1;
        &mut self.known[last]
    }

    fn phase(&mut self, conduction: &Conduction) -> Prepared<'a, STATES> {
        self.known(conduction).phase.clone()
    }

    /// Maps of `phase`, a phase of this circuit, for steps within `total`.
    fn ladder(
        &mut self,
        phase: &Phase<'a, STATES>,
        total: Time,
    ) -> Result<&mut Ladder<STATES>, CircuitError> {
        let ladders = &mut self.known(phase.conduction()).ladders;
        let bits = total.into_base().to_bits();
        if let Some(index) = ladders.iter().rposition(|(b, _)| *b == bits) {
            ladders[index..].rotate_left(1);
        } else {
            let oldest = (ladders.len() == SPANS).then(|| ladders.remove(0).1);
            ladders.push((bits, phase.mode().ladder(total, oldest)?));
        }
        let last = ladders.len() - 1;
        Ok(&mut ladders[last].1)
    }
}
impl<const STATES: usize> std::fmt::Debug for Phases<'_, STATES> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let patterns = self.known.iter().map(|k| &k.conduction);
        f.debug_list().entries(patterns).finish()
    }
}

/// Position of a circuit in time. It keeps the conduction patterns that it met,
/// so carry on with one run instead of starting a new one for each step.
#[derive(Clone, Debug)]
pub struct Run<'a, const STATES: usize> {
    circuit: &'a SwitchedCircuit<STATES>,
    state: [f64; STATES],
    /// Largest terms that added up in each state so far.
    reach: [f64; STATES],
    /// Rounding error of each state: the largest so far.
    noise: [f64; STATES],
    phases: Phases<'a, STATES>,
}

impl<const STATES: usize> SwitchedCircuit<STATES> {
    /// Conduction pattern with the given switches closed, the others open and
    /// every diode blocking. A handle names a part by its position, so use only
    /// switches of the netlist that this circuit was prepared from.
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
        let mut run = Run {
            circuit: self,
            state,
            reach: [0.; STATES],
            noise: [0.; STATES],
            phases: Phases {
                circuit: self,
                known: Vec::new(),
            },
        };
        run.restart(state)?;
        Ok(run)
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

/// Rounding level of the event search over that of a guard, so that a guard that
/// the search reports is also decided.
const FLOOR: f64 = 4.;

/// Relative rounding error of a guard.
fn relative<const N: usize>() -> f64 {
    NOISE / FLOOR * N as f64
}

fn weighted<const N: usize>(weight: &[f64; N], size: &[f64; N]) -> f64 {
    weight.iter().zip(size).map(|(w, s)| (w * s).abs()).sum()
}

/// How a conduction pattern fits a state.
enum Fit {
    Good,
    /// This condition fails.
    Wrong(Change),
    /// Every condition holds, but an inductor current has no path.
    Interrupted,
}

impl<'a, const STATES: usize> Run<'a, STATES> {
    /// Present state.
    pub fn state(&self) -> &[f64; STATES] {
        &self.state
    }

    /// Start again from a state.
    pub fn restart(&mut self, state: [f64; STATES]) -> Result<(), CircuitError> {
        if !state.iter().all(|v| v.is_finite()) {
            return Err(CircuitError::State);
        }
        // No state holds more than the stored energy, whose rounding error comes
        // with a state that was computed before.
        let twice = 2. * self.circuit.stored_energy(&state).into_base();
        let inverse = &self.circuit.metric.inverse;
        self.state = state;
        self.reach = std::array::from_fn(|i| (twice * inverse[i][i]).max(0.).sqrt());
        self.noise = self.reach.map(|v| relative::<STATES>() * v);
        Ok(())
    }

    /// Hold the gates for `duration`. `each` receives every linear interval.
    pub fn advance(
        &mut self,
        gates: &Conduction,
        duration: Time,
        mut each: impl FnMut(Interval<'a, STATES>),
    ) -> Result<(), CircuitError> {
        self.follow(gates, duration, None, |interval, _, _| each(interval))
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
            self.follow(gates, within, Some(level), |interval, _, _| each(interval))?;
        Ok(crossed.then_some(time))
    }

    /// Sign of the first term beyond rounding among the value and the derivatives
    /// of a guard at `state`, which counts as exact. The value itself may be off by
    /// `slack` times its rounding.
    fn sign(
        phase: &Phase<'_, STATES>,
        guard: &Guard<STATES>,
        state: &[f64; STATES],
        slack: f64,
    ) -> f64 {
        let (output, relative) = (&guard.output, relative::<STATES>());
        let y = output.at(state);
        if y.abs() > slack * relative * output.terms(state) {
            return y.signum();
        }
        let (a, b) = &phase.equations;
        let mut slope = phase.mode().rate(state);
        let mut error: [f64; STATES] =
            std::array::from_fn(|i| relative * (weighted(&a[i], state) + b[i].abs()));
        for _ in 0..=STATES {
            let y = value(&output.weight, 0., &slope);
            let noise =
                relative * weighted(&output.size.0, &slope) + weighted(&output.weight, &error);
            if y.abs() > noise {
                return y.signum();
            }
            error = std::array::from_fn(|i| {
                relative * weighted(&a[i], &slope) + weighted(&a[i], &error)
            });
            slope = std::array::from_fn(|i| value(&a[i], 0., &slope));
        }
        0.
    }

    /// Whether an inductor current has no path in a phase.
    fn interrupted(&self, phase: &Phase<'_, STATES>) -> bool {
        phase.excess.iter().any(|(w, d)| {
            let size = weighted(w, &self.reach) + d.abs();
            let noise = weighted(w, &self.noise).clamp(LEFT * size, 10. * LEFT * size);
            value(w, *d, &self.state).abs() > noise
        })
    }

    /// Compare the state with every condition of a phase. An interrupted current
    /// makes a voltage impulse, whose sign comes first, and moves to the coupled
    /// windings at once, so the other terms are taken after that jump.
    fn fit(&self, phase: &Phase<'_, STATES>, slack: f64) -> Fit {
        let interrupted = self.interrupted(phase);
        let change = phase.correction(&self.state);
        let state = std::array::from_fn(|i| self.state[i] + change[i]);
        let wrong = phase.guards().iter().find(|guard| {
            if interrupted {
                let impulse = &guard.impulse;
                let y = impulse.at(&self.state);
                let noise = weighted(&impulse.weight, &self.noise)
                    + relative::<STATES>() * impulse.terms(&self.state);
                if y.abs() > noise {
                    return y > 0.;
                }
            }
            Self::sign(phase, guard, &state, slack) > 0.
        });
        match wrong {
            Some(guard) => Fit::Wrong(guard.change),
            None if interrupted => Fit::Interrupted,
            None => Fit::Good,
        }
    }

    /// Diodes and current limits that agree with the state.
    ///
    /// Changing the first condition that fails ends for passive circuits without
    /// visiting a pattern twice (Murty's rule), unless rounding decides a
    /// condition that sits on its limit. Every pattern is then compared.
    fn settle(&mut self, conduction: &mut Conduction) -> Prepared<'a, STATES> {
        let mut seen: Vec<Arc<Phase<'a, STATES>>> = Vec::new();
        loop {
            let phase = match self.phases.phase(conduction) {
                Err(CircuitError::Floating) => break,
                phase => phase?,
            };
            match self.fit(&phase, 1.) {
                Fit::Good => return Ok(phase),
                Fit::Wrong(change) => conduction.apply(change),
                Fit::Interrupted => break,
            }
            seen.push(phase);
            if seen.iter().any(|p| p.conduction() == conduction) {
                break;
            }
        }
        self.search(conduction)
    }

    /// Compare the state with every pattern of the diodes and closed limited
    /// switches. When none fits, patterns whose values fail within the rounding of
    /// the event search count, first those whose values also move the right way, then
    /// the closest. The event search corrects the choice as soon as a condition
    /// fails beyond that rounding.
    fn search(&mut self, conduction: &mut Conduction) -> Prepared<'a, STATES> {
        let limited: Vec<usize> = (0..conduction.switches.len())
            .filter(|&k| {
                self.circuit.parts.switches[k].value.limit.is_some()
                    && conduction.switches[k] != SwitchState::Open
            })
            .collect();
        let count = u32::try_from(conduction.diodes.len())
            .ok()
            .and_then(|n| 2_u32.checked_pow(n))
            .zip(
                u32::try_from(limited.len())
                    .ok()
                    .and_then(|n| 3_u32.checked_pow(n)),
            )
            .and_then(|(d, s)| d.checked_mul(s))
            .filter(|&n| n <= MAX_PATTERNS)
            .ok_or(CircuitError::Conduction)?;
        let (mut interrupted, mut solved) = (false, false);
        let mut close: Option<(bool, f64, Arc<Phase<'a, STATES>>)> = None;
        for index in 0..count {
            let mut code = index;
            for on in &mut conduction.diodes {
                *on = code % 2 == 1;
                code /= 2;
            }
            for &k in &limited {
                conduction.switches[k] = [
                    SwitchState::Closed,
                    SwitchState::Forward,
                    SwitchState::Reverse,
                ][(code % 3) as usize];
                code /= 3;
            }
            let phase = match self.phases.phase(conduction) {
                Err(CircuitError::Floating) => continue,
                phase => phase?,
            };
            solved = true;
            match self.fit(&phase, 1.) {
                Fit::Good => return Ok(phase),
                Fit::Interrupted => interrupted = true,
                Fit::Wrong(_) => {
                    if self.interrupted(&phase) {
                        continue;
                    }
                    let worst = phase
                        .guards()
                        .iter()
                        .map(|g| g.output.at(&self.state) / g.output.terms(&self.state))
                        .fold(0., f64::max);
                    if worst <= FLOOR * relative::<STATES>() {
                        let drifts = !matches!(self.fit(&phase, FLOOR), Fit::Good);
                        if close.as_ref().is_none_or(|c| (drifts, worst) < (c.0, c.1)) {
                            close = Some((drifts, worst, phase));
                        }
                    }
                }
            }
        }
        match close {
            Some((_, _, phase)) => {
                *conduction = phase.conduction().clone();
                Ok(phase)
            }
            None if !solved => Err(CircuitError::Floating),
            None if interrupted => Err(CircuitError::InterruptedCurrent),
            None => Err(CircuitError::Conduction),
        }
    }

    /// Move through `duration` or to the stop level. Reports each interval with
    /// the way it ended and its state map, and returns the elapsed time and whether the level stopped it.
    pub(super) fn follow(
        &mut self,
        gates: &Conduction,
        duration: Time,
        stop: Option<Level>,
        mut each: impl FnMut(Interval<'a, STATES>, End<STATES>, &StateMap<STATES>),
    ) -> Result<(Time, bool), CircuitError> {
        let mut conduction = gates.clone();
        let mut left = duration;
        // Side of the stop level, zero until the output leaves it.
        let mut side = 0.;
        let mut stalled = 0;
        let mut recent = 0_f64;
        for _ in 0..MAX_EVENTS {
            let phase = self.settle(&mut conduction)?;
            let change = phase.correction(&self.state);
            let start: [f64; STATES] = std::array::from_fn(|i| self.state[i] + change[i]);
            let mode = phase.mode();
            let metric = &self.circuit.metric;
            let ladder = self.phases.ladder(&phase, left)?;
            let mut find = |output: &Sized<STATES>, side: f64, within: Time| {
                let line = (&output.weight, output.offset);
                mode.passive_crossing(
                    ladder,
                    metric,
                    &start,
                    line,
                    &output.size,
                    &phase.excess,
                    side,
                    within,
                )
            };
            // The first event among the guards and the stop level.
            let mut first: Option<(Time, [f64; STATES])> = None;
            let mut stopped = false;
            let level = stop.map(|level| phase.distance(level)).transpose()?;
            let entered = side;
            // Search a stretch of a few recent intervals for every condition before a
            // longer one. A condition that never fails would otherwise be followed to
            // the end of the step again after each event of another.
            let whole = left.into_base();
            let mut window = if recent > 0. {
                whole.min(NEARBY * recent)
            } else {
                whole
            };
            loop {
                let stretch = Time::from_base(window);
                for guard in phase.guards() {
                    let within = first.map_or(stretch, |f| f.0);
                    if let (Some(t), _) = find(&guard.output, -1., within)? {
                        first = Some((t, guard.output.weight));
                    }
                }
                if let Some(output) = &level {
                    let within = first.map_or(stretch, |f| f.0);
                    let (crossed, last) = find(output, entered, within)?;
                    side = last;
                    if let Some(t) = crossed {
                        first = Some((t, output.weight));
                        stopped = true;
                    }
                }
                if first.is_some() || window >= whole {
                    break;
                }
                window = whole.min(WIDER * window);
            }
            let time = first.map_or(left, |f| f.0);
            // Events at one instant say nothing about the next stretch.
            recent = time.into_base().max(1e-9 * duration.into_base());
            let map = match first {
                Some(_) => mode.over(time)?,
                None => mode.whole(ladder, left)?,
            };
            let relative = map.noise.max(relative::<STATES>());
            for (i, terms) in mode.terms(ladder, &start, time).into_iter().enumerate() {
                self.reach[i] = self.reach[i].max(terms);
                self.noise[i] = self.noise[i].max(relative * terms);
            }
            self.state = map.apply(&start)?;
            left = Time::from_base((left - time).into_base().max(0.));
            if let (Some(output), false) = (&level, stopped) {
                let y = output.at(&self.state);
                let noise = weighted(&output.weight, &self.noise)
                    + 4. * relative * output.terms(&self.state);
                if y.abs() > noise {
                    side = y.signum();
                } else if side != 0. && first.is_some() {
                    // The event that ended the interval sits on the level itself.
                    stopped = true;
                }
            }
            let interval = Interval {
                phase,
                start,
                duration: time,
            };
            match first {
                Some((_, weight)) => each(interval, End::Event(weight), &map),
                None => {
                    each(interval, End::Time, &map);
                    return Ok((duration, false));
                }
            }
            if stopped {
                return Ok((duration - left, true));
            }
            stalled = if time.into_base() > 0. {
                0
            } else {
                stalled + 1
            };
            if stalled > MAX_STALLED {
                return Err(CircuitError::Conduction);
            }
        }
        Err(CircuitError::Events)
    }
}
