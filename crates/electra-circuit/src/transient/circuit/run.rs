//! Follow a switched circuit through the events that it decides itself.
use super::{
    CircuitError, CircuitState, Element, Node, Phase, Switch, SwitchedCircuit,
    netlist::Storage,
    phase::{Change, Guard, Sized, value},
};
use crate::{
    ElectricCurrent, ElectricPotential,
    transient::{
        LinearMode, StateMap, Time,
        switched::{NOISE, Probe},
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

/// Which switches and diodes conduct, and the piece of its curve on which every
/// nonlinear capacitor and inductor is. [`SwitchedCircuit::gates`] makes one from
/// the closed switches; the solver finds the rest.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Conduction {
    pub(super) switches: Vec<SwitchState>,
    pub(super) diodes: Vec<bool>,
    pub(super) pieces: Vec<u16>,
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
    fn copy_from(&mut self, other: &Self) {
        self.switches.clear();
        self.switches.extend_from_slice(&other.switches);
        self.diodes.clear();
        self.diodes.extend_from_slice(&other.diodes);
        self.pieces.clear();
        self.pieces.extend_from_slice(&other.pieces);
    }
    fn apply(&mut self, change: Change) {
        match change {
            Change::Diode(k, on) => self.diodes[k] = on,
            Change::Switch(k, state) => self.switches[k] = state,
            Change::Piece(k, piece) => self.pieces[k] = piece,
        }
    }
    /// Hash of the pattern (FNV-1a over its parts).
    fn key(&self) -> u64 {
        let switches = self.switches.iter().map(|&s| s as u64);
        let diodes = self.diodes.iter().map(|&d| u64::from(d));
        let pieces = self.pieces.iter().map(|&p| u64::from(p));
        switches
            .chain(diodes)
            .chain(pieces)
            .fold(0xcbf2_9ce4_8422_2325, |hash, value| {
                (hash ^ value).wrapping_mul(0x0100_0000_01b3)
            })
    }
}

/// One linear phase between two events.
pub struct Interval<'a, const STATES: usize> {
    /// State equations and outputs of the phase. Intervals of a run with the same
    /// conduction share it.
    pub phase: Arc<Phase<'a, STATES>>,
    /// State at the start.
    pub start: CircuitState<STATES>,
    /// Length of the interval.
    pub duration: Time,
}
impl<const STATES: usize> Interval<'_, STATES> {
    /// State at `after` from the start of the interval.
    pub fn state(&self, after: Time) -> Result<CircuitState<STATES>, CircuitError> {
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

/// Largest number of events in one step, for each piece of the curves.
const MAX_EVENTS: u64 = 100_000;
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
#[derive(Clone, Copy)]
pub(super) enum End<const N: usize> {
    /// The requested time passed.
    Time,
    /// `weight . x` reached a level, and the conduction changes or the step ends.
    Event([f64; N]),
}

/// Largest number of prepared conduction patterns that a run keeps, and how many
/// more for each piece of a curve. A part passes its pieces under several patterns.
const KEPT: usize = 32;
const KEPT_PIECE: usize = 8;
/// Largest number of durations for which each pattern keeps its state maps. The
/// steps of a gate pattern repeat theirs, the rest of a step after an event does not.
const SPANS: usize = 4;

/// Phases of one circuit that a run prepared. The circuit cannot change while they
/// borrow it, so a phase holds for its pattern as long as it exists.
#[derive(Clone)]
struct Phases<'a, const STATES: usize> {
    circuit: &'a SwitchedCircuit<STATES>,
    /// Hash of each known pattern, apart from the rest to keep the search short.
    keys: Vec<u64>,
    known: Vec<Known<'a, STATES>>,
    /// Open-addressed hash index (`0` = empty, `idx + 1` = slot in `known`).
    buckets: Vec<u32>,
    capacity: usize,
    clock: u64,
}
#[derive(Clone)]
struct Known<'a, const STATES: usize> {
    conduction: Conduction,
    phase: Prepared<'a, STATES>,
    /// Time of the last use.
    used: u64,
    /// Maps of the phase for the bits of a duration, the latest used last.
    maps: Vec<(u64, StateMap<STATES>)>,
}
/// A phase, or the reason that the pattern has none.
type Prepared<'a, const STATES: usize> = Result<Arc<Phase<'a, STATES>>, CircuitError>;

impl<'a, const STATES: usize> Phases<'a, STATES> {
    fn new(circuit: &'a SwitchedCircuit<STATES>) -> Self {
        let pieces: usize = circuit.parts.curved.iter().map(|c| c.law.len()).sum();
        let capacity = KEPT + KEPT_PIECE * pieces;
        let bucket_count = (capacity * 2).max(16).next_power_of_two();
        Self {
            circuit,
            keys: Vec::new(),
            known: Vec::new(),
            buckets: vec![0; bucket_count],
            capacity,
            clock: 0,
        }
    }

    fn insert_bucket(&mut self, key: u64, index: usize) {
        let mask = self.buckets.len() - 1;
        let mut pos = (key as usize) & mask;
        while self.buckets[pos] != 0 {
            pos = (pos + 1) & mask;
        }
        self.buckets[pos] = (index + 1) as u32;
    }

    fn rebuild_buckets(&mut self) {
        self.buckets.fill(0);
        let mask = self.buckets.len() - 1;
        for (index, &key) in self.keys.iter().enumerate() {
            let mut pos = (key as usize) & mask;
            while self.buckets[pos] != 0 {
                pos = (pos + 1) & mask;
            }
            self.buckets[pos] = (index + 1) as u32;
        }
    }

    /// Phase of a pattern from the parts of known ones that it shares.
    fn prepare(&self, conduction: &Conduction) -> Prepared<'a, STATES> {
        if conduction.pieces.is_empty() {
            return self.circuit.phase(conduction).map(Arc::new);
        }
        let known = |same: &dyn Fn(&Conduction) -> bool| {
            let mut all = self.known.iter().filter(|k| same(&k.conduction));
            all.find_map(|k| k.phase.as_ref().ok())
        };
        let stored = match known(&|c| c.pieces == conduction.pieces) {
            Some(phase) => phase.stored.clone(),
            None => self.circuit.stored(&conduction.pieces)?,
        };
        let curved = &self.circuit.parts.curved;
        let network = known(&|c| {
            let mut pieces = c.pieces.iter().zip(&conduction.pieces).zip(curved);
            c.switches == conduction.switches
                && c.diodes == conduction.diodes
                && pieces.all(|((a, b), c)| a == b || matches!(c.part, Storage::Capacitor(_)))
        });
        let network = match network {
            Some(phase) => phase.network.clone(),
            None => Arc::new(self.circuit.network(conduction, &stored)?),
        };
        let phase = self.circuit.combine(conduction, stored, network)?;
        Ok(Arc::new(phase))
    }

    fn known(&mut self, conduction: &Conduction) -> &mut Known<'a, STATES> {
        let key = conduction.key();
        self.clock += 1;
        let mask = self.buckets.len() - 1;
        let mut pos = (key as usize) & mask;
        let found = loop {
            let entry = self.buckets[pos];
            if entry == 0 {
                break None;
            }
            let idx = (entry - 1) as usize;
            if self.keys[idx] == key && self.known[idx].conduction == *conduction {
                break Some(idx);
            }
            pos = (pos + 1) & mask;
        };
        let index = found.unwrap_or_else(|| {
            if self.known.len() == self.capacity {
                let oldest = (0..self.known.len()).min_by_key(|&k| self.known[k].used);
                let oldest = oldest.unwrap_or(0);
                self.known.swap_remove(oldest);
                self.keys.swap_remove(oldest);
                self.rebuild_buckets();
            }
            let phase = self.prepare(conduction);
            let idx = self.known.len();
            self.keys.push(key);
            self.known.push(Known {
                conduction: conduction.clone(),
                phase,
                used: 0,
                maps: Vec::new(),
            });
            self.insert_bucket(key, idx);
            idx
        });
        let known = &mut self.known[index];
        known.used = self.clock;
        known
    }

    fn phase(&mut self, conduction: &Conduction) -> Prepared<'a, STATES> {
        self.known(conduction).phase.clone()
    }

    /// Map of `phase`, a phase of this circuit, over a duration that may come again.
    fn map(
        &mut self,
        phase: &Phase<'a, STATES>,
        total: Time,
    ) -> Result<&StateMap<STATES>, CircuitError> {
        let maps = &mut self.known(phase.conduction()).maps;
        let bits = total.into_base().to_bits();
        if let Some(index) = maps.iter().rposition(|(b, _)| *b == bits) {
            maps[index..].rotate_left(1);
        } else {
            let map = phase.flow.over(phase.mode(), total)?;
            if maps.len() == SPANS {
                maps.rotate_left(1);
                maps[SPANS - 1] = (bits, map);
            } else {
                if maps.is_empty() {
                    maps.reserve_exact(SPANS);
                }
                maps.push((bits, map));
            }
        }
        Ok(&maps[maps.len() - 1].1)
    }
}
impl<const STATES: usize> std::fmt::Debug for Phases<'_, STATES> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let patterns = self.known.iter().map(|k| &k.conduction);
        f.debug_list().entries(patterns).finish()
    }
}

#[derive(Clone)]
struct SeenPhases<'a, const STATES: usize>(Vec<Arc<Phase<'a, STATES>>>);

impl<const STATES: usize> std::fmt::Debug for SeenPhases<'_, STATES> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_list()
            .entries(self.0.iter().map(|p| p.conduction()))
            .finish()
    }
}

/// Position of a circuit in time. It keeps the conduction patterns that it met,
/// so carry on with one run instead of starting a new one for each step.
#[derive(Clone, Debug)]
pub struct Run<'a, const STATES: usize> {
    circuit: &'a SwitchedCircuit<STATES>,
    pub(super) state: CircuitState<STATES>,
    /// Largest terms that added up in each state so far.
    pub(super) reach: [f64; STATES],
    /// Rounding error of each state: the largest so far.
    noise: [f64; STATES],
    phases: Phases<'a, STATES>,
    scratch_conduction: Conduction,
    scratch_seen: SeenPhases<'a, STATES>,
    scratch_limited: Vec<usize>,
}

impl<const STATES: usize> SwitchedCircuit<STATES> {
    /// Conduction pattern with the given switches closed, the others open, every
    /// diode blocking and every nonlinear part at zero. A handle names a part by its position, so use only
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
            pieces: self
                .parts
                .curved
                .iter()
                .map(|c| c.law.piece(0.) as u16)
                .collect(),
        }
    }

    /// Put every nonlinear capacitor and inductor of a pattern on the piece of its
    /// curve that holds at `state`. A run does so by itself; use it for a
    /// [`Self::phase`] of your own.
    pub fn place(&self, conduction: &mut Conduction, state: &CircuitState<STATES>) {
        self.place_raw(conduction, &state.values);
    }

    pub(super) fn place_raw(&self, conduction: &mut Conduction, state: &[f64; STATES]) {
        let curves = self.parts.curved.iter().zip(&self.curves);
        for ((curved, axis), piece) in curves.zip(&mut conduction.pieces) {
            let x = axis.at(state);
            let [low, high] = curved.law.ends((*piece).into());
            // A value on a limit may be on either side.
            if !(low <= x && x <= high) {
                *piece = curved.law.piece(x) as u16;
            }
        }
    }

    /// Start a run from a state.
    pub fn run(&self, state: CircuitState<STATES>) -> Result<Run<'_, STATES>, CircuitError> {
        let mut run = Run {
            circuit: self,
            state,
            reach: [0.; STATES],
            noise: [0.; STATES],
            phases: Phases::new(self),
            scratch_conduction: Conduction {
                switches: Vec::with_capacity(self.parts.switches.len()),
                diodes: Vec::with_capacity(self.parts.diodes.len()),
                pieces: Vec::with_capacity(self.parts.curved.len()),
            },
            scratch_seen: SeenPhases(Vec::new()),
            scratch_limited: Vec::new(),
        };
        run.restart(state)?;
        Ok(run)
    }

    /// Run one gate pattern for `duration` and return the final state.
    pub fn advance(
        &self,
        gates: &Conduction,
        state: CircuitState<STATES>,
        duration: Time,
    ) -> Result<CircuitState<STATES>, CircuitError> {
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
    pub fn state(&self) -> &CircuitState<STATES> {
        &self.state
    }

    /// Largest value of each state for twice a stored energy.
    fn largest(&self, twice: f64) -> [f64; STATES] {
        let inverse = &self.circuit.least.metric.inverse;
        std::array::from_fn(|i| (twice * inverse[i][i]).max(0.).sqrt())
    }

    /// Largest value that each state could take with the energy that any one has reached.
    pub(super) fn within_reach(&self) -> [f64; STATES] {
        let inverse = &self.circuit.least.metric.inverse;
        let twice = (0..STATES).map(|i| self.reach[i].powi(2) / inverse[i][i]);
        self.largest(twice.fold(0., f64::max))
    }

    /// Start again from a state.
    pub fn restart(&mut self, state: CircuitState<STATES>) -> Result<(), CircuitError> {
        self.restart_raw(state.values)
    }

    pub(super) fn restart_raw(&mut self, state: [f64; STATES]) -> Result<(), CircuitError> {
        if !state.iter().all(|v| v.is_finite()) {
            return Err(CircuitError::State);
        }
        // No state holds more than the stored energy, whose rounding error comes
        // with a state that was computed before.
        let twice = 2. * self.circuit.stored_energy_raw(&state).into_base();
        let twice = twice.max(self.circuit.square(&state));
        self.state = CircuitState::from_raw(state);
        self.reach = self.largest(twice);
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
        self.follow::<false>(gates, duration, None, |interval, _, _| each(interval))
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
            self.follow::<false>(gates, within, Some(level), |interval, _, _| each(interval))?;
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
        // A coil whose current can only be zero still takes up the rounding of others.
        let coils = &self.reach[self.circuit.tree.len()..];
        let floor = relative::<STATES>() * coils.iter().fold(0_f64, |a, i| a.max(*i));
        phase.network.excess.iter().any(|(w, d)| {
            let size = weighted(w, &self.reach) + d.abs();
            let noise = weighted(w, &self.noise).clamp(LEFT * size, 10. * LEFT * size);
            value(w, *d, &self.state.values).abs() > noise.max(floor)
        })
    }

    /// Compare the state with every condition of a phase. An interrupted current
    /// makes a voltage impulse, whose sign comes first, and moves to the coupled
    /// windings at once, so the other terms are taken after that jump.
    fn fit(&self, phase: &Phase<'_, STATES>, slack: f64) -> Fit {
        let interrupted = self.interrupted(phase);
        let change = phase.correction(&self.state.values);
        let state = std::array::from_fn(|i| self.state.values[i] + change[i]);
        let wrong = phase.guards().find(|guard| {
            if interrupted {
                // The jump of the currents says nothing about the curves, and such a
                // pattern does not hold on any piece.
                if matches!(guard.change, Change::Piece(..)) {
                    return false;
                }
                let impulse = &guard.impulse;
                let y = impulse.at(&self.state.values);
                let noise = weighted(&impulse.weight, &self.noise)
                    + relative::<STATES>() * impulse.terms(&self.state.values);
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
        self.scratch_seen.0.clear();
        loop {
            let phase = match self.phases.phase(conduction) {
                Err(CircuitError::Floating | CircuitError::InterruptedCurrent) => break,
                phase => phase?,
            };
            match self.fit(&phase, 1.) {
                Fit::Good => {
                    self.scratch_seen.0.clear();
                    return Ok(phase);
                }
                Fit::Wrong(change) => conduction.apply(change),
                Fit::Interrupted => break,
            }
            if self
                .scratch_seen
                .0
                .iter()
                .any(|p| p.conduction() == conduction)
            {
                break;
            }
            self.scratch_seen.0.push(phase);
        }
        self.scratch_seen.0.clear();
        self.search(conduction)
    }

    /// Compare the state with every pattern of the diodes and closed limited
    /// switches. When none fits, patterns whose values fail within the rounding of
    /// the event search count, first those whose values also move the right way, then
    /// the closest. The event search corrects the choice as soon as a condition
    /// fails beyond that rounding.
    fn search(&mut self, conduction: &mut Conduction) -> Prepared<'a, STATES> {
        let mut limited = std::mem::take(&mut self.scratch_limited);
        limited.clear();
        for k in 0..conduction.switches.len() {
            if self.circuit.parts.switches[k].value.limit.is_some()
                && conduction.switches[k] != SwitchState::Open
            {
                limited.push(k);
            }
        }
        let result = (|| -> Prepared<'a, STATES> {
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
            // Curved parts that sit on a limit take the side to which they move under
            // each pattern. That choice is unique and found one condition at a time.
            let turns = 1_u32 << conduction.pieces.len().min(8);
            // Whether a pattern fails only for the path of a current, and whether every one
            // leaves some current without a path.
            let (mut interrupted, mut none, mut solved) = (false, true, false);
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
                let mut phase = match self.phases.phase(conduction) {
                    Err(CircuitError::Floating) => continue,
                    Err(CircuitError::InterruptedCurrent) => {
                        interrupted = true;
                        continue;
                    }
                    phase => phase?,
                };
                solved = true;
                let mut fit = self.fit(&phase, 1.);
                for _ in 0..turns {
                    let Fit::Wrong(change @ Change::Piece(..)) = fit else {
                        break;
                    };
                    conduction.apply(change);
                    phase = self.phases.phase(conduction)?;
                    fit = self.fit(&phase, 1.);
                }
                match fit {
                    Fit::Good => return Ok(phase),
                    Fit::Interrupted => interrupted = true,
                    Fit::Wrong(_) => {
                        if self.interrupted(&phase) {
                            continue;
                        }
                        none = false;
                        let worst = phase
                            .guards()
                            .map(|g| {
                                g.output.at(&self.state.values) / g.output.terms(&self.state.values)
                            })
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
                    conduction.copy_from(phase.conduction());
                    Ok(phase)
                }
                None if interrupted => Err(CircuitError::InterruptedCurrent),
                None if !solved => Err(CircuitError::Floating),
                None if none => Err(CircuitError::InterruptedCurrent),
                None => Err(CircuitError::Conduction),
            }
        })();
        self.scratch_limited = limited;
        result
    }

    /// Move through `duration` or to the stop level. Reports each interval with
    /// the way it ended, and returns the elapsed time and whether the level stopped it.
    /// `MAPS` adds the state map of each interval.
    pub(super) fn follow<const MAPS: bool>(
        &mut self,
        gates: &Conduction,
        duration: Time,
        stop: Option<Level>,
        mut each: impl FnMut(Interval<'a, STATES>, End<STATES>, Option<&StateMap<STATES>>),
    ) -> Result<(Time, bool), CircuitError> {
        let mut conduction = std::mem::replace(
            &mut self.scratch_conduction,
            Conduction {
                switches: Vec::new(),
                diodes: Vec::new(),
                pieces: Vec::new(),
            },
        );
        conduction.copy_from(gates);
        let result = self.follow_with::<MAPS>(&mut conduction, duration, stop, &mut each);
        self.scratch_conduction = conduction;
        result
    }

    fn follow_with<const MAPS: bool>(
        &mut self,
        conduction: &mut Conduction,
        duration: Time,
        stop: Option<Level>,
        each: &mut impl FnMut(Interval<'a, STATES>, End<STATES>, Option<&StateMap<STATES>>),
    ) -> Result<(Time, bool), CircuitError> {
        self.circuit.place_raw(conduction, &self.state.values);
        let mut left = duration;
        // Side of the stop level, zero until the output leaves it.
        let mut side = 0.;
        let mut stalled = 0;
        let mut recent = 0_f64;
        let min_step = f64::EPSILON * duration.into_base();
        let pieces: usize = self.circuit.parts.curved.iter().map(|c| c.law.len()).sum();
        for _ in 0..MAX_EVENTS * (pieces as u64).max(1) {
            let phase = self.settle(conduction)?;
            let change = phase.correction(&self.state.values);
            let start: [f64; STATES] = std::array::from_fn(|i| self.state.values[i] + change[i]);
            let mode = phase.mode();
            let metric = &phase.stored.metric;
            let ladder = phase.flow.ladder(mode, left)?;
            let departure = mode.depart(metric, &start);
            let find = |probe: &Probe<STATES>, side: f64, within: Time| {
                if LinearMode::stays(&departure, probe, side, within) {
                    return Ok((None, side));
                }
                mode.passive_crossing(&ladder, metric, &departure, probe, side, within)
            };
            // The first event among the guards and the stop level.
            let mut first: Option<(Time, Sized<STATES>, Option<Change>)> = None;
            let mut stopped = false;
            let level = stop.map(|level| phase.distance(level)).transpose()?;
            let level = level.map(|l| (l, l.probe(mode, &phase.stored, &phase.network.excess)));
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
                for (guard, probe) in phase.guards().zip(&phase.probes) {
                    let within = first.map_or(stretch, |f| f.0);
                    if let (Some(t), _) = find(probe, -1., within)? {
                        first = Some((t, guard.output, Some(guard.change)));
                    }
                }
                if let Some((output, probe)) = &level {
                    let within = first.map_or(stretch, |f| f.0);
                    let (crossed, last) = find(probe, entered, within)?;
                    side = last;
                    if let Some(t) = crossed {
                        first = Some((t, *output, None));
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
            let relative = mode.noise(time).max(relative::<STATES>());
            for (i, terms) in mode.terms(&ladder, &start, time).into_iter().enumerate() {
                self.reach[i] = self.reach[i].max(terms);
                self.noise[i] = self.noise[i].max(relative * terms);
            }
            self.state = CircuitState::from_raw(phase.flow.state(mode, &start, time)?);
            left = Time::from_base((left - time).into_base().max(0.));
            if let (Some((output, _)), false) = (&level, stopped) {
                let y = output.at(&self.state.values);
                let noise = weighted(&output.weight, &self.noise)
                    + 4. * relative * output.terms(&self.state.values);
                if y.abs() > noise {
                    side = y.signum();
                } else if side != 0. && first.is_some() {
                    // The event that ended the interval sits on the level itself.
                    stopped = true;
                }
            }
            let end = first.map_or(End::Time, |f| End::Event(f.1.weight));
            let once;
            let map = match (MAPS, end) {
                (false, _) => None,
                (true, End::Time) => Some(self.phases.map(&phase, time)?),
                (true, End::Event(_)) => {
                    once = phase.flow.over(mode, time)?;
                    Some(&once)
                }
            };
            let interval = Interval {
                phase: phase.clone(),
                start: CircuitState::from_raw(start),
                duration: time,
            };
            each(interval, end, map);
            match first {
                None => return Ok((duration, false)),
                // The condition that ended the interval has failed, also when rounding
                // leaves its value on the old side. Otherwise a current that just
                // stopped would go on for more empty intervals.
                Some((_, _, Some(change))) => conduction.apply(change),
                Some(_) => {}
            }
            if stopped {
                return Ok((duration - left, true));
            }
            stalled = if time.into_base() > min_step {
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
