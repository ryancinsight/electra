//! Runs of a gate pattern with one thing that goes wrong.
use super::{
    super::{
        CircuitError, CircuitState, Interval, Level, Node, Phase, Resistor, Switch,
        SwitchedCircuit, SwitchedNetlist,
        phase::{Row, value},
    },
    Device, Edge, Stress, Timeline, Watch,
    stress::follow,
};
use crate::{
    Dimensionless, ElectricalImpedance,
    transient::{Instant, ModeError, Time},
};
use std::sync::Arc;

/// What goes wrong. An edge is given by its place in [`Timeline::edges`].
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Fault {
    /// Nothing: the reference case.
    None,
    /// Every edge of some switches comes later, or earlier for a negative time: the fixed
    /// mismatch of one board. The state at time zero is that of the pattern without it.
    Delays(Vec<(Switch, Time)>),
    /// One edge comes later or earlier. A pulse that vanishes by it is lost, and two pulses
    /// whose pause vanishes become one. Keep the time below the shortest pause and pulse
    /// together: an edge does not pass a whole pulse beside it.
    Shift {
        /// The edge.
        edge: usize,
        /// Later by this.
        by: Time,
    },
    /// One pulse does not come.
    Lost {
        /// The edge that would turn the switch on.
        edge: usize,
    },
    /// A gate stays on or off. The interlock sees it.
    Stuck {
        /// The switch.
        switch: Switch,
        /// It stays on.
        on: bool,
        /// Since this instant.
        from: Instant,
    },
    /// A transistor has failed as a short circuit with the resistance of its channel. Its
    /// gate shows nothing, and the current of its own device no longer counts.
    Shorted {
        /// The switch.
        switch: Switch,
        /// Since this instant.
        from: Instant,
    },
    /// Two nodes are joined from an instant on: a shorted load or cable, or a bridge between
    /// two conductors.
    Bridged {
        /// The nodes.
        nodes: [Node; 2],
        /// Resistance of the bridge.
        through: ElectricalImpedance,
        /// Since this instant.
        from: Instant,
    },
    /// A connection opens: a lead, a connector or a fuse, given by the resistor that stands
    /// for it. The gap lies at its second end. A coil that loses its path this way ends the
    /// run with [`CircuitError::InterruptedCurrent`].
    Broken {
        /// The connection.
        resistor: Resistor,
        /// Since this instant.
        from: Instant,
    },
    /// Some gates go low and stay there whatever the pattern and the stop plan ask: a driver
    /// that loses its supply or its command pulls its outputs down.
    Dropped {
        /// Switches of that driver.
        switches: Vec<Switch>,
        /// Since this instant.
        from: Instant,
    },
    /// The controller stops at an arbitrary instant.
    Stop {
        /// The instant.
        at: Instant,
    },
}

/// Share of the resistance of a connection that the switch at its gap has until a
/// [`Fault::Broken`] opens it.
const GAP: f64 = 1e-6;

/// Comparator that the controller reads: the condition has to hold at some instant from
/// `from` to `until`. With both equal, it has to hold then. The end lies after time zero and
/// within the run.
#[derive(Clone, Copy, Debug)]
pub struct Check {
    /// Start of the look.
    pub from: Instant,
    /// End of the look, at which the controller decides.
    pub until: Instant,
    /// Threshold.
    pub level: Level,
    /// The voltage or current has to be above the threshold, else below it.
    pub above: bool,
}

/// Condition for a gate to turn on, read at the driver itself: a half bridge that closes
/// only when the node has come close to its level.
#[derive(Clone, Copy, Debug)]
pub struct Permit {
    /// The switch.
    pub switch: Switch,
    /// Threshold.
    pub level: Level,
    /// The voltage or current has to be above the threshold, else below it. If it is not when
    /// the gate would turn on, the whole pulse is left out.
    pub above: bool,
}

/// Why and when the controller leaves the pattern.
#[derive(Clone, Copy, Debug)]
pub struct Trip<'a> {
    /// The check that failed. `None` for [`Fault::Stop`].
    pub check: Option<usize>,
    /// Instant at which the gates can change.
    pub at: Instant,
    /// Switches whose gates are on then.
    pub closed: &'a [Switch],
}

/// Gate states after a [`Trip`], each with a relative elapsed delay after the trip.
pub type Stop<'a> = dyn Fn(Trip<'_>) -> Vec<(Time, Vec<Switch>)> + Sync + 'a;

/// What stands between a fault and the devices.
#[derive(Clone, Copy, Default)]
pub struct Protection<'a> {
    /// Sets of switches that the logic at the driver keeps from closing together, usually
    /// from [`SwitchedNetlist::shorts`]. The last one of a set waits.
    pub interlock: &'a [Vec<Switch>],
    /// Time for which another switch of the set has to be off before the last one closes.
    pub dead: Time,
    /// Conditions for single gates.
    pub permits: &'a [Permit],
    /// Comparators, for the instants of the pattern without a fault.
    pub checks: &'a [Check],
    /// Time from a failed check to the gates.
    pub delay: Time,
    /// Gate states after a trip. Without it every switch opens.
    pub stop: Option<&'a Stop<'a>>,
}
impl std::fmt::Debug for Protection<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Protection")
            .field("interlock", &self.interlock)
            .field("dead", &self.dead)
            .field("permits", &self.permits)
            .field("checks", &self.checks)
            .field("delay", &self.delay)
            .field("stop", &self.stop.is_some())
            .finish()
    }
}

/// Result of one fault.
#[derive(Clone, Debug, PartialEq)]
pub struct Case {
    /// What went wrong.
    pub fault: Fault,
    /// Largest values on the devices of the campaign, in their order.
    pub stress: Vec<Stress>,
    /// First check that failed.
    pub check: Option<usize>,
    /// Instant at which the gates left the pattern.
    pub stopped: Option<Instant>,
    /// The run ended early, and the other values are those until then.
    /// [`CircuitError::InterruptedCurrent`] is a result of its own: a coil was left without a
    /// path.
    pub error: Option<CircuitError>,
}

/// The device and the case with its largest voltage and its largest current.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Worst {
    /// Place of the device in the campaign.
    pub device: usize,
    /// Case with the largest voltage.
    pub voltage: usize,
    /// Case with the largest current.
    pub current: usize,
}

/// Results of a campaign.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Report {
    /// One entry for each fault, in the given order.
    pub cases: Vec<Case>,
}
impl Report {
    /// Worst cases of each device. Empty without a case.
    #[must_use]
    pub fn worst(&self) -> Vec<Worst> {
        let devices = self.cases.first().map_or(0, |c| c.stress.len());
        let most = |device: usize, of: fn(&Stress) -> f64| {
            let size = |case: &usize| of(&self.cases[*case].stress[device]);
            let cases = 0..self.cases.len();
            // The first of equal ones.
            cases.rev().max_by(|a, b| size(a).total_cmp(&size(b)))
        };
        (0..devices)
            .filter_map(|device| {
                Some(Worst {
                    device,
                    voltage: most(device, |s| s.voltage.into_base())?,
                    current: most(device, |s| s.current.into_base())?,
                })
            })
            .collect()
    }

    /// Case and device of every value above a rating.
    #[must_use]
    pub fn beyond(&self, devices: &[Device]) -> Vec<(usize, usize)> {
        let over = |case: usize| {
            let pairs = self.cases[case].stress.iter().zip(devices).enumerate();
            pairs.filter_map(move |(k, (s, d))| (!s.within(&d.rating)).then_some((case, k)))
        };
        (0..self.cases.len()).flat_map(over).collect()
    }
}

/// Everything that stays the same from fault to fault.
#[derive(Clone, Copy, Debug)]
pub struct Campaign<'a> {
    /// The circuit.
    pub net: &'a SwitchedNetlist,
    /// Its gate pattern. It starts at time zero.
    pub gates: &'a Timeline,
    /// Devices to watch.
    pub devices: &'a [Device],
    /// Checks and what follows from them.
    pub protection: Protection<'a>,
    /// Step of the [`Watch`].
    pub step: Time,
    /// Length of each run. The gates of the pattern stay as they are after its end.
    pub length: Time,
}

/// Logic of the gates in one case.
struct Gates<'a> {
    protection: Protection<'a>,
    /// What the pattern asks for.
    command: Vec<bool>,
    /// What the gates do.
    on: Vec<bool>,
    /// Instant at which each gate turned off.
    off: Vec<Time>,
    /// Gates that do not follow, with their state and since when.
    stuck: Vec<(usize, bool, Time)>,
}
impl Gates<'_> {
    /// Bring the gates up to date. Returns the next instant at which a waiting one can turn on.
    /// `permitted` tells whether the condition of a gate holds.
    fn update(
        &mut self,
        now: Time,
        permitted: impl Fn(usize) -> Result<bool, CircuitError>,
    ) -> Result<Option<Time>, CircuitError> {
        let want: Vec<bool> = (0..self.command.len())
            .map(|k| {
                let own = |s: &&(usize, bool, Time)| s.0 == k && s.2 <= now;
                self.stuck.iter().find(own).map_or(self.command[k], |s| s.1)
            })
            .collect();
        for (k, want) in want.iter().enumerate() {
            if self.on[k] && !want {
                self.on[k] = false;
                self.off[k] = now;
            }
        }
        let mut wake: Option<Time> = None;
        for (k, want) in want.iter().enumerate() {
            if self.on[k] || !want {
                continue;
            }
            // The set is free once one of its other gates has been off for the dead time.
            let free = |set: &Vec<Switch>| {
                let others = set.iter().filter(|s| s.0 != k);
                others
                    .filter(|s| !self.on[s.0])
                    .map(|s| self.off[s.0] + self.protection.dead)
                    .min_by(|a, b| a.into_base().total_cmp(&b.into_base()))
            };
            let sets = self.protection.interlock.iter();
            let sets = sets.filter(|set| set.iter().any(|s| s.0 == k));
            let mut ready = Some(now);
            for set in sets {
                ready = match (ready, free(set)) {
                    (Some(a), Some(b)) => Some(a.max(b)),
                    _ => None,
                };
            }
            match ready {
                Some(at) if at <= now => {
                    self.on[k] = permitted(k)?;
                    // A refused pulse does not come later.
                    self.command[k] &= self.on[k];
                }
                Some(at) => wake = Some(wake.map_or(at, |w| w.min(at))),
                None => {}
            }
        }
        Ok(wake)
    }

    fn closed(&self) -> Vec<Switch> {
        let all = self.on.iter().enumerate();
        all.filter(|(_, on)| **on).map(|(k, _)| Switch(k)).collect()
    }
}

impl Campaign<'_> {
    /// Every single fault of the edges from `span[0]` to `span[1]`: each edge moved by each
    /// of `shifts`, each pulse lost, and each switch stuck off, stuck on and shorted since the
    /// start of each of its pulses. A switch that is always on has no edge and is left out.
    #[must_use]
    pub fn single_faults(&self, span: [Time; 2], shifts: &[Time]) -> Vec<Fault> {
        let mut faults = Vec::new();
        for (edge, e) in self.gates.edges().iter().enumerate() {
            // An edge after the end of the run does nothing in it.
            if !(span[0] <= e.at && e.at < span[1].min(self.length)) {
                continue;
            }
            faults.extend(shifts.iter().map(|&by| Fault::Shift { edge, by }));
            if e.on {
                let switch = e.switch;
                faults.push(Fault::Lost { edge });
                // The edges of a timeline are finite.
                let Ok(from) = Instant::new(e.at) else {
                    continue;
                };
                faults.extend([false, true].map(|on| Fault::Stuck { switch, on, from }));
                faults.push(Fault::Shorted { switch, from });
            }
        }
        faults
    }

    /// Stops at `count` even instants of a span.
    #[must_use]
    pub fn stops(&self, span: [Instant; 2], count: u32) -> Vec<Fault> {
        let [first, last] = span.map(|at| at.into_time().into_base());
        let at = |k: u32| {
            // Each term is finite, also for a span that has no finite length.
            let share = f64::from(k) / f64::from(count.max(1));
            Instant::new(Time::from_base(first * (1. - share) + last * share))
        };
        let stop = |k| at(k).ok().map(|at| Fault::Stop { at });
        (0..count).filter_map(stop).collect()
    }

    /// Edges that reach the logic under a fault.
    fn commands(&self, fault: &Fault) -> Result<Vec<Edge>, CircuitError> {
        let mut edges = self.gates.edges();
        // The other edge of a pulse.
        let partner = |edges: &[Edge], edge: usize| {
            let same = |k: &usize| edges[*k].switch == edges[edge].switch;
            if edges[edge].on {
                (edge + 1..edges.len()).find(same)
            } else {
                (0..edge).rev().find(same)
            }
        };
        let drop = |edges: &mut Vec<Edge>, pair: [Option<usize>; 2]| {
            let mut index = 0;
            edges.retain(|_| {
                index += 1;
                !pair.contains(&Some(index - 1))
            });
        };
        match fault {
            Fault::Delays(delays) => {
                if delays.iter().any(|(s, _)| s.0 >= self.net.switches.len()) {
                    return Err(CircuitError::Connection);
                }
                if delays.iter().any(|(_, dt)| !dt.into_base().is_finite()) {
                    return Err(CircuitError::Mode(ModeError::Interval));
                }
                let zero = Time::default();
                let mut shifted_edges = Vec::with_capacity(edges.len());
                for mut edge in edges {
                    let own = delays.iter().filter(|d| d.0 == edge.switch);
                    let shifted = own.fold(edge.at, |at, d| at + d.1);
                    if !shifted.into_base().is_finite() {
                        return Err(CircuitError::Mode(ModeError::Interval));
                    }
                    // Preserve the t = 0 state of the pattern without the fault: an edge that
                    // originally lay after t = 0 and was shifted across t = 0 must not alter t = 0.
                    if edge.at > zero && shifted <= zero {
                        continue;
                    }
                    edge.at = shifted;
                    shifted_edges.push(edge);
                }
                edges = shifted_edges;
            }
            Fault::Shift { edge, by } => {
                if *edge >= edges.len() || !by.into_base().is_finite() {
                    return Err(CircuitError::Mode(ModeError::Interval));
                }
                let zero = Time::default();
                let orig = edges[*edge].at;
                let other = partner(&edges, *edge);
                let (at, on) = (orig + *by, edges[*edge].on);
                if !at.into_base().is_finite() {
                    return Err(CircuitError::Mode(ModeError::Interval));
                }
                // The edge on the far side of the pause beside it.
                let same = |k: &usize| edges[*k].switch == edges[*edge].switch;
                let pause = if on {
                    (0..*edge).rev().find(same)
                } else {
                    (*edge + 1..edges.len()).find(same)
                };
                let past = |other: Option<usize>, before: bool| {
                    other.is_some_and(|k| {
                        if before {
                            at <= edges[k].at
                        } else {
                            at >= edges[k].at
                        }
                    })
                };
                if past(other, !on) {
                    drop(&mut edges, [Some(*edge), other]);
                } else if past(pause, on) {
                    drop(&mut edges, [Some(*edge), pause]);
                } else if orig > zero && at <= zero {
                    // Preserve the t = 0 state of the pattern without the fault: an edge that
                    // originally lay after t = 0 and was shifted across t = 0 must not alter t = 0.
                    drop(&mut edges, [Some(*edge), None]);
                } else {
                    edges[*edge].at = at;
                }
            }
            Fault::Lost { edge } => {
                if *edge >= edges.len() {
                    return Err(CircuitError::Mode(ModeError::Interval));
                }
                let other = partner(&edges, *edge);
                drop(&mut edges, [Some(*edge), other]);
            }
            _ => {}
        }
        edges.sort_by(|a, b| {
            a.at.into_base()
                .total_cmp(&b.at.into_base())
                .then(a.on.cmp(&b.on))
        });
        Ok(edges)
    }

    /// Run every fault from the same state at time zero, usually that of
    /// [`SwitchedCircuit::periodic`] with [`Timeline::steps`]. Give parts of a long list to
    /// several threads and join the reports.
    ///
    /// A fault that starts at an instant of its own, such as [`Fault::Shorted`], has to start
    /// before the end of the run and name parts of this netlist. Anything else is an error, since
    /// it would pass for a fault without effect.
    pub fn run<const STATES: usize>(
        &self,
        start: CircuitState<STATES>,
        faults: impl IntoIterator<Item = Fault>,
    ) -> Result<Report, CircuitError> {
        let circuit = self.net.clone().prepare::<STATES>()?;
        self.validate()?;
        let mut cases = Vec::new();
        for fault in faults {
            cases.push(match self.beside(&fault)? {
                Some(net) => self.case(&net.prepare::<STATES>()?, start, fault)?,
                None => self.case(&circuit, start, fault)?,
            });
        }
        Ok(Report { cases })
    }

    /// The netlist with one more plain switch at the place of a failed part, for the faults
    /// that change the circuit.
    fn beside(&self, fault: &Fault) -> Result<Option<SwitchedNetlist>, CircuitError> {
        let missing = CircuitError::Connection;
        let mut net;
        match *fault {
            Fault::Shorted { switch, .. } => {
                let mut own = *self.net.switches.get(switch.0).ok_or(missing)?;
                net = self.net.clone();
                own.value.limit = None;
                net.switches.push(own);
            }
            Fault::Bridged {
                nodes: [a, b],
                through,
                ..
            } => {
                net = self.net.clone();
                net.switch(a, b, through)?;
            }
            Fault::Broken { resistor, .. } => {
                net = self.net.clone();
                // A node in the connection, and a switch from there to its second end.
                let gap = net.node();
                let own = net.resistors.get_mut(resistor.0).ok_or(missing)?;
                let whole = own.value.reciprocal();
                let share = |by: f64| whole * Dimensionless::from_base(by);
                let end = std::mem::replace(&mut own.ends[1], gap.0);
                own.value = share(1. - GAP).reciprocal();
                let on = share(GAP);
                net.switch(gap, Node(end), on)?;
            }
            _ => return Ok(None),
        }
        Ok(Some(net))
    }

    /// Refuse switches of another netlist and checks that a run does not decide.
    fn validate(&self) -> Result<(), CircuitError> {
        let windows = self.gates.windows().iter().map(|w| w.switch);
        let sets = self.protection.interlock.iter().flatten().copied();
        let permits = self.protection.permits.iter().map(|p| p.switch);
        let mut switches = windows.chain(sets).chain(permits);
        if !switches.all(|s| s.0 < self.net.switches.len()) {
            return Err(CircuitError::Connection);
        }
        let zero = Time::default();
        let len = self.length.into_base();
        let step = self.step.into_base();
        let dead = self.protection.dead.into_base();
        let delay = self.protection.delay.into_base();
        if !(len.is_finite()
            && len > 0.
            && step.is_finite()
            && step > 0.
            && dead.is_finite()
            && dead >= 0.
            && delay.is_finite()
            && delay >= 0.)
        {
            return Err(CircuitError::Mode(ModeError::Interval));
        }
        let decided = |c: &Check| {
            let from = c.from.into_time();
            let until = c.until.into_time();
            zero <= from && from <= until && zero < until && until <= self.length
        };
        if self.protection.checks.iter().all(decided) {
            Ok(())
        } else {
            Err(CircuitError::Mode(ModeError::Interval))
        }
    }

    fn case<const STATES: usize>(
        &self,
        circuit: &SwitchedCircuit<STATES>,
        start: CircuitState<STATES>,
        fault: Fault,
    ) -> Result<Case, CircuitError> {
        let count = self.net.switches.len();
        let zero = Time::default();
        let mut gates = Gates {
            protection: self.protection,
            command: vec![false; count],
            on: vec![false; count],
            off: vec![Time::from_base(f64::NEG_INFINITY); count],
            stuck: match &fault {
                Fault::Stuck { switch, on, from } => vec![(switch.0, *on, from.into_time())],
                Fault::Dropped { switches, from } => {
                    let from = from.into_time();
                    switches.iter().map(|s| (s.0, false, from)).collect()
                }
                _ => Vec::new(),
            },
        };
        let named = match &fault {
            Fault::Stuck { switch, .. } => std::slice::from_ref(switch),
            Fault::Dropped { switches, .. } if switches.is_empty() => {
                return Err(CircuitError::Connection);
            }
            Fault::Dropped { switches, .. } => switches,
            _ => &[],
        };
        if named.iter().any(|s| s.0 >= count) {
            return Err(CircuitError::Connection);
        }
        for switch in self.gates.closed(zero) {
            gates.command[switch.0] = true;
        }
        let onset = match fault {
            Fault::Stuck { from, .. }
            | Fault::Shorted { from, .. }
            | Fault::Bridged { from, .. }
            | Fault::Broken { from, .. }
            | Fault::Dropped { from, .. } => Some(from.into_time()),
            Fault::Stop { at } => Some(at.into_time()),
            _ => None,
        };
        // A fault after the end of the run would pass for one that does no harm.
        // A controller stop before t = 0 would corrupt relative shutdown-plan timing.
        let within = |from: &Time| from.into_base().is_finite() && *from < self.length;
        if onset.as_ref().is_some_and(|from| !within(from))
            || matches!(fault, Fault::Stop { at } if at.into_time() < zero)
        {
            return Err(CircuitError::Mode(ModeError::Interval));
        }
        // State of the switch that [`Self::beside`] adds, after the onset.
        let added = match fault {
            Fault::Shorted { .. } | Fault::Bridged { .. } => Some(true),
            Fault::Broken { .. } => Some(false),
            _ => None,
        };
        let mut commands = self.commands(&fault)?.into_iter().peekable();
        let mut plan: Vec<(Time, Vec<Switch>)> = Vec::new();
        let mut trip: Option<(Option<usize>, Time)> = match fault {
            Fault::Stop { at } => Some((None, at.into_time())),
            _ => None,
        };
        let mut done = Case {
            fault: fault.clone(),
            stress: Vec::new(),
            check: None,
            stopped: None,
            error: None,
        };
        // Whether the condition of each check has held.
        let mut held = vec![false; self.protection.checks.len()];
        let mut watch = Watch::new(self.devices, self.step);
        let mut run = circuit.run(start)?;
        // Phase before the present instant.
        let mut last: Option<Arc<Phase<'_, STATES>>> = None;
        let mut now = zero;
        loop {
            // What happens at this instant.
            while let Some(edge) = commands.next_if(|e| e.at <= now) {
                gates.command[edge.switch.0] = edge.on;
            }
            if let Some((check, at)) = trip
                && at <= now
                && done.stopped.is_none()
            {
                let Ok(at_instant) = Instant::new(at) else {
                    done.error = Some(CircuitError::Mode(ModeError::Interval));
                    break;
                };
                let closed = gates.closed();
                let trip = Trip {
                    check,
                    at: at_instant,
                    closed: &closed,
                };
                let stop = self.protection.stop;
                plan = stop.map_or_else(|| vec![(zero, Vec::new())], |stop| stop(trip));
                if !plan.iter().all(|(delay, _)| {
                    let d = delay.into_base();
                    d.is_finite() && d >= 0.
                }) {
                    done.error = Some(CircuitError::Mode(ModeError::Interval));
                    break;
                }
                plan.sort_by(|a, b| b.0.into_base().total_cmp(&a.0.into_base()));
                done.stopped = Some(at_instant);
                commands = Vec::new().into_iter().peekable();
            }
            if let Some(stopped) = done.stopped {
                let stopped_t = stopped.into_time();
                while plan.last().is_some_and(|step| stopped_t + step.0 <= now) {
                    if let Some((_, closed)) = plan.pop() {
                        for (k, on) in gates.command.iter_mut().enumerate() {
                            *on = closed.contains(&Switch(k));
                        }
                    }
                }
            }
            let update = gates.update(now, |k| {
                let own = |p: &&Permit| p.switch.0 == k;
                let Some(phase) = &last else { return Ok(true) };
                self.protection
                    .permits
                    .iter()
                    .filter(own)
                    .try_fold(true, |all, permit| {
                        let (weight, offset) = distance(permit.level, permit.above, phase)?;
                        Ok(all && value(&weight, offset, &run.state().values) >= 0.)
                    })
            });
            let wake = match update {
                Ok(wake) => wake,
                Err(error) => {
                    done.error = Some(error);
                    break;
                }
            };
            if now >= self.length {
                break;
            }
            // The next instant at which something happens.
            let checks = self.protection.checks.iter();
            let marks = checks.flat_map(|c| [c.from.into_time(), c.until.into_time()]);
            let next = commands
                .peek()
                .map(|e| e.at)
                .into_iter()
                .chain(trip.map(|t| t.1))
                .chain(
                    plan.last()
                        .and_then(|p| Some(done.stopped?.into_time() + p.0)),
                )
                .chain(wake)
                .chain(onset)
                .chain(marks)
                .filter(|t| *t > now)
                .fold(self.length, Time::min);
            let mut closed = gates.closed();
            if added.is_some_and(|after| after == onset.is_some_and(|from| from <= now)) {
                closed.push(Switch(count));
            }
            let conduction = circuit.gates(&closed);
            let mut result = Ok(());
            let checks = self.protection.checks;
            let ended = run.advance(&conduction, next - now, |interval| {
                last = Some(interval.phase.clone());
                let mut both = || {
                    watch.add(&interval)?;
                    for (check, held) in checks.iter().zip(&mut held) {
                        let from = check.from.into_time();
                        let until = check.until.into_time();
                        let looks = from <= now && next <= until;
                        let decides = from == until && next == until;
                        if looks && !*held {
                            *held = met(check, &interval, self.step)?;
                        } else if decides {
                            *held = met_at_end(check, &interval)?;
                        }
                    }
                    Ok(())
                };
                if result.is_ok() {
                    result = both();
                }
            });
            if let Err(error) = result.and(ended) {
                done.error = Some(error);
                break;
            }
            now = next;
            let failed = checks
                .iter()
                .zip(&held)
                .position(|(c, held)| c.until.into_time() == now && !held);
            if let (Some(k), None) = (failed, trip) {
                trip = Some((Some(k), now + self.protection.delay));
                done.check = Some(k);
            }
        }
        done.stress = watch.stress().to_vec();
        Ok(done)
    }
}

/// Distance of a voltage or current on the wanted side of a threshold.
fn distance<const STATES: usize>(
    level: Level,
    above: bool,
    phase: &Phase<'_, STATES>,
) -> Result<Row<STATES>, CircuitError> {
    let sign = if above { 1. } else { -1. };
    let (weight, offset) = match level {
        Level::Voltage(from, to, level) => {
            let output = phase.voltage(from, to)?;
            (*output.weight(), output.offset() - level.into_base())
        }
        Level::Current(part, level) => {
            let output = phase.current(part)?;
            (*output.weight(), output.offset() - level.into_base())
        }
    };
    Ok((weight.map(|w| sign * w), sign * offset))
}

/// Whether the condition of a check holds at the end of an interval.
fn met_at_end<const STATES: usize>(
    check: &Check,
    interval: &Interval<'_, STATES>,
) -> Result<bool, CircuitError> {
    let (weight, offset) = distance(check.level, check.above, &interval.phase)?;
    Ok(value(&weight, offset, &interval.state(interval.duration)?.values) >= 0.)
}

/// Whether the condition of a check holds at some instant of an interval.
fn met<const STATES: usize>(
    check: &Check,
    interval: &Interval<'_, STATES>,
    step: Time,
) -> Result<bool, CircuitError> {
    let mut met = false;
    let output = distance(check.level, check.above, &interval.phase)?;
    follow(interval, &[output], step, |_, piece| {
        met |= piece.extremes()[1] >= 0.;
    })?;
    Ok(met)
}
