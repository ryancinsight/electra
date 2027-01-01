//! The events of a circuit in their order.
use crate::{
    Drive, Level, Logic, LogicError, Net,
    block::Order,
    netlist::{Kind, Part},
    ticks::{Ticks, ticks, time},
};
use aequitas::systems::si::quantities::Time;
use std::collections::{BTreeMap, VecDeque};

/// Rounds without time after which a circuit counts as one that never settles.
const ROUNDS: usize = 10_000;

/// Time of a flip-flop that the data have violated.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Check {
    /// The data changed too short before the edge of the clock.
    Setup,
    /// The data changed too soon after the edge of the clock.
    Hold,
}

/// Edge of a clock at which the data of a flip-flop were not steady for long enough.
#[derive(Clone, Debug, PartialEq)]
pub struct Violation {
    /// Name of the flip-flop.
    pub part: String,
    /// Which time is too short.
    pub check: Check,
    /// When it showed: the edge of the clock, or the change of the data after it.
    pub time: Time,
    /// What is missing.
    pub missing: Time,
}

#[derive(Clone, Copy)]
enum Target {
    /// Driver, and the number of its order.
    Driver(usize, u64),
    Part(usize),
}

/// Order of a driver that is still to come.
#[derive(Clone, Copy)]
struct Pending {
    at: Ticks,
    level: Level,
    /// Number of its event. An event without its order here has been dropped.
    event: u64,
}

/// Run of a [`Logic`].
pub struct Simulation {
    logic: Logic,
    now: Ticks,
    started: bool,
    levels: Vec<Level>,
    driven: Vec<Level>,
    /// Drivers of net `n`: `onto[starts[n]..starts[n + 1]]`.
    onto: Vec<usize>,
    starts: Vec<usize>,
    /// Parts that read net `n`, in the same way.
    readers: Vec<usize>,
    reads: Vec<usize>,
    pending: Vec<VecDeque<Pending>>,
    /// Clock or stimulus that a driver belongs to.
    sources: Vec<Option<usize>>,
    /// Events by their time. Those of one time act together, in any order.
    events: BTreeMap<Ticks, Vec<Target>>,
    /// Memory of past events for new ones.
    spare: Vec<Vec<Target>>,
    count: u64,
    pub(crate) waves: Vec<Vec<(Ticks, Level)>>,
    /// Nets whose whole wave is kept. Of the others the last change is.
    pub(crate) watched: Vec<bool>,
    violations: Vec<Violation>,
    /// Nets that changed at this instant, and parts to look at in this round, each once.
    touched: Vec<usize>,
    dirty: Vec<usize>,
    is_touched: Vec<bool>,
    is_dirty: Vec<bool>,
    orders: Vec<Order>,
    inputs: Vec<Level>,
}

/// For each of `count` keys the values that come with it, one after the other, and where they
/// start.
fn grouped(count: usize, pairs: &[(usize, usize)]) -> (Vec<usize>, Vec<usize>) {
    let mut starts = vec![0; count + 1];
    for (key, _) in pairs {
        starts[key + 1] += 1;
    }
    for at in 0..count {
        starts[at + 1] += starts[at];
    }
    let mut next = starts.clone();
    let mut values = vec![0; pairs.len()];
    for (key, value) in pairs {
        values[next[*key]] = *value;
        next[*key] += 1;
    }
    (values, starts)
}

impl Simulation {
    /// Start at time zero. Every net is unknown until its drivers have a level.
    #[must_use]
    pub fn new(logic: Logic) -> Self {
        let nets = logic.names.len();
        let onto: Vec<_> = logic
            .drivers
            .iter()
            .enumerate()
            .map(|(driver, net)| (*net, driver))
            .collect();
        let (onto, starts) = grouped(nets, &onto);
        let mut reading: Vec<(usize, usize)> = Vec::new();
        for (at, part) in logic.parts.iter().enumerate() {
            for (place, net) in part.inputs.iter().enumerate() {
                if !part.inputs[..place].contains(net) {
                    reading.push((*net, at));
                }
            }
        }
        let (readers, reads) = grouped(nets, &reading);
        let (drivers, parts) = (logic.drivers.len(), logic.parts.len());
        let mut sources = vec![None; drivers];
        for (at, part) in logic.parts.iter().enumerate() {
            if matches!(part.kind, Kind::Source { .. }) {
                sources[part.driver] = Some(at);
            }
        }
        Self {
            now: 0,
            started: false,
            levels: vec![Level::Unknown; nets],
            driven: vec![Level::Unknown; drivers],
            onto,
            starts,
            readers,
            reads,
            pending: (0..drivers).map(|_| VecDeque::new()).collect(),
            sources,
            events: BTreeMap::new(),
            spare: Vec::new(),
            count: 0,
            waves: vec![Vec::new(); nets],
            watched: vec![true; nets],
            violations: Vec::new(),
            touched: Vec::with_capacity(nets),
            dirty: Vec::with_capacity(parts),
            is_touched: vec![false; nets],
            is_dirty: vec![false; parts],
            orders: Vec::new(),
            inputs: Vec::new(),
            logic,
        }
    }

    /// Start at time zero and keep only the waves of these nets, so that a long run of a large
    /// circuit needs little memory. Of any other net only the last change is known.
    #[must_use]
    pub fn watching(logic: Logic, nets: &[Net]) -> Self {
        let mut simulation = Self::new(logic);
        simulation.watched.fill(false);
        for net in nets {
            simulation.watched[net.0] = true;
        }
        simulation
    }

    /// Present time.
    #[must_use]
    pub fn now(&self) -> Time {
        time(self.now)
    }

    /// Present level of a net.
    #[must_use]
    pub fn level(&self, net: Net) -> Level {
        self.levels[net.0]
    }

    /// Number on these nets, the lowest bit first. `None` if a level is not low or high, or for more
    /// than 64 nets.
    #[must_use]
    pub fn number(&self, nets: &[Net]) -> Option<u64> {
        if nets.len() > 64 {
            return None;
        }
        nets.iter().rev().try_fold(0, |number, net| {
            let bit = self.level(*net).known()?;
            Some(number << 1 | u64::from(bit))
        })
    }

    /// Violated times of flip-flops so far.
    #[must_use]
    pub fn violations(&self) -> &[Violation] {
        &self.violations
    }

    pub(crate) fn names(&self) -> &[String] {
        &self.logic.names
    }

    /// Bring an input of the circuit to a level at the present time. It acts with the next call of
    /// [`advance`](Self::advance).
    ///
    /// # Errors
    ///
    /// [`LogicError::Driven`] for a net without [`Logic::input`].
    pub fn set(&mut self, net: Net, level: Level) -> Result<(), LogicError> {
        let Some(&driver) = self.logic.outside.get(&net.0) else {
            return Err(LogicError::Driven(self.logic.names[net.0].clone()));
        };
        self.order(driver, level, 0, false);
        Ok(())
    }

    /// Time of the next event, if there is one. This is the time up to which the nets keep their
    /// levels if no input changes.
    pub fn next_event(&mut self) -> Option<Time> {
        if !self.started {
            return Some(time(0));
        }
        self.upcoming().map(time)
    }

    /// Time of the next event that has not been dropped.
    fn upcoming(&mut self) -> Option<Ticks> {
        while let Some((&at, targets)) = self.events.first_key_value() {
            let here = |target: &Target| match *target {
                Target::Driver(driver, event) => self.is_next(driver, event),
                Target::Part(_) => true,
            };
            if targets.iter().any(here) {
                return Some(at);
            }
            self.events.pop_first();
        }
        None
    }

    fn push(&mut self, at: Ticks, target: Target) {
        let spare = &mut self.spare;
        let new = || spare.pop().unwrap_or_default();
        self.events.entry(at).or_insert_with(new).push(target);
    }

    fn is_next(&self, driver: usize, event: u64) -> bool {
        self.pending[driver]
            .front()
            .is_some_and(|next| next.event == event)
    }

    /// Run up to and including a time.
    ///
    /// # Errors
    ///
    /// [`LogicError::Past`], [`LogicError::Time`], [`LogicError::Loop`], and [`LogicError::Output`]
    /// for a block that set an output which it does not have.
    pub fn advance(&mut self, to: Time) -> Result<(), LogicError> {
        let to = ticks(to).ok_or(LogicError::Past(to))?;
        if to < self.now {
            return Err(LogicError::Past(time(to)));
        }
        if !self.started {
            self.started = true;
            self.start();
            self.instant()?;
        }
        while let Some(at) = self.upcoming().filter(|at| *at <= to) {
            self.now = at;
            self.instant()?;
        }
        self.now = to;
        Ok(())
    }

    fn start(&mut self) {
        for at in 0..self.logic.parts.len() {
            self.mark(at);
            if let Kind::Source { steps, before, .. } = &self.logic.parts[at].kind {
                let (driver, before) = (self.logic.parts[at].driver, *before);
                let first = steps.first().copied();
                if first.is_none_or(|(at, _)| at > 0) {
                    self.driven[driver] = before;
                }
                if let Some((time, level)) = first {
                    self.expect(driver, level, time);
                }
            }
        }
        for net in 0..self.levels.len() {
            self.levels[net] = self.resolve(net);
            self.touch(net);
        }
    }

    fn mark(&mut self, part: usize) {
        if !std::mem::replace(&mut self.is_dirty[part], true) {
            self.dirty.push(part);
        }
    }

    fn touch(&mut self, net: usize) {
        if !std::mem::replace(&mut self.is_touched[net], true) {
            self.touched.push(net);
        }
    }

    fn resolve(&self, net: usize) -> Level {
        let drivers = &self.onto[self.starts[net]..self.starts[net + 1]];
        let levels = drivers.iter().map(|driver| self.driven[*driver]);
        match levels.fold(Level::Floating, Level::with) {
            Level::Floating => self.logic.pulls[net],
            level => level,
        }
    }

    /// Bring a driver to a level after a time.
    fn order(&mut self, driver: usize, level: Level, after: Ticks, transport: bool) {
        let at = self.now + after;
        let pending = &mut self.pending[driver];
        if transport {
            while pending.back().is_some_and(|last| last.at >= at) {
                pending.pop_back();
            }
        } else if let Some(last) = pending.back() {
            // The same level is already on its way, or the input has gone back before it came.
            if last.level == level {
                return;
            }
            pending.clear();
        }
        let before = pending
            .back()
            .map_or(self.driven[driver], |last| last.level);
        if before != level {
            self.expect(driver, level, at);
        }
    }

    /// Put an order behind those of a driver.
    fn expect(&mut self, driver: usize, level: Level, at: Ticks) {
        self.count += 1;
        let event = self.count;
        self.pending[driver].push_back(Pending { at, level, event });
        self.push(at, Target::Driver(driver, event));
    }

    /// Everything that happens at the present time.
    fn instant(&mut self) -> Result<(), LogicError> {
        for _ in 0..ROUNDS {
            if let Some(mut targets) = self.events.remove(&self.now) {
                for target in targets.drain(..) {
                    match target {
                        Target::Part(part) => self.mark(part),
                        Target::Driver(driver, event) if self.is_next(driver, event) => {
                            if let Some(next) = self.pending[driver].pop_front() {
                                self.driven[driver] = next.level;
                                self.drive(driver);
                            }
                        }
                        Target::Driver(..) => {}
                    }
                }
                self.spare.push(targets);
            }
            if self.dirty.is_empty() {
                self.settle();
                return Ok(());
            }
            let mut dirty = std::mem::take(&mut self.dirty);
            for part in dirty.drain(..) {
                self.is_dirty[part] = false;
                self.react(part)?;
            }
            // Parts only order events, so nothing was marked while this was in use.
            self.dirty = dirty;
        }
        let now = self.now;
        let restless = self.events.get(&now).into_iter().flatten();
        let mut nets: Vec<String> = restless
            .filter_map(|target| match target {
                Target::Driver(driver, _) => {
                    Some(self.logic.names[self.logic.drivers[*driver]].clone())
                }
                Target::Part(_) => None,
            })
            .collect();
        nets.sort_unstable();
        nets.dedup();
        Err(LogicError::Loop {
            time: time(now),
            nets,
        })
    }

    /// Take the new level of a driver to its net and to the parts that read it. A source goes on to
    /// its next step.
    fn drive(&mut self, driver: usize) {
        let net = self.logic.drivers[driver];
        let level = self.resolve(net);
        if level != self.levels[net] {
            self.levels[net] = level;
            self.touch(net);
            for at in self.reads[net]..self.reads[net + 1] {
                self.mark(self.readers[at]);
            }
        }
        if let Some(part) = self.sources[driver]
            && let Some((at, level)) = step(&mut self.logic.parts[part])
        {
            // Also without a change of the level, because the step after it follows from this one.
            self.expect(driver, level, at);
        }
    }

    /// Keep the levels at the end of an instant.
    fn settle(&mut self) {
        for net in self.touched.drain(..) {
            self.is_touched[net] = false;
            let (level, wave) = (self.levels[net], &mut self.waves[net]);
            if wave.last().is_none_or(|(_, last)| *last != level) {
                if !self.watched[net] {
                    wave.clear();
                }
                wave.push((self.now, level));
            }
        }
    }

    /// Let a part look at its inputs.
    fn react(&mut self, at: usize) -> Result<(), LogicError> {
        let now = self.now;
        let part = &mut self.logic.parts[at];
        let levels = &self.levels;
        let (driver, wait) = (part.driver, part.wait);
        let read = |place: usize| part.inputs.get(place).map(|net| levels[*net].read());
        let output = match &mut part.kind {
            Kind::Source { .. } => return Ok(()),
            Kind::Gate(gate) => gate.of(part.inputs.iter().map(|net| levels[*net])),
            Kind::Latch { stored } => {
                let [enable, data] = [0, 1].map(|place| read(place).unwrap_or_default());
                *stored = match enable.known() {
                    Some(true) => data,
                    Some(false) => *stored,
                    None if data == *stored => data,
                    None => Level::Unknown,
                };
                *stored
            }
            Kind::FlipFlop {
                setup,
                hold,
                clock,
                data,
                stored,
                changed,
                edge,
            } => {
                let [next_clock, next_data] = [0, 1].map(|place| read(place).unwrap_or_default());
                let reset = read(2).unwrap_or(Level::Low);
                let mut missing = None;
                if next_data != *data {
                    // At time zero the data begin. That is no change.
                    *changed = (now > 0).then_some(now);
                    let since = edge.map(|edge| now - edge);
                    if let Some(since) = since.filter(|since| since < hold) {
                        missing = Some((Check::Hold, *hold - since));
                    }
                }
                let rises = *clock != Level::High && next_clock != Level::Low;
                if rises && next_clock != *clock {
                    // From low to high for sure, or perhaps, if one of the two is unknown.
                    if (*clock, next_clock) == (Level::Low, Level::High) {
                        *stored = *data;
                        *edge = Some(now);
                        let since = changed.map(|changed| now - changed);
                        if let Some(since) = since.filter(|since| since < setup) {
                            missing = Some((Check::Setup, *setup - since));
                        }
                    } else if *stored != *data {
                        *stored = Level::Unknown;
                    }
                }
                (*clock, *data) = (next_clock, next_data);
                if reset == Level::High {
                    *stored = Level::Low;
                    // What the data do during a reset does not matter.
                    (missing, *edge) = (None, None);
                } else if reset == Level::Unknown && *stored != Level::Low {
                    *stored = Level::Unknown;
                }
                if let Some((check, ticks)) = missing {
                    *stored = Level::Unknown;
                    self.violations.push(Violation {
                        part: part.name.clone(),
                        check,
                        time: time(now),
                        missing: time(ticks),
                    });
                }
                *stored
            }
            Kind::Block(block) => {
                self.inputs.clear();
                self.inputs
                    .extend(part.inputs.iter().map(|net| levels[*net]));
                let mut orders = std::mem::take(&mut self.orders);
                let mut drive = Drive {
                    orders: &mut orders,
                    valid: true,
                };
                block.react(time(now), &self.inputs, &mut drive);
                if !drive.valid {
                    return Err(LogicError::Time(part.name.clone()));
                }
                let outputs = part.outputs;
                for order in orders.drain(..) {
                    match order {
                        Order::Set(output, level, after) if output < outputs => {
                            self.order(driver + output, level, after, true);
                        }
                        Order::Set(..) => {
                            return Err(LogicError::Output(self.logic.parts[at].name.clone()));
                        }
                        Order::Wake(after) => {
                            self.push(now + after, Target::Part(at));
                        }
                    }
                }
                self.orders = orders;
                return Ok(());
            }
        };
        self.order(driver, output, wait.to(output), wait.transport);
        Ok(())
    }
}

/// Next step of a source, once the one before has come.
fn step(part: &mut Part) -> Option<(Ticks, Level)> {
    let Kind::Source {
        steps,
        period,
        next,
        base,
        ..
    } = &mut part.kind
    else {
        return None;
    };
    *next += 1;
    if *next == steps.len() {
        *next = 0;
        *base += (*period)?;
    }
    let (at, level) = *steps.get(*next)?;
    Some((*base + at, level))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::netlist::Wait;

    #[test]
    fn groups_keep_the_order_of_their_values() {
        let (values, starts) = grouped(4, &[(2, 7), (0, 5), (2, 6), (3, 1)]);
        assert_eq!((values, starts), (vec![5, 7, 6, 1], vec![0, 1, 1, 3, 4]));
        assert_eq!(Wait::NONE.to(Level::High), 0);
    }
}
