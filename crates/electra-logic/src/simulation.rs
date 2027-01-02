//! The events of a circuit in their order.
use crate::{
    Drive, Level, Logic, LogicError, Net,
    block::Order,
    netlist::{Kind, Part},
    ticks::{Ticks, instant, nearest, ticks, time},
};
use aequitas::systems::si::quantities::Time;
use horae::time::Instant;
use std::collections::{BTreeMap, VecDeque};

/// Rounds without time after which a circuit counts as one that never settles, beside some for
/// each part, because a chain needs one, and gates behind storage settle more than once.
const ROUNDS: usize = 10_000;
const PATH: usize = 100;
/// Most empty lists of events that are kept for new ones.
const SPARE: usize = 1024;

/// Time of a flip-flop that the data have violated.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Check {
    /// The data changed too short before the edge of the clock.
    Setup,
    /// The data changed too soon after the edge of the clock.
    Hold,
}

/// Edges of a clock at which the data of a flip-flop were not steady for long enough.
#[derive(Clone, Debug, PartialEq)]
pub struct Violation {
    /// Name of the flip-flop.
    pub part: String,
    /// Which time is too short.
    pub check: Check,
    /// When it first showed: the edge of the clock, or the change of the data at or after it.
    pub first: Instant,
    /// Number of edges where it did.
    pub count: u64,
    /// The most that is missing at any of them.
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
    /// Events in the map, and those of them that have been dropped.
    queued: usize,
    dropped: usize,
    /// Why the run has ended.
    failed: Option<LogicError>,
    pub(crate) waves: Vec<Vec<(Ticks, Level)>>,
    /// Nets whose whole wave is kept. Of the others the last change is.
    pub(crate) watched: Vec<bool>,
    violations: Vec<Violation>,
    /// Nets that changed at this instant, each once, with their levels before it.
    touched: Vec<usize>,
    is_touched: Vec<bool>,
    before: Vec<Level>,
    /// Nets of several drivers that have to be looked at in this round.
    stirred: Vec<usize>,
    is_stirred: Vec<bool>,
    /// Parts to look at, those of each stage once the stages before have settled: gates without
    /// delay, storage without delay and blocks, and all that has a delay.
    dirty: [Vec<usize>; 3],
    is_dirty: Vec<bool>,
    stages: Vec<u8>,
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
            queued: 0,
            dropped: 0,
            failed: None,
            waves: vec![Vec::new(); nets],
            watched: vec![true; nets],
            violations: Vec::new(),
            touched: Vec::with_capacity(nets),
            is_touched: vec![false; nets],
            before: vec![Level::Unknown; nets],
            stirred: Vec::new(),
            is_stirred: vec![false; nets],
            dirty: Default::default(),
            is_dirty: vec![false; parts],
            stages: logic.parts.iter().map(stage).collect(),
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

    /// Present instant.
    #[must_use]
    pub fn now(&self) -> Instant {
        Instant::new(time(self.now)).expect("simulation ticks are finite")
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

    /// Violated times of flip-flops so far, one entry for each flip-flop and check.
    #[must_use]
    pub fn violations(&self) -> &[Violation] {
        &self.violations
    }

    pub(crate) fn names(&self) -> &[String] {
        &self.logic.names
    }

    /// Bring an input of the circuit to a level at the present time. It acts with the next call of
    /// [`advance`](Self::advance). A level that lasts only from one call to the next at the same time
    /// is not in the wave, but the parts have seen it.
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
    pub fn next_event(&mut self) -> Option<Instant> {
        if !self.started {
            return Some(Instant::new(time(0)).expect("zero instant is finite"));
        }
        self.upcoming()
            .map(|at| Instant::new(time(at)).expect("event ticks are finite"))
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
            self.queued -= targets.len();
            self.dropped -= targets.len();
            self.events.pop_first();
        }
        None
    }

    fn push(&mut self, at: Ticks, target: Target) {
        let spare = &mut self.spare;
        let new = || spare.pop().unwrap_or_default();
        self.events.entry(at).or_insert_with(new).push(target);
        self.queued += 1;
    }

    /// Count dropped events, and take them out once they are most of all.
    fn forget(&mut self, count: usize) {
        self.dropped += count;
        if self.dropped > 1024 && self.dropped > self.queued / 2 {
            let pending = &self.pending;
            self.events.retain(|_, targets| {
                targets.retain(|target| match *target {
                    Target::Driver(driver, event) => {
                        // Events of a driver have rising numbers.
                        pending[driver]
                            .binary_search_by_key(&event, |next| next.event)
                            .is_ok()
                    }
                    Target::Part(_) => true,
                });
                !targets.is_empty()
            });
            self.queued = self.events.values().map(Vec::len).sum();
            self.dropped = 0;
        }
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
    /// [`LogicError::Past`], [`LogicError::Until`], [`LogicError::Time`], [`LogicError::Loop`], and
    /// [`LogicError::Output`] for a block that set an output which it does not have. After one of the
    /// last three every later call gives it again.
    pub fn advance(&mut self, to: Instant) -> Result<(), LogicError> {
        if let Some(error) = &self.failed {
            return Err(error.clone());
        }
        let to_time = to.into_time();
        let end = ticks(to_time)
            .or_else(|| nearest(to_time).filter(|at| *at == 0))
            .ok_or(LogicError::Until(to_time))?;
        if end < self.now {
            return Err(LogicError::Past(to_time));
        }
        let done = self.run(end);
        self.failed = done.clone().err();
        done
    }

    fn run(&mut self, to: Ticks) -> Result<(), LogicError> {
        if !self.started {
            self.started = true;
            self.start();
            self.instant()?;
        }
        while let Some(at) = self.upcoming().filter(|at| *at <= to) {
            self.go(at);
            self.instant()?;
        }
        self.go(to);
        Ok(())
    }

    /// Let time go on. What changed before belongs to an earlier instant then.
    fn go(&mut self, to: Ticks) {
        if to > self.now {
            self.now = to;
            for net in self.touched.drain(..) {
                self.is_touched[net] = false;
            }
        }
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
            self.touch(net);
            self.levels[net] = self.resolve(net);
        }
    }

    fn mark(&mut self, part: usize) {
        if !std::mem::replace(&mut self.is_dirty[part], true) {
            self.dirty[usize::from(self.stages[part])].push(part);
        }
    }

    /// Keep the level of a net from before this instant, if it has not changed in it yet.
    fn touch(&mut self, net: usize) {
        if !std::mem::replace(&mut self.is_touched[net], true) {
            self.before[net] = self.levels[net];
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
        let count = pending.len();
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
        let gone = count - pending.len();
        if before != level {
            self.expect(driver, level, at);
        }
        if gone > 0 {
            self.forget(gone);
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
        for _ in 0..ROUNDS + PATH * self.logic.parts.len() {
            if let Some(mut targets) = self.events.remove(&self.now) {
                self.queued -= targets.len();
                for target in targets.drain(..) {
                    match target {
                        Target::Part(part) => self.mark(part),
                        Target::Driver(driver, event) if self.is_next(driver, event) => {
                            if let Some(next) = self.pending[driver].pop_front() {
                                self.driven[driver] = next.level;
                                self.drive(driver);
                            }
                        }
                        Target::Driver(..) => self.dropped -= 1,
                    }
                }
                if self.spare.len() < SPARE {
                    self.spare.push(targets);
                }
                while let Some(net) = self.stirred.pop() {
                    self.is_stirred[net] = false;
                    self.refresh(net);
                }
            }
            let Some(stage) = self.dirty.iter().position(|list| !list.is_empty()) else {
                self.settle();
                return Ok(());
            };
            let mut parts = std::mem::take(&mut self.dirty[stage]);
            for part in parts.drain(..) {
                self.is_dirty[part] = false;
                self.react(part)?;
            }
            // Parts only order events, so nothing was marked while this was in use.
            self.dirty[stage] = parts;
        }
        let now = self.now;
        let restless = self.events.get(&now).into_iter().flatten();
        let name = |target: &Target| match *target {
            Target::Driver(driver, _) => self.logic.names[self.logic.drivers[driver]].clone(),
            Target::Part(part) => self.logic.parts[part].name.clone(),
        };
        let mut names: Vec<String> = restless.map(name).collect();
        names.sort_unstable();
        names.dedup();
        Err(LogicError::Loop {
            time: time(now),
            names,
        })
    }

    /// Take the new level of a driver to its net. A source goes on to its next step.
    fn drive(&mut self, driver: usize) {
        let net = self.logic.drivers[driver];
        if self.starts[net + 1] - self.starts[net] == 1 {
            self.refresh(net);
        } else if !std::mem::replace(&mut self.is_stirred[net], true) {
            // The other drivers can change in this round too.
            self.stirred.push(net);
        }
        if let Some(part) = self.sources[driver]
            && let Some((at, level)) = step(&mut self.logic.parts[part])
        {
            // Also without a change of the level, because the step after it follows from this one.
            self.expect(driver, level, at);
        }
    }

    /// Find the level of a net, and mark the parts that read it if it has changed.
    fn refresh(&mut self, net: usize) {
        let level = self.resolve(net);
        if level != self.levels[net] {
            self.touch(net);
            self.levels[net] = level;
            for at in self.reads[net]..self.reads[net + 1] {
                self.mark(self.readers[at]);
            }
        }
    }

    /// Keep the levels at the end of an instant. A run can come back to the same one after
    /// [`set`](Self::set), and then the last levels count.
    fn settle(&mut self) {
        for &net in &self.touched {
            let (level, wave) = (self.levels[net], &mut self.waves[net]);
            if wave.last().is_some_and(|(at, _)| *at == self.now) {
                wave.pop();
            }
            if wave.last().is_none_or(|(_, last)| *last != level) {
                if !self.watched[net] && wave.len() > 1 {
                    wave.remove(0);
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
        // Level before this instant.
        let before = |place: usize| {
            let net = *part.inputs.get(place)?;
            let changed = self.is_touched[net];
            Some(
                (if changed {
                    self.before[net]
                } else {
                    levels[net]
                })
                .read(),
            )
        };
        let earlier = || before(1).unwrap_or_default();
        let output = match &mut part.kind {
            Kind::Source { .. } => return Ok(()),
            Kind::Gate(gate) => gate.of(part.inputs.iter().map(|net| levels[*net])),
            Kind::Latch { stored, enable } => {
                let [next, data] = [0, 1].map(|place| read(place).unwrap_or_default());
                match next.known() {
                    Some(true) => *stored = data,
                    Some(false) if *enable == Level::High => *stored = earlier(),
                    Some(false) => {}
                    None if data == *stored => {}
                    None => *stored = Level::Unknown,
                }
                *enable = next;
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
                seen,
            } => {
                let [next_clock, next_data] = [0, 1].map(|place| read(place).unwrap_or_default());
                // A reset that ends at the instant of an edge still holds.
                let reset = match before(2) {
                    Some(Level::High) => Level::High,
                    _ => read(2).unwrap_or(Level::Low),
                };
                // At time zero the data begin. That is no change.
                if next_data != *data && now > 0 && changed[1] != Some(now) {
                    *changed = [changed[1], Some(now)];
                }
                let changes_now = changed[1] == Some(now);
                let mut missing = [None; 2];
                if (*clock, next_clock) == (Level::Low, Level::High) {
                    *stored = earlier();
                    *edge = Some(now);
                    let last = if changes_now { changed[0] } else { changed[1] };
                    let since = last.map(|last| now - last);
                    missing[0] = since.and_then(|since| setup.checked_sub(since));
                } else if next_clock == Level::Unknown || *clock == Level::Unknown {
                    // There may be an edge now, or there may have been one since the last look.
                    let edges = next_clock != Level::Low;
                    if edges && (earlier() != *stored || next_data != *stored) {
                        *stored = Level::Unknown;
                    }
                }
                if let Some(last) = edge.filter(|_| changes_now) {
                    missing[1] = hold.checked_sub(now - last);
                    if missing[1].is_some() {
                        // Once for each edge.
                        *edge = None;
                    }
                }
                (*clock, *data) = (next_clock, next_data);
                if reset == Level::High {
                    *stored = Level::Low;
                    // What the data do during a reset does not matter.
                    (missing, *edge) = ([None; 2], None);
                } else if reset == Level::Unknown && *stored != Level::Low {
                    *stored = Level::Unknown;
                }
                for (at, check) in [Check::Setup, Check::Hold].into_iter().enumerate() {
                    let Some(short) = missing[at].filter(|short| *short > 0) else {
                        continue;
                    };
                    *stored = Level::Unknown;
                    let short = time(short);
                    let place = *seen[at].get_or_insert(self.violations.len());
                    if let Some(entry) = self.violations.get_mut(place) {
                        entry.count += 1;
                        entry.missing = entry.missing.max(short);
                    } else {
                        self.violations.push(Violation {
                            part: part.name.clone(),
                            check,
                            first: instant(now),
                            count: 1,
                            missing: short,
                        });
                    }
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
                block.react(instant(now), &self.inputs, &mut drive);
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

/// Stage of an instant in which a part looks at its inputs.
fn stage(part: &Part) -> u8 {
    match part.kind {
        Kind::Block(_) => 1,
        _ if part.wait.rise.min(part.wait.fall) > 0 => 2,
        Kind::FlipFlop { .. } | Kind::Latch { .. } => 1,
        Kind::Gate(_) | Kind::Source { .. } => 0,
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

    /// A clock that never gets through a slow gate, and breaks the setup time of a flip-flop at
    /// every edge, does not fill the memory.
    #[test]
    fn long_runs_need_no_more_memory() {
        let ns = |x: f64| Time::from_base(x * 1e-9);
        let mut logic = Logic::new();
        let [clock, slow, data, out] = ["clock", "slow", "data", "out"].map(|n| logic.net(n));
        logic.clock("c", clock, ns(10.), ns(5.), ns(5.)).unwrap();
        logic.clock("d", data, ns(20.), ns(10.), ns(4.)).unwrap();
        let delay = crate::Delay::both(ns(1e7));
        logic
            .gate("slow", crate::Gate::Buffer, &[clock], slow, delay)
            .unwrap();
        let part = crate::FlipFlop {
            clock,
            data,
            reset: None,
            output: out,
            delay: crate::Delay::NONE,
            setup: ns(2.),
            hold: ns(0.),
        };
        logic.flip_flop("ff", part).unwrap();
        let mut run = Simulation::watching(logic, &[out]);
        run.advance(Instant::new(ns(1e6)).unwrap()).unwrap();
        let held: usize = run.events.values().map(Vec::len).sum();
        assert_eq!(held, run.queued);
        assert!(held < 3000, "{held}");
        assert!(run.waves.iter().all(|wave| wave.len() < 3));
        let [found] = run.violations() else { panic!() };
        assert_eq!(
            (found.count, found.first),
            (100_000, Instant::new(ns(5.)).unwrap())
        );
    }
}
