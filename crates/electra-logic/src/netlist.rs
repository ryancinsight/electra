//! Nets and parts.
use crate::{
    Block, Gate, Level, LogicError,
    ticks::{Ticks, ticks},
};
use aequitas::systems::si::quantities::Time;
use std::collections::HashMap;

/// Net of a [`Logic`].
///
/// It belongs to the circuit that gave it. In another one it means another net, or ends the program
/// with a panic if there are fewer.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Net(pub(crate) usize);

/// Time from a change of the inputs of a part to that of its output.
///
/// A level that is not low or high takes the shorter of the two times.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Delay {
    /// To a high output.
    pub rise: Time,
    /// To a low output.
    pub fall: Time,
    /// Whether the output also follows pulses that are shorter than the delay, as a cable does. A
    /// gate swallows them. With unequal times for the two edges, a pulse that the delay would turn
    /// around is lost here too.
    pub transport: bool,
}

impl Delay {
    /// No delay. The output follows at the same instant.
    pub const NONE: Self = Self {
        rise: Time::from_base(0.),
        fall: Time::from_base(0.),
        transport: false,
    };

    /// The same time for both edges, for a part that swallows shorter pulses.
    #[must_use]
    pub const fn both(time: Time) -> Self {
        Self {
            rise: time,
            fall: time,
            transport: false,
        }
    }

    /// A time for each edge, for a part that swallows shorter pulses.
    #[must_use]
    pub const fn edges(rise: Time, fall: Time) -> Self {
        Self {
            rise,
            fall,
            transport: false,
        }
    }

    /// The same time for both edges, for a part that lets every pulse through.
    #[must_use]
    pub const fn line(time: Time) -> Self {
        Self {
            rise: time,
            fall: time,
            transport: true,
        }
    }
}

/// Flip-flop that takes its data at the rising edge of the clock.
///
/// It looks at its inputs when the gates without delay have settled, so their pulses of no length do
/// not act. With a delay of its own it also waits for storage without delay. If the data change at the very instant of the edge, the level before that instant counts,
/// however many parts without delay the clock or the data pass. A reset that ends at that instant
/// still holds. A change within the setup time before the edge, or within the hold time from the
/// edge on, is a [`Violation`](crate::Violation) and
/// makes the output unknown until the next good edge.
#[derive(Clone, Copy, Debug)]
pub struct FlipFlop {
    /// Clock.
    pub clock: Net,
    /// Data.
    pub data: Net,
    /// Net that holds the output low while it is high, with or without a clock.
    pub reset: Option<Net>,
    /// Output.
    pub output: Net,
    /// Time from the clock or the reset to the output.
    pub delay: Delay,
    /// Time that the data have to be steady before the edge.
    pub setup: Time,
    /// Time that the data have to be steady after the edge.
    pub hold: Time,
}

/// Latch that follows its data while the enable input is high, and holds them while it is low.
///
/// It holds the level from before the instant at which the enable input falls.
#[derive(Clone, Copy, Debug)]
pub struct Latch {
    /// Enable input.
    pub enable: Net,
    /// Data.
    pub data: Net,
    /// Output.
    pub output: Net,
    /// Time from the inputs to the output.
    pub delay: Delay,
}

/// Delay in ticks.
#[derive(Clone, Copy)]
pub(crate) struct Wait {
    pub rise: Ticks,
    pub fall: Ticks,
    pub transport: bool,
}

impl Wait {
    pub const NONE: Self = Self {
        rise: 0,
        fall: 0,
        transport: true,
    };

    pub fn to(self, level: Level) -> Ticks {
        match level {
            Level::High => self.rise,
            Level::Low => self.fall,
            Level::Unknown | Level::Floating => self.rise.min(self.fall),
        }
    }
}

pub(crate) enum Kind {
    Gate(Gate),
    FlipFlop {
        setup: Ticks,
        hold: Ticks,
        clock: Level,
        data: Level,
        stored: Level,
        /// Instants of the last two changes of the data, and last edge of the clock.
        changed: [Option<Ticks>; 2],
        edge: Option<Ticks>,
        /// Places of its violations of each kind.
        seen: [Option<usize>; 2],
    },
    Latch {
        stored: Level,
        enable: Level,
    },
    /// Steps at their times, from the one at `next` on, again after each period.
    Source {
        steps: Vec<(Ticks, Level)>,
        period: Option<Ticks>,
        next: usize,
        base: Ticks,
        /// Level before the first step.
        before: Level,
    },
    Block(Box<dyn Block>),
}

pub(crate) struct Part {
    pub name: String,
    pub kind: Kind,
    pub inputs: Vec<usize>,
    /// First of its drivers, one for each output.
    pub driver: usize,
    pub outputs: usize,
    pub wait: Wait,
}

/// Digital circuit.
#[derive(Default)]
pub struct Logic {
    pub(crate) names: Vec<String>,
    pub(crate) places: HashMap<String, usize>,
    /// Level of a net while no driver is on.
    pub(crate) pulls: Vec<Level>,
    pub(crate) parts: Vec<Part>,
    /// Net of each driver.
    pub(crate) drivers: Vec<usize>,
    /// Driver of each net that takes its levels from outside.
    pub(crate) outside: HashMap<usize, usize>,
}

impl Logic {
    /// Circuit without parts.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// The net with this name. It is new if there is none yet.
    pub fn net(&mut self, name: &str) -> Net {
        if let Some(&at) = self.places.get(name) {
            return Net(at);
        }
        let at = self.names.len();
        self.names.push(name.into());
        self.places.insert(name.into(), at);
        self.pulls.push(Level::Floating);
        Net(at)
    }

    /// Nets `name[0]` to `name[width - 1]`, the lowest bit first.
    pub fn bus(&mut self, name: &str, width: usize) -> Vec<Net> {
        (0..width)
            .map(|bit| self.net(&format!("{name}[{bit}]")))
            .collect()
    }

    /// Name of a net.
    #[must_use]
    pub fn name(&self, net: Net) -> &str {
        &self.names[net.0]
    }

    /// Give a net a resistor to a level. The net has this level while no driver is on.
    pub fn pull(&mut self, net: Net, level: Level) {
        self.pulls[net.0] = level;
    }

    /// Let a net take its levels from [`Simulation::set`](crate::Simulation::set).
    pub fn input(&mut self, net: Net) {
        if !self.outside.contains_key(&net.0) {
            self.outside.insert(net.0, self.drivers.len());
            self.drivers.push(net.0);
        }
    }

    fn part(&mut self, name: &str, kind: Kind, inputs: &[Net], outputs: &[Net], wait: Wait) {
        self.parts.push(Part {
            name: name.into(),
            kind,
            inputs: inputs.iter().map(|net| net.0).collect(),
            driver: self.drivers.len(),
            outputs: outputs.len(),
            wait,
        });
        self.drivers.extend(outputs.iter().map(|net| net.0));
    }

    fn wait(name: &str, delay: Delay) -> Result<Wait, LogicError> {
        Ok(Wait {
            rise: Self::ticks(name, delay.rise)?,
            fall: Self::ticks(name, delay.fall)?,
            transport: delay.transport,
        })
    }

    fn ticks(name: &str, time: Time) -> Result<Ticks, LogicError> {
        ticks(time).ok_or_else(|| LogicError::Time(name.into()))
    }

    /// Add a gate.
    ///
    /// # Errors
    ///
    /// [`LogicError::Inputs`] for a number of inputs that the gate does not take, and
    /// [`LogicError::Time`].
    pub fn gate(
        &mut self,
        name: &str,
        gate: Gate,
        inputs: &[Net],
        output: Net,
        delay: Delay,
    ) -> Result<(), LogicError> {
        if !gate.takes(inputs.len()) {
            return Err(LogicError::Inputs {
                part: name.into(),
                given: inputs.len(),
            });
        }
        let wait = Self::wait(name, delay)?;
        self.part(name, Kind::Gate(gate), inputs, &[output], wait);
        Ok(())
    }

    /// Add a flip-flop.
    ///
    /// # Errors
    ///
    /// [`LogicError::Time`].
    pub fn flip_flop(&mut self, name: &str, part: FlipFlop) -> Result<(), LogicError> {
        let wait = Self::wait(name, part.delay)?;
        let kind = Kind::FlipFlop {
            setup: Self::ticks(name, part.setup)?,
            hold: Self::ticks(name, part.hold)?,
            clock: Level::Unknown,
            data: Level::Unknown,
            stored: Level::Unknown,
            changed: [None; 2],
            edge: None,
            seen: [None; 2],
        };
        let inputs: Vec<Net> = [part.clock, part.data]
            .into_iter()
            .chain(part.reset)
            .collect();
        self.part(name, kind, &inputs, &[part.output], wait);
        Ok(())
    }

    /// Add a latch.
    ///
    /// # Errors
    ///
    /// [`LogicError::Time`].
    pub fn latch(&mut self, name: &str, part: Latch) -> Result<(), LogicError> {
        let wait = Self::wait(name, part.delay)?;
        let kind = Kind::Latch {
            stored: Level::Unknown,
            enable: Level::Unknown,
        };
        self.part(name, kind, &[part.enable, part.data], &[part.output], wait);
        Ok(())
    }

    /// Drive a net with a clock that is low, rises at `start` and after each period from there, and
    /// stays high for `high`.
    ///
    /// # Errors
    ///
    /// [`LogicError::Time`], also if `high` is not between zero and the period.
    pub fn clock(
        &mut self,
        name: &str,
        output: Net,
        period: Time,
        high: Time,
        start: Time,
    ) -> Result<(), LogicError> {
        let [period, high, start] = [period, high, start].map(ticks);
        let (Some(period), Some(high), Some(start)) = (period, high, start) else {
            return Err(LogicError::Time(name.into()));
        };
        if high == 0 || high >= period {
            return Err(LogicError::Time(name.into()));
        }
        let kind = Kind::Source {
            steps: vec![(start, Level::High), (start + high, Level::Low)],
            period: Some(period),
            next: 0,
            base: 0,
            before: Level::Low,
        };
        self.part(name, kind, &[], &[output], Wait::NONE);
        Ok(())
    }

    /// Drive a net with these levels from these times on.
    ///
    /// # Errors
    ///
    /// [`LogicError::Time`], also if the times do not rise.
    pub fn stimulus(
        &mut self,
        name: &str,
        output: Net,
        steps: &[(Time, Level)],
    ) -> Result<(), LogicError> {
        let steps: Option<Vec<_>> = steps
            .iter()
            .map(|&(time, level)| Some((ticks(time)?, level)))
            .collect();
        let steps = steps.filter(|steps| steps.windows(2).all(|pair| pair[0].0 < pair[1].0));
        let kind = Kind::Source {
            steps: steps.ok_or_else(|| LogicError::Time(name.into()))?,
            period: None,
            next: 0,
            base: 0,
            before: Level::Unknown,
        };
        self.part(name, kind, &[], &[output], Wait::NONE);
        Ok(())
    }

    /// Add a part with logic of its own.
    pub fn block(&mut self, name: &str, block: Box<dyn Block>, inputs: &[Net], outputs: &[Net]) {
        self.part(name, Kind::Block(block), inputs, outputs, Wait::NONE);
    }
}
