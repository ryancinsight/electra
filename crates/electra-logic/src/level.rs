//! Levels of a net, and what gates make of them.
use std::fmt;

/// Level of a net.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Level {
    /// Logic zero.
    Low,
    /// Logic one.
    High,
    /// Low or high, and nobody knows which: before the first reset, after a violated setup time or
    /// with two drivers against each other.
    #[default]
    Unknown,
    /// No driver is on.
    Floating,
}

impl Level {
    /// The level if it is low or high.
    #[must_use]
    pub fn known(self) -> Option<bool> {
        match self {
            Self::Low => Some(false),
            Self::High => Some(true),
            Self::Unknown | Self::Floating => None,
        }
    }

    /// What an input makes of the level: a floating one is unknown.
    pub(crate) fn read(self) -> Self {
        match self {
            Self::Floating => Self::Unknown,
            level => level,
        }
    }

    /// Level of a net with two drivers.
    pub(crate) fn with(self, other: Self) -> Self {
        match (self, other) {
            (Self::Floating, level) | (level, Self::Floating) => level,
            (a, b) if a == b => a,
            _ => Self::Unknown,
        }
    }
}

impl From<bool> for Level {
    fn from(high: bool) -> Self {
        if high { Self::High } else { Self::Low }
    }
}

impl std::ops::Not for Level {
    type Output = Self;
    fn not(self) -> Self {
        match self {
            Self::Low => Self::High,
            Self::High => Self::Low,
            Self::Unknown | Self::Floating => Self::Unknown,
        }
    }
}

/// The letter of a VCD file.
impl fmt::Display for Level {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Low => "0",
            Self::High => "1",
            Self::Unknown => "x",
            Self::Floating => "z",
        })
    }
}

/// Gate without memory. An unknown input makes the output unknown only if it matters.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Gate {
    /// One input.
    Buffer,
    /// One input.
    Not,
    /// Any number of inputs.
    And,
    /// Any number of inputs.
    Nand,
    /// Any number of inputs.
    Or,
    /// Any number of inputs.
    Nor,
    /// High for an odd number of high inputs.
    Xor,
    /// High for an even number of high inputs.
    Xnor,
    /// Inputs `select`, `a` and `b`: `a` while `select` is low, and else `b`.
    Select,
    /// Inputs `enable` and `data`: the output floats while `enable` is low.
    Tristate,
}

impl Gate {
    pub(crate) fn takes(self, inputs: usize) -> bool {
        match self {
            Self::Buffer | Self::Not => inputs == 1,
            Self::Select => inputs == 3,
            Self::Tristate => inputs == 2,
            _ => inputs >= 1,
        }
    }

    /// Output for these inputs.
    pub(crate) fn of(self, mut inputs: impl Iterator<Item = Level>) -> Level {
        // All inputs but those at `idle` decide: one at the other level at once.
        let all = |inputs: &mut dyn Iterator<Item = Level>, idle: Level| {
            let mut found = idle;
            for level in inputs {
                if level == !idle {
                    return !idle;
                }
                if level != idle {
                    found = Level::Unknown;
                }
            }
            found
        };
        let odd = |inputs: &mut dyn Iterator<Item = Level>| {
            inputs.fold(Level::Low, |odd, level| match level.known() {
                Some(true) => !odd,
                Some(false) => odd,
                None => Level::Unknown,
            })
        };
        let mut next = || inputs.next().unwrap_or_default().read();
        match self {
            Self::Buffer => next(),
            Self::Not => !next(),
            Self::And => all(&mut inputs, Level::High),
            Self::Nand => !all(&mut inputs, Level::High),
            Self::Or => all(&mut inputs, Level::Low),
            Self::Nor => !all(&mut inputs, Level::Low),
            Self::Xor => odd(&mut inputs),
            Self::Xnor => !odd(&mut inputs),
            Self::Select => {
                let [select, a, b] = [next(), next(), next()];
                match select.known() {
                    Some(false) => a,
                    Some(true) => b,
                    None if a == b => a,
                    None => Level::Unknown,
                }
            }
            Self::Tristate => {
                let [enable, data] = [next(), next()];
                match enable.known() {
                    Some(true) => data,
                    Some(false) => Level::Floating,
                    None => Level::Unknown,
                }
            }
        }
    }
}
