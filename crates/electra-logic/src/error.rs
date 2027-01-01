use aequitas::systems::si::quantities::Time;
use std::fmt;

/// Why a part is refused or a simulation stops.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum LogicError {
    /// A part with this name does not take this number of inputs.
    Inputs {
        /// Name of the part.
        part: String,
        /// Number of nets that it got.
        given: usize,
    },
    /// A time of this part is negative, not a number, longer than an hour, or below 1 fs without
    /// being zero. Steps of a stimulus also have to be in order.
    Time(String),
    /// A part drives a net that takes its levels from outside.
    Driven(String),
    /// These go on without time going on. A loop of parts without delay does that, and a block that
    /// always wants to be called again at once.
    Loop {
        /// The instant.
        time: Time,
        /// Nets that still change and blocks that are still called, in alphabetic order.
        names: Vec<String>,
    },
    /// This time lies before the present one of the simulation.
    Past(Time),
    /// A run cannot go to this time. It is negative, not a number, or longer than an hour.
    Until(Time),
    /// A block set an output that it does not have.
    Output(String),
}

impl fmt::Display for LogicError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Inputs { part, given } => write!(f, "'{part}' does not take {given} inputs"),
            Self::Time(part) => write!(
                f,
                "'{part}' has a time that is negative, out of order, too long, or below 1 fs"
            ),
            Self::Driven(net) => write!(f, "net '{net}' is not an input of the circuit"),
            Self::Loop { time, names } => write!(
                f,
                "this never settles at {:e} s, give a part of the loop a delay: {}",
                time.into_base(),
                names.join(", ")
            ),
            Self::Past(time) => write!(f, "{:e} s has passed", time.into_base()),
            Self::Until(time) => write!(f, "cannot run to {:e} s", time.into_base()),
            Self::Output(part) => write!(f, "'{part}' set an output that it does not have"),
        }
    }
}

impl std::error::Error for LogicError {}
