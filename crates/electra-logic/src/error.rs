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
    /// These nets go on changing without time going on. A loop of parts without delay does that.
    Loop {
        /// The instant.
        time: Time,
        /// Nets that still change, in alphabetic order.
        nets: Vec<String>,
    },
    /// This time lies before the present one of the simulation.
    Past(Time),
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
            Self::Loop { time, nets } => write!(
                f,
                "these nets never settle at {:e} s, give a part of their loop a delay: {}",
                time.into_base(),
                nets.join(", ")
            ),
            Self::Past(time) => write!(f, "{:e} s has passed", time.into_base()),
            Self::Output(part) => write!(f, "'{part}' set an output that it does not have"),
        }
    }
}

impl std::error::Error for LogicError {}
