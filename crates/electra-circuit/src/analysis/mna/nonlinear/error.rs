use super::MnaError;
use crate::{SourceValue, Time, TranError};
use std::fmt;

/// Failure to build or solve a nonlinear circuit.
#[derive(Debug)]
pub enum NonlinearError {
    /// Two parts or devices have the same name.
    DuplicateName(String),
    /// No path for direct current leads from this node to the reference.
    Floating(String),
    /// Newton's method found no solution within its iterations. An ideal junction across a
    /// voltage source has none within the range of numbers; give it its series resistance.
    Convergence {
        /// Linear solutions used in all attempts.
        iterations: usize,
    },
    /// The linear part of the circuit cannot be solved, or a check of the solution failed.
    Linear(MnaError),
    /// Failure at one point of a transfer curve.
    Point(SourceValue, Box<NonlinearError>),
    /// Invalid or unknown independent source specified for an excitation.
    Source(String),
    /// Transient analysis that could not begin.
    Transient(TranError),
    /// Failure at one instant of a transient analysis.
    Instant(Time, Box<NonlinearError>),
}

impl fmt::Display for NonlinearError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DuplicateName(name) => write!(f, "duplicate element name {name}"),
            Self::Floating(node) => write!(f, "node {node} has no path to the reference"),
            Self::Convergence { iterations } => {
                write!(f, "no operating point after {iterations} Newton iterations")
            }
            Self::Linear(e) => e.fmt(f),
            Self::Point(value, e) => write!(f, "sweep failed at {value}: {e}"),
            Self::Source(msg) => f.write_str(msg),
            Self::Transient(e) => e.fmt(f),
            Self::Instant(t, e) => write!(f, "transient failed at {} s: {e}", t.into_base()),
        }
    }
}

impl std::error::Error for NonlinearError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Linear(e) => Some(e),
            Self::Point(_, e) | Self::Instant(_, e) => Some(e),
            Self::Transient(e) => Some(e),
            _ => None,
        }
    }
}

impl From<TranError> for NonlinearError {
    fn from(error: TranError) -> Self {
        Self::Transient(error)
    }
}

impl From<MnaError> for NonlinearError {
    fn from(error: MnaError) -> Self {
        Self::Linear(error)
    }
}
