//! The `.tran` transient analysis request.
//!
//! A transient deck carries its analysis request with it, either as a
//! `.tran` directive or as a `tran` command inside a `.control` block
//! (the command wins when both appear, as the executed one). This module
//! is the checked spec; [`crate::Circuit::transient`] runs it.

mod drive;
mod lu;
mod solve;
mod system;

pub(crate) use drive::collect_breakpoints;
pub use solve::{TranError, TranSample, Transient};

/// A `.tran TSTEP TSTOP [TSTART [TMAX]]` request, in seconds.
///
/// The solver steps at the internal step — TMAX when given, TSTEP
/// otherwise — subdivided so output points land exactly on solver steps,
/// and reports the step it actually took.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TranSpec {
    /// The print (output) step.
    pub step: f64,
    /// The stop time; the run starts at t = 0.
    pub stop: f64,
    /// The first reported time; earlier steps are computed, not reported.
    pub start: f64,
    /// The maximum internal step, when the deck bounds it.
    pub max_step: Option<f64>,
}

impl TranSpec {
    /// Build a spec from its positional values, in seconds.
    pub(crate) fn from_values(values: &[f64]) -> Result<Self, String> {
        let (Some(&step), Some(&stop)) = (values.first(), values.get(1)) else {
            return Err(".tran expects at least a print step and a stop time".into());
        };
        if values.len() > 4 {
            return Err(".tran takes at most four values: TSTEP TSTOP TSTART TMAX".into());
        }
        let start = values.get(2).copied().unwrap_or(0.);
        let max_step = values.get(3).copied();
        if step <= 0. {
            return Err(".tran print step must be positive".into());
        }
        if stop <= 0. {
            return Err(".tran stop time must be positive".into());
        }
        if !(0. ..stop).contains(&start) {
            return Err(".tran start time must lie in [0, TSTOP)".into());
        }
        if max_step.is_some_and(|m| m <= 0.) {
            return Err(".tran maximum step must be positive".into());
        }
        Ok(Self {
            step,
            stop,
            start,
            max_step,
        })
    }

    /// The step the solver takes before output subdivision.
    #[must_use]
    pub fn internal_step(&self) -> f64 {
        self.max_step.unwrap_or(self.step)
    }
}
