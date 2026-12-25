//! The `.tran` transient analysis request.
//!
//! A transient deck carries its analysis request with it, either as a
//! `.tran` directive or as a `tran` command inside a `.control` block
//! (the command wins when both appear, as the executed one). This module
//! is the checked spec; [`crate::Circuit::transient`] runs it.

mod lu;
mod solve;
mod system;

pub(crate) use solve::collect_breakpoints;
pub use solve::{TranError, TranSample, Transient};

use crate::Time;

/// A `.tran TSTEP TSTOP [TSTART [TMAX]]` request.
///
/// The solver steps at the internal step — TMAX when given, TSTEP
/// otherwise — subdivided so output points land exactly on solver steps,
/// and reports the step it actually took.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TranSpec {
    /// The print (output) step.
    pub step: Time,
    /// The stop time; the run starts at t = 0.
    pub stop: Time,
    /// The first reported time; earlier steps are computed, not reported.
    pub start: Time,
    /// The maximum internal step, when the deck bounds it.
    pub max_step: Option<Time>,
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
        if !(step.is_finite() && step > 0.) {
            return Err(".tran print step must be positive".into());
        }
        if !(stop.is_finite() && stop > 0.) {
            return Err(".tran stop time must be positive".into());
        }
        if !(start.is_finite() && (0. ..stop).contains(&start)) {
            return Err(".tran start time must lie in [0, TSTOP)".into());
        }
        if max_step.is_some_and(|m| !(m.is_finite() && m > 0.)) {
            return Err(".tran maximum step must be positive".into());
        }
        Ok(Self {
            step: Time::from_base(step),
            stop: Time::from_base(stop),
            start: Time::from_base(start),
            max_step: max_step.map(Time::from_base),
        })
    }

    /// Whether all fields are finite and satisfy `step > 0`, `stop > 0`,
    /// `0 <= start < stop`, and `max_step > 0` when present.
    pub(crate) fn is_valid(&self) -> bool {
        let step = self.step.into_base();
        let stop = self.stop.into_base();
        let start = self.start.into_base();
        step.is_finite()
            && step > 0.
            && stop.is_finite()
            && stop > 0.
            && start.is_finite()
            && (0. ..stop).contains(&start)
            && self
                .max_step
                .is_none_or(|m| m.into_base().is_finite() && m.into_base() > 0.)
    }

    /// The step the solver takes before output subdivision.
    #[must_use]
    pub fn internal_step(&self) -> Time {
        self.max_step.unwrap_or(self.step)
    }
}
