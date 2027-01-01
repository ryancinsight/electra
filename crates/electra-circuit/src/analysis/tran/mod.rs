//! The `.tran` transient analysis request.
//!
//! A transient deck carries its analysis request with it, either as a
//! `.tran` directive or as a `tran` command inside a `.control` block
//! (the command wins when both appear, as the executed one). This module
//! is the checked spec; [`crate::Circuit::transient`] runs it.

mod drive;
mod measure;
mod packed;
mod readings;
pub(crate) use packed::Record;
pub use packed::{PackedSamples, PackedTransient};
mod scheme;
mod solve;
mod start;
pub mod stl;
mod system;
mod ties;
mod views;
pub use views::{ReadingsView, SampleRows, TranSampleView};

pub(crate) use drive::Intervals;
pub(crate) use measure::parse_meas_tran;
pub use measure::{
    CrossingEdge, CrossingSpec, DeadTimeMeasurement, DutyCycle, MeasureDim, MeasureError,
    MeasureKind, MeasureValue, MeasuredValue, PropagationDelay, SettlingMeasurement,
    SetupHoldMeasurement, TranMeasure, TranSignal,
};
pub use readings::{Pairs, Readings};
pub(crate) use solve::{Probes, steady};
pub use solve::{TranError, TranSample, TranStats, Transient, TransientRun};
pub use stl::{
    CompareOp, RobustnessReport, SignalDim, StlError, StlExpr, StlFormula, StlPredicate, StlTrace,
    StlValue, TimeInterval,
};

use crate::Time;

/// A `.tran TSTEP TSTOP [TSTART [TMAX]]` request.
///
/// The solver meets every multiple of TSTEP, or of the largest equal part of it that does
/// not exceed TMAX, and takes smaller steps where the error asks for them.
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

/// The same request in seconds.
#[derive(Clone, Copy)]
pub(crate) struct Seconds {
    pub step: f64,
    pub stop: f64,
    pub start: f64,
    pub max_step: f64,
}

impl Seconds {
    /// The step the solver takes before output subdivision.
    pub fn internal_step(self) -> f64 {
        self.max_step
    }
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
            return Err(".tran print step must be finite and positive".into());
        }
        if !(stop.is_finite() && stop > 0.) {
            return Err(".tran stop time must be finite and positive".into());
        }
        if !(start.is_finite() && (0. ..stop).contains(&start)) {
            return Err(".tran start time must be finite and lie in [0, TSTOP)".into());
        }
        if max_step.is_some_and(|m| !(m.is_finite() && m > 0.)) {
            return Err(".tran maximum step must be finite and positive".into());
        }
        Ok(Self {
            step: Time::from_base(step),
            stop: Time::from_base(stop),
            start: Time::from_base(start),
            max_step: max_step.map(Time::from_base),
        })
    }

    /// The largest step that the request allows.
    #[must_use]
    pub fn internal_step(&self) -> Time {
        self.max_step.unwrap_or(self.step)
    }

    pub(crate) fn seconds(self) -> Seconds {
        Seconds {
            step: self.step.into_base(),
            stop: self.stop.into_base(),
            start: self.start.into_base(),
            max_step: self.internal_step().into_base(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn r17_13_from_values_rejects_non_finite_inputs() {
        for bad in [
            &[f64::NAN, 1.0][..],
            &[f64::INFINITY, 1.0],
            &[1e-3, f64::NAN],
            &[1e-3, f64::INFINITY],
            &[1e-3, 1.0, f64::NAN],
            &[1e-3, 1.0, 0.0, f64::NAN],
            &[1e-3, 1.0, 0.0, f64::INFINITY],
        ] {
            assert!(
                TranSpec::from_values(bad).is_err(),
                "expected error for {bad:?}"
            );
        }
    }
}
