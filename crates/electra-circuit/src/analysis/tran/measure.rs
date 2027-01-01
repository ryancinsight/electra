//! Transient measurement statements (`.meas tran`) and typed post-processing evaluation.
//!
//! Shared signal selection ([`TranSignal`]) and typed results ([`MeasureValue`],
//! [`MeasuredValue`]) are reused by tolerance studies (`Study::measure_time`,
//! `Study::measure_voltage`, `Study::measure_current`).
use super::{SampleRows, TranSampleView, TransientRun};
#[cfg(doc)]
use super::{TranSample, Transient};
use crate::{Dimensionless, ElectricCurrent, ElectricPotential, Frequency, Instant, Time};
use std::error::Error;
use std::fmt;

/// Physical dimension produced by a [`TranMeasure`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MeasureDim {
    /// Time in seconds (`when`, `trig`/`targ`).
    Time,
    /// Voltage in volts (windowed statistics on a voltage signal).
    Voltage,
    /// Current in amperes (windowed statistics on a current signal).
    Current,
}

/// Signal referenced by a transient measurement statement.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum TranSignal {
    /// Node voltage `V(node)` relative to ground (`0`).
    Voltage(String),
    /// Differential node voltage `V(pos, neg) = V(pos) - V(neg)`.
    VoltageDiff(String, String),
    /// Voltage-defined branch current `I(part)` (`V`, `L`, `E`, or `H`, matching
    /// [`TranSample::amperes`]).
    Current(String),
}

impl TranSignal {
    /// True when the signal measures electrical current rather than voltage.
    #[must_use]
    pub fn is_current(&self) -> bool {
        matches!(self, Self::Current(_))
    }

    /// Canonical SPICE-style signal text for diagnostics.
    #[must_use]
    pub fn display_name(&self) -> String {
        match self {
            Self::Voltage(node) => format!("V({node})"),
            Self::VoltageDiff(pos, neg) => format!("V({pos}, {neg})"),
            Self::Current(part) => format!("I({part})"),
        }
    }

    fn eval(&self, sample: TranSampleView<'_>, measure: &str) -> Result<f64, MeasureError> {
        let lookup_node = |node: &str| -> Result<f64, MeasureError> {
            if node == "0" || node.eq_ignore_ascii_case("gnd") {
                return Ok(0.);
            }
            sample
                .volts
                .get(node)
                .map(|value| value.into_base())
                .ok_or_else(|| MeasureError::MissingSignal {
                    measure: measure.to_owned(),
                    signal: node.to_owned(),
                })
        };
        match self {
            Self::Voltage(node) => lookup_node(node),
            Self::VoltageDiff(pos, neg) => Ok(lookup_node(pos)? - lookup_node(neg)?),
            Self::Current(part) => sample
                .amperes
                .get(part)
                .map(|value| value.into_base())
                .ok_or_else(|| MeasureError::MissingSignal {
                    measure: measure.to_owned(),
                    signal: part.to_owned(),
                }),
        }
    }
}

/// Which crossing occurrence to select in a `WHEN`, `TRIG`, or `TARG` clause.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CrossingEdge {
    /// `n`-th rising crossing (`1`-based).
    Rise(usize),
    /// `n`-th falling crossing (`1`-based).
    Fall(usize),
    /// `n`-th crossing in either direction (`1`-based).
    Cross(usize),
    /// Last rising crossing in the trace.
    RiseLast,
    /// Last falling crossing in the trace.
    FallLast,
    /// Last crossing in either direction in the trace.
    CrossLast,
}

impl CrossingEdge {
    fn validate(self, measure: &str) -> Result<(), MeasureError> {
        match self {
            Self::Rise(0) | Self::Fall(0) | Self::Cross(0) => Err(MeasureError::InvalidSpec {
                measure: measure.to_owned(),
                reason: "crossing occurrence must be >= 1".into(),
            }),
            _ => Ok(()),
        }
    }
}

/// Threshold-crossing event specification used by `WHEN`, `TRIG`, and `TARG`.
#[derive(Clone, Debug, PartialEq)]
pub struct CrossingSpec {
    /// Signal whose crossing is detected.
    pub signal: TranSignal,
    /// Threshold value in SI base units (volts for voltage signals, amperes for current signals).
    pub target: f64,
    /// Crossing direction and occurrence selector.
    pub edge: CrossingEdge,
    /// Optional start delay `TD` before searching for crossings.
    pub td: Option<Time>,
}

impl CrossingSpec {
    /// Construct a voltage crossing specification with an Aequitas [`ElectricPotential`] target.
    #[must_use]
    pub fn voltage(
        signal: TranSignal,
        target: ElectricPotential,
        edge: CrossingEdge,
        td: Option<Time>,
    ) -> Self {
        Self {
            signal,
            target: target.into_base(),
            edge,
            td,
        }
    }

    /// Construct a current crossing specification with an Aequitas [`ElectricCurrent`] target.
    #[must_use]
    pub fn current(
        signal: TranSignal,
        target: ElectricCurrent,
        edge: CrossingEdge,
        td: Option<Time>,
    ) -> Self {
        Self {
            signal,
            target: target.into_base(),
            edge,
            td,
        }
    }
}

/// Operation evaluated by a [`TranMeasure`].
#[derive(Clone, Debug, PartialEq)]
pub enum MeasureKind {
    /// Crossing time `WHEN sig = target [RISE|FALL|CROSS=n|LAST] [TD=t]`.
    When(CrossingSpec),
    /// Delay `t_targ - t_trig` between two crossings.
    TrigTarg {
        /// Trigger crossing specification.
        trig: CrossingSpec,
        /// Target crossing specification.
        targ: CrossingSpec,
    },
    /// Maximum value of `signal` over `[from, to]`.
    Max {
        /// Signal to inspect.
        signal: TranSignal,
        /// Optional window start instant.
        from: Option<Instant>,
        /// Optional window end instant.
        to: Option<Instant>,
    },
    /// Minimum value of `signal` over `[from, to]`.
    Min {
        /// Signal to inspect.
        signal: TranSignal,
        /// Optional window start instant.
        from: Option<Instant>,
        /// Optional window end instant.
        to: Option<Instant>,
    },
    /// Peak-to-peak (`max - min`) of `signal` over `[from, to]`.
    Pp {
        /// Signal to inspect.
        signal: TranSignal,
        /// Optional window start instant.
        from: Option<Instant>,
        /// Optional window end instant.
        to: Option<Instant>,
    },
    /// Time-weighted trapezoidal average of `signal` over `[from, to]`.
    Avg {
        /// Signal to inspect.
        signal: TranSignal,
        /// Optional window start instant.
        from: Option<Instant>,
        /// Optional window end instant.
        to: Option<Instant>,
    },
    /// Time-weighted RMS of `signal` over `[from, to]`.
    Rms {
        /// Signal to inspect.
        signal: TranSignal,
        /// Optional window start instant.
        from: Option<Instant>,
        /// Optional window end instant.
        to: Option<Instant>,
    },
}

/// Named transient measurement statement (`.meas tran`).
#[derive(Clone, Debug, PartialEq)]
pub struct TranMeasure {
    /// Measurement identifier.
    pub name: String,
    /// Measurement operation.
    pub kind: MeasureKind,
}

impl TranMeasure {
    /// The signals that the measurement reads.
    pub fn signals(&self) -> impl Iterator<Item = &TranSignal> {
        let signals = match &self.kind {
            MeasureKind::When(crossing) => [Some(&crossing.signal), None],
            MeasureKind::TrigTarg { trig, targ } => [Some(&trig.signal), Some(&targ.signal)],
            MeasureKind::Max { signal, .. }
            | MeasureKind::Min { signal, .. }
            | MeasureKind::Pp { signal, .. }
            | MeasureKind::Avg { signal, .. }
            | MeasureKind::Rms { signal, .. } => [Some(signal), None],
        };
        signals.into_iter().flatten()
    }

    /// Create a `WHEN` crossing-time measurement.
    #[must_use]
    pub fn when(name: impl Into<String>, crossing: CrossingSpec) -> Self {
        Self {
            name: name.into(),
            kind: MeasureKind::When(crossing),
        }
    }

    /// Create a `TRIG`/`TARG` delay measurement (`t_targ - t_trig`).
    #[must_use]
    pub fn trig_targ(name: impl Into<String>, trig: CrossingSpec, targ: CrossingSpec) -> Self {
        Self {
            name: name.into(),
            kind: MeasureKind::TrigTarg { trig, targ },
        }
    }

    /// Create a windowed `MAX` measurement.
    #[must_use]
    pub fn max(
        name: impl Into<String>,
        signal: TranSignal,
        from: Option<Instant>,
        to: Option<Instant>,
    ) -> Self {
        Self {
            name: name.into(),
            kind: MeasureKind::Max { signal, from, to },
        }
    }

    /// Create a windowed `MIN` measurement.
    #[must_use]
    pub fn min(
        name: impl Into<String>,
        signal: TranSignal,
        from: Option<Instant>,
        to: Option<Instant>,
    ) -> Self {
        Self {
            name: name.into(),
            kind: MeasureKind::Min { signal, from, to },
        }
    }

    /// Create a windowed `PP` (peak-to-peak) measurement.
    #[must_use]
    pub fn pp(
        name: impl Into<String>,
        signal: TranSignal,
        from: Option<Instant>,
        to: Option<Instant>,
    ) -> Self {
        Self {
            name: name.into(),
            kind: MeasureKind::Pp { signal, from, to },
        }
    }

    /// Create a windowed `AVG` (time-weighted average) measurement.
    #[must_use]
    pub fn avg(
        name: impl Into<String>,
        signal: TranSignal,
        from: Option<Instant>,
        to: Option<Instant>,
    ) -> Self {
        Self {
            name: name.into(),
            kind: MeasureKind::Avg { signal, from, to },
        }
    }

    /// Create a windowed `RMS` (time-weighted root-mean-square) measurement.
    #[must_use]
    pub fn rms(
        name: impl Into<String>,
        signal: TranSignal,
        from: Option<Instant>,
        to: Option<Instant>,
    ) -> Self {
        Self {
            name: name.into(),
            kind: MeasureKind::Rms { signal, from, to },
        }
    }

    /// Create a rising-edge transition time (`t_high - t_low`) measurement using `TrigTarg`.
    ///
    /// Note: `TrigTarg` evaluates `trig` (`low`) and `targ` (`high`) independently using the
    /// same `td` start delay. If the signal starts between `low` and `high`, prefer
    /// [`Transient::measure_rise_time`] which guarantees `t_high >= t_low`.
    #[must_use]
    pub fn rise_time(
        name: impl Into<String>,
        signal: TranSignal,
        low: f64,
        high: f64,
        occurrence: usize,
        td: Option<Time>,
    ) -> Self {
        Self::trig_targ(
            name,
            CrossingSpec {
                signal: signal.clone(),
                target: low,
                edge: CrossingEdge::Rise(occurrence),
                td,
            },
            CrossingSpec {
                signal,
                target: high,
                edge: CrossingEdge::Rise(occurrence),
                td,
            },
        )
    }

    /// Create a falling-edge transition time (`t_low - t_high`) measurement using `TrigTarg`.
    ///
    /// Note: `TrigTarg` evaluates `trig` (`high`) and `targ` (`low`) independently using the
    /// same `td` start delay. If the signal starts between `low` and `high`, prefer
    /// [`Transient::measure_fall_time`] which guarantees `t_low >= t_high`.
    #[must_use]
    pub fn fall_time(
        name: impl Into<String>,
        signal: TranSignal,
        high: f64,
        low: f64,
        occurrence: usize,
        td: Option<Time>,
    ) -> Self {
        Self::trig_targ(
            name,
            CrossingSpec {
                signal: signal.clone(),
                target: high,
                edge: CrossingEdge::Fall(occurrence),
                td,
            },
            CrossingSpec {
                signal,
                target: low,
                edge: CrossingEdge::Fall(occurrence),
                td,
            },
        )
    }

    /// Create an input-to-output propagation delay (`t_out - t_in`) measurement using `TrigTarg`.
    ///
    /// Note: `TrigTarg` evaluates `trig` (`input`) and `targ` (`output`) independently with the
    /// same `td` start delay. For automatic causal edge pairing across both rising and falling
    /// edges, use [`Transient::measure_propagation_delay`].
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub fn propagation_delay(
        name: impl Into<String>,
        input: TranSignal,
        output: TranSignal,
        threshold_in: f64,
        threshold_out: f64,
        input_edge: CrossingEdge,
        output_edge: CrossingEdge,
        td: Option<Time>,
    ) -> Self {
        Self::trig_targ(
            name,
            CrossingSpec {
                signal: input,
                target: threshold_in,
                edge: input_edge,
                td,
            },
            CrossingSpec {
                signal: output,
                target: threshold_out,
                edge: output_edge,
                td,
            },
        )
    }

    /// Create a channel-to-channel skew (`t_b - t_a`) measurement using `TrigTarg`.
    ///
    /// Positive when `signal_b` lags `signal_a`, negative when `signal_b` leads `signal_a`.
    /// Note: `TrigTarg` evaluates both crossings independently with the same `td` start delay.
    #[must_use]
    pub fn skew(
        name: impl Into<String>,
        signal_a: TranSignal,
        signal_b: TranSignal,
        threshold: f64,
        edge: CrossingEdge,
        td: Option<Time>,
    ) -> Self {
        Self::trig_targ(
            name,
            CrossingSpec {
                signal: signal_a,
                target: threshold,
                edge,
                td,
            },
            CrossingSpec {
                signal: signal_b,
                target: threshold,
                edge,
                td,
            },
        )
    }

    /// Physical dimension of the quantity produced by this measurement.
    #[must_use]
    pub fn output_kind(&self) -> MeasureDim {
        match &self.kind {
            MeasureKind::When(_) | MeasureKind::TrigTarg { .. } => MeasureDim::Time,
            MeasureKind::Max { signal, .. }
            | MeasureKind::Min { signal, .. }
            | MeasureKind::Pp { signal, .. }
            | MeasureKind::Avg { signal, .. }
            | MeasureKind::Rms { signal, .. } => {
                if signal.is_current() {
                    MeasureDim::Current
                } else {
                    MeasureDim::Voltage
                }
            }
        }
    }
}

/// Typed scalar result of evaluating a [`TranMeasure`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MeasureValue {
    /// Time quantity (from `when` or `trig`/`targ`).
    Time(Time),
    /// Voltage quantity (from windowed statistics on a voltage signal).
    Voltage(ElectricPotential),
    /// Current quantity (from windowed statistics on a current signal).
    Current(ElectricCurrent),
}

impl MeasureValue {
    /// Raw SI base value (`s`, `V`, or `A`).
    #[must_use]
    pub fn into_base(self) -> f64 {
        match self {
            Self::Time(v) => v.into_base(),
            Self::Voltage(v) => v.into_base(),
            Self::Current(v) => v.into_base(),
        }
    }
}

/// Named measurement output from [`Transient::measure_all`].
#[derive(Clone, Debug, PartialEq)]
pub struct MeasuredValue {
    /// Measurement identifier.
    pub name: String,
    /// Typed measured quantity.
    pub value: MeasureValue,
}

/// Failure while validating or evaluating a transient measurement.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MeasureError {
    /// Referenced node or branch was absent from the transient samples.
    MissingSignal {
        /// Measurement name.
        measure: String,
        /// Missing node or part name.
        signal: String,
    },
    /// Requested threshold crossing did not occur within the trace.
    NoCrossing {
        /// Measurement name.
        measure: String,
        /// Signal description.
        signal: String,
    },
    /// Window `[from, to]` was empty, inverted, or outside the trace.
    EmptyWindow {
        /// Measurement name.
        measure: String,
    },
    /// Invalid measurement specification (e.g. `rise=0` or non-finite value).
    InvalidSpec {
        /// Measurement name.
        measure: String,
        /// Human-readable reason.
        reason: String,
    },
}

impl fmt::Display for MeasureError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingSignal { measure, signal } => {
                write!(f, "measurement '{measure}': missing signal '{signal}'")
            }
            Self::NoCrossing { measure, signal } => {
                write!(f, "measurement '{measure}': no crossing for {signal}")
            }
            Self::EmptyWindow { measure } => {
                write!(f, "measurement '{measure}': empty or invalid time window")
            }
            Self::InvalidSpec { measure, reason } => {
                write!(f, "measurement '{measure}': {reason}")
            }
        }
    }
}

impl Error for MeasureError {}

/// Turn-on (`t_PLH`) and turn-off (`t_PHL`) propagation delays between an input and output signal.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct PropagationDelay {
    /// Propagation delay for an output rising transition (`t_out_rise - t_in_edge`).
    pub t_plh: Option<Time>,
    /// Propagation delay for an output falling transition (`t_out_fall - t_in_edge`).
    pub t_phl: Option<Time>,
    /// Pulse-width distortion `|t_PLH - t_PHL|`, when both transitions are observed.
    pub pulse_width_distortion: Option<Time>,
}

/// Measured period, pulse widths, duty ratio, and frequency of a periodic waveform.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct DutyCycle {
    /// Full switching period `t_rise_{n+1} - t_rise_n`.
    pub period: Time,
    /// Active-high pulse duration `t_fall - t_rise_n`.
    pub t_on: Time,
    /// Inactive-low duration `t_rise_{n+1} - t_fall`.
    pub t_off: Time,
    /// Duty ratio `t_on / period`.
    pub duty: Dimensionless,
    /// Switching frequency `1 / period`.
    pub frequency: Frequency,
}

/// Dead-time and shoot-through measurement between complementary gate waveforms.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct DeadTimeMeasurement {
    /// Dead times from high-side turn-off to low-side turn-on (negative indicates shoot-through).
    pub high_to_low: Vec<Time>,
    /// Dead times from low-side turn-off to high-side turn-on (negative indicates shoot-through).
    pub low_to_high: Vec<Time>,
    /// Minimum observed dead time across all transitions (negative if any shoot-through occurred).
    pub min_dead_time: Time,
    /// Maximum simultaneous overlap duration (`0` when no shoot-through occurred).
    pub max_overlap: Time,
    /// True when both gates were simultaneously above threshold.
    pub has_shoot_through: bool,
}

/// Setup and hold timing margins of a data signal relative to a clock edge.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct SetupHoldMeasurement {
    /// Clock crossing instant.
    pub clock_time: Time,
    /// Time from the last data transition at or before `clock_time` to `clock_time`.
    pub setup_time: Option<Time>,
    /// Time from `clock_time` to the first data transition at or after `clock_time`.
    pub hold_time: Option<Time>,
}

/// Edges of a clock against an ideal one with the same period and the best phase.
///
/// Crosstalk and noise move the edges of a clock, hide some of them and add others. A circuit
/// with ideal sources for its timing shows none of this.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct ClockMeasurement {
    /// Periods with an edge.
    pub edges: usize,
    /// Periods between the first and the last edge without one.
    pub missing: usize,
    /// Edges beyond the one of a period that is closest to the ideal one.
    pub extra: usize,
    /// First ideal edge, which lets half of the edges come early and half late.
    pub phase: Time,
    /// Range of the deviations of the edges.
    pub peak_to_peak: Time,
    /// Root of the mean square of the deviations from their mean.
    pub rms: Time,
}

/// Settling-time measurement into a symmetric tolerance band `|y(t) - final_value| <= tolerance_band`.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct SettlingMeasurement {
    /// Elapsed time from `start_time` until the signal enters and stays inside the band.
    /// `None` if the signal is still outside the band at the end of the trace.
    pub settling_time: Option<Time>,
    /// Instant at which the signal permanently enters the tolerance band.
    pub settled_at: Option<Time>,
    /// Peak absolute deviation `max |y(t) - final_value|` over `[start_time, t_end]`.
    pub peak_deviation: f64,
    /// Final absolute deviation `|y(t_end) - final_value|`.
    pub final_deviation: f64,
    /// True when the signal is inside the tolerance band at the end of the trace.
    pub settled: bool,
}

impl<S: SampleRows> TransientRun<S> {
    /// Evaluate a single [`TranMeasure`] against this transient trace.
    pub fn measure(&self, spec: &TranMeasure) -> Result<MeasureValue, MeasureError> {
        let name = spec.name.as_str();
        if self.samples.rows().len() == 0 {
            return Err(MeasureError::EmptyWindow {
                measure: name.to_owned(),
            });
        }
        match &spec.kind {
            MeasureKind::When(crossing) => {
                let t = find_crossing(&self.samples, crossing, name)?;
                Ok(MeasureValue::Time(Time::from_base(t)))
            }
            MeasureKind::TrigTarg { trig, targ } => {
                let t_trig = find_crossing(&self.samples, trig, name)?;
                let t_targ = find_crossing(&self.samples, targ, name)?;
                Ok(MeasureValue::Time(Time::from_base(t_targ - t_trig)))
            }
            MeasureKind::Max { signal, from, to } => {
                let val = windowed(&self.samples, signal, *from, *to, name, StatOp::Max)?;
                Ok(wrap_signal(signal, val))
            }
            MeasureKind::Min { signal, from, to } => {
                let val = windowed(&self.samples, signal, *from, *to, name, StatOp::Min)?;
                Ok(wrap_signal(signal, val))
            }
            MeasureKind::Pp { signal, from, to } => {
                let val = windowed(&self.samples, signal, *from, *to, name, StatOp::Pp)?;
                Ok(wrap_signal(signal, val))
            }
            MeasureKind::Avg { signal, from, to } => {
                let val = windowed(&self.samples, signal, *from, *to, name, StatOp::Avg)?;
                Ok(wrap_signal(signal, val))
            }
            MeasureKind::Rms { signal, from, to } => {
                let val = windowed(&self.samples, signal, *from, *to, name, StatOp::Rms)?;
                Ok(wrap_signal(signal, val))
            }
        }
    }

    /// Evaluate all `specs` in order, returning named typed values.
    pub fn measure_all(&self, specs: &[TranMeasure]) -> Result<Vec<MeasuredValue>, MeasureError> {
        specs
            .iter()
            .map(|spec| {
                self.measure(spec).map(|value| MeasuredValue {
                    name: spec.name.clone(),
                    value,
                })
            })
            .collect()
    }

    /// Measure the rising-edge transition time from `v_low` to `v_high` (`v_low < v_high`),
    /// pairing the `occurrence`-th rising crossing of `v_low` with the first subsequent rising
    /// crossing of `v_high`.
    pub fn measure_rise_time(
        &self,
        signal: &TranSignal,
        v_low: f64,
        v_high: f64,
        occurrence: usize,
        td: Option<Time>,
    ) -> Result<Time, MeasureError> {
        const NAME: &str = "rise_time";
        if !(v_low.is_finite() && v_high.is_finite() && v_low < v_high) {
            return Err(MeasureError::InvalidSpec {
                measure: NAME.into(),
                reason: "rise_time requires finite v_low < v_high".into(),
            });
        }
        CrossingEdge::Rise(occurrence).validate(NAME)?;
        let series = extract_series(&self.samples, signal, NAME)?;
        let t_min = resolve_td(td, series[0].0, NAME)?;
        let lo_crossings: Vec<f64> = find_all_crossings(&series, v_low, t_min)
            .into_iter()
            .filter_map(|(t, rising)| rising.then_some(t))
            .collect();
        let Some(&t_lo) = lo_crossings.get(occurrence - 1) else {
            return Err(MeasureError::NoCrossing {
                measure: NAME.into(),
                signal: signal.display_name(),
            });
        };
        let hi = find_all_crossings(&series, v_high, t_lo)
            .into_iter()
            .find_map(|(t, rising)| (rising && t >= t_lo).then_some(t));
        let Some(t_hi) = hi else {
            return Err(MeasureError::NoCrossing {
                measure: NAME.into(),
                signal: signal.display_name(),
            });
        };
        Ok(Time::from_base((t_hi - t_lo).max(0.)))
    }

    /// Measure the falling-edge transition time from `v_high` to `v_low` (`v_low < v_high`),
    /// pairing the `occurrence`-th falling crossing of `v_high` with the first subsequent
    /// falling crossing of `v_low`.
    pub fn measure_fall_time(
        &self,
        signal: &TranSignal,
        v_high: f64,
        v_low: f64,
        occurrence: usize,
        td: Option<Time>,
    ) -> Result<Time, MeasureError> {
        const NAME: &str = "fall_time";
        if !(v_low.is_finite() && v_high.is_finite() && v_low < v_high) {
            return Err(MeasureError::InvalidSpec {
                measure: NAME.into(),
                reason: "fall_time requires finite v_low < v_high".into(),
            });
        }
        CrossingEdge::Fall(occurrence).validate(NAME)?;
        let series = extract_series(&self.samples, signal, NAME)?;
        let t_min = resolve_td(td, series[0].0, NAME)?;
        let hi_crossings: Vec<f64> = find_all_crossings(&series, v_high, t_min)
            .into_iter()
            .filter_map(|(t, rising)| (!rising).then_some(t))
            .collect();
        let Some(&t_hi) = hi_crossings.get(occurrence - 1) else {
            return Err(MeasureError::NoCrossing {
                measure: NAME.into(),
                signal: signal.display_name(),
            });
        };
        let lo = find_all_crossings(&series, v_low, t_hi)
            .into_iter()
            .find_map(|(t, rising)| (!rising && t >= t_hi).then_some(t));
        let Some(t_lo) = lo else {
            return Err(MeasureError::NoCrossing {
                measure: NAME.into(),
                signal: signal.display_name(),
            });
        };
        Ok(Time::from_base((t_lo - t_hi).max(0.)))
    }

    /// Measure causal rising (`t_PLH`) and falling (`t_PHL`) propagation delays from `input` to
    /// `output`, pairing each input edge with the first subsequent matching output edge.
    pub fn measure_propagation_delay(
        &self,
        input: &TranSignal,
        output: &TranSignal,
        threshold_in: f64,
        threshold_out: f64,
        inverting: bool,
        td: Option<Time>,
    ) -> Result<PropagationDelay, MeasureError> {
        const NAME: &str = "propagation_delay";
        if !(threshold_in.is_finite() && threshold_out.is_finite()) {
            return Err(MeasureError::InvalidSpec {
                measure: NAME.into(),
                reason: "thresholds must be finite".into(),
            });
        }
        let in_series = extract_series(&self.samples, input, NAME)?;
        let out_series = extract_series(&self.samples, output, NAME)?;
        let t_min = resolve_td(td, in_series[0].0, NAME)?;
        let in_edges = find_all_crossings(&in_series, threshold_in, t_min);
        let out_edges = find_all_crossings(&out_series, threshold_out, t_min);

        let pair = |in_rising: bool, out_rising: bool| -> Option<Time> {
            let t_in = in_edges
                .iter()
                .find_map(|&(t, r)| (r == in_rising).then_some(t))?;
            let t_out = out_edges
                .iter()
                .find_map(|&(t, r)| (r == out_rising && t >= t_in).then_some(t))?;
            Some(Time::from_base(t_out - t_in))
        };

        let t_plh = pair(!inverting, true);
        let t_phl = pair(inverting, false);
        if t_plh.is_none() && t_phl.is_none() {
            return Err(MeasureError::NoCrossing {
                measure: NAME.into(),
                signal: output.display_name(),
            });
        }
        let pulse_width_distortion = match (t_plh, t_phl) {
            (Some(a), Some(b)) => Some(Time::from_base((a.into_base() - b.into_base()).abs())),
            _ => None,
        };
        Ok(PropagationDelay {
            t_plh,
            t_phl,
            pulse_width_distortion,
        })
    }

    /// Measure channel-to-channel skew `t_b - t_a` at `threshold` on `edge`.
    pub fn measure_skew(
        &self,
        signal_a: &TranSignal,
        signal_b: &TranSignal,
        threshold: f64,
        edge: CrossingEdge,
        td: Option<Time>,
    ) -> Result<Time, MeasureError> {
        let spec = TranMeasure::skew(
            "skew",
            signal_a.clone(),
            signal_b.clone(),
            threshold,
            edge,
            td,
        );
        match self.measure(&spec)? {
            MeasureValue::Time(dt) => Ok(dt),
            _ => unreachable!("skew always produces Time"),
        }
    }

    /// Measure switching period, active-high width `t_on`, low width `t_off`, duty ratio, and
    /// frequency for the `occurrence`-th full cycle starting on a rising crossing of `threshold`.
    pub fn measure_duty_cycle(
        &self,
        signal: &TranSignal,
        threshold: f64,
        occurrence: usize,
        td: Option<Time>,
    ) -> Result<DutyCycle, MeasureError> {
        const NAME: &str = "duty_cycle";
        if !threshold.is_finite() {
            return Err(MeasureError::InvalidSpec {
                measure: NAME.into(),
                reason: "threshold must be finite".into(),
            });
        }
        CrossingEdge::Rise(occurrence).validate(NAME)?;
        let series = extract_series(&self.samples, signal, NAME)?;
        let t_min = resolve_td(td, series[0].0, NAME)?;
        let all = find_all_crossings(&series, threshold, t_min);
        let rises: Vec<f64> = all.iter().filter_map(|&(t, r)| r.then_some(t)).collect();
        let (Some(&t_r1), Some(&t_r2)) = (rises.get(occurrence - 1), rises.get(occurrence)) else {
            return Err(MeasureError::NoCrossing {
                measure: NAME.into(),
                signal: signal.display_name(),
            });
        };
        let t_fall = all
            .iter()
            .find_map(|&(t, r)| (!r && t > t_r1 && t < t_r2).then_some(t));
        let Some(t_f) = t_fall else {
            return Err(MeasureError::NoCrossing {
                measure: NAME.into(),
                signal: signal.display_name(),
            });
        };
        let period = t_r2 - t_r1;
        let t_on = t_f - t_r1;
        let t_off = t_r2 - t_f;
        Ok(DutyCycle {
            period: Time::from_base(period),
            t_on: Time::from_base(t_on),
            t_off: Time::from_base(t_off),
            duty: Dimensionless::from_base(t_on / period),
            frequency: Frequency::from_base(period.recip()),
        })
    }

    /// Measure dead time and shoot-through overlap between complementary high-side and low-side
    /// gate waveforms using active-high interval extraction.
    ///
    /// Unlike naive crossing subtraction, extracting active-high intervals ensures that
    /// shoot-through overlap reports negative dead time (`-overlap`) rather than jumping to the
    /// next switching cycle (`+T`).
    pub fn measure_dead_time(
        &self,
        high_gate: &TranSignal,
        low_gate: &TranSignal,
        threshold: f64,
        td: Option<Time>,
    ) -> Result<DeadTimeMeasurement, MeasureError> {
        const NAME: &str = "dead_time";
        if !threshold.is_finite() {
            return Err(MeasureError::InvalidSpec {
                measure: NAME.into(),
                reason: "threshold must be finite".into(),
            });
        }
        let h_series = extract_series(&self.samples, high_gate, NAME)?;
        let l_series = extract_series(&self.samples, low_gate, NAME)?;
        let t_min = resolve_td(td, h_series[0].0, NAME)?;

        let h_ints = extract_active_intervals(&h_series, threshold, t_min);
        let l_ints = extract_active_intervals(&l_series, threshold, t_min);
        if h_ints.is_empty() && l_ints.is_empty() {
            return Err(MeasureError::NoCrossing {
                measure: NAME.into(),
                signal: high_gate.display_name(),
            });
        }

        // Direct overlap scan catches any simultaneous conduction, including full containment.
        let mut max_overlap = 0.0_f64;
        for &(h_on, h_off, _, _) in &h_ints {
            for &(l_on, l_off, _, _) in &l_ints {
                let ov = h_off.min(l_off) - h_on.max(l_on);
                if ov > max_overlap {
                    max_overlap = ov;
                }
            }
        }

        // High-to-low transitions: pair each interior H turn-off with the first L pulse that
        // starts at or after H turned on, ends after H turn-off, and begins before the next H pulse.
        let mut high_to_low = Vec::new();
        for (i, &(h_on, h_off, _, end_int)) in h_ints.iter().enumerate() {
            if !end_int {
                continue;
            }
            let next_h_on = h_ints.get(i + 1).map_or(f64::INFINITY, |x| x.0);
            if let Some(&(l_on, _, _, _)) = l_ints
                .iter()
                .find(|&&(l_on, l_off, _, _)| l_on >= h_on && l_off > h_off && l_on < next_h_on)
            {
                high_to_low.push(Time::from_base(l_on - h_off));
            }
        }

        // Low-to-high transitions: pair each interior L turn-off with the first H pulse that
        // starts at or after L turned on, ends after L turn-off, and begins before the next L pulse.
        let mut low_to_high = Vec::new();
        for (j, &(l_on, l_off, _, end_int)) in l_ints.iter().enumerate() {
            if !end_int {
                continue;
            }
            let next_l_on = l_ints.get(j + 1).map_or(f64::INFINITY, |x| x.0);
            if let Some(&(h_on, _, _, _)) = h_ints
                .iter()
                .find(|&&(h_on, h_off, _, _)| h_on >= l_on && h_off > l_off && h_on < next_l_on)
            {
                low_to_high.push(Time::from_base(h_on - l_off));
            }
        }

        if high_to_low.is_empty() && low_to_high.is_empty() && max_overlap == 0. {
            return Err(MeasureError::NoCrossing {
                measure: NAME.into(),
                signal: low_gate.display_name(),
            });
        }

        let mut min_dt = high_to_low
            .iter()
            .chain(&low_to_high)
            .map(|t| t.into_base())
            .fold(f64::INFINITY, f64::min);
        if max_overlap > 0. {
            min_dt = min_dt.min(-max_overlap);
        }

        Ok(DeadTimeMeasurement {
            high_to_low,
            low_to_high,
            min_dead_time: Time::from_base(min_dt),
            max_overlap: Time::from_base(max_overlap),
            has_shoot_through: max_overlap > 0.,
        })
    }

    /// Measure data setup and hold margins around the specified `clock_edge`.
    pub fn measure_setup_hold(
        &self,
        data: &TranSignal,
        clock: &TranSignal,
        data_threshold: f64,
        clock_threshold: f64,
        clock_edge: CrossingEdge,
        td: Option<Time>,
    ) -> Result<SetupHoldMeasurement, MeasureError> {
        const NAME: &str = "setup_hold";
        if !(data_threshold.is_finite() && clock_threshold.is_finite()) {
            return Err(MeasureError::InvalidSpec {
                measure: NAME.into(),
                reason: "thresholds must be finite".into(),
            });
        }
        let clk_spec = CrossingSpec {
            signal: clock.clone(),
            target: clock_threshold,
            edge: clock_edge,
            td,
        };
        let t_clk = find_crossing(&self.samples, &clk_spec, NAME)?;
        let data_series = extract_series(&self.samples, data, NAME)?;
        let data_edges = find_all_crossings(&data_series, data_threshold, data_series[0].0);

        let setup_time = data_edges
            .iter()
            .filter_map(|&(t, _)| (t <= t_clk).then_some(t_clk - t))
            .next_back()
            .map(Time::from_base);
        let hold_time = data_edges
            .iter()
            .find_map(|&(t, _)| (t >= t_clk).then_some(t - t_clk))
            .map(Time::from_base);

        Ok(SetupHoldMeasurement {
            clock_time: Time::from_base(t_clk),
            setup_time,
            hold_time,
        })
    }

    /// Compare the edges of a clock in one direction with those of an ideal clock.
    pub fn measure_clock(
        &self,
        clock: &TranSignal,
        threshold: f64,
        rising: bool,
        period: Time,
        td: Option<Time>,
    ) -> Result<ClockMeasurement, MeasureError> {
        const NAME: &str = "clock";
        let period = period.into_base();
        if !(threshold.is_finite() && period.is_finite() && period > 0.) {
            return Err(MeasureError::InvalidSpec {
                measure: NAME.into(),
                reason: "the threshold must be finite and the period positive".into(),
            });
        }
        let series = extract_series(&self.samples, clock, NAME)?;
        let start = resolve_td(td, series[0].0, NAME)?;
        let edges: Vec<f64> = find_all_crossings(&series, threshold, start)
            .into_iter()
            .filter_map(|(t, up)| (up == rising).then_some(t))
            .collect();
        let Some(&first) = edges.first() else {
            return Err(MeasureError::NoCrossing {
                measure: NAME.into(),
                signal: clock.display_name(),
            });
        };
        let place = |t: f64, phase: f64| {
            let number = ((t - phase) / period).round();
            (number, (t - phase) - number * period)
        };
        let median = |mut values: Vec<f64>| {
            values.sort_by(f64::total_cmp);
            let half = values.len() / 2;
            if values.len() % 2 == 1 {
                values[half]
            } else {
                0.5 * (values[half - 1] + values[half])
            }
        };
        // Any single edge can be far off, so the phase follows from all of them: from the mean
        // direction on a circle, and then from the median.
        let [sine, cosine] = edges.iter().fold([0., 0.], |[sine, cosine], t| {
            let (s, c) = (std::f64::consts::TAU * ((t - first) / period).fract()).sin_cos();
            [sine + s, cosine + c]
        });
        let mut phase = first + period * sine.atan2(cosine) / std::f64::consts::TAU;
        for _ in 0..2 {
            phase += median(edges.iter().map(|&t| place(t, phase).1).collect());
        }
        let mut kept: Vec<(f64, f64)> = Vec::new();
        for &t in &edges {
            let (number, off) = place(t, phase);
            match kept.last_mut() {
                Some((last, best)) if *last == number => {
                    if off.abs() < best.abs() {
                        *best = off;
                    }
                }
                _ => kept.push((number, off)),
            }
        }
        let count = kept.len() as f64;
        let mean = kept.iter().map(|(_, off)| off).sum::<f64>() / count;
        let square = kept
            .iter()
            .map(|(_, off)| (off - mean).powi(2))
            .sum::<f64>()
            / count;
        let range = kept.iter().fold(
            [f64::INFINITY, f64::NEG_INFINITY],
            |[low, high], (_, off)| [low.min(*off), high.max(*off)],
        );
        let span = kept[kept.len() - 1].0 - kept[0].0;
        Ok(ClockMeasurement {
            edges: kept.len(),
            missing: (span + 1. - count) as usize,
            extra: edges.len() - kept.len(),
            phase: Time::from_base(phase + kept[0].0 * period),
            peak_to_peak: Time::from_base(range[1] - range[0]),
            rms: Time::from_base(square.sqrt()),
        })
    }

    /// Measure settling time into `|y(t) - final_value| <= tolerance_band` from `start_time`
    /// (defaulting to the first sample time) through the end of the trace.
    pub fn measure_settling_time(
        &self,
        signal: &TranSignal,
        final_value: f64,
        tolerance_band: f64,
        start_time: Option<Time>,
    ) -> Result<SettlingMeasurement, MeasureError> {
        const NAME: &str = "settling_time";
        if !(final_value.is_finite() && tolerance_band.is_finite() && tolerance_band > 0.) {
            return Err(MeasureError::InvalidSpec {
                measure: NAME.into(),
                reason: "settling_time requires finite final_value and tolerance_band > 0".into(),
            });
        }
        let series = extract_series(&self.samples, signal, NAME)?;
        let t_first = series[0].0;
        let t_last = series[series.len() - 1].0;
        let t_start = match start_time {
            Some(st) => {
                let s = st.into_base();
                if !s.is_finite() {
                    return Err(MeasureError::InvalidSpec {
                        measure: NAME.into(),
                        reason: "start_time must be finite".into(),
                    });
                }
                if s > t_last {
                    return Err(MeasureError::EmptyWindow {
                        measure: NAME.into(),
                    });
                }
                s.max(t_first)
            }
            None => t_first,
        };

        let clipped = clip_series_from(&series, t_start);
        let mut peak_dev = 0.0_f64;
        for &(_, y) in &clipped {
            peak_dev = peak_dev.max((y - final_value).abs());
        }
        let final_dev = (clipped[clipped.len() - 1].1 - final_value).abs();
        if final_dev > tolerance_band {
            return Ok(SettlingMeasurement {
                settling_time: None,
                settled_at: None,
                peak_deviation: peak_dev,
                final_deviation: final_dev,
                settled: false,
            });
        }

        // Walk backward to find the last instant outside the band.
        let mut settled_at = t_start;
        for pair in clipped.windows(2).rev() {
            let (t0, y0) = pair[0];
            let (t1, y1) = pair[1];
            let e0 = (y0 - final_value).abs();
            let e1 = (y1 - final_value).abs();
            if e0 > tolerance_band {
                // Segment enters the band between t0 (outside) and t1 (inside).
                // Solve linearly on the signed side of final_value where y0 lies.
                let bound = if y0 > final_value {
                    final_value + tolerance_band
                } else {
                    final_value - tolerance_band
                };
                let t_enter = if (y1 - y0).abs() > 0. {
                    let frac = ((bound - y0) / (y1 - y0)).clamp(0., 1.);
                    t0 + (t1 - t0) * frac
                } else {
                    t1
                };
                settled_at = t_enter;
                break;
            }
            if e1 > tolerance_band {
                settled_at = t1;
                break;
            }
        }

        Ok(SettlingMeasurement {
            settling_time: Some(Time::from_base((settled_at - t_start).max(0.))),
            settled_at: Some(Time::from_base(settled_at)),
            peak_deviation: peak_dev,
            final_deviation: final_dev,
            settled: true,
        })
    }
}

fn wrap_signal(signal: &TranSignal, value: f64) -> MeasureValue {
    if signal.is_current() {
        MeasureValue::Current(ElectricCurrent::from_base(value))
    } else {
        MeasureValue::Voltage(ElectricPotential::from_base(value))
    }
}

fn resolve_td(td: Option<Time>, t_first: f64, measure: &str) -> Result<f64, MeasureError> {
    match td {
        Some(td) => {
            let v = td.into_base();
            if !v.is_finite() {
                return Err(MeasureError::InvalidSpec {
                    measure: measure.to_owned(),
                    reason: "TD delay must be finite".into(),
                });
            }
            Ok(v.max(t_first))
        }
        None => Ok(t_first),
    }
}

fn extract_series(
    samples: &impl SampleRows,
    signal: &TranSignal,
    measure: &str,
) -> Result<Vec<(f64, f64)>, MeasureError> {
    if samples.rows().len() == 0 {
        return Err(MeasureError::EmptyWindow {
            measure: measure.to_owned(),
        });
    }
    let mut out = Vec::with_capacity(samples.rows().len());
    for sample in samples.rows() {
        let t = sample.time.into_base();
        let y = signal.eval(sample, measure)?;
        if !(t.is_finite() && y.is_finite()) {
            return Err(MeasureError::InvalidSpec {
                measure: measure.to_owned(),
                reason: "non-finite transient sample".into(),
            });
        }
        out.push((t, y));
    }
    Ok(out)
}

fn clip_series_from(series: &[(f64, f64)], t_min: f64) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    let (mut prev_t, mut prev_y) = series[0];
    if t_min <= prev_t {
        return series.to_vec();
    }
    let mut started = false;
    for &(curr_t, curr_y) in &series[1..] {
        if !started && curr_t >= t_min {
            let y_start = if curr_t > prev_t {
                prev_y + (curr_y - prev_y) * ((t_min - prev_t) / (curr_t - prev_t))
            } else {
                curr_y
            };
            out.push((t_min, y_start));
            started = true;
            if curr_t > t_min {
                out.push((curr_t, curr_y));
            }
        } else if started {
            out.push((curr_t, curr_y));
        }
        prev_t = curr_t;
        prev_y = curr_y;
    }
    if out.is_empty() {
        out.push(*series.last().unwrap());
    }
    out
}

/// Find all genuine threshold crossings `(t_cross, is_rising)` at or after `t_min`.
///
/// Rejects tangent touches (`d0 < 0, d1 == 0, d2 < 0` or `d0 > 0, d1 == 0, d2 > 0`) and
/// detects crossings leaving `series[0]` when the trace starts exactly on `target`.
fn find_all_crossings(series: &[(f64, f64)], target: f64, t_min: f64) -> Vec<(f64, bool)> {
    let mut out = Vec::new();
    let (mut prev_t, mut prev_y) = series[0];
    let d_init = prev_y - target;
    let mut prev_nonzero_sign: i8 = if d_init > 0. {
        1
    } else if d_init < 0. {
        -1
    } else {
        0
    };
    let mut zero_start_t: Option<f64> = (d_init == 0.).then_some(prev_t);

    for &(curr_t, curr_y) in &series[1..] {
        if curr_t < prev_t {
            continue;
        }
        let d0 = prev_y - target;
        let d1 = curr_y - target;
        let eps = if t_min.is_finite() {
            1e-12 * t_min.abs().max(curr_t.abs()).max(1e-30)
        } else {
            0.
        };

        if d1 == 0. {
            zero_start_t.get_or_insert(curr_t);
        } else if d1 > 0. {
            let hit = if prev_nonzero_sign < 0 {
                if let Some(tz) = zero_start_t {
                    Some(tz)
                } else if curr_t == prev_t || !(d0 < 0. && d1 > d0) {
                    Some(curr_t)
                } else {
                    Some(prev_t + (curr_t - prev_t) * (-d0 / (d1 - d0)))
                }
            } else if prev_nonzero_sign == 0 {
                // Leaving samples[0] (or initial flat plateau on target) upward.
                Some(prev_t)
            } else {
                // Tangent touch from above (d > 0 -> 0 -> > 0): not a crossing.
                None
            };
            if let Some(t_cross) = hit
                && t_cross + eps >= t_min
            {
                out.push((t_cross.max(t_min), true));
            }
            prev_nonzero_sign = 1;
            zero_start_t = None;
        } else {
            // d1 < 0.
            let hit = if prev_nonzero_sign > 0 {
                if let Some(tz) = zero_start_t {
                    Some(tz)
                } else if curr_t == prev_t || !(d0 > 0. && d0 > d1) {
                    Some(curr_t)
                } else {
                    Some(prev_t + (curr_t - prev_t) * (d0 / (d0 - d1)))
                }
            } else if prev_nonzero_sign == 0 {
                // Leaving samples[0] (or initial flat plateau on target) downward.
                Some(prev_t)
            } else {
                // Tangent touch from below (d < 0 -> 0 -> < 0): not a crossing.
                None
            };
            if let Some(t_cross) = hit
                && t_cross + eps >= t_min
            {
                out.push((t_cross.max(t_min), false));
            }
            prev_nonzero_sign = -1;
            zero_start_t = None;
        }

        prev_t = curr_t;
        prev_y = curr_y;
    }

    out
}

/// Extract active-high intervals `(start, end, start_is_interior, end_is_interior)` where
/// `signal > threshold` over `[t_min, t_last]`.
fn extract_active_intervals(
    series: &[(f64, f64)],
    threshold: f64,
    t_min: f64,
) -> Vec<(f64, f64, bool, bool)> {
    let clipped = clip_series_from(series, t_min);
    let mut intervals = Vec::new();
    let d_init = clipped[0].1 - threshold;
    let init_active = if d_init > 0. {
        true
    } else if d_init < 0. {
        false
    } else {
        clipped
            .iter()
            .skip(1)
            .find_map(|&(_, y)| {
                let d = y - threshold;
                (d != 0.).then_some(d > 0.)
            })
            .unwrap_or(false)
    };
    let mut cur_start: Option<(f64, bool)> = init_active.then_some((clipped[0].0, false));
    let (mut prev_t, mut prev_y) = clipped[0];

    for &(curr_t, curr_y) in &clipped[1..] {
        if curr_t < prev_t {
            continue;
        }
        let d0 = prev_y - threshold;
        let d1 = curr_y - threshold;
        match cur_start {
            None => {
                if d1 > 0. {
                    let t_on = if curr_t == prev_t || d0 >= 0. {
                        curr_t.min(prev_t)
                    } else {
                        prev_t + (curr_t - prev_t) * (-d0 / (d1 - d0))
                    };
                    cur_start = Some((t_on, true));
                }
            }
            Some((t_on, start_int)) => {
                if d1 < 0. {
                    let t_off = if curr_t == prev_t || d0 <= 0. {
                        curr_t.min(prev_t)
                    } else {
                        prev_t + (curr_t - prev_t) * (d0 / (d0 - d1))
                    };
                    if t_off > t_on {
                        intervals.push((t_on, t_off, start_int, true));
                    }
                    cur_start = None;
                }
            }
        }
        prev_t = curr_t;
        prev_y = curr_y;
    }

    if let Some((t_on, start_int)) = cur_start {
        let t_last = clipped[clipped.len() - 1].0;
        if t_last > t_on {
            intervals.push((t_on, t_last, start_int, false));
        }
    }
    intervals
}

fn find_crossing(
    samples: &impl SampleRows,
    spec: &CrossingSpec,
    measure: &str,
) -> Result<f64, MeasureError> {
    spec.edge.validate(measure)?;
    if !spec.target.is_finite() {
        return Err(MeasureError::InvalidSpec {
            measure: measure.to_owned(),
            reason: "crossing target must be finite".into(),
        });
    }
    let series = extract_series(samples, &spec.signal, measure)?;
    let t_min = resolve_td(spec.td, series[0].0, measure)?;

    let want_rise = matches!(
        spec.edge,
        CrossingEdge::Rise(_)
            | CrossingEdge::Cross(_)
            | CrossingEdge::RiseLast
            | CrossingEdge::CrossLast
    );
    let want_fall = matches!(
        spec.edge,
        CrossingEdge::Fall(_)
            | CrossingEdge::Cross(_)
            | CrossingEdge::FallLast
            | CrossingEdge::CrossLast
    );
    let nth = match spec.edge {
        CrossingEdge::Rise(n) | CrossingEdge::Fall(n) | CrossingEdge::Cross(n) => Some(n),
        CrossingEdge::RiseLast | CrossingEdge::FallLast | CrossingEdge::CrossLast => None,
    };

    let mut count = 0usize;
    let mut last_hit = None;
    for (t_cross, is_rising) in find_all_crossings(&series, spec.target, t_min) {
        if (is_rising && want_rise) || (!is_rising && want_fall) {
            count += 1;
            last_hit = Some(t_cross);
            if nth == Some(count) {
                return Ok(t_cross);
            }
        }
    }

    if nth.is_none()
        && let Some(t_cross) = last_hit
    {
        return Ok(t_cross);
    }

    Err(MeasureError::NoCrossing {
        measure: measure.to_owned(),
        signal: spec.signal.display_name(),
    })
}

#[derive(Clone, Copy)]
enum StatOp {
    Max,
    Min,
    Pp,
    Avg,
    Rms,
}

fn windowed(
    samples: &impl SampleRows,
    signal: &TranSignal,
    from: Option<Instant>,
    to: Option<Instant>,
    measure: &str,
    op: StatOp,
) -> Result<f64, MeasureError> {
    let series = extract_series(samples, signal, measure)?;
    let t_first = series[0].0;
    let t_last = series[series.len() - 1].0;
    let lo_req = from.map_or(t_first, |t| t.into_time().into_base());
    let hi_req = to.map_or(t_last, |t| t.into_time().into_base());
    if !(lo_req.is_finite() && hi_req.is_finite() && lo_req <= hi_req) {
        return Err(MeasureError::EmptyWindow {
            measure: measure.to_owned(),
        });
    }
    if lo_req > t_last || hi_req < t_first {
        return Err(MeasureError::EmptyWindow {
            measure: measure.to_owned(),
        });
    }
    let lo = lo_req.max(t_first);
    let hi = hi_req.min(t_last);

    let mut min_v = f64::INFINITY;
    let mut max_v = f64::NEG_INFINITY;
    let mut area = 0.;
    let mut sq_area = 0.;
    let mut any_point = false;

    let (mut prev_t, mut prev_y) = series[0];
    if lo == hi {
        // Evaluate single-point value by linear interpolation.
        let val = if lo == t_first {
            prev_y
        } else {
            let mut found = prev_y;
            for &(curr_t, curr_y) in &series[1..] {
                if curr_t >= lo {
                    let frac = if curr_t > prev_t {
                        (lo - prev_t) / (curr_t - prev_t)
                    } else {
                        0.
                    };
                    found = prev_y + (curr_y - prev_y) * frac;
                    break;
                }
                prev_t = curr_t;
                prev_y = curr_y;
            }
            found
        };
        return Ok(match op {
            StatOp::Max | StatOp::Min | StatOp::Avg => val,
            StatOp::Pp => 0.,
            StatOp::Rms => val.abs(),
        });
    }

    for &(curr_t, curr_y) in &series[1..] {
        if curr_t > prev_t && curr_t >= lo && prev_t <= hi {
            let seg_lo = prev_t.max(lo);
            let seg_hi = curr_t.min(hi);
            if seg_hi > seg_lo {
                let span = curr_t - prev_t;
                let y0 = prev_y + (curr_y - prev_y) * ((seg_lo - prev_t) / span);
                let y1 = prev_y + (curr_y - prev_y) * ((seg_hi - prev_t) / span);
                let dt = seg_hi - seg_lo;
                min_v = min_v.min(y0).min(y1);
                max_v = max_v.max(y0).max(y1);
                area += 0.5 * (y0 + y1) * dt;
                // Exact integral of (linear function)^2 over [seg_lo, seg_hi].
                sq_area += (y0 * y0 + y0 * y1 + y1 * y1) * (dt / 3.);
                any_point = true;
            }
        }
        prev_t = curr_t;
        prev_y = curr_y;
    }

    if !any_point {
        return Err(MeasureError::EmptyWindow {
            measure: measure.to_owned(),
        });
    }
    let dur = hi - lo;
    Ok(match op {
        StatOp::Max => max_v,
        StatOp::Min => min_v,
        StatOp::Pp => max_v - min_v,
        StatOp::Avg => area / dur,
        StatOp::Rms => (sq_area / dur).max(0.).sqrt(),
    })
}

/// Normalize whitespace around `=` and inside `V(a, b)` / `I(a)` / `{expr}` tokens.
fn tokenize_meas(text: &str) -> Vec<String> {
    let mut tokens = Vec::new();
    let mut cur = String::new();
    let chars: Vec<char> = text.chars().collect();
    let mut paren_depth = 0usize;
    let mut brace_depth = 0usize;
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        if c == '(' && brace_depth == 0 {
            paren_depth += 1;
            cur.push(c);
            i += 1;
            continue;
        }
        if c == ')' && brace_depth == 0 {
            paren_depth = paren_depth.saturating_sub(1);
            cur.push(c);
            i += 1;
            continue;
        }
        if c == '{' {
            brace_depth += 1;
            cur.push(c);
            i += 1;
            continue;
        }
        if c == '}' {
            brace_depth = brace_depth.saturating_sub(1);
            cur.push(c);
            i += 1;
            continue;
        }
        if c == '=' && paren_depth == 0 && brace_depth == 0 {
            cur.push('=');
            i += 1;
            while i < chars.len() && chars[i].is_ascii_whitespace() {
                i += 1;
            }
            continue;
        }
        if c.is_ascii_whitespace() {
            if brace_depth > 0 {
                cur.push(c);
                i += 1;
                continue;
            }
            if paren_depth > 0 {
                i += 1;
                continue;
            }
            // Peek ahead: if the next non-whitespace char is `=`, attach it to `cur`.
            let mut next = i;
            while next < chars.len() && chars[next].is_ascii_whitespace() {
                next += 1;
            }
            if next < chars.len() && chars[next] == '=' {
                i = next;
                continue;
            }
            if !cur.is_empty() {
                tokens.push(std::mem::take(&mut cur));
            }
            i = next;
            continue;
        }
        cur.push(c);
        i += 1;
    }
    if !cur.is_empty() {
        tokens.push(cur);
    }
    tokens
}

fn parse_signal(token: &str) -> Result<TranSignal, String> {
    let open = token
        .find('(')
        .ok_or_else(|| format!("expected V(node), V(a,b), or I(part), got '{token}'"))?;
    let inner = token[open + 1..]
        .strip_suffix(')')
        .ok_or_else(|| format!("unterminated signal '{token}'"))?;
    let head = token[..open].to_ascii_lowercase();
    match head.as_str() {
        "v" => {
            if let Some((pos, neg)) = inner.split_once(',') {
                if pos.is_empty() || neg.is_empty() || neg.contains(',') {
                    return Err(format!("invalid differential voltage signal '{token}'"));
                }
                Ok(TranSignal::VoltageDiff(pos.to_owned(), neg.to_owned()))
            } else if inner.is_empty() {
                Err(format!("empty node name in '{token}'"))
            } else {
                Ok(TranSignal::Voltage(inner.to_owned()))
            }
        }
        "i" => {
            if inner.is_empty() || inner.contains(',') {
                Err(format!("invalid current signal '{token}'"))
            } else {
                Ok(TranSignal::Current(inner.to_owned()))
            }
        }
        _ => Err(format!("expected V(...) or I(...) signal, got '{token}'")),
    }
}

fn parse_edge_count(
    kind: &str,
    raw: &str,
    eval_number: &impl Fn(&str, Option<MeasureDim>) -> Result<f64, String>,
) -> Result<CrossingEdge, String> {
    if raw.eq_ignore_ascii_case("last") {
        return Ok(match kind {
            "rise" => CrossingEdge::RiseLast,
            "fall" => CrossingEdge::FallLast,
            _ => CrossingEdge::CrossLast,
        });
    }
    let n: usize = match raw.parse::<usize>() {
        Ok(n) => n,
        Err(_) => {
            let v = eval_number(raw, None).map_err(|_| format!("invalid {kind} count '{raw}'"))?;
            if !v.is_finite() || v < 0.0 || v > (usize::MAX as f64) {
                return Err(format!("invalid {kind} count '{raw}'"));
            }
            let rounded = v.round();
            if (v - rounded).abs() > 1e-9 {
                return Err(format!("invalid {kind} count '{raw}'"));
            }
            rounded as usize
        }
    };
    if n == 0 {
        return Err(format!("{kind} occurrence must be >= 1"));
    }
    Ok(match kind {
        "rise" => CrossingEdge::Rise(n),
        "fall" => CrossingEdge::Fall(n),
        _ => CrossingEdge::Cross(n),
    })
}

fn parse_crossing_clause(
    tokens: &[String],
    eval_number: &impl Fn(&str, Option<MeasureDim>) -> Result<f64, String>,
    stop_on_targ: bool,
) -> Result<(CrossingSpec, usize), String> {
    let Some(first) = tokens.first() else {
        return Err("missing signal in crossing clause".into());
    };
    let mut idx = 1usize;
    let (signal, mut target) = if let Some((sig, rhs)) = first.split_once('=') {
        let signal = parse_signal(sig)?;
        let dim = if signal.is_current() {
            MeasureDim::Current
        } else {
            MeasureDim::Voltage
        };
        let val = eval_number(rhs, Some(dim))?;
        (signal, Some(val))
    } else {
        (parse_signal(first)?, None)
    };
    let sig_dim = if signal.is_current() {
        MeasureDim::Current
    } else {
        MeasureDim::Voltage
    };
    let mut edge = CrossingEdge::Cross(1);
    let mut td = None;
    while idx < tokens.len() {
        let tok = &tokens[idx];
        if stop_on_targ && tok.eq_ignore_ascii_case("targ") {
            break;
        }
        let Some((key, val)) = tok.split_once('=') else {
            return Err(format!("unexpected token '{tok}' in crossing clause"));
        };
        match key.to_ascii_lowercase().as_str() {
            "val" => target = Some(eval_number(val, Some(sig_dim))?),
            "rise" => edge = parse_edge_count("rise", val, eval_number)?,
            "fall" => edge = parse_edge_count("fall", val, eval_number)?,
            "cross" => edge = parse_edge_count("cross", val, eval_number)?,
            "td" => td = Some(Time::from_base(eval_number(val, Some(MeasureDim::Time))?)),
            _ => return Err(format!("unsupported crossing qualifier '{key}'")),
        }
        idx += 1;
    }
    let Some(target) = target else {
        return Err(format!(
            "missing target value (e.g. VAL=... or =...) for {}",
            signal.display_name()
        ));
    };
    if !target.is_finite() {
        return Err("crossing target must be finite".into());
    }
    Ok((
        CrossingSpec {
            signal,
            target,
            edge,
            td,
        },
        idx,
    ))
}

/// Parse the argument text after `.meas` / `.measure` (or `meas` / `measure` inside `.control`).
pub(crate) fn parse_meas_tran(
    rest: &str,
    eval_number: impl Fn(&str, Option<MeasureDim>) -> Result<f64, String>,
) -> Result<TranMeasure, String> {
    let tokens = tokenize_meas(rest);
    if tokens.len() < 3 {
        return Err("expected .meas tran <name> <when|trig|max|min|pp|avg|rms> ...".into());
    }
    if !tokens[0].eq_ignore_ascii_case("tran") {
        return Err(format!(
            "unsupported .meas analysis '{}': only 'tran' is supported",
            tokens[0]
        ));
    }
    let name = tokens[1].clone();
    let op = tokens[2].to_ascii_lowercase();
    let args = &tokens[3..];
    match op.as_str() {
        "when" => {
            let (crossing, used) = parse_crossing_clause(args, &eval_number, false)?;
            if used != args.len() {
                return Err(format!("{name}: unexpected trailing tokens in WHEN clause"));
            }
            Ok(TranMeasure::when(name, crossing))
        }
        "trig" => {
            let (trig, used) = parse_crossing_clause(args, &eval_number, true)?;
            let rest = &args[used..];
            let Some(targ_kw) = rest.first() else {
                return Err(format!("{name}: TRIG requires a matching TARG clause"));
            };
            if !targ_kw.eq_ignore_ascii_case("targ") {
                return Err(format!("{name}: expected TARG, got '{targ_kw}'"));
            }
            let (targ, used2) = parse_crossing_clause(&rest[1..], &eval_number, false)?;
            if 1 + used2 != rest.len() {
                return Err(format!("{name}: unexpected trailing tokens in TARG clause"));
            }
            Ok(TranMeasure::trig_targ(name, trig, targ))
        }
        "max" | "min" | "pp" | "avg" | "rms" => {
            let Some(sig_tok) = args.first() else {
                return Err(format!("{name}: missing signal after {op}"));
            };
            let signal = parse_signal(sig_tok)?;
            let mut from = None;
            let mut to = None;
            for tok in &args[1..] {
                let Some((key, val)) = tok.split_once('=') else {
                    return Err(format!("{name}: unexpected token '{tok}'"));
                };
                match key.to_ascii_lowercase().as_str() {
                    "from" => {
                        let t = Time::from_base(eval_number(val, Some(MeasureDim::Time))?);
                        from = Some(
                            Instant::new(t)
                                .map_err(|_| format!("{name}: FROM instant must be finite"))?,
                        );
                    }
                    "to" => {
                        let t = Time::from_base(eval_number(val, Some(MeasureDim::Time))?);
                        to = Some(
                            Instant::new(t)
                                .map_err(|_| format!("{name}: TO instant must be finite"))?,
                        );
                    }
                    _ => return Err(format!("{name}: unsupported window qualifier '{key}'")),
                }
            }
            Ok(match op.as_str() {
                "max" => TranMeasure::max(name, signal, from, to),
                "min" => TranMeasure::min(name, signal, from, to),
                "pp" => TranMeasure::pp(name, signal, from, to),
                "avg" => TranMeasure::avg(name, signal, from, to),
                _ => TranMeasure::rms(name, signal, from, to),
            })
        }
        _ => Err(format!("{name}: unsupported .meas tran keyword '{op}'")),
    }
}
