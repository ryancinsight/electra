//! Transient measurement statements (`.meas tran`) and typed post-processing evaluation.
//!
//! Shared signal selection ([`TranSignal`]) and typed results ([`MeasureValue`],
//! [`MeasuredValue`]) are reused by tolerance studies (`Study::measure_time`,
//! `Study::measure_voltage`, `Study::measure_current`).
use super::solve::{TranSample, Transient};
use crate::{ElectricCurrent, ElectricPotential, Instant, Time};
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

    fn eval(&self, sample: &TranSample, measure: &str) -> Result<f64, MeasureError> {
        let lookup_node = |node: &str| -> Result<f64, MeasureError> {
            if node == "0" || node.eq_ignore_ascii_case("gnd") {
                return Ok(0.);
            }
            sample
                .volts
                .iter()
                .find(|(name, _)| name.eq_ignore_ascii_case(node))
                .map(|(_, v)| v.into_base())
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
                .iter()
                .find(|(name, _)| name.eq_ignore_ascii_case(part))
                .map(|(_, i)| i.into_base())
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

impl Transient {
    /// Evaluate a single [`TranMeasure`] against this transient trace.
    pub fn measure(&self, spec: &TranMeasure) -> Result<MeasureValue, MeasureError> {
        let name = spec.name.as_str();
        if self.samples.is_empty() {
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
}

fn wrap_signal(signal: &TranSignal, value: f64) -> MeasureValue {
    if signal.is_current() {
        MeasureValue::Current(ElectricCurrent::from_base(value))
    } else {
        MeasureValue::Voltage(ElectricPotential::from_base(value))
    }
}

fn find_crossing(
    samples: &[TranSample],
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
    let t_first = samples[0].time.into_base();
    let t_min = match spec.td {
        Some(td) => {
            let v = td.into_base();
            if !v.is_finite() {
                return Err(MeasureError::InvalidSpec {
                    measure: measure.to_owned(),
                    reason: "TD delay must be finite".into(),
                });
            }
            v.max(t_first)
        }
        None => t_first,
    };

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
    let mut prev_t = samples[0].time.into_base();
    let mut prev_y = spec.signal.eval(&samples[0], measure)?;

    for sample in &samples[1..] {
        let curr_t = sample.time.into_base();
        let curr_y = spec.signal.eval(sample, measure)?;
        let eps = if t_min.is_finite() {
            1e-12 * t_min.abs().max(curr_t.abs()).max(1e-30)
        } else {
            0.
        };
        if curr_t > prev_t && curr_t + eps >= t_min {
            let d0 = prev_y - spec.target;
            let d1 = curr_y - spec.target;
            let hit = if want_rise && d0 < 0. && d1 >= 0. {
                Some(if d1 == 0. {
                    curr_t
                } else {
                    prev_t + (curr_t - prev_t) * (-d0 / (d1 - d0))
                })
            } else if want_fall && d0 > 0. && d1 <= 0. {
                Some(if d1 == 0. {
                    curr_t
                } else {
                    prev_t + (curr_t - prev_t) * (d0 / (d0 - d1))
                })
            } else {
                None
            };
            if let Some(t_cross) = hit
                && t_cross + eps >= t_min
            {
                let t_cross = t_cross.max(t_min);
                count += 1;
                last_hit = Some(t_cross);
                if nth == Some(count) {
                    return Ok(t_cross);
                }
            }
        }
        prev_t = curr_t;
        prev_y = curr_y;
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
    samples: &[TranSample],
    signal: &TranSignal,
    from: Option<Instant>,
    to: Option<Instant>,
    measure: &str,
    op: StatOp,
) -> Result<f64, MeasureError> {
    let t_first = samples[0].time.into_base();
    let t_last = samples[samples.len() - 1].time.into_base();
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

    let mut prev_t = t_first;
    let mut prev_y = signal.eval(&samples[0], measure)?;
    if lo == hi {
        // Evaluate single-point value by linear interpolation.
        let val = if lo == t_first {
            prev_y
        } else {
            let mut found = prev_y;
            for sample in &samples[1..] {
                let curr_t = sample.time.into_base();
                let curr_y = signal.eval(sample, measure)?;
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

    for sample in &samples[1..] {
        let curr_t = sample.time.into_base();
        let curr_y = signal.eval(sample, measure)?;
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
