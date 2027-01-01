//! Signal Temporal Logic (STL) quantitative robustness monitoring over transient traces.
//!
//! Evaluates dimension-checked temporal specifications against [`Transient`] waveforms or
//! standalone [`StlTrace`] records, returning quantitative robustness margins in SI base
//! units of the predicate dimension.
//!
//! # Semantic Conventions
//!
//! Two boundary conventions in discrete-time STL vary across tools and are pinned here
//! rather than left implicit:
//!
//! 1. **Empty temporal window (standard vacuous lattice semantics)**:
//!    When no trace sample `t_j` falls within `[t_i + a, t_i + b]` (for instance near the
//!    tail of a finite trace where `t_i + a > t_last`), temporal operators return the
//!    lattice identity of their quantifier:
//!    - [`StlFormula::always`] (`G_I φ`): **`+∞`** (`f64::INFINITY`)
//!    - [`StlFormula::eventually`] (`F_I φ`): **`-∞`** (`f64::NEG_INFINITY`)
//!    - [`StlFormula::until`] (`φ U_I ψ`): **`-∞`** (`f64::NEG_INFINITY`)
//!
//!    This preserves exact De Morgan temporal duality `ρ(G_I φ, t_i) == -ρ(F_I ¬φ, t_i)`
//!    at **every** sample index, including empty-window tail indices (`+∞ == -(-∞)`).
//!
//! 2. **Zero-margin satisfaction boundary (non-strict)**:
//!    [`RobustnessReport::is_satisfied`] uses the closed threshold **`ρ >= 0.0`**, so a
//!    waveform that touches a closed inequality limit (`<=` / `>=`, such as
//!    `|V_out - 1.0 V| <= 10 mV` at exactly `10 mV` error) has robustness `0.0` and is
//!    satisfied. Callers requiring positive margin can use
//!    [`RobustnessReport::is_strictly_satisfied`] (`ρ > 0.0`).
//!
//! 3. **Until prefix semantics**:
//!    `ρ(φ U_[a,b] ψ, t_i) = sup_{j : t_j ∈ [t_i+a, t_i+b]} min(ρ(ψ, t_j), inf_{i <= k < j} ρ(φ, t_k))`,
//!    with the empty prefix (`j == i`) having infimum `+∞`. Thus `φ` must hold strictly
//!    before the witness `t_j` where `ψ` holds, and `⊤ U_I ψ` coincides with `F_I ψ`.

#[cfg(doc)]
use super::Transient;
use super::measure::TranSignal;
use super::{SampleRows, TransientRun};
use crate::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency, Instant,
    Time,
};
use aequitas::systems::si::quantities::Power;
use std::collections::HashMap;
use std::error::Error;
use std::fmt;

/// Physical dimension carried by an STL signal, constant, or predicate.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SignalDim {
    /// Electrical potential in volts (`V`).
    Voltage,
    /// Electrical current in amperes (`A`).
    Current,
    /// Electrical resistance / impedance in ohms (`Ohm`).
    Resistance,
    /// Electrical or mechanical power in watts (`W`).
    Power,
    /// Time in seconds (`s`).
    Time,
    /// Frequency in hertz (`Hz`).
    Frequency,
    /// Dimensionless ratio (`1`).
    Dimensionless,
}

impl SignalDim {
    /// Short SI symbol (`"V"`, `"A"`, `"Ohm"`, `"W"`, `"s"`, `"Hz"`, `"1"`).
    #[must_use]
    pub const fn symbol(self) -> &'static str {
        match self {
            Self::Voltage => "V",
            Self::Current => "A",
            Self::Resistance => "Ohm",
            Self::Power => "W",
            Self::Time => "s",
            Self::Frequency => "Hz",
            Self::Dimensionless => "1",
        }
    }

    /// Descriptive dimension name with SI unit for diagnostics.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Voltage => "voltage (V)",
            Self::Current => "current (A)",
            Self::Resistance => "resistance (Ohm)",
            Self::Power => "power (W)",
            Self::Time => "time (s)",
            Self::Frequency => "frequency (Hz)",
            Self::Dimensionless => "dimensionless (1)",
        }
    }
}

impl fmt::Display for SignalDim {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.label())
    }
}

/// Errors returned during STL formula construction, trace validation, or monitoring.
#[derive(Clone, Debug, PartialEq)]
pub enum StlError {
    /// Two operands or a signal and trace disagree in physical dimension.
    DimensionMismatch {
        /// Context describing where the mismatch occurred.
        context: String,
        /// Expected or left-hand dimension.
        expected: SignalDim,
        /// Actual or right-hand dimension.
        found: SignalDim,
    },
    /// A numeric constant, sample, or time bound is NaN or infinite where finite is required.
    NonFinite {
        /// Context describing the offending value.
        context: String,
    },
    /// A temporal interval `[start, end]` has negative bounds or `start > end`.
    InvalidInterval {
        /// Interval start in seconds.
        start_s: f64,
        /// Interval end in seconds, if bounded.
        end_s: Option<f64>,
    },
    /// A trace has zero samples.
    EmptyTrace,
    /// Trace timestamps are not strictly monotonically increasing.
    NonMonotonicTime {
        /// Sample index where `t[index] <= t[index - 1]`.
        index: usize,
        /// Previous timestamp in seconds.
        previous_s: f64,
        /// Offending timestamp in seconds.
        current_s: f64,
    },
    /// A signal channel length does not match the trace time vector length.
    LengthMismatch {
        /// Channel name.
        signal: String,
        /// Expected sample count (`times.len()`).
        expected: usize,
        /// Actual channel sample count.
        found: usize,
    },
    /// A signal channel was registered more than once on the same trace.
    DuplicateSignal {
        /// Duplicate signal name.
        signal: String,
    },
    /// A formula references a signal name not present in the trace.
    MissingSignal {
        /// Missing signal name.
        signal: String,
    },
}

impl fmt::Display for StlError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DimensionMismatch {
                context,
                expected,
                found,
            } => write!(
                f,
                "{context}: dimension mismatch between {expected} and {found}"
            ),
            Self::NonFinite { context } => write!(f, "{context}: value must be finite"),
            Self::InvalidInterval { start_s, end_s } => match end_s {
                Some(end) => write!(
                    f,
                    "invalid STL interval [{start_s} s, {end} s]: require 0 <= start <= end"
                ),
                None => write!(
                    f,
                    "invalid STL interval [{start_s} s, +inf): require finite start >= 0"
                ),
            },
            Self::EmptyTrace => f.write_str("STL trace must contain at least one time sample"),
            Self::NonMonotonicTime {
                index,
                previous_s,
                current_s,
            } => write!(
                f,
                "STL trace timestamps must be strictly increasing: t[{index}] = {current_s} s <= t[{}] = {previous_s} s",
                index.saturating_sub(1)
            ),
            Self::LengthMismatch {
                signal,
                expected,
                found,
            } => write!(
                f,
                "STL signal '{signal}' has {found} samples, expected {expected}"
            ),
            Self::DuplicateSignal { signal } => {
                write!(f, "duplicate STL signal channel '{signal}'")
            }
            Self::MissingSignal { signal } => {
                write!(f, "STL signal '{signal}' not found in trace")
            }
        }
    }
}

impl Error for StlError {}

/// A finite SI-typed scalar constant for STL expressions and predicates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StlValue {
    dim: SignalDim,
    base: f64,
}

impl StlValue {
    /// Construct from an explicit [`SignalDim`] and base SI magnitude, checking finiteness.
    pub fn from_base(dim: SignalDim, base: f64) -> Result<Self, StlError> {
        if !base.is_finite() {
            return Err(StlError::NonFinite {
                context: format!("STL constant ({dim})"),
            });
        }
        Ok(Self { dim, base })
    }

    /// Voltage constant from an Aequitas [`ElectricPotential`].
    pub fn voltage(v: ElectricPotential) -> Result<Self, StlError> {
        Self::from_base(SignalDim::Voltage, v.into_base())
    }

    /// Current constant from an Aequitas [`ElectricCurrent`].
    pub fn current(i: ElectricCurrent) -> Result<Self, StlError> {
        Self::from_base(SignalDim::Current, i.into_base())
    }

    /// Resistance constant from an Aequitas [`ElectricalImpedance`].
    pub fn resistance(r: ElectricalImpedance) -> Result<Self, StlError> {
        Self::from_base(SignalDim::Resistance, r.into_base())
    }

    /// Power constant from an Aequitas [`Power`].
    pub fn power(p: Power) -> Result<Self, StlError> {
        Self::from_base(SignalDim::Power, p.into_base())
    }

    /// Time constant from an Aequitas [`Time`].
    pub fn time(t: Time) -> Result<Self, StlError> {
        Self::from_base(SignalDim::Time, t.into_base())
    }

    /// Frequency constant from an Aequitas [`Frequency`].
    pub fn frequency(f: Frequency) -> Result<Self, StlError> {
        Self::from_base(SignalDim::Frequency, f.into_base())
    }

    /// Dimensionless constant from an Aequitas [`Dimensionless`].
    pub fn dimensionless(d: Dimensionless) -> Result<Self, StlError> {
        Self::from_base(SignalDim::Dimensionless, d.into_base())
    }

    /// Physical dimension of this scalar.
    #[must_use]
    pub const fn dim(self) -> SignalDim {
        self.dim
    }

    /// Magnitude in SI base units.
    #[must_use]
    pub const fn base(self) -> f64 {
        self.base
    }
}

/// Dimension-checked waveform expression over named trace channels.
#[derive(Clone, Debug, PartialEq)]
pub enum StlExpr {
    /// Named signal channel with its expected physical dimension.
    Signal {
        /// Channel name in the [`StlTrace`].
        name: String,
        /// Physical dimension of the signal.
        dim: SignalDim,
    },
    /// Constant SI quantity.
    Constant(StlValue),
    /// Arithmetic negation `-e`.
    Neg(Box<StlExpr>),
    /// Absolute value `|e|`.
    Abs(Box<StlExpr>),
    /// Addition `a + b` (same dimension).
    Add(Box<StlExpr>, Box<StlExpr>),
    /// Subtraction `a - b` (same dimension).
    Sub(Box<StlExpr>, Box<StlExpr>),
    /// Dimensionless scalar scaling `k * e`.
    Scale(f64, Box<StlExpr>),
}

impl StlExpr {
    /// Reference a named signal channel with an explicit physical dimension.
    #[must_use]
    pub fn signal(name: impl Into<String>, dim: SignalDim) -> Self {
        Self::Signal {
            name: name.into(),
            dim,
        }
    }

    /// Reference a voltage channel (e.g. `"V(out)"` or `"V_out"`).
    #[must_use]
    pub fn voltage(name: impl Into<String>) -> Self {
        Self::signal(name, SignalDim::Voltage)
    }

    /// Reference a current channel (e.g. `"I(V1)"` or `"I_load"`).
    #[must_use]
    pub fn current(name: impl Into<String>) -> Self {
        Self::signal(name, SignalDim::Current)
    }

    /// Reference a [`TranSignal`] using its canonical SPICE display name (`V(node)`, `I(part)`).
    ///
    /// Ground nodes (`"0"` and ASCII case-insensitive `"gnd"`) resolve to constant `0.0 V`.
    #[must_use]
    pub fn from_tran_signal(signal: &TranSignal) -> Self {
        let node_expr = |node: &str| {
            if node == "0" || node.eq_ignore_ascii_case("gnd") {
                Self::Constant(StlValue {
                    dim: SignalDim::Voltage,
                    base: 0.0,
                })
            } else {
                Self::voltage(format!("V({node})"))
            }
        };
        match signal {
            TranSignal::Voltage(node) => node_expr(node),
            TranSignal::VoltageDiff(pos, neg) => {
                Self::Sub(Box::new(node_expr(pos)), Box::new(node_expr(neg)))
            }
            TranSignal::Current(part) => Self::current(format!("I({part})")),
        }
    }

    /// Constant SI quantity expression.
    #[must_use]
    pub fn constant(value: StlValue) -> Self {
        Self::Constant(value)
    }

    /// Negate an expression.
    #[must_use]
    pub fn negated(self) -> Self {
        Self::Neg(Box::new(self))
    }

    /// Take the pointwise absolute value `|self|`.
    #[must_use]
    pub fn abs(self) -> Self {
        Self::Abs(Box::new(self))
    }

    /// Dimension-checked sum `lhs + rhs`.
    pub fn checked_add(lhs: Self, rhs: Self) -> Result<Self, StlError> {
        if lhs.dim() != rhs.dim() {
            return Err(StlError::DimensionMismatch {
                context: "STL addition".into(),
                expected: lhs.dim(),
                found: rhs.dim(),
            });
        }
        Ok(Self::Add(Box::new(lhs), Box::new(rhs)))
    }

    /// Dimension-checked difference `lhs - rhs`.
    pub fn checked_sub(lhs: Self, rhs: Self) -> Result<Self, StlError> {
        if lhs.dim() != rhs.dim() {
            return Err(StlError::DimensionMismatch {
                context: "STL subtraction".into(),
                expected: lhs.dim(),
                found: rhs.dim(),
            });
        }
        Ok(Self::Sub(Box::new(lhs), Box::new(rhs)))
    }

    /// Multiply by a finite dimensionless scalar.
    pub fn scale(factor: f64, expr: Self) -> Result<Self, StlError> {
        if !factor.is_finite() {
            return Err(StlError::NonFinite {
                context: "STL scale factor".into(),
            });
        }
        Ok(Self::Scale(factor, Box::new(expr)))
    }

    /// Static physical dimension of this expression.
    #[must_use]
    pub fn dim(&self) -> SignalDim {
        match self {
            Self::Signal { dim, .. } => *dim,
            Self::Constant(v) => v.dim,
            Self::Neg(inner) | Self::Abs(inner) | Self::Scale(_, inner) => inner.dim(),
            Self::Add(lhs, _) | Self::Sub(lhs, _) => lhs.dim(),
        }
    }

    /// Recursively validate dimensional consistency and finiteness of all sub-expressions.
    ///
    /// Ensures invariants hold even when enum variants are constructed directly without the
    /// checked helper methods.
    pub fn validate(&self) -> Result<SignalDim, StlError> {
        match self {
            Self::Signal { dim, .. } => Ok(*dim),
            Self::Constant(v) => {
                if !v.base.is_finite() {
                    return Err(StlError::NonFinite {
                        context: format!("STL constant ({})", v.dim),
                    });
                }
                Ok(v.dim)
            }
            Self::Neg(inner) | Self::Abs(inner) => inner.validate(),
            Self::Scale(k, inner) => {
                if !k.is_finite() {
                    return Err(StlError::NonFinite {
                        context: "STL scale factor".into(),
                    });
                }
                inner.validate()
            }
            Self::Add(lhs, rhs) => {
                let dl = lhs.validate()?;
                let dr = rhs.validate()?;
                if dl != dr {
                    return Err(StlError::DimensionMismatch {
                        context: "STL addition".into(),
                        expected: dl,
                        found: dr,
                    });
                }
                Ok(dl)
            }
            Self::Sub(lhs, rhs) => {
                let dl = lhs.validate()?;
                let dr = rhs.validate()?;
                if dl != dr {
                    return Err(StlError::DimensionMismatch {
                        context: "STL subtraction".into(),
                        expected: dl,
                        found: dr,
                    });
                }
                Ok(dl)
            }
        }
    }

    fn eval_series(&self, trace: &StlTrace) -> Result<Vec<f64>, StlError> {
        let _ = self.validate()?;
        let n = trace.len();
        let check_finite = |series: Vec<f64>, ctx: &str| -> Result<Vec<f64>, StlError> {
            if let Some(idx) = series.iter().position(|v| !v.is_finite()) {
                return Err(StlError::NonFinite {
                    context: format!("{ctx} at sample index {idx}"),
                });
            }
            Ok(series)
        };
        match self {
            Self::Signal { name, dim } => {
                let (trace_dim, values) = trace.lookup_channel(name)?;
                if trace_dim != *dim {
                    return Err(StlError::DimensionMismatch {
                        context: format!("STL signal '{name}'"),
                        expected: *dim,
                        found: trace_dim,
                    });
                }
                Ok(values.to_vec())
            }
            Self::Constant(v) => Ok(vec![v.base; n]),
            Self::Neg(inner) => Ok(inner.eval_series(trace)?.into_iter().map(|x| -x).collect()),
            Self::Abs(inner) => Ok(inner
                .eval_series(trace)?
                .into_iter()
                .map(f64::abs)
                .collect()),
            Self::Scale(k, inner) => {
                let out = inner
                    .eval_series(trace)?
                    .into_iter()
                    .map(|x| k * x)
                    .collect();
                check_finite(out, "STL scaling")
            }
            Self::Add(lhs, rhs) => {
                let a = lhs.eval_series(trace)?;
                let b = rhs.eval_series(trace)?;
                let out = a.into_iter().zip(b).map(|(x, y)| x + y).collect();
                check_finite(out, "STL addition")
            }
            Self::Sub(lhs, rhs) => {
                let a = lhs.eval_series(trace)?;
                let b = rhs.eval_series(trace)?;
                let out = a.into_iter().zip(b).map(|(x, y)| x - y).collect();
                check_finite(out, "STL subtraction")
            }
        }
    }
}

impl std::ops::Neg for StlExpr {
    type Output = Self;

    fn neg(self) -> Self::Output {
        self.negated()
    }
}

/// Comparison operator for an atomic STL predicate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CompareOp {
    /// `lhs <= rhs`, robustness `rhs - lhs`.
    Le,
    /// `lhs < rhs`, robustness `rhs - lhs`.
    Lt,
    /// `lhs >= rhs`, robustness `lhs - rhs`.
    Ge,
    /// `lhs > rhs`, robustness `lhs - rhs`.
    Gt,
}

/// Dimension-checked atomic inequality predicate (`lhs <op> rhs`).
///
/// Construction fails with [`StlError::DimensionMismatch`] naming both dimensions if
/// `lhs` and `rhs` do not share the same physical dimension.
#[derive(Clone, Debug, PartialEq)]
pub struct StlPredicate {
    lhs: StlExpr,
    op: CompareOp,
    rhs: StlExpr,
}

impl StlPredicate {
    /// Construct a dimension-checked predicate `lhs <op> rhs`.
    pub fn new(lhs: StlExpr, op: CompareOp, rhs: StlExpr) -> Result<Self, StlError> {
        let dl = lhs.validate()?;
        let dr = rhs.validate()?;
        if dl != dr {
            return Err(StlError::DimensionMismatch {
                context: "STL predicate comparison".into(),
                expected: dl,
                found: dr,
            });
        }
        Ok(Self { lhs, op, rhs })
    }

    /// Convenience constructor for `lhs <= rhs`.
    pub fn le(lhs: StlExpr, rhs: StlExpr) -> Result<Self, StlError> {
        Self::new(lhs, CompareOp::Le, rhs)
    }

    /// Convenience constructor for `lhs < rhs`.
    pub fn lt(lhs: StlExpr, rhs: StlExpr) -> Result<Self, StlError> {
        Self::new(lhs, CompareOp::Lt, rhs)
    }

    /// Convenience constructor for `lhs >= rhs`.
    pub fn ge(lhs: StlExpr, rhs: StlExpr) -> Result<Self, StlError> {
        Self::new(lhs, CompareOp::Ge, rhs)
    }

    /// Convenience constructor for `lhs > rhs`.
    pub fn gt(lhs: StlExpr, rhs: StlExpr) -> Result<Self, StlError> {
        Self::new(lhs, CompareOp::Gt, rhs)
    }

    /// Physical dimension of the predicate's robustness margin.
    #[must_use]
    pub fn dim(&self) -> SignalDim {
        self.lhs.dim()
    }

    fn robustness_series(&self, trace: &StlTrace) -> Result<Vec<f64>, StlError> {
        let a = self.lhs.eval_series(trace)?;
        let b = self.rhs.eval_series(trace)?;
        let series: Vec<f64> = match self.op {
            CompareOp::Le | CompareOp::Lt => a.into_iter().zip(b).map(|(x, y)| y - x).collect(),
            CompareOp::Ge | CompareOp::Gt => a.into_iter().zip(b).map(|(x, y)| x - y).collect(),
        };
        if let Some(idx) = series.iter().position(|v| !v.is_finite()) {
            return Err(StlError::NonFinite {
                context: format!("STL predicate margin at sample index {idx}"),
            });
        }
        Ok(series)
    }
}

/// Relative duration interval `[start, end]` (optionally unbounded above) for STL temporal
/// operators, measured as non-negative elapsed offsets from each evaluation instant `t_i`
/// (selecting trace instants `t_j` with `t_i + start <= t_j <= t_i + end`).
///
/// Because these bounds are relative durations rather than absolute timestamps, they use
/// `aequitas` [`Time`] while trace timestamps use [`Instant`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TimeInterval {
    start: Time,
    end: Option<Time>,
}

impl TimeInterval {
    /// Unbounded interval `[0, +∞)`.
    #[must_use]
    pub fn unbounded() -> Self {
        Self {
            start: Time::from_base(0.0),
            end: None,
        }
    }

    /// Half-open unbounded interval `[start, +∞)`.
    pub fn from(start: Time) -> Result<Self, StlError> {
        let s = start.into_base();
        if !s.is_finite() || s < 0.0 {
            return Err(StlError::InvalidInterval {
                start_s: s,
                end_s: None,
            });
        }
        Ok(Self { start, end: None })
    }

    /// Closed bounded interval `[start, end]`, requiring finite `0 <= start <= end`.
    pub fn bounded(start: Time, end: Time) -> Result<Self, StlError> {
        let s = start.into_base();
        let e = end.into_base();
        if !s.is_finite() || !e.is_finite() || s < 0.0 || e < s {
            return Err(StlError::InvalidInterval {
                start_s: s,
                end_s: Some(e),
            });
        }
        Ok(Self {
            start,
            end: Some(end),
        })
    }

    /// Lower bound of the interval.
    #[must_use]
    pub const fn start(self) -> Time {
        self.start
    }

    /// Upper bound of the interval, or `None` for `+∞`.
    #[must_use]
    pub const fn end(self) -> Option<Time> {
        self.end
    }
}

/// Signal Temporal Logic formula over dimension-checked predicates.
#[derive(Clone, Debug, PartialEq)]
pub enum StlFormula {
    /// Atomic inequality predicate.
    Predicate(StlPredicate),
    /// Logical negation `¬φ`: `ρ(¬φ) = -ρ(φ)`.
    Not(Box<StlFormula>),
    /// Conjunction `φ ∧ ψ`: `ρ(φ ∧ ψ) = min(ρ(φ), ρ(ψ))`.
    And(Box<StlFormula>, Box<StlFormula>),
    /// Disjunction `φ ∨ ψ`: `ρ(φ ∨ ψ) = max(ρ(φ), ρ(ψ))`.
    Or(Box<StlFormula>, Box<StlFormula>),
    /// Implication `φ → ψ`: `ρ(φ → ψ) = max(-ρ(φ), ρ(ψ))`.
    Implies(Box<StlFormula>, Box<StlFormula>),
    /// Globally / Always `G_I φ`: infimum over `t_j ∈ t_i + I` (vacuous `+∞` on empty window).
    Always {
        /// Temporal horizon relative to each evaluation instant.
        interval: TimeInterval,
        /// Inner specification formula.
        inner: Box<StlFormula>,
    },
    /// Finally / Eventually `F_I φ`: supremum over `t_j ∈ t_i + I` (vacuous `-∞` on empty window).
    Eventually {
        /// Temporal horizon relative to each evaluation instant.
        interval: TimeInterval,
        /// Inner specification formula.
        inner: Box<StlFormula>,
    },
    /// Until `φ U_I ψ`: supremum over `t_j ∈ t_i + I` of `min(ρ(ψ, t_j), inf_{i <= k < j} ρ(φ, t_k))`
    /// (vacuous `-∞` on empty window).
    Until {
        /// Temporal horizon relative to each evaluation instant.
        interval: TimeInterval,
        /// Formula that must hold prior to the witness instant.
        lhs: Box<StlFormula>,
        /// Witness formula that must hold inside the interval.
        rhs: Box<StlFormula>,
    },
}

impl StlFormula {
    /// Wrap an atomic [`StlPredicate`].
    #[must_use]
    pub fn predicate(predicate: StlPredicate) -> Self {
        Self::Predicate(predicate)
    }

    /// Logical negation `¬φ` (also available via `!formula`).
    #[must_use]
    pub fn negated(inner: Self) -> Self {
        Self::Not(Box::new(inner))
    }

    /// Logical conjunction `φ ∧ ψ`.
    #[must_use]
    pub fn and(lhs: Self, rhs: Self) -> Self {
        Self::And(Box::new(lhs), Box::new(rhs))
    }

    /// Logical disjunction `φ ∨ ψ`.
    #[must_use]
    pub fn or(lhs: Self, rhs: Self) -> Self {
        Self::Or(Box::new(lhs), Box::new(rhs))
    }

    /// Logical implication `φ → ψ` (`¬φ ∨ ψ`).
    #[must_use]
    pub fn implies(premise: Self, conclusion: Self) -> Self {
        Self::Implies(Box::new(premise), Box::new(conclusion))
    }

    /// Temporal operator `G_I φ` (Always over `interval`).
    #[must_use]
    pub fn always(interval: TimeInterval, inner: Self) -> Self {
        Self::Always {
            interval,
            inner: Box::new(inner),
        }
    }

    /// Temporal operator `F_I φ` (Eventually over `interval`).
    #[must_use]
    pub fn eventually(interval: TimeInterval, inner: Self) -> Self {
        Self::Eventually {
            interval,
            inner: Box::new(inner),
        }
    }

    /// Temporal operator `φ U_I ψ` (`lhs` Until `rhs` over `interval`).
    #[must_use]
    pub fn until(interval: TimeInterval, lhs: Self, rhs: Self) -> Self {
        Self::Until {
            interval,
            lhs: Box::new(lhs),
            rhs: Box::new(rhs),
        }
    }

    /// Uniform SI dimension if every atomic predicate in this formula shares the same dimension;
    /// `None` if a boolean connective combines predicates of distinct dimensions.
    #[must_use]
    pub fn uniform_dim(&self) -> Option<SignalDim> {
        match self {
            Self::Predicate(p) => Some(p.dim()),
            Self::Not(inner) | Self::Always { inner, .. } | Self::Eventually { inner, .. } => {
                inner.uniform_dim()
            }
            Self::And(a, b)
            | Self::Or(a, b)
            | Self::Implies(a, b)
            | Self::Until { lhs: a, rhs: b, .. } => {
                let da = a.uniform_dim()?;
                let db = b.uniform_dim()?;
                (da == db).then_some(da)
            }
        }
    }

    /// Evaluate quantitative robustness at every sample index of `trace`.
    pub fn evaluate(&self, trace: &StlTrace) -> Result<RobustnessReport, StlError> {
        let series = self.eval_series(trace)?;
        Ok(RobustnessReport {
            times: trace.times.clone(),
            series,
            dimension: self.uniform_dim(),
        })
    }

    fn eval_series(&self, trace: &StlTrace) -> Result<Vec<f64>, StlError> {
        let times = &trace.times_s;
        let n = times.len();
        match self {
            Self::Predicate(pred) => pred.robustness_series(trace),
            Self::Not(inner) => Ok(inner.eval_series(trace)?.into_iter().map(|r| -r).collect()),
            Self::And(lhs, rhs) => {
                let a = lhs.eval_series(trace)?;
                let b = rhs.eval_series(trace)?;
                Ok(a.into_iter().zip(b).map(|(x, y)| x.min(y)).collect())
            }
            Self::Or(lhs, rhs) => {
                let a = lhs.eval_series(trace)?;
                let b = rhs.eval_series(trace)?;
                Ok(a.into_iter().zip(b).map(|(x, y)| x.max(y)).collect())
            }
            Self::Implies(lhs, rhs) => {
                let a = lhs.eval_series(trace)?;
                let b = rhs.eval_series(trace)?;
                Ok(a.into_iter().zip(b).map(|(x, y)| (-x).max(y)).collect())
            }
            Self::Always { interval, inner } => {
                let rho = inner.eval_series(trace)?;
                let mut out = Vec::with_capacity(n);
                for i in 0..n {
                    let range = window_indices(times, i, *interval);
                    let val = range.map(|j| rho[j]).fold(f64::INFINITY, f64::min);
                    out.push(val);
                }
                Ok(out)
            }
            Self::Eventually { interval, inner } => {
                let rho = inner.eval_series(trace)?;
                let mut out = Vec::with_capacity(n);
                for i in 0..n {
                    let range = window_indices(times, i, *interval);
                    let val = range.map(|j| rho[j]).fold(f64::NEG_INFINITY, f64::max);
                    out.push(val);
                }
                Ok(out)
            }
            Self::Until { interval, lhs, rhs } => {
                let rho_l = lhs.eval_series(trace)?;
                let rho_r = rhs.eval_series(trace)?;
                let mut out = Vec::with_capacity(n);
                for i in 0..n {
                    let range = window_indices(times, i, *interval);
                    let mut best = f64::NEG_INFINITY;
                    let mut prefix_min = f64::INFINITY;
                    let mut prefix_end = i;
                    for j in range {
                        while prefix_end < j {
                            prefix_min = prefix_min.min(rho_l[prefix_end]);
                            prefix_end += 1;
                        }
                        let candidate = rho_r[j].min(prefix_min);
                        if candidate > best {
                            best = candidate;
                        }
                    }
                    out.push(best);
                }
                Ok(out)
            }
        }
    }
}

impl std::ops::Not for StlFormula {
    type Output = Self;

    fn not(self) -> Self::Output {
        Self::negated(self)
    }
}

/// Contiguous sample index range `{ j >= i : t_i + a <= t_j <= t_i + b }` using binary search
/// on strictly increasing timestamps with 4-ULP rounding guard for decimal grids.
fn window_indices(times: &[f64], i: usize, interval: TimeInterval) -> std::ops::Range<usize> {
    let t_i = times[i];
    let a = interval.start.into_base();
    let start_idx = if a == 0.0 {
        i
    } else {
        let lo_target = t_i + a;
        if !lo_target.is_finite() {
            return times.len()..times.len();
        }
        let lo_tol = 4.0 * f64::EPSILON * t_i.abs().max(a.abs()).max(lo_target.abs());
        i + times[i..].partition_point(|&t| t + lo_tol < lo_target)
    };
    let end_idx = match interval.end {
        None => times.len(),
        Some(end) => {
            let b = end.into_base();
            if b == 0.0 {
                // `0 <= a <= b == 0` is a point interval `[0, 0]`: only sample `i` matches.
                i + 1
            } else {
                let hi_target = t_i + b;
                if !hi_target.is_finite() {
                    times.len()
                } else {
                    let hi_tol = 4.0 * f64::EPSILON * t_i.abs().max(b.abs()).max(hi_target.abs());
                    start_idx + times[start_idx..].partition_point(|&t| t <= hi_target + hi_tol)
                }
            }
        }
    };
    start_idx..end_idx
}

/// Validated multi-channel trace for STL monitoring.
///
/// Guarantees non-empty strictly monotonic timestamps, matching channel lengths,
/// uniform physical dimension per channel, and finite samples throughout.
#[derive(Clone, Debug)]
pub struct StlTrace {
    times: Vec<Instant>,
    times_s: Vec<f64>,
    channels: HashMap<String, (SignalDim, Vec<f64>)>,
}

impl StlTrace {
    /// Construct an empty-channel trace validated for strictly monotonic timestamps.
    pub fn new(times: Vec<Instant>) -> Result<Self, StlError> {
        if times.is_empty() {
            return Err(StlError::EmptyTrace);
        }
        let mut times_s = Vec::with_capacity(times.len());
        for (idx, t) in times.iter().enumerate() {
            let s = t.into_time().into_base();
            if !s.is_finite() {
                return Err(StlError::NonFinite {
                    context: format!("STL trace timestamp at index {idx}"),
                });
            }
            if idx > 0 && s <= times_s[idx - 1] {
                return Err(StlError::NonMonotonicTime {
                    index: idx,
                    previous_s: times_s[idx - 1],
                    current_s: s,
                });
            }
            times_s.push(s);
        }
        Ok(Self {
            times,
            times_s,
            channels: HashMap::new(),
        })
    }

    /// Add a validated signal channel in SI base units with an explicit [`SignalDim`].
    pub fn add_channel(
        &mut self,
        name: impl Into<String>,
        dim: SignalDim,
        values: Vec<f64>,
    ) -> Result<(), StlError> {
        let name = name.into();
        if self.channels.contains_key(&name) {
            return Err(StlError::DuplicateSignal { signal: name });
        }
        if values.len() != self.times.len() {
            return Err(StlError::LengthMismatch {
                signal: name,
                expected: self.times.len(),
                found: values.len(),
            });
        }
        if let Some(bad) = values.iter().position(|v| !v.is_finite()) {
            return Err(StlError::NonFinite {
                context: format!("STL signal '{name}' sample at index {bad}"),
            });
        }
        self.channels.insert(name, (dim, values));
        Ok(())
    }

    /// Add a typed voltage channel from Aequitas [`ElectricPotential`] samples.
    pub fn add_voltages(
        &mut self,
        name: impl Into<String>,
        volts: &[ElectricPotential],
    ) -> Result<(), StlError> {
        self.add_channel(
            name,
            SignalDim::Voltage,
            volts.iter().map(|v| v.into_base()).collect(),
        )
    }

    /// Add a typed current channel from Aequitas [`ElectricCurrent`] samples.
    pub fn add_currents(
        &mut self,
        name: impl Into<String>,
        amperes: &[ElectricCurrent],
    ) -> Result<(), StlError> {
        self.add_channel(
            name,
            SignalDim::Current,
            amperes.iter().map(|i| i.into_base()).collect(),
        )
    }

    /// Look up a channel by exact name first, falling back to a unique ASCII case-insensitive match
    /// so SPICE-style names (e.g. `V(OUT)` vs `V(out)`) resolve without breaking distinct custom keys.
    fn lookup_channel(&self, name: &str) -> Result<(SignalDim, &[f64]), StlError> {
        if let Some((dim, values)) = self.channels.get(name) {
            return Ok((*dim, values));
        }
        let mut found: Option<(SignalDim, &[f64])> = None;
        for (key, (dim, values)) in &self.channels {
            if key.eq_ignore_ascii_case(name) {
                if found.is_some() {
                    return Err(StlError::MissingSignal {
                        signal: name.to_owned(),
                    });
                }
                found = Some((*dim, values.as_slice()));
            }
        }
        found.ok_or_else(|| StlError::MissingSignal {
            signal: name.to_owned(),
        })
    }

    /// Build a validated [`StlTrace`] directly from a [`Transient`] simulation result.
    ///
    /// Registers every non-ground node voltage as `"V(<node>)"` and every voltage-defined branch
    /// current as `"I(<part>)"`.
    pub fn from_transient(transient: &TransientRun<impl SampleRows>) -> Result<Self, StlError> {
        let mut times = Vec::with_capacity(transient.samples.rows().len());
        for (idx, sample) in transient.samples.rows().enumerate() {
            let instant = Instant::new(sample.time).map_err(|_| StlError::NonFinite {
                context: format!("STL trace timestamp at index {idx}"),
            })?;
            times.push(instant);
        }
        let mut trace = Self::new(times)?;
        let Some(first) = transient.samples.rows().next() else {
            return Err(StlError::EmptyTrace);
        };
        for (idx, (node, _)) in first.volts.iter().enumerate() {
            let channel = format!("V({node})");
            let mut values = Vec::with_capacity(transient.samples.rows().len());
            for s in transient.samples.rows() {
                let val = s
                    .volts
                    .iter()
                    .nth(idx)
                    .filter(|(name, _)| *name == node)
                    .or_else(|| s.volts.iter().find(|(name, _)| *name == node))
                    .map(|(_, value)| value.into_base())
                    .ok_or_else(|| StlError::MissingSignal {
                        signal: channel.clone(),
                    })?;
                values.push(val);
            }
            trace.add_channel(channel, SignalDim::Voltage, values)?;
        }
        for (idx, (part, _)) in first.amperes.iter().enumerate() {
            let channel = format!("I({part})");
            let mut values = Vec::with_capacity(transient.samples.rows().len());
            for s in transient.samples.rows() {
                let val = s
                    .amperes
                    .iter()
                    .nth(idx)
                    .filter(|(name, _)| *name == part)
                    .or_else(|| s.amperes.iter().find(|(name, _)| *name == part))
                    .map(|(_, value)| value.into_base())
                    .ok_or_else(|| StlError::MissingSignal {
                        signal: channel.clone(),
                    })?;
                values.push(val);
            }
            trace.add_channel(channel, SignalDim::Current, values)?;
        }
        Ok(trace)
    }

    /// Number of time samples in the trace.
    #[must_use]
    pub fn len(&self) -> usize {
        self.times.len()
    }

    /// Always `false` for a validated trace (provided for Rust collection conventions).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.times.is_empty()
    }

    /// Strictly increasing timestamps of the trace.
    #[must_use]
    pub fn times(&self) -> &[Instant] {
        &self.times
    }
}

/// Quantitative robustness result of evaluating an [`StlFormula`] over an [`StlTrace`].
#[derive(Clone, Debug, PartialEq)]
pub struct RobustnessReport {
    times: Vec<Instant>,
    series: Vec<f64>,
    dimension: Option<SignalDim>,
}

impl RobustnessReport {
    /// Timestamps corresponding to each entry in [`Self::series`].
    #[must_use]
    pub fn times(&self) -> &[Instant] {
        &self.times
    }

    /// Quantitative robustness `ρ(φ, t_i)` at every sample index `i`, in SI base units.
    #[must_use]
    pub fn series(&self) -> &[f64] {
        &self.series
    }

    /// Quantitative robustness at the initial trace timestamp `t_0`, in SI base units.
    #[must_use]
    pub fn at_start(&self) -> f64 {
        self.series[0]
    }

    /// Uniform SI dimension of the robustness margins, or `None` for mixed-dimension boolean formulas.
    #[must_use]
    pub const fn dimension(&self) -> Option<SignalDim> {
        self.dimension
    }

    /// Whether the specification is satisfied at `t_0` under the **non-strict** convention (`ρ >= 0.0`).
    #[must_use]
    pub fn is_satisfied(&self) -> bool {
        self.at_start() >= 0.0
    }

    /// Whether the specification is strictly satisfied at `t_0` with positive margin (`ρ > 0.0`).
    #[must_use]
    pub fn is_strictly_satisfied(&self) -> bool {
        self.at_start() > 0.0
    }
}

impl<S: SampleRows> TransientRun<S> {
    /// Convert this transient simulation result into a validated [`StlTrace`].
    pub fn to_stl_trace(&self) -> Result<StlTrace, StlError> {
        StlTrace::from_transient(self)
    }

    /// Evaluate an [`StlFormula`] directly against this transient simulation result.
    pub fn monitor_stl(&self, formula: &StlFormula) -> Result<RobustnessReport, StlError> {
        let trace = self.to_stl_trace()?;
        formula.evaluate(&trace)
    }
}
