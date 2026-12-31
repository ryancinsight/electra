//! Physical values and dimensional expressions at the deck boundary.
//!
//! Formal dimensions survive through parsing, `.param` arithmetic, and device
//! binding, converting into typed Aequitas SI quantities at every boundary.
use super::{
    expr::{self, Algebra, Operator},
    number::magnitude,
};
use crate::{
    Capacitance, Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Inductance,
};
use aequitas::systems::si::quantities::Time;
use std::fmt;

/// SI base-dimension exponent vector `(L, M, T, I)` for deck quantity algebra.
///
/// Matches Aequitas SI dimensions (`Length`, `Mass`, `Time`, `ElectricCurrent`)
/// so every dimensioned literal and `.param` arithmetic expression is checked
/// before binding to a device or parameter slot.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) struct Dim {
    pub l: i8,
    pub m: i8,
    pub t: i8,
    pub i: i8,
}

impl Dim {
    pub const DIMENSIONLESS: Self = Self {
        l: 0,
        m: 0,
        t: 0,
        i: 0,
    };
    pub const OHM: Self = Self {
        l: 2,
        m: 1,
        t: -3,
        i: -2,
    };
    pub const SIEMENS: Self = Self {
        l: -2,
        m: -1,
        t: 3,
        i: 2,
    };
    pub const VOLT: Self = Self {
        l: 2,
        m: 1,
        t: -3,
        i: -1,
    };
    pub const AMPERE: Self = Self {
        l: 0,
        m: 0,
        t: 0,
        i: 1,
    };
    pub const SECOND: Self = Self {
        l: 0,
        m: 0,
        t: 1,
        i: 0,
    };
    pub const FARAD: Self = Self {
        l: -2,
        m: -1,
        t: 4,
        i: 2,
    };
    pub const HENRY: Self = Self {
        l: 2,
        m: 1,
        t: -2,
        i: -2,
    };
    pub const HERTZ: Self = Self {
        l: 0,
        m: 0,
        t: -1,
        i: 0,
    };
    pub const METER: Self = Self {
        l: 1,
        m: 0,
        t: 0,
        i: 0,
    };
    pub const WATT: Self = Self {
        l: 2,
        m: 1,
        t: -3,
        i: 0,
    };
    pub const COULOMB: Self = Self {
        l: 0,
        m: 0,
        t: 1,
        i: 1,
    };

    /// Canonical unit symbol for diagnostics (exact match with [`Unit::symbol`] for known units).
    pub fn symbol(self) -> String {
        match self {
            Self::DIMENSIONLESS => "x".into(),
            Self::OHM => "Ohm".into(),
            Self::SIEMENS => "S".into(),
            Self::VOLT => "V".into(),
            Self::AMPERE => "A".into(),
            Self::SECOND => "s".into(),
            Self::FARAD => "F".into(),
            Self::HENRY => "H".into(),
            Self::HERTZ => "Hz".into(),
            Self::METER => "m".into(),
            Self::WATT => "W".into(),
            Self::COULOMB => "C".into(),
            other => {
                let mut parts = Vec::new();
                for (name, exp) in [
                    ("m", other.l),
                    ("kg", other.m),
                    ("s", other.t),
                    ("A", other.i),
                ] {
                    match exp {
                        0 => {}
                        1 => parts.push(name.to_string()),
                        e => parts.push(format!("{name}^{e}")),
                    }
                }
                parts.join("*")
            }
        }
    }

    pub fn mul(self, rhs: Self) -> Result<Self, String> {
        Ok(Self {
            l: self
                .l
                .checked_add(rhs.l)
                .ok_or("dimension exponent overflow")?,
            m: self
                .m
                .checked_add(rhs.m)
                .ok_or("dimension exponent overflow")?,
            t: self
                .t
                .checked_add(rhs.t)
                .ok_or("dimension exponent overflow")?,
            i: self
                .i
                .checked_add(rhs.i)
                .ok_or("dimension exponent overflow")?,
        })
    }

    pub fn div(self, rhs: Self) -> Result<Self, String> {
        Ok(Self {
            l: self
                .l
                .checked_sub(rhs.l)
                .ok_or("dimension exponent overflow")?,
            m: self
                .m
                .checked_sub(rhs.m)
                .ok_or("dimension exponent overflow")?,
            t: self
                .t
                .checked_sub(rhs.t)
                .ok_or("dimension exponent overflow")?,
            i: self
                .i
                .checked_sub(rhs.i)
                .ok_or("dimension exponent overflow")?,
        })
    }

    pub fn powi(self, exp: i32) -> Result<Self, String> {
        let scale = |base: i8| -> Result<i8, String> {
            let scaled = i32::from(base)
                .checked_mul(exp)
                .ok_or("dimension exponent overflow")?;
            i8::try_from(scaled).map_err(|_| "dimension exponent overflow".into())
        };
        Ok(Self {
            l: scale(self.l)?,
            m: scale(self.m)?,
            t: scale(self.t)?,
            i: scale(self.i)?,
        })
    }

    pub fn sqrt(self) -> Result<Self, String> {
        if self.l % 2 != 0 || self.m % 2 != 0 || self.t % 2 != 0 || self.i % 2 != 0 {
            return Err(format!("cannot take sqrt of dimension {}", self.symbol()));
        }
        Ok(Self {
            l: self.l / 2,
            m: self.m / 2,
            t: self.t / 2,
            i: self.i / 2,
        })
    }
}

impl fmt::Display for Dim {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.symbol())
    }
}

/// A finite base-SI magnitude paired with its physical dimension.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct DimValue {
    pub value: f64,
    pub dim: Dim,
}

impl DimValue {
    pub fn from_value(v: Value) -> Self {
        match v {
            Value::Gain(q) => Self {
                value: q.into_base(),
                dim: Dim::DIMENSIONLESS,
            },
            Value::Conductance(q) => Self {
                value: q.into_base(),
                dim: Dim::SIEMENS,
            },
            Value::Resistance(q) => Self {
                value: q.into_base(),
                dim: Dim::OHM,
            },
            Value::Voltage(q) => Self {
                value: q.into_base(),
                dim: Dim::VOLT,
            },
            Value::Current(q) => Self {
                value: q.into_base(),
                dim: Dim::AMPERE,
            },
            Value::Time(q) => Self {
                value: q.into_base(),
                dim: Dim::SECOND,
            },
            Value::Capacitance(q) => Self {
                value: q.into_base(),
                dim: Dim::FARAD,
            },
            Value::Inductance(q) => Self {
                value: q.into_base(),
                dim: Dim::HENRY,
            },
        }
    }

    pub fn into_unit(self, want: Unit) -> Result<Value, String> {
        if self.dim != want.dim() {
            return Err(format!("expected {}, got {}", want.symbol(), self.dim));
        }
        Ok(want.base(self.value))
    }

    /// Parse a single token carrying an explicit unit (e.g. `4.7pF`, `10kOhm`, `100kHz`, `1mil`).
    ///
    /// Returns `Ok(Some(v))` when `token` ends with a recognized unit and has a valid finite
    /// SPICE-scaled magnitude, `Ok(None)` when `token` has no recognized unit suffix, and `Err`
    /// when a recognized unit suffix is paired with an invalid magnitude.
    pub fn parse_labelled(token: &str) -> Result<Option<Self>, String> {
        let Some((prefix, dim, extra_scale)) = split_labelled_unit(token) else {
            return Ok(None);
        };
        let Some(base) = parse_scaled_prefix(prefix, extra_scale) else {
            return Err(format!(
                "invalid finite {} magnitude '{prefix}'",
                dim.symbol()
            ));
        };
        Ok(Some(Self { value: base, dim }))
    }

    /// Parse a numeric token followed by a separate unit token (e.g. `10` + `kOhm`, `4.7` + `pF`).
    pub fn parse_spaced(number_token: &str, unit_token: &str) -> Result<Self, String> {
        let (scale, dim) =
            parse_unit_token(unit_token).ok_or_else(|| format!("invalid unit '{unit_token}'"))?;
        let raw = parse_plain_number(number_token)
            .ok_or_else(|| format!("invalid finite {} magnitude '{number_token}'", dim.symbol()))?;
        let value = raw * scale;
        if value == 0.0 && has_nonzero_mantissa(number_token) {
            return Err(format!(
                "invalid finite {} magnitude '{number_token}'",
                dim.symbol()
            ));
        }
        if !value.is_finite() {
            return Err(format!(
                "invalid finite {} magnitude '{number_token} {unit_token}'",
                dim.symbol()
            ));
        }
        Ok(Self { value, dim })
    }
}

fn has_nonzero_mantissa(numeric: &str) -> bool {
    numeric
        .split(['e', 'E'])
        .next()
        .is_some_and(|m| m.bytes().any(|d| matches!(d, b'1'..=b'9')))
}

/// Parse a bare finite `f64` with no trailing letters (e.g., `10`, `4.7`, `1e-3`).
pub(super) fn parse_plain_number(token: &str) -> Option<f64> {
    if token.is_empty()
        || !token
            .as_bytes()
            .last()
            .is_some_and(|b| b.is_ascii_digit() || *b == b'.')
    {
        return None;
    }
    let v = token.parse::<f64>().ok()?;
    if v == 0.0 && has_nonzero_mantissa(token) {
        return None;
    }
    v.is_finite().then_some(v)
}

/// Parse a SPICE scale factor prefix (`T G MEG MIL K M U N P F`, or empty).
/// Preserves SPICE convention: `M`/`m` is milli (`1e-3`), `meg` is mega (`1e6`).
fn spice_prefix_scale(prefix: &str) -> Option<f64> {
    Some(match prefix.as_bytes() {
        [] => 1.0,
        [b't' | b'T'] => 1e12,
        [b'g' | b'G'] => 1e9,
        s if s.eq_ignore_ascii_case(b"meg") => 1e6,
        [b'k' | b'K'] => 1e3,
        [b'm' | b'M'] => 1e-3,
        [b'u' | b'U'] => 1e-6,
        [b'n' | b'N'] => 1e-9,
        [b'p' | b'P'] => 1e-12,
        [b'f' | b'F'] => 1e-15,
        _ => return None,
    })
}

/// Parse a standalone unit token such as `kOhm`, `KOHM`, `pF`, `uH`, `mV`, `kHz`, `mil`, `mm`.
///
/// Rejects SPICE keywords (`AC`, `DC`) and bare scale factors without a unit symbol.
pub(super) fn parse_unit_token(token: &str) -> Option<(f64, Dim)> {
    if token.is_empty()
        || !token.bytes().all(|b| b.is_ascii_alphabetic())
        || token.eq_ignore_ascii_case("ac")
        || token.eq_ignore_ascii_case("dc")
    {
        return None;
    }
    // Special length units.
    if token.eq_ignore_ascii_case("mil") {
        return Some((25.4e-6, Dim::METER));
    }
    if token == "cm" {
        return Some((1e-2, Dim::METER));
    }
    // Multi-character unit suffixes checked before single-character suffixes.
    for (suffix, dim, case_insensitive) in [
        ("ohms", Dim::OHM, true),
        ("ohm", Dim::OHM, true),
        ("Hz", Dim::HERTZ, true),
    ] {
        if let Some(split) = token.len().checked_sub(suffix.len()) {
            let (pre, suf) = token.split_at(split);
            let matched = if case_insensitive {
                suf.eq_ignore_ascii_case(suffix)
            } else {
                suf == suffix
            };
            if matched {
                let scale = spice_prefix_scale(pre)?;
                return Some((scale, dim));
            }
        }
    }
    // Single-character unit symbols.
    let (pre, suf) = token.split_at(token.len() - 1);
    let dim = match suf {
        "V" | "v" => Dim::VOLT,
        "A" | "a" => Dim::AMPERE,
        "S" => Dim::SIEMENS,
        "s" => Dim::SECOND,
        "F" => Dim::FARAD,
        "f" if !pre.is_empty() => Dim::FARAD,
        "H" | "h" => Dim::HENRY,
        "m" => Dim::METER,
        "W" | "w" => Dim::WATT,
        "C" => Dim::COULOMB,
        "x" | "X" => Dim::DIMENSIONLESS,
        _ => return None,
    };
    let scale = spice_prefix_scale(pre)?;
    Some((scale, dim))
}

/// True when `token` is a standalone prefixed or base unit symbol (e.g. `kOhm`, `pF`, `V`, `mil`).
pub(super) fn is_unit_token(token: &str) -> bool {
    parse_unit_token(token).is_some()
}

/// Strip a single matching outer `{...}` pair only when the opening `{` closes at the end.
pub(super) fn strip_outer_braces(s: &str) -> Option<&str> {
    let rest = s.strip_prefix('{')?;
    let mut depth = 1usize;
    for (i, ch) in rest.char_indices() {
        match ch {
            '{' => depth += 1,
            '}' => {
                depth -= 1;
                if depth == 0 {
                    return (i + 1 == rest.len()).then_some(&rest[..i]);
                }
            }
            _ => {}
        }
    }
    None
}

/// Split an attached unit suffix from a literal token (e.g. `"4.7pF"` -> `("4.7p", Dim::FARAD, 1.0)`).
///
/// Careful with SPICE single-letter scale factors:
/// - `10m` is NOT meters (it's bare SPICE milli); `10mm`/`10um`/`10cm` ARE meters.
/// - `4.7f` and `1F` are NOT farads (they are bare SPICE femto); `4.7pF`/`4.7pf`/`1fF` and
///   spaced `1 F` ARE farads.
fn split_labelled_unit(token: &str) -> Option<(&str, Dim, f64)> {
    // Check `mil` before single-letter units.
    if let Some(split) = token.len().checked_sub(3)
        && let Some((num, suf)) = token.split_at_checked(split)
        && suf.eq_ignore_ascii_case("mil")
        && parse_plain_number(num).is_some()
    {
        return Some((num, Dim::METER, 25.4e-6));
    }
    // Check `cm` (centimeters) before single-letter units.
    if let Some(split) = token.len().checked_sub(2)
        && let Some((num, suf)) = token.split_at_checked(split)
        && suf == "cm"
        && parse_plain_number(num).is_some()
    {
        return Some((num, Dim::METER, 1e-2));
    }
    // Multi-character units (`ohms` before `ohm` and before `s`; `Hz`).
    for (suffix, dim) in [("ohms", Dim::OHM), ("ohm", Dim::OHM), ("hz", Dim::HERTZ)] {
        if let Some(split) = token.len().checked_sub(suffix.len())
            && let Some((num, suf)) = token.split_at_checked(split)
            && suf.eq_ignore_ascii_case(suffix)
            && !num.is_empty()
        {
            return Some((num, dim, 1.0));
        }
    }
    // Single-character units.
    let split = token.len().checked_sub(1)?;
    let (num, suf) = token.split_at_checked(split)?;
    if num.is_empty() {
        return None;
    }
    let has_alpha_prefix = num.as_bytes().last().is_some_and(u8::is_ascii_alphabetic);
    let dim = match suf {
        "V" | "v" => Dim::VOLT,
        "A" | "a" => Dim::AMPERE,
        "S" => Dim::SIEMENS,
        "s" => Dim::SECOND,
        "F" | "f" if has_alpha_prefix => Dim::FARAD,
        "H" | "h" => Dim::HENRY,
        "m" if has_alpha_prefix => Dim::METER,
        "W" | "w" => Dim::WATT,
        "C" => Dim::COULOMB,
        "x" | "X" => Dim::DIMENSIONLESS,
        _ => return None,
    };
    Some((num, dim, 1.0))
}

fn parse_scaled_prefix(prefix: &str, extra_scale: f64) -> Option<f64> {
    let numeric = prefix.trim_end_matches(|c: char| c.is_ascii_alphabetic());
    let scale_str = &prefix[numeric.len()..];
    let factor = spice_prefix_scale(scale_str)?;
    let value = parse_plain_number(numeric)?;
    let scaled = value * factor * extra_scale;
    if scaled == 0.0 && has_nonzero_mantissa(numeric) {
        return None;
    }
    scaled.is_finite().then_some(scaled)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Unit {
    Gain,
    Siemens,
    Ohm,
    Volt,
    Ampere,
    Second,
    Farad,
    Henry,
}

impl Unit {
    pub fn dim(self) -> Dim {
        match self {
            Self::Gain => Dim::DIMENSIONLESS,
            Self::Siemens => Dim::SIEMENS,
            Self::Ohm => Dim::OHM,
            Self::Volt => Dim::VOLT,
            Self::Ampere => Dim::AMPERE,
            Self::Second => Dim::SECOND,
            Self::Farad => Dim::FARAD,
            Self::Henry => Dim::HENRY,
        }
    }

    pub fn symbol(self) -> &'static str {
        match self {
            Self::Gain => "x",
            Self::Siemens => "S",
            Self::Ohm => "Ohm",
            Self::Volt => "V",
            Self::Ampere => "A",
            Self::Second => "s",
            Self::Farad => "F",
            Self::Henry => "H",
        }
    }

    pub fn device(name: &str) -> Result<Self, String> {
        match name.as_bytes().first().map(u8::to_ascii_uppercase) {
            Some(b'R' | b'H') => Ok(Self::Ohm),
            Some(b'E' | b'F') => Ok(Self::Gain),
            Some(b'G') => Ok(Self::Siemens),
            Some(b'V') => Ok(Self::Volt),
            Some(b'I') => Ok(Self::Ampere),
            Some(b'C') => Ok(Self::Farad),
            Some(b'L') => Ok(Self::Henry),
            _ => Err(format!("unsupported element {name}")),
        }
    }

    /// Read a magnitude that this unit or no unit follows.
    ///
    /// Preserves SPICE scale semantics (`M` is milli, `meg` is mega, bare `1F` is femto,
    /// bare `1mil` is `25.4e-6`) while rejecting explicit mismatched units (e.g., `5V` or
    /// `4.7pF` where `Ohm` is expected) with both dimensions named.
    pub fn number(self, token: &str) -> Result<f64, String> {
        if let Some(value) = magnitude(token) {
            return Ok(value);
        }
        if let Some(dim_val) = DimValue::parse_labelled(token)? {
            if dim_val.dim == self.dim() {
                return Ok(dim_val.value);
            }
            return Err(format!("expected {}, got {}", self.symbol(), dim_val.dim));
        }
        Err(format!(
            "invalid finite {} magnitude '{token}'",
            self.symbol()
        ))
    }

    /// Read a spaced quantity literal `number_token unit_token` (e.g. `10` + `kOhm`).
    pub fn number_spaced(self, number_token: &str, unit_token: &str) -> Result<f64, String> {
        let dim_val = DimValue::parse_spaced(number_token, unit_token)?;
        if dim_val.dim == self.dim() {
            Ok(dim_val.value)
        } else {
            Err(format!("expected {}, got {}", self.symbol(), dim_val.dim))
        }
    }

    pub fn value(self, token: &str) -> Result<Value, String> {
        let value = self.number(token)?;
        Ok(self.base(value))
    }

    /// Read a magnitude, or an expression in braces without parameters.
    pub fn base_of(self, token: &str) -> Result<Value, String> {
        if strip_outer_braces(token).is_none() {
            return self.value(token);
        }
        let unknown = |name: &str| Err(format!("unknown local parameter {name}"));
        DimExpr::compile(token, unknown)?.eval(&[])?.into_unit(self)
    }

    pub fn value_spaced(self, number_token: &str, unit_token: &str) -> Result<Value, String> {
        let value = self.number_spaced(number_token, unit_token)?;
        Ok(self.base(value))
    }

    /// The typed value of an already-parsed base-unit magnitude.
    pub fn base(self, value: f64) -> Value {
        match self {
            Self::Gain => Value::Gain(Dimensionless::from_base(value)),
            Self::Siemens => Value::Conductance(ElectricConductance::from_base(value)),
            Self::Ohm => Value::Resistance(ElectricalImpedance::from_base(value)),
            Self::Volt => Value::Voltage(ElectricPotential::from_base(value)),
            Self::Ampere => Value::Current(ElectricCurrent::from_base(value)),
            Self::Second => Value::Time(Time::from_base(value)),
            Self::Farad => Value::Capacitance(Capacitance::from_base(value)),
            Self::Henry => Value::Inductance(Inductance::from_base(value)),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) enum Value {
    Gain(Dimensionless),
    Conductance(ElectricConductance),
    Resistance(ElectricalImpedance),
    Voltage(ElectricPotential),
    Current(ElectricCurrent),
    Time(Time),
    Capacitance(Capacitance),
    Inductance(Inductance),
}

impl Value {
    /// Read a literal value whose unit the token itself names (including spaced `10 kOhm`).
    pub fn literal_dim(token: &str) -> Result<DimValue, String> {
        let mut parts = token.split_whitespace();
        if let (Some(num), Some(unit_tok), None) = (parts.next(), parts.next(), parts.next())
            && parse_plain_number(num).is_some()
            && is_unit_token(unit_tok)
        {
            return DimValue::parse_spaced(num, unit_tok);
        }
        DimValue::parse_labelled(token)?.ok_or_else(|| {
            format!(
                "parameter default '{token}' needs a unit (Ohm, V, A, s, S, F, H, Hz, m, mil or x)"
            )
        })
    }
}

/// Operation in a statically dimension-checked parameter expression.
#[derive(Clone, Copy, Debug)]
enum DimOp {
    Const(f64),
    Param(usize),
    Neg,
    Not,
    Binary(Operator),
    PowFunc,
    PwrFunc,
    Unary(DimUnary),
    MinMax(bool),
    /// Pop condition; if `0.0`, skip `skip` following instructions.
    JumpIfZero(usize),
    /// Unconditionally skip `skip` following instructions.
    Jump(usize),
}

#[derive(Clone, Copy, Debug)]
enum DimUnary {
    Abs,
    Sqrt,
    Sqr,
    Exp,
    Ln,
    Log10,
    Sin,
    Cos,
    Tan,
    Asin,
    Acos,
    Atan,
    Sinh,
    Cosh,
    Tanh,
    Trunc,
    Floor,
    Ceil,
    RoundEven,
    Sgn,
}

/// A compiled, statically dimension-checked `.param` / `{expr}` arithmetic expression.
#[derive(Clone, Debug)]
pub(super) struct DimExpr {
    ops: Vec<DimOp>,
    dim: Dim,
}

impl DimExpr {
    /// Static physical dimension verified at compile/bind time.
    pub fn dim(&self) -> Dim {
        self.dim
    }

    /// Compile an expression against a table of named parameter dimensions.
    pub fn compile(
        source: &str,
        lookup: impl FnMut(&str) -> Result<(usize, Dim), String>,
    ) -> Result<Self, String> {
        let trimmed = source.trim();
        let inner = strip_outer_braces(trimmed).unwrap_or(trimmed);
        let mut compiler = DimCompiler { lookup };
        let built = expr::parse(inner, &mut compiler)?;
        Ok(Self {
            ops: built.ops,
            dim: built.dim,
        })
    }

    /// Evaluate the compiled expression against resolved parameter values.
    pub fn eval(&self, env: &[DimValue]) -> Result<DimValue, String> {
        let mut stack = Vec::with_capacity(8);
        let mut pc = 0usize;
        while pc < self.ops.len() {
            match self.ops[pc] {
                DimOp::Const(v) => stack.push(v),
                DimOp::Param(slot) => stack.push(env[slot].value),
                DimOp::Neg => {
                    let v = stack.pop().expect("operand");
                    stack.push(-v);
                }
                DimOp::Not => {
                    let v = stack.pop().expect("operand");
                    if v.is_nan() {
                        return Err("expression evaluated to a non-finite value".into());
                    }
                    stack.push(f64::from(v == 0.0));
                }
                DimOp::Binary(operator) => {
                    let b = stack.pop().expect("rhs");
                    let a = stack.pop().expect("lhs");
                    if a.is_nan() || b.is_nan() {
                        return Err("expression evaluated to a non-finite value".into());
                    }
                    let v = match operator {
                        Operator::Add => a + b,
                        Operator::Sub => a - b,
                        Operator::Mul => a * b,
                        Operator::Div => {
                            if b == 0.0 {
                                return Err("division by zero in an expression".into());
                            }
                            a / b
                        }
                        Operator::Pow => {
                            if a < 0.0 && b % 2.0 != 0.0 {
                                return Err("a negative base needs pow(x, y) or pwr(x, y)".into());
                            }
                            a.powf(b)
                        }
                        _ => f64::from(operator.test(a, b).unwrap_or_default()),
                    };
                    if v.is_nan() {
                        return Err("expression evaluated to a non-finite value".into());
                    }
                    stack.push(v);
                }
                DimOp::PowFunc => {
                    let b = stack.pop().expect("rhs");
                    let a = stack.pop().expect("lhs");
                    if a.is_nan() || b.is_nan() {
                        return Err("expression evaluated to a non-finite value".into());
                    }
                    let v = a.powf(b);
                    if v.is_nan() {
                        return Err("expression evaluated to a non-finite value".into());
                    }
                    stack.push(v);
                }
                DimOp::PwrFunc => {
                    let b = stack.pop().expect("rhs");
                    let a = stack.pop().expect("lhs");
                    if a.is_nan() || b.is_nan() {
                        return Err("expression evaluated to a non-finite value".into());
                    }
                    let v = a.abs().powf(b);
                    if v.is_nan() {
                        return Err("expression evaluated to a non-finite value".into());
                    }
                    stack.push(v);
                }
                DimOp::Unary(func) => {
                    let x = stack.pop().expect("operand");
                    if x.is_nan() {
                        return Err("expression evaluated to a non-finite value".into());
                    }
                    let v = match func {
                        DimUnary::Abs => x.abs(),
                        DimUnary::Sqrt => {
                            if x < 0.0 {
                                return Err("sqrt expects one nonnegative argument".into());
                            }
                            x.sqrt()
                        }
                        DimUnary::Sqr => x * x,
                        DimUnary::Exp => x.exp(),
                        DimUnary::Ln => {
                            if x <= 0.0 {
                                return Err("ln expects one positive argument".into());
                            }
                            x.ln()
                        }
                        DimUnary::Log10 => {
                            if x <= 0.0 {
                                return Err("log10 expects one positive argument".into());
                            }
                            x.log10()
                        }
                        DimUnary::Sin => x.sin(),
                        DimUnary::Cos => x.cos(),
                        DimUnary::Tan => x.tan(),
                        DimUnary::Asin => {
                            if !(-1.0..=1.0).contains(&x) {
                                return Err("asin expects one argument in [-1, 1]".into());
                            }
                            x.asin()
                        }
                        DimUnary::Acos => {
                            if !(-1.0..=1.0).contains(&x) {
                                return Err("acos expects one argument in [-1, 1]".into());
                            }
                            x.acos()
                        }
                        DimUnary::Atan => x.atan(),
                        DimUnary::Sinh => x.sinh(),
                        DimUnary::Cosh => x.cosh(),
                        DimUnary::Tanh => x.tanh(),
                        DimUnary::Trunc => x.trunc(),
                        DimUnary::Floor => x.floor(),
                        DimUnary::Ceil => x.ceil(),
                        DimUnary::RoundEven => x.round_ties_even(),
                        DimUnary::Sgn => {
                            if x == 0.0 {
                                0.0
                            } else {
                                x.signum()
                            }
                        }
                    };
                    if v.is_nan() {
                        return Err("expression evaluated to a non-finite value".into());
                    }
                    stack.push(v);
                }
                DimOp::MinMax(is_max) => {
                    let b = stack.pop().expect("rhs");
                    let a = stack.pop().expect("lhs");
                    if a.is_nan() || b.is_nan() {
                        return Err("expression evaluated to a non-finite value".into());
                    }
                    stack.push(if is_max { a.max(b) } else { a.min(b) });
                }
                DimOp::JumpIfZero(skip) => {
                    let cond = stack.pop().expect("cond");
                    if cond.is_nan() {
                        return Err("expression evaluated to a non-finite value".into());
                    }
                    if cond == 0.0 {
                        pc += 1 + skip;
                        continue;
                    }
                }
                DimOp::Jump(skip) => {
                    pc += 1 + skip;
                    continue;
                }
            }
            pc += 1;
        }
        let value = stack.pop().expect("result");
        if !value.is_finite() {
            return Err("expression evaluated to a non-finite value".into());
        }
        Ok(DimValue {
            value,
            dim: self.dim,
        })
    }
}

struct BuiltDim {
    ops: Vec<DimOp>,
    dim: Dim,
    /// Constant value when known at compile time (needed for constant integer exponents).
    constant: Option<f64>,
}

impl BuiltDim {
    fn constant(value: f64, dim: Dim) -> Self {
        Self {
            ops: vec![DimOp::Const(value)],
            dim,
            constant: Some(value),
        }
    }
}

fn pow_result_dim(a_dim: Dim, b_dim: Dim, b_const: Option<f64>) -> Result<Dim, String> {
    if b_dim != Dim::DIMENSIONLESS {
        return Err(format!("exponent must be dimensionless, got {b_dim}"));
    }
    if a_dim == Dim::DIMENSIONLESS {
        return Ok(Dim::DIMENSIONLESS);
    }
    let exp = b_const.ok_or_else(|| {
        format!("raising dimensioned quantity ({a_dim}) requires a constant integer exponent")
    })?;
    let rounded = exp.round();
    if (exp - rounded).abs() > 1e-12
        || !rounded.is_finite()
        || !(i32::MIN as f64..=i32::MAX as f64).contains(&rounded)
    {
        return Err(format!(
            "raising dimensioned quantity ({a_dim}) requires an integer exponent, got {exp}"
        ));
    }
    a_dim.powi(rounded as i32)
}

struct DimCompiler<F> {
    lookup: F,
}

impl<F: FnMut(&str) -> Result<(usize, Dim), String>> Algebra for DimCompiler<F> {
    type Value = BuiltDim;
    const VOLTAGES: bool = false;
    const SPACED_UNITS: bool = true;

    fn number(&mut self, value: f64) -> Self::Value {
        BuiltDim::constant(value, Dim::DIMENSIONLESS)
    }

    fn literal(&mut self, token: &str) -> Result<Self::Value, String> {
        if let Some(dim_val) = DimValue::parse_labelled(token)? {
            return Ok(BuiltDim::constant(dim_val.value, dim_val.dim));
        }
        let value =
            magnitude(token).ok_or_else(|| format!("invalid number '{token}' in an expression"))?;
        Ok(BuiltDim::constant(value, Dim::DIMENSIONLESS))
    }

    fn spaced_literal(&mut self, number: &str, unit: &str) -> Result<Self::Value, String> {
        let dim_val = DimValue::parse_spaced(number, unit)?;
        Ok(BuiltDim::constant(dim_val.value, dim_val.dim))
    }

    fn name(&mut self, name: &str) -> Result<Self::Value, String> {
        match (self.lookup)(name) {
            Ok((slot, dim)) => Ok(BuiltDim {
                ops: vec![DimOp::Param(slot)],
                dim,
                constant: None,
            }),
            Err(err) => match name {
                "pi" => Ok(BuiltDim::constant(std::f64::consts::PI, Dim::DIMENSIONLESS)),
                "e" => Ok(BuiltDim::constant(std::f64::consts::E, Dim::DIMENSIONLESS)),
                _ => Err(err),
            },
        }
    }

    fn voltage(&mut self, node: &str) -> Self::Value {
        let _ = node;
        unreachable!("VOLTAGES is false")
    }

    fn negate(&mut self, mut value: Self::Value) -> Self::Value {
        if let Some(c) = value.constant {
            return BuiltDim::constant(-c, value.dim);
        }
        value.ops.push(DimOp::Neg);
        value.constant = None;
        value
    }

    fn not(&mut self, mut value: Self::Value) -> Result<Self::Value, String> {
        if value.dim != Dim::DIMENSIONLESS {
            return Err(format!(
                "logical '!' expects dimensionless operand, got {}",
                value.dim
            ));
        }
        value.ops.push(DimOp::Not);
        value.constant = value.constant.map(|c| f64::from(c == 0.0));
        Ok(value)
    }

    fn binary(
        &mut self,
        operator: Operator,
        mut a: Self::Value,
        b: Self::Value,
    ) -> Result<Self::Value, String> {
        let (dim, constant) = match operator {
            Operator::Add | Operator::Sub => {
                if a.dim != b.dim {
                    let op_name = if operator == Operator::Add {
                        "add"
                    } else {
                        "subtract"
                    };
                    return Err(format!("cannot {op_name} {} and {}", a.dim, b.dim));
                }
                let c = match (a.constant, b.constant) {
                    (Some(x), Some(y)) => Some(if operator == Operator::Add {
                        x + y
                    } else {
                        x - y
                    }),
                    _ => None,
                };
                (a.dim, c)
            }
            Operator::Mul => {
                let dim = a.dim.mul(b.dim)?;
                let c = a.constant.zip(b.constant).map(|(x, y)| x * y);
                (dim, c)
            }
            Operator::Div => {
                let dim = a.dim.div(b.dim)?;
                let c = match (a.constant, b.constant) {
                    (Some(x), Some(y)) if y != 0.0 => Some(x / y),
                    _ => None,
                };
                (dim, c)
            }
            Operator::Pow => {
                let dim = pow_result_dim(a.dim, b.dim, b.constant)?;
                let c = match (a.constant, b.constant) {
                    (Some(x), Some(y)) if !(x < 0.0 && y % 2.0 != 0.0) => Some(x.powf(y)),
                    _ => None,
                };
                (dim, c)
            }
            Operator::Gt
            | Operator::Lt
            | Operator::Ge
            | Operator::Le
            | Operator::Eq
            | Operator::Ne => {
                if a.dim != b.dim {
                    return Err(format!("cannot compare {} and {}", a.dim, b.dim));
                }
                let c = a
                    .constant
                    .zip(b.constant)
                    .map(|(x, y)| f64::from(operator.test(x, y).unwrap_or_default()));
                (Dim::DIMENSIONLESS, c)
            }
            Operator::And | Operator::Or => {
                if a.dim != Dim::DIMENSIONLESS || b.dim != Dim::DIMENSIONLESS {
                    return Err(format!(
                        "logical operator expects dimensionless operands, got {} and {}",
                        a.dim, b.dim
                    ));
                }
                let c = a
                    .constant
                    .zip(b.constant)
                    .map(|(x, y)| f64::from(operator.test(x, y).unwrap_or_default()));
                (Dim::DIMENSIONLESS, c)
            }
        };
        if let Some(c) = constant
            && c.is_finite()
        {
            return Ok(BuiltDim::constant(c, dim));
        }
        a.ops.extend(b.ops);
        a.ops.push(DimOp::Binary(operator));
        Ok(BuiltDim {
            ops: a.ops,
            dim,
            constant: None,
        })
    }

    fn choose(&mut self, [mut cond, yes, no]: [Self::Value; 3]) -> Result<Self::Value, String> {
        if cond.dim != Dim::DIMENSIONLESS {
            return Err(format!("condition must be dimensionless, got {}", cond.dim));
        }
        if yes.dim != no.dim {
            return Err(format!(
                "conditional branches have different dimensions: {} vs {}",
                yes.dim, no.dim
            ));
        }
        if let Some(c) = cond.constant {
            return Ok(if c != 0.0 { yes } else { no });
        }
        let dim = yes.dim;
        let yes_len = yes.ops.len();
        let no_len = no.ops.len();
        cond.ops.push(DimOp::JumpIfZero(yes_len + 1));
        cond.ops.extend(yes.ops);
        cond.ops.push(DimOp::Jump(no_len));
        cond.ops.extend(no.ops);
        Ok(BuiltDim {
            ops: cond.ops,
            dim,
            constant: None,
        })
    }

    fn call(&mut self, name: &str, mut args: Vec<Self::Value>) -> Result<Self::Value, String> {
        let one = |args: Vec<Self::Value>| -> Result<Self::Value, String> {
            <[Self::Value; 1]>::try_from(args)
                .map(|[a]| a)
                .map_err(|_| format!("function '{name}' expects 1 argument"))
        };
        let two = |args: Vec<Self::Value>| -> Result<[Self::Value; 2], String> {
            args.try_into()
                .map_err(|_| format!("function '{name}' expects 2 arguments"))
        };
        match name {
            "abs" => {
                let mut a = one(args)?;
                if let Some(c) = a.constant {
                    return Ok(BuiltDim::constant(c.abs(), a.dim));
                }
                a.ops.push(DimOp::Unary(DimUnary::Abs));
                Ok(a)
            }
            "sqrt" => {
                let mut a = one(args)?;
                let dim = a.dim.sqrt()?;
                if let Some(c) = a.constant
                    && c >= 0.0
                {
                    return Ok(BuiltDim::constant(c.sqrt(), dim));
                }
                a.ops.push(DimOp::Unary(DimUnary::Sqrt));
                a.dim = dim;
                a.constant = None;
                Ok(a)
            }
            "sqr" => {
                let mut a = one(args)?;
                let dim = a.dim.powi(2)?;
                if let Some(c) = a.constant
                    && (c * c).is_finite()
                {
                    return Ok(BuiltDim::constant(c * c, dim));
                }
                a.ops.push(DimOp::Unary(DimUnary::Sqr));
                a.dim = dim;
                a.constant = None;
                Ok(a)
            }
            "min" | "max" => {
                let [mut a, b] = two(args)?;
                if a.dim != b.dim {
                    return Err(format!(
                        "cannot compare {} and {} in '{name}'",
                        a.dim, b.dim
                    ));
                }
                let is_max = name == "max";
                if let Some((x, y)) = a.constant.zip(b.constant) {
                    return Ok(BuiltDim::constant(
                        if is_max { x.max(y) } else { x.min(y) },
                        a.dim,
                    ));
                }
                a.ops.extend(b.ops);
                a.ops.push(DimOp::MinMax(is_max));
                a.constant = None;
                Ok(a)
            }
            "pow" | "pwr" => {
                let [mut a, b] = two(args)?;
                let dim = pow_result_dim(a.dim, b.dim, b.constant)?;
                let is_pwr = name == "pwr";
                if let Some((x, y)) = a.constant.zip(b.constant) {
                    let v = if is_pwr { x.abs().powf(y) } else { x.powf(y) };
                    if v.is_finite() {
                        return Ok(BuiltDim::constant(v, dim));
                    }
                }
                a.ops.extend(b.ops);
                a.ops.push(if is_pwr {
                    DimOp::PwrFunc
                } else {
                    DimOp::PowFunc
                });
                Ok(BuiltDim {
                    ops: a.ops,
                    dim,
                    constant: None,
                })
            }
            _ => {
                let func = match name {
                    "exp" => DimUnary::Exp,
                    "ln" | "log" => DimUnary::Ln,
                    "log10" => DimUnary::Log10,
                    "sin" => DimUnary::Sin,
                    "cos" => DimUnary::Cos,
                    "tan" => DimUnary::Tan,
                    "asin" | "arcsin" => DimUnary::Asin,
                    "acos" | "arccos" => DimUnary::Acos,
                    "atan" | "arctan" => DimUnary::Atan,
                    "sinh" => DimUnary::Sinh,
                    "cosh" => DimUnary::Cosh,
                    "tanh" => DimUnary::Tanh,
                    "int" => DimUnary::Trunc,
                    "floor" => DimUnary::Floor,
                    "ceil" => DimUnary::Ceil,
                    "nint" => DimUnary::RoundEven,
                    "sgn" => DimUnary::Sgn,
                    _ => return Err(format!("unknown function '{name}'")),
                };
                if args.len() != 1 {
                    return Err(format!("function '{name}' expects 1 argument"));
                }
                let mut a = args.pop().expect("len == 1");
                if a.dim != Dim::DIMENSIONLESS {
                    return Err(format!(
                        "function '{name}' expects dimensionless argument, got {}",
                        a.dim
                    ));
                }
                a.ops.push(DimOp::Unary(func));
                a.constant = None;
                Ok(a)
            }
        }
    }
}
