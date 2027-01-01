use super::*;
/// Runtime value of a module parameter.
#[derive(Clone, Debug, PartialEq)]
pub enum ParamValue {
    /// Real (`f64`) parameter value.
    Real(f64),
    /// Integer (`i64`) parameter value.
    Int(i64),
    /// String parameter value.
    Str(String),
}

/// Evaluated endpoint of a parameter `from`/`exclude` bound.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ParamBoundVal {
    /// Negative infinity `-inf`.
    NegInf,
    /// Positive infinity `+inf`.
    PosInf,
    /// Finite numeric bound.
    Finite(f64),
}

/// Lowered parameter range constraint (`from` or `exclude`).
#[derive(Clone, Debug, PartialEq)]
pub struct ParamBoundIr {
    /// `From` (allowed range) or `Exclude` (forbidden value/range).
    pub kind: BoundKind,
    /// Lower endpoint (or exact excluded value when `is_single` is true).
    pub lower: ParamBoundVal,
    /// Inclusive lower bound (`[`).
    pub lower_inclusive: bool,
    /// Upper endpoint.
    pub upper: ParamBoundVal,
    /// Inclusive upper bound (`]`).
    pub upper_inclusive: bool,
    /// True for single-value `exclude x`.
    pub is_single: bool,
    /// Source span of the bound clause.
    pub span: Span,
}

/// Compiled parameter or localparam declaration.
#[derive(Clone, Debug, PartialEq)]
pub struct VaParamDecl {
    /// Parameter identifier.
    pub id: ParamId,
    /// Parameter name.
    pub name: String,
    /// Parameter scalar type.
    pub ty: ParamType,
    /// True when declared via `localparam` (cannot be overridden by callers).
    pub is_local: bool,
    /// Evaluated default value.
    pub default: ParamValue,
    /// Range constraints (`from` / `exclude`) checked on defaults and overrides.
    pub bounds: Vec<ParamBoundIr>,
    /// Source span.
    pub span: Span,
}

/// Parameter alias mapping (`aliasparam alias = target;`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VaParamAlias {
    /// Alias identifier.
    pub alias: String,
    /// Target parameter identifier.
    pub target: ParamId,
}
