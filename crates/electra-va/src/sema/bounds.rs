//! Exact comparisons for integer endpoints, including mixed integer/real ranges.
use super::*;
use ParamBoundVal::*;
use std::cmp::Ordering::{self, *};

pub(super) fn endpoint(ep: &RangeEndpoint, env: &HashMap<&str, Number>) -> Result<ParamBoundVal> {
    Ok(match ep {
        RangeEndpoint::NegInf => NegInf,
        RangeEndpoint::PosInf => PosInf,
        RangeEndpoint::Finite(e) => match eval_const_expr(e, env)? {
            Number::Int(i) => Integer(i),
            x => Finite(x.real()),
        },
    })
}

/// Validate a real value against lowered parameter ranges.
pub fn validate_param_bounds(
    name: &str,
    value: f64,
    bounds: &[ParamBoundIr],
    span: Span,
) -> Result<()> {
    validate(name, Number::Real(value), bounds, span)
}

/// Compare the integer to trunc(r) first. Only a tie can be changed by
/// r - trunc(r) because its magnitude is strictly less than one.
fn mixed(i: i64, r: f64) -> Ordering {
    if r >= -(i64::MIN as f64) {
        return Less;
    }
    if r < i64::MIN as f64 {
        return Greater;
    }
    i.cmp(&(r as i64)).then_with(|| {
        if r.fract() > 0. {
            Less
        } else if r.fract() < 0. {
            Greater
        } else {
            Equal
        }
    })
}
fn compare(x: Number, y: ParamBoundVal) -> Option<Ordering> {
    Some(match (x, y) {
        (_, NegInf) => Greater,
        (_, PosInf) => Less,
        (_, Finite(r)) if !r.is_finite() => return None,
        (Number::Int(i), Integer(j)) => i.cmp(&j),
        (Number::Int(i), Finite(r)) => mixed(i, r),
        (x, Integer(j)) => mixed(j, x.real()).reverse(),
        (x, Finite(r)) => x.real().partial_cmp(&r)?,
    })
}
pub(super) fn validate(name: &str, x: Number, bounds: &[ParamBoundIr], span: Span) -> Result<()> {
    let error = |msg: &str| {
        Diagnostic::new(
            DiagnosticKind::Semantic,
            span,
            format!("parameter `{name}` value {x:?} {msg}"),
        )
    };
    if !x.real().is_finite() {
        return Err(error("must be finite"));
    }
    let mut has_from = false;
    let mut allowed = false;
    for b in bounds {
        let lo = compare(x, b.lower).ok_or_else(|| error("has invalid lower endpoint"))?;
        let hi = compare(x, b.upper).ok_or_else(|| error("has invalid upper endpoint"))?;
        let inside = if b.is_single {
            lo == Equal
        } else {
            (lo == Greater || b.lower_inclusive && lo == Equal)
                && (hi == Less || b.upper_inclusive && hi == Equal)
        };
        if b.kind == BoundKind::From {
            has_from = true;
            allowed |= inside
        } else if inside {
            return Err(error("violates `exclude` constraint"));
        }
    }
    if has_from && !allowed {
        return Err(error("violates `from` range constraint"));
    }
    Ok(())
}
