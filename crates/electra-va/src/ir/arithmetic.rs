//! Shared scalar semantics for constant folding and VM execution.
use super::{BinaryIntOp, BinaryRealOp, CmpOp, UnaryIntOp, UnaryRealOp};
use crate::dual::{DEFAULT_LIMEXP_THRESHOLD, slopes};

/// Convert a real to an integer per Verilog/Verilog-AMS rules: round to the nearest integer,
/// with ties away from zero (`f64::round`). The positive endpoint rounds up when cast from
/// `i64::MAX`, so compare against the exclusive power of two `-LOW`.
pub(crate) fn truncate(x: f64) -> Option<i64> {
    const LOW: f64 = i64::MIN as f64;
    let rounded = x.round();
    (rounded.is_finite() && (LOW..-LOW).contains(&rounded)).then_some(rounded as i64)
}

pub(crate) fn unary_integer(op: UnaryIntOp, x: i64) -> i64 {
    match op {
        UnaryIntOp::Neg => x.wrapping_neg(),
        UnaryIntOp::BitNot => !x,
        UnaryIntOp::Abs => x.wrapping_abs(),
    }
}

pub(crate) fn binary_integer(op: BinaryIntOp, x: i64, y: i64) -> Option<i64> {
    Some(match op {
        BinaryIntOp::Add => x.wrapping_add(y),
        BinaryIntOp::Sub => x.wrapping_sub(y),
        BinaryIntOp::Mul => x.wrapping_mul(y),
        BinaryIntOp::Div => {
            if y == 0 {
                return None;
            }
            x.wrapping_div(y)
        }
        BinaryIntOp::Rem => {
            if y == 0 {
                return None;
            }
            x.wrapping_rem(y)
        }
        BinaryIntOp::BitAnd => x & y,
        BinaryIntOp::BitOr => x | y,
        BinaryIntOp::BitXor => x ^ y,
        BinaryIntOp::Shl => x.wrapping_shl(y as u32),
        BinaryIntOp::Shr => x.wrapping_shr(y as u32),
        BinaryIntOp::Min => x.min(y),
        BinaryIntOp::Max => x.max(y),
    })
}

pub(crate) fn compare_real(op: CmpOp, x: f64, y: f64) -> bool {
    match op {
        CmpOp::Eq => x == y,
        CmpOp::Ne => x != y,
        CmpOp::Lt => x < y,
        CmpOp::Le => x <= y,
        CmpOp::Gt => x > y,
        CmpOp::Ge => x >= y,
    }
}

pub(crate) fn compare_integer(op: CmpOp, x: i64, y: i64) -> bool {
    match op {
        CmpOp::Eq => x == y,
        CmpOp::Ne => x != y,
        CmpOp::Lt => x < y,
        CmpOp::Le => x <= y,
        CmpOp::Gt => x > y,
        CmpOp::Ge => x >= y,
    }
}
pub(crate) fn unary_real(op: UnaryRealOp, x: f64) -> Option<f64> {
    if !x.is_finite() {
        return None;
    }
    let out = match op {
        UnaryRealOp::Neg => -x,
        UnaryRealOp::Abs => x.abs(),
        UnaryRealOp::Sqrt => {
            if x < 0.0 {
                return None;
            }
            x.sqrt()
        }
        UnaryRealOp::Exp => x.exp(),
        UnaryRealOp::Expm1 => x.exp_m1(),
        UnaryRealOp::Limexp => {
            if x <= DEFAULT_LIMEXP_THRESHOLD {
                x.exp()
            } else {
                let e = DEFAULT_LIMEXP_THRESHOLD.exp();
                e * (1.0 + (x - DEFAULT_LIMEXP_THRESHOLD))
            }
        }
        UnaryRealOp::Ln => {
            if x <= 0.0 {
                return None;
            }
            x.ln()
        }
        UnaryRealOp::Ln1p => {
            if x <= -1.0 {
                return None;
            }
            x.ln_1p()
        }
        UnaryRealOp::Log10 => {
            if x <= 0.0 {
                return None;
            }
            x.log10()
        }
        UnaryRealOp::Sin => x.sin(),
        UnaryRealOp::Cos => x.cos(),
        UnaryRealOp::Tan => x.tan(),
        UnaryRealOp::Asin => {
            if x.abs() > 1.0 {
                return None;
            }
            x.asin()
        }
        UnaryRealOp::Acos => {
            if x.abs() > 1.0 {
                return None;
            }
            x.acos()
        }
        UnaryRealOp::Atan => x.atan(),
        UnaryRealOp::Sinh => x.sinh(),
        UnaryRealOp::Cosh => x.cosh(),
        UnaryRealOp::Tanh => x.tanh(),
        UnaryRealOp::Asinh => x.asinh(),
        UnaryRealOp::Acosh => {
            if x < 1.0 {
                return None;
            }
            x.acosh()
        }
        UnaryRealOp::Atanh => {
            if x.abs() >= 1.0 {
                return None;
            }
            x.atanh()
        }
        UnaryRealOp::Floor => x.floor(),
        UnaryRealOp::Ceil => x.ceil(),
    };
    out.is_finite().then_some(out)
}

pub(crate) fn binary_real(op: BinaryRealOp, x: f64, y: f64) -> Option<f64> {
    if !x.is_finite() || !y.is_finite() {
        return None;
    }
    let out = match op {
        BinaryRealOp::Add => x + y,
        BinaryRealOp::Sub => x - y,
        BinaryRealOp::Mul => x * y,
        BinaryRealOp::Div => {
            if y == 0.0 {
                return None;
            }
            x / y
        }
        BinaryRealOp::Pow => {
            if x < 0.0 && y.fract() != 0.0 {
                return None;
            }
            x.powf(y)
        }
        BinaryRealOp::Min => x.min(y),
        BinaryRealOp::Max => x.max(y),
        BinaryRealOp::Hypot => x.hypot(y),
        BinaryRealOp::Atan2 => {
            if x == 0.0 && y == 0.0 {
                return None;
            }
            x.atan2(y)
        }
        BinaryRealOp::SmoothPos => slopes::positive(x, y).0,
    };
    out.is_finite().then_some(out)
}
