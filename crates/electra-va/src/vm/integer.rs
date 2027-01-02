use super::*;

pub(super) fn unary_integer(op: UnaryIntOp, x: i64) -> i64 {
    match op {
        UnaryIntOp::Neg => x.wrapping_neg(),
        UnaryIntOp::BitNot => !x,
        UnaryIntOp::Abs => x.wrapping_abs(),
    }
}

pub(super) fn binary_integer(op: BinaryIntOp, x: i64, y: i64) -> Option<i64> {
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

pub(super) fn compare_real(op: CmpOp, x: f64, y: f64) -> bool {
    match op {
        CmpOp::Eq => x == y,
        CmpOp::Ne => x != y,
        CmpOp::Lt => x < y,
        CmpOp::Le => x <= y,
        CmpOp::Gt => x > y,
        CmpOp::Ge => x >= y,
    }
}

pub(super) fn compare_integer(op: CmpOp, x: i64, y: i64) -> bool {
    match op {
        CmpOp::Eq => x == y,
        CmpOp::Ne => x != y,
        CmpOp::Lt => x < y,
        CmpOp::Le => x <= y,
        CmpOp::Gt => x > y,
        CmpOp::Ge => x >= y,
    }
}

/// Convert a real to an integer as the Verilog/Verilog-AMS rules require: round to the
/// nearest integer, with ties away from zero (`f64::round`). Returns `None` for a
/// non-finite value or a rounded value outside the range of `i64`.
pub(super) fn real_to_int(x: f64) -> Option<i64> {
    // `i64::MIN as f64` is exact; `i64::MAX as f64` rounds up to 2^63.
    const LOW: f64 = i64::MIN as f64;
    let rounded = x.round();
    (rounded.is_finite() && (LOW..-LOW).contains(&rounded)).then_some(rounded as i64)
}
