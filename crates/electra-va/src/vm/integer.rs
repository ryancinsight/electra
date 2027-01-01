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
