use super::*;

pub(super) fn eval_unary_dual<const K: usize>(op: UnaryRealOp, x: Dual<K>) -> Option<Dual<K>> {
    match op {
        UnaryRealOp::Neg => x.neg().checked(),
        UnaryRealOp::Abs => x.abs().checked(),
        UnaryRealOp::Sqrt => x.checked_sqrt(),
        UnaryRealOp::Exp => x.checked_exp(),
        UnaryRealOp::Expm1 => x.checked_expm1(),
        UnaryRealOp::Limexp => x.limexp().checked(),
        UnaryRealOp::Ln => x.checked_ln(),
        UnaryRealOp::Ln1p => x.checked_ln1p(),
        UnaryRealOp::Log10 => x.checked_log10(),
        UnaryRealOp::Sin => x.sin().checked(),
        UnaryRealOp::Cos => x.cos().checked(),
        UnaryRealOp::Tan => x.checked_tan(),
        UnaryRealOp::Asin => x.checked_asin(),
        UnaryRealOp::Acos => x.checked_acos(),
        UnaryRealOp::Atan => x.atan().checked(),
        UnaryRealOp::Sinh => x.checked_sinh(),
        UnaryRealOp::Cosh => x.checked_cosh(),
        UnaryRealOp::Tanh => x.tanh().checked(),
        UnaryRealOp::Asinh => x.asinh().checked(),
        UnaryRealOp::Acosh => x.checked_acosh(),
        UnaryRealOp::Atanh => x.checked_atanh(),
        UnaryRealOp::Floor => Dual::<K>::constant(x.v.floor()).checked(),
        UnaryRealOp::Ceil => Dual::<K>::constant(x.v.ceil()).checked(),
    }
}

pub(super) fn eval_binary_dual<const K: usize>(
    op: BinaryRealOp,
    x: Dual<K>,
    y: Dual<K>,
) -> Option<Dual<K>> {
    match op {
        BinaryRealOp::Add => (x + y).checked(),
        BinaryRealOp::Sub => (x - y).checked(),
        BinaryRealOp::Mul => (x * y).checked(),
        BinaryRealOp::Div => x.checked_div(y),
        BinaryRealOp::Pow => x.checked_pow(y),
        BinaryRealOp::Min => x.min(y).checked(),
        BinaryRealOp::Max => x.max(y).checked(),
        BinaryRealOp::Hypot => x.checked_hypot(y),
        BinaryRealOp::Atan2 => x.checked_atan2(y),
        BinaryRealOp::SmoothPos => {
            let (v, sx, sy) = slopes::positive(x.v, y.v);
            Dual {
                v,
                d: std::array::from_fn(|i| {
                    slopes::smooth_direction(x.v, y.v, sx, sy, x.d[i], y.d[i])
                }),
            }
            .checked()
        }
    }
}
