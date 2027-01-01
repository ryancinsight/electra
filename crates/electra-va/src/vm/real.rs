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

pub(super) fn unary_real(op: UnaryRealOp, x: f64) -> Option<f64> {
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

pub(super) fn binary_real(op: BinaryRealOp, x: f64, y: f64) -> Option<f64> {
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
