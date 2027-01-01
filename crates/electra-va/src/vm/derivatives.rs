use super::*;

pub(super) fn eval_unary_slab(
    op: UnaryRealOp,
    x: f64,
    dx: &[f64],
    out_d: &mut [f64],
) -> Option<f64> {
    let v = unary_real(op, x)?;
    let has_nz = || dx.iter().any(|&d| d != 0.0);
    let factor = match op {
        UnaryRealOp::Neg => -1.0,
        UnaryRealOp::Abs => {
            if x > 0.0 {
                1.0
            } else if x < 0.0 {
                -1.0
            } else {
                0.0
            }
        }
        UnaryRealOp::Sqrt => {
            if x == 0.0 {
                if has_nz() {
                    return None;
                }
                0.0
            } else {
                0.5 / v
            }
        }
        UnaryRealOp::Exp => return map_direction(v, dx, out_d, slopes::exp(x, v)),
        UnaryRealOp::Expm1 => return map_direction(v, dx, out_d, slopes::exp(x, x.exp())),
        UnaryRealOp::Limexp => {
            if x <= DEFAULT_LIMEXP_THRESHOLD {
                return map_direction(v, dx, out_d, slopes::exp(x, v));
            } else {
                DEFAULT_LIMEXP_THRESHOLD.exp()
            }
        }
        UnaryRealOp::Ln => {
            return map_direction(v, dx, out_d, |a| a / x);
        }
        UnaryRealOp::Ln1p => (1.0 + x).recip(),
        UnaryRealOp::Log10 => return map_direction(v, dx, out_d, |a| slopes::log10(x, a)),
        UnaryRealOp::Sin => x.cos(),
        UnaryRealOp::Cos => -x.sin(),
        UnaryRealOp::Tan => 1.0 + v * v,
        UnaryRealOp::Asin => {
            if x.abs() == 1.0 {
                if has_nz() {
                    return None;
                }
                0.0
            } else {
                (1.0 - x * x).sqrt().recip()
            }
        }
        UnaryRealOp::Acos => {
            if x.abs() == 1.0 {
                if has_nz() {
                    return None;
                }
                0.0
            } else {
                -(1.0 - x * x).sqrt().recip()
            }
        }
        UnaryRealOp::Atan => {
            let r = x.hypot(1.);
            return map_direction(v, dx, out_d, |a| (a / r) / r);
        }
        UnaryRealOp::Sinh => x.cosh(),
        UnaryRealOp::Cosh => x.sinh(),
        UnaryRealOp::Tanh => {
            let h = slopes::sech(x);
            return map_direction(v, dx, out_d, |a| (a * h) * h);
        }
        UnaryRealOp::Asinh => x.hypot(1.0).recip(),
        UnaryRealOp::Acosh => {
            if x == 1.0 {
                if has_nz() {
                    return None;
                }
                0.0
            } else {
                ((x - 1.0).sqrt() * (x + 1.0).sqrt()).recip()
            }
        }
        UnaryRealOp::Atanh => (1.0 - x * x).recip(),
        UnaryRealOp::Floor | UnaryRealOp::Ceil => 0.0,
    };
    if !factor.is_finite() {
        return None;
    }
    map_direction(v, dx, out_d, |d| d * factor)
}

fn map_direction(v: f64, dx: &[f64], out_d: &mut [f64], slope: impl Fn(f64) -> f64) -> Option<f64> {
    for (o, &d) in out_d.iter_mut().zip(dx) {
        let val = slope(d);
        if !val.is_finite() {
            return None;
        }
        *o = val;
    }
    Some(v)
}

pub(super) fn eval_binary_slab(
    op: BinaryRealOp,
    x: f64,
    dx: &[f64],
    y: f64,
    dy: &[f64],
    out_d: &mut [f64],
) -> Option<f64> {
    let v = binary_real(op, x, y)?;
    match op {
        BinaryRealOp::Add => {
            for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                let d = a + b;
                if !d.is_finite() {
                    return None;
                }
                *o = d;
            }
        }
        BinaryRealOp::Sub => {
            for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                let d = a - b;
                if !d.is_finite() {
                    return None;
                }
                *o = d;
            }
        }
        BinaryRealOp::Mul => {
            for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                let d = a * y + x * b;
                if !d.is_finite() {
                    return None;
                }
                *o = d;
            }
        }
        BinaryRealOp::Div => {
            for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                let d = slopes::quotient(x, y, a, b);
                if !d.is_finite() {
                    return None;
                }
                *o = d;
            }
        }
        BinaryRealOp::Pow => {
            let y_is_const = dy.iter().all(|&d| d == 0.0);
            if y_is_const {
                if y == 0.0 {
                    out_d.fill(0.0);
                } else if y == 1.0 {
                    out_d.copy_from_slice(dx);
                } else {
                    if x == 0.0 && y < 1.0 && dx.iter().any(|&d| d != 0.0) {
                        return None;
                    }
                    let factor = slopes::power(x, y, v);
                    for (o, &a) in out_d.iter_mut().zip(dx) {
                        let d = factor(a);
                        if !d.is_finite() {
                            return None;
                        }
                        *o = d;
                    }
                }
            } else {
                if x <= 0.0 {
                    return None;
                }
                let da = slopes::power(x, y, v);
                let db = v * x.ln();
                if !db.is_finite() {
                    return None;
                }
                for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                    let d = da(a) + db * b;
                    if !d.is_finite() {
                        return None;
                    }
                    *o = d;
                }
            }
        }
        BinaryRealOp::Min => {
            if x <= y {
                out_d.copy_from_slice(dx);
            } else {
                out_d.copy_from_slice(dy);
            }
        }
        BinaryRealOp::Max => {
            if x >= y {
                out_d.copy_from_slice(dx);
            } else {
                out_d.copy_from_slice(dy);
            }
        }
        BinaryRealOp::Hypot => {
            if v == 0.0 {
                if dx.iter().chain(dy).any(|d| *d != 0.) {
                    return None;
                }
                out_d.fill(0.0);
            } else {
                let sx = x / v;
                let sy = y / v;
                for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                    let d = sx * a + sy * b;
                    if !d.is_finite() {
                        return None;
                    }
                    *o = d;
                }
            }
        }
        BinaryRealOp::Atan2 => {
            let slope = slopes::angle(x, y);
            for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                let d = slope(a, b);
                if !d.is_finite() {
                    return None;
                }
                *o = d;
            }
        }
        BinaryRealOp::SmoothPos => {
            let (_, sx, sy) = slopes::positive(x, y);
            for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                *o = slopes::smooth_direction(x, y, sx, sy, a, b);
                if !o.is_finite() {
                    return None;
                }
            }
        }
    }
    Some(v)
}
