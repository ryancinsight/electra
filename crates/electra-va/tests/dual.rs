//! Central finite-difference verification of all 30+ IEEE 1364-2005 Verilog-A math ops and
//! finite-domain guards in [`electra_va::Dual`].

use electra_va::{DEFAULT_LIMEXP_THRESHOLD, Dual};

type Dual2 = Dual<2>;

fn assert_fd_parity<F>(name: &str, f: F, points: &[(f64, f64)])
where
    F: Fn(Dual2, Dual2) -> Dual2,
{
    let h = 1e-6;
    for &(x, y) in points {
        let res = f(Dual2::var(x, 0), Dual2::var(y, 1));
        assert!(res.is_finite(), "{name} non-finite at ({x}, {y}): {res:?}");
        let df_dx = (f(Dual2::constant(x + h), Dual2::constant(y)).v
            - f(Dual2::constant(x - h), Dual2::constant(y)).v)
            / (2.0 * h);
        let df_dy = (f(Dual2::constant(x), Dual2::constant(y + h)).v
            - f(Dual2::constant(x), Dual2::constant(y - h)).v)
            / (2.0 * h);
        let tol_x = 1e-6 * (1.0 + df_dx.abs());
        let tol_y = 1e-6 * (1.0 + df_dy.abs());
        assert!(
            (res.d[0] - df_dx).abs() <= tol_x,
            "{name} d/dx mismatch at ({x}, {y}): dual={:.12e} fd={:.12e}",
            res.d[0],
            df_dx
        );
        assert!(
            (res.d[1] - df_dy).abs() <= tol_y,
            "{name} d/dy mismatch at ({x}, {y}): dual={:.12e} fd={:.12e}",
            res.d[1],
            df_dy
        );
    }
}

#[test]
fn all_30_plus_veriloga_math_ops_match_central_finite_differences() {
    let pos = &[(1.3, 0.7), (2.4, 1.8), (0.6, 2.2)];
    let signed = &[(-1.3, 0.7), (0.8, -1.4), (2.1, 0.9)];
    let unit = &[(0.35, -0.45), (-0.6, 0.55), (0.15, 0.72)];
    let gt1 = &[(1.4, 2.2), (3.1, 1.8)];

    // Arithmetic & order ops
    assert_fd_parity("add", |x, y| x + y, signed);
    assert_fd_parity("sub", |x, y| x - y, signed);
    assert_fd_parity("mul", |x, y| x * y, signed);
    assert_fd_parity("div", |x, y| x / y, signed);
    assert_fd_parity("neg", |x, y| -x + y.scale(2.0), signed);
    assert_fd_parity("recip", |x, y| x.recip() + y.add_const(3.0), signed);
    assert_fd_parity("abs", |x, y| x.abs() + y.abs(), signed);
    assert_fd_parity("min", |x, y| x.min(y), signed);
    assert_fd_parity("max", |x, y| x.max(y), signed);

    // Roots, powers, hypot, smooth_pos
    assert_fd_parity("sqrt", |x, y| x.sqrt() + y.sqrt(), pos);
    assert_fd_parity("pow(Dual, Dual)", |x, y| x.pow(y), pos);
    assert_fd_parity("powf", |x, y| x.powf(2.3) + y.powf(-0.7), pos);
    assert_fd_parity("hypot", |x, y| x.hypot(y), signed);
    assert_fd_parity(
        "smooth_pos",
        |x, y| x.smooth_pos(0.1) + y.smooth_pos(1e-4),
        signed,
    );

    // Exponentials & logarithms
    assert_fd_parity("exp", |x, y| x.exp() + y.exp(), signed);
    assert_fd_parity(
        "expm1",
        |x, y| x.expm1() + y.expm1(),
        &[(-1e-4, 2e-4), (0.7, -0.5)],
    );
    assert_fd_parity(
        "limexp",
        |x, y| x.limexp() + y.exp_clamped(2.0),
        &[(-1.0, 1.2), (0.5, 3.5)],
    );
    assert_fd_parity("ln", |x, y| x.ln() + y.ln(), pos);
    assert_fd_parity(
        "ln1p",
        |x, y| x.ln1p() + y.ln1p(),
        &[(-0.4, 0.8), (1e-4, 2.0)],
    );
    assert_fd_parity("log10", |x, y| x.log10() + y.log10(), pos);

    // Trigonometric & inverse trigonometric
    assert_fd_parity("sin", |x, y| x.sin() + y.sin(), signed);
    assert_fd_parity("cos", |x, y| x.cos() + y.cos(), signed);
    assert_fd_parity("tan", |x, y| x.tan() + y.tan(), &[(-0.7, 0.5), (0.4, -0.9)]);
    assert_fd_parity("asin", |x, y| x.asin() + y.asin(), unit);
    assert_fd_parity("acos", |x, y| x.acos() + y.acos(), unit);
    assert_fd_parity("atan", |x, y| x.atan() + y.atan(), signed);
    assert_fd_parity("atan2", |x, y| x.atan2(y), signed);

    // Hyperbolic & inverse hyperbolic
    assert_fd_parity("sinh", |x, y| x.sinh() + y.sinh(), signed);
    assert_fd_parity("cosh", |x, y| x.cosh() + y.cosh(), signed);
    assert_fd_parity("tanh", |x, y| x.tanh() + y.tanh(), signed);
    assert_fd_parity("asinh", |x, y| x.asinh() + y.asinh(), signed);
    assert_fd_parity("acosh", |x, y| x.acosh() + y.acosh(), gt1);
    assert_fd_parity("atanh", |x, y| x.atanh() + y.atanh(), unit);
}

#[test]
fn limexp_and_smooth_pos_boundary_and_overflow_safety() {
    // limexp is C^1 continuous at DEFAULT_LIMEXP_THRESHOLD = 80.0 and stays finite at x = 1000.
    let lo = Dual::<1>::var(DEFAULT_LIMEXP_THRESHOLD - 1e-9, 0).limexp();
    let hi = Dual::<1>::var(DEFAULT_LIMEXP_THRESHOLD + 1e-9, 0).limexp();
    let rel_v = (hi.v - lo.v).abs() / hi.v;
    let rel_d = (hi.d[0] - lo.d[0]).abs() / hi.d[0];
    assert!(
        rel_v < 1e-8 && rel_d < 1e-8,
        "limexp seam: rel_v={rel_v}, rel_d={rel_d}"
    );

    let huge = Dual::<1>::var(1000.0, 0).limexp();
    assert!(huge.is_finite() && huge.v > 0.0 && huge.d[0] > 0.0);

    // smooth_pos avoids negative cancellation for large negative x and tiny eps.
    let sp = Dual::<1>::var(-1000.0, 0).smooth_pos(1e-6);
    assert!(sp.is_finite() && sp.v > 0.0 && sp.d[0] > 0.0);
    let expected = 0.5 * 1e-12 / 2000.0;
    assert!((sp.v - expected).abs() <= 1e-10 * expected);
}

#[test]
fn domain_guards_return_none_on_nan_inf_or_out_of_domain() {
    let x = Dual::<1>::var(1.0, 0);
    let zero_var = Dual::<1>::var(0.0, 0);
    let zero_const = Dual::<1>::constant(0.0);
    let neg_var = Dual::<1>::var(-0.5, 0);

    assert!(x.checked_div(zero_const).is_none());
    assert!(zero_var.checked_recip().is_none());
    assert!(neg_var.checked_sqrt().is_none());
    assert!(zero_var.checked_sqrt().is_none()); // unbounded derivative at 0
    assert!(zero_const.checked_sqrt().is_some()); // constant 0 has 0 derivative
    assert!(Dual::<1>::var(1000.0, 0).checked_exp().is_none());
    assert!(Dual::<1>::var(1000.0, 0).checked_expm1().is_none());
    assert!(zero_var.checked_ln().is_none());
    assert!(neg_var.checked_ln().is_none());
    assert!(Dual::<1>::var(-1.0, 0).checked_ln1p().is_none());
    assert!(zero_var.checked_log10().is_none());
    assert!(neg_var.checked_pow(Dual::<1>::var(0.5, 0)).is_none());
    assert!(neg_var.checked_powf(0.5).is_none());
    assert!(Dual::<1>::var(1.0, 0).checked_asin().is_none());
    assert!(Dual::<1>::var(-1.5, 0).checked_acos().is_none());
    assert!(zero_const.checked_atan2(zero_const).is_none());
    assert!(Dual::<1>::var(1.0, 0).checked_acosh().is_none());
    assert!(Dual::<1>::var(0.5, 0).checked_acosh().is_none());
    assert!(Dual::<1>::var(1.0, 0).checked_atanh().is_none());
    assert!(Dual::<1>::var(1000.0, 0).checked_sinh().is_none());
    assert!(Dual::<1>::var(1000.0, 0).checked_cosh().is_none());
    assert!(Dual::<1>::constant(f64::NAN).checked().is_none());
    assert!(Dual::<1>::constant(f64::INFINITY).checked().is_none());
    assert!(Dual::<1>::constant(f64::NAN).abs().checked().is_none());
    assert!(
        Dual::<1>::constant(f64::NAN)
            .min(Dual::ONE)
            .checked()
            .is_none()
    );
    assert!(
        Dual::<1>::ONE
            .min(Dual::constant(f64::NAN))
            .checked()
            .is_none()
    );
    assert!(
        Dual::<1>::constant(f64::NAN)
            .max(Dual::ONE)
            .checked()
            .is_none()
    );
    assert!(
        Dual::<1>::ONE
            .max(Dual::constant(f64::NAN))
            .checked()
            .is_none()
    );
    assert!(Dual::<1>::var(f64::NAN, 0).checked_powf(0.0).is_none());
    assert!(
        Dual::<1>::constant(f64::INFINITY)
            .checked_powf(0.0)
            .is_none()
    );
    assert!(
        Dual::<1>::var(f64::NAN, 0)
            .checked_pow(Dual::<1>::ZERO)
            .is_none()
    );
}

#[test]
fn extreme_scale_div_atan2_acosh_and_smooth_pos_stay_finite() {
    let q = Dual::<2>::var(1e-200, 0)
        .checked_div(Dual::<2>::var(1e-200, 1))
        .expect("1e-200 / 1e-200 must avoid inv^2 overflow");
    assert!((q.v - 1.0).abs() < 1e-12);
    assert!((q.d[0] - 1e200).abs() < 1e188);
    assert!((q.d[1] + 1e200).abs() < 1e188);

    let a2_small = Dual::<2>::var(1e-200, 0)
        .checked_atan2(Dual::<2>::var(1e-200, 1))
        .expect("atan2(1e-200, 1e-200) must avoid r^2 underflow");
    assert!((a2_small.d[0] - 0.5e200).abs() < 1e188);
    assert!((a2_small.d[1] + 0.5e200).abs() < 1e188);

    let a2_big = Dual::<2>::var(1e200, 0)
        .checked_atan2(Dual::<2>::var(1e200, 1))
        .expect("atan2(1e200, 1e200) must avoid r^2 overflow");
    assert!((a2_big.d[0] - 0.5e-200).abs() < 1e-212);

    let ac = Dual::<1>::var(1e200, 0)
        .checked_acosh()
        .expect("acosh(1e200) must avoid (v-1)*(v+1) overflow");
    assert!((ac.d[0] - 1e-200).abs() < 1e-212);

    let sp = Dual::<1>::var(-1e200, 0).smooth_pos(1e200);
    assert!(sp.is_finite() && sp.v > 0.0 && sp.d[0] > 0.0);
}

#[test]
fn r20_2_and_r20_3_recip_sub_1e154_and_nonfinite_derivative_propagation() {
    // R20-2: recip avoids inv * inv overflow when |v| < 1e-154.
    let tiny_const = Dual::<1>::constant(1e-200)
        .checked_recip()
        .expect("recip(constant(1e-200)) must remain finite");
    assert!((tiny_const.v - 1e200).abs() < 1e188);
    assert_eq!(tiny_const.d[0], 0.0);

    let tiny_scaled = Dual {
        v: 1e-200,
        d: [1e-200],
    }
    .checked_recip()
    .expect("recip(1e-200, d=1e-200) has finite derivative -1e200");
    assert!((tiny_scaled.v - 1e200).abs() < 1e188);
    assert!((tiny_scaled.d[0] + 1e200).abs() < 1e188);

    // R20-3: abs propagates NaN/Inf derivatives at 0.
    let abs_nan = Dual {
        v: 0.0,
        d: [f64::NAN],
    }
    .abs();
    assert!(abs_nan.d[0].is_nan());
    let abs_inf = Dual {
        v: 0.0,
        d: [f64::INFINITY],
    }
    .abs();
    assert!(abs_inf.d[0].is_nan());

    // R20-3: hypot propagates NaN/Inf derivatives at (0, 0), and checked_hypot checks is_finite.
    let h_nan = Dual {
        v: 0.0,
        d: [f64::NAN],
    }
    .hypot(Dual::<1>::ZERO);
    assert!(h_nan.d[0].is_nan());
    let h_inf = Dual::<1>::ZERO.hypot(Dual {
        v: 0.0,
        d: [f64::INFINITY],
    });
    assert!(h_inf.d[0].is_nan());
    assert!(
        Dual {
            v: 0.0,
            d: [f64::INFINITY]
        }
        .checked_hypot(Dual::<1>::ZERO)
        .is_none()
    );
    assert!(
        Dual {
            v: 1.0,
            d: [f64::NAN]
        }
        .checked_hypot(Dual::<1>::ZERO)
        .is_none()
    );
    assert!(
        Dual { v: 1.0, d: [0.0] }
            .checked_hypot(Dual {
                v: 0.0,
                d: [f64::INFINITY]
            })
            .is_none()
    );

    // R20-3: exp_clamped propagates NaN value/max_arg and non-finite derivatives.
    let ec_nan = Dual {
        v: f64::NAN,
        d: [1.0],
    }
    .exp_clamped(80.0);
    assert!(ec_nan.v.is_nan() && ec_nan.d[0].is_nan());
    let ec_max_nan = Dual::<1>::var(1.0, 0).exp_clamped(f64::NAN);
    assert!(ec_max_nan.v.is_nan() && ec_max_nan.d[0].is_nan());
    let ec_inf_d = Dual {
        v: 100.0,
        d: [f64::NAN],
    }
    .exp_clamped(80.0);
    assert!(ec_inf_d.d[0].is_nan());
    let ec_neg_inf_max = Dual::<1>::var(0.0, 0).exp_clamped(f64::NEG_INFINITY);
    assert!(ec_neg_inf_max.v.is_nan() && ec_neg_inf_max.d[0].is_nan());
}
#[test]
fn clamped_overflow_reconciliation() {
    let t = 2_f64.powi(1023);
    let got = Dual { v: t, d: [t] }.exp_clamped(-800.);
    // 95-digit reference for 2^1023 exp(-800), rounded to nearest.
    // At this scale 1+800 cannot change that rounded product. Allow
    // two exp half-factor errors and the final product rounding.
    let expected = 3.2968564797561e-40_f64;
    assert!(expected.is_normal());
    assert!(
        (got.v - expected).abs() < 8. * f64::EPSILON * expected
            && (got.d[0] - expected).abs() < 8. * f64::EPSILON * expected,
        "got={got:?}, want={expected:e}"
    );
}
#[test]
fn shifted_power() {
    let x = -800_f64;
    let t = 2_f64.powi(1023);
    let lower = Dual { v: x, d: [t] }.exp_clamped(x);
    let upper = Dual {
        v: x.next_up(),
        d: [t],
    }
    .exp_clamped(x);
    assert_eq!(
        lower.d[0], upper.d[0],
        "clamped extension derivative discontinuity"
    );
}
#[test]
fn finite_clamp_distance_overflow() {
    // For x = MAX the factors are bounded by 3x. Since exp(x)>x^3/6,
    // 3x/exp(x)<18/x², well below half the smallest subnormal.
    let x = f64::MAX;
    let r = Dual { v: x, d: [x, -x] }.exp_clamped(-x);
    assert_eq!(r.v, 0.);
    assert_eq!(r.d, [0., -0.]);
    assert!(r.d[1].is_sign_negative());
}
