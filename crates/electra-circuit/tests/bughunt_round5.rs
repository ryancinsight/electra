//! Regression tests for Bug Hunt Round 5 findings in `electra-circuit` (#343–#344).

use aequitas::systems::si::quantities::{Power, ThermodynamicTemperature};
use electra_circuit::optimize::{
    DesignVariable, OptimizeError, RatingLimits, SizingOptions, adjoint_dc_sensitivities,
    optimize_sizing,
};
use electra_circuit::{
    BehavioralExpr, CrossingEdge, ElectricCurrent, ElectricPotential, MeasureKind, parse_nonlinear,
};

/// R5-8 (#343): `RatingLimits::check` and `DeratingCheck::max_utilization` must never swallow
/// `NaN` stress inputs or limits.
#[test]
fn r5_8_rating_limits_and_max_utilization_propagate_nan() {
    let limits = RatingLimits {
        v_max: ElectricPotential::from_base(50.0),
        i_max: ElectricCurrent::from_base(2.0),
        p_max: Power::from_base(1.0),
        t_max: ThermodynamicTemperature::from_base(400.0),
        derating: 0.8,
    };

    for (v, i, p, t) in [
        (f64::NAN, 0.1, 0.1, 300.0),
        (5.0, f64::NAN, 0.1, 300.0),
        (5.0, 0.1, f64::NAN, 300.0),
        (5.0, 0.1, 0.1, f64::NAN),
    ] {
        let chk = limits.check(
            ElectricPotential::from_base(v),
            ElectricCurrent::from_base(i),
            Power::from_base(p),
            ThermodynamicTemperature::from_base(t),
        );
        assert!(
            !chk.is_within_limits(),
            "NaN stress ({v}, {i}, {p}, {t}) must NOT report is_within_limits == true"
        );
        assert!(
            chk.max_utilization().is_nan(),
            "max_utilization must propagate NaN for ({v}, {i}, {p}, {t})"
        );
    }

    let bad_limits = RatingLimits {
        derating: f64::NAN,
        ..limits
    };
    let chk_bad = bad_limits.check(
        ElectricPotential::from_base(5.0),
        ElectricCurrent::from_base(0.1),
        Power::from_base(0.1),
        ThermodynamicTemperature::from_base(300.0),
    );
    assert!(!chk_bad.is_within_limits());
    assert!(chk_bad.max_utilization().is_nan());
}

/// R5-16 (#343): `adjoint_dc_sensitivities` must multiply `dmag_dvalue` by the sign of `V_out_dc`
/// when `V_out_dc < 0`.
#[test]
fn r5_16_adjoint_dc_sensitivities_respects_negative_v_out_sign() {
    let deck = "\
* Negative divider for DC adjoint d|V_out|/dR sign test
V1 in 0 -10
R1 in out 1k
R2 out 0 1k
.end
";
    let parsed = parse_nonlinear(deck).unwrap();
    let net = parsed.build().unwrap();
    let ss = net.small_signal(parsed.options()).unwrap();
    let sens = adjoint_dc_sensitivities(&ss, "out", None).unwrap();

    // V_out = -10 * R2 / (R1 + R2) = -5 V < 0, |V_out| = +10 * R2 / (R1 + R2) = +5 V.
    // dV_out/dR2 = -10 * R1 / (R1 + R2)^2 = -2.5e-3 V/Ω.
    // d|V_out|/dR2 = +2.5e-3 V/Ω (increasing R2 INCREASES |V_out|!).
    let r2 = sens
        .iter()
        .find(|s| s.part_name.eq_ignore_ascii_case("r2"))
        .unwrap();
    assert!((r2.dv_dvalue.re - (-2.5e-3)).abs() < 1e-9);
    assert!(
        (r2.dmag_dvalue - 2.5e-3).abs() < 1e-9,
        "d|V_out|/dR2 must be +2.5e-3 when V_out = -5V, got {}",
        r2.dmag_dvalue
    );

    let r1 = sens
        .iter()
        .find(|s| s.part_name.eq_ignore_ascii_case("r1"))
        .unwrap();
    assert!((r1.dv_dvalue.re - 2.5e-3).abs() < 1e-9);
    assert!(
        (r1.dmag_dvalue - (-2.5e-3)).abs() < 1e-9,
        "d|V_out|/dR1 must be -2.5e-3 when V_out = -5V, got {}",
        r1.dmag_dvalue
    );
}

/// R5-17 (#343): `optimize_sizing` must reject non-finite initial parameters/objectives/gradients
/// and return `Err(InvalidSpec)` rather than panicking on a mismatched Armijo gradient length.
#[test]
fn r5_17_optimize_sizing_rejects_nan_and_mismatched_trial_gradient_len() {
    let vars = vec![
        DesignVariable {
            name: "x0".into(),
            lower: 0.0,
            upper: 10.0,
        },
        DesignVariable {
            name: "x1".into(),
            lower: 0.0,
            upper: 10.0,
        },
    ];

    // 1. NaN initial parameter must fail with InvalidSpec.
    let res_nan_init = optimize_sizing(&vars, &[f64::NAN, 1.0], SizingOptions::default(), |_| {
        Ok((0.0, vec![0.0, 0.0]))
    });
    assert!(matches!(res_nan_init, Err(OptimizeError::InvalidSpec(_))));

    // 2. NaN initial objective must fail with InvalidSpec.
    let res_nan_obj = optimize_sizing(&vars, &[1.0, 1.0], SizingOptions::default(), |_| {
        Ok((f64::NAN, vec![0.0, 0.0]))
    });
    assert!(matches!(res_nan_obj, Err(OptimizeError::InvalidSpec(_))));

    // 3. NaN initial gradient must fail with InvalidSpec.
    let res_nan_grad = optimize_sizing(&vars, &[1.0, 1.0], SizingOptions::default(), |_| {
        Ok((1.0, vec![f64::NAN, 0.0]))
    });
    assert!(matches!(res_nan_grad, Err(OptimizeError::InvalidSpec(_))));

    // 4. Mismatched gradient length on an Armijo trial step must return Err(InvalidSpec), not panic!
    let mut call = 0usize;
    let res_bad_trial_grad = optimize_sizing(&vars, &[5.0, 5.0], SizingOptions::default(), |x| {
        call += 1;
        let f = (x[0] - 1.0).powi(2) + (x[1] - 1.0).powi(2);
        if call == 1 {
            Ok((f, vec![2.0 * (x[0] - 1.0), 2.0 * (x[1] - 1.0)]))
        } else {
            // Return 3 elements instead of 2 on Armijo trial evaluation.
            Ok((f, vec![0.0, 0.0, 0.0]))
        }
    });
    assert!(
        matches!(res_bad_trial_grad, Err(OptimizeError::InvalidSpec(_))),
        "mismatched trial gradient length must return Err(InvalidSpec)"
    );
}

/// R5-9 (#344): `.meas tran ... rise={n}` / `fall={n}` / `cross={n}` must work on nonlinear decks.
#[test]
fn r5_9_meas_tran_parameterized_rise_fall_cross_on_nonlinear_deck() {
    let deck = "\
* Parameterized .meas tran crossing occurrence counts
.param n_rise = 2
.param n_fall = 1
.param n_cross = {n_rise + 1}
V1 in 0 PULSE(0 5 0 1u 1u 4u 10u)
R1 in out 1k
D1 out 0 DMOD
.model DMOD D(IS=1e-14)
.tran 0.5u 25u
.meas tran t_r when V(out)=0.3 rise={n_rise}
.meas tran t_f when V(out)=0.3 fall={n_fall}
.meas tran t_c when V(out)=0.3 cross={n_cross}
.end
";
    let parsed = parse_nonlinear(deck).expect("parameterized rise/fall/cross must parse");
    let measures = parsed.tran_measures();
    assert_eq!(measures.len(), 3);
    match &measures[0].kind {
        MeasureKind::When(c) => assert_eq!(c.edge, CrossingEdge::Rise(2)),
        other => panic!("unexpected measure kind: {other:?}"),
    }
    match &measures[1].kind {
        MeasureKind::When(c) => assert_eq!(c.edge, CrossingEdge::Fall(1)),
        other => panic!("unexpected measure kind: {other:?}"),
    }
    match &measures[2].kind {
        MeasureKind::When(c) => assert_eq!(c.edge, CrossingEdge::Cross(3)),
        other => panic!("unexpected measure kind: {other:?}"),
    }

    // Fractional or zero parameterized count must still be rejected.
    let bad_zero = "\
* Zero crossing count
.param n = 0
V1 in 0 1
R1 in 0 1k
.meas tran t_r when V(in)=0.5 rise={n}
.end
";
    assert!(parse_nonlinear(bad_zero).is_err());

    let bad_frac = "\
* Fractional crossing count
.param n = 1.5
V1 in 0 1
R1 in 0 1k
.meas tran t_r when V(in)=0.5 rise={n}
.end
";
    assert!(parse_nonlinear(bad_frac).is_err());
}

/// R5-18 (#344): `0 ** 0.5`, `pwr(0, 0.5)`, `abs(V) ** 0.5 @ 0`, and `0 * pwr(V, 0.5) @ 0`
/// must evaluate cleanly instead of returning `None`.
#[test]
fn r5_18_behavioral_zero_base_fractional_powers() {
    let e_const_pow = BehavioralExpr::parse("0 ** 0.5").unwrap();
    assert_eq!(e_const_pow.eval(&[]), Some(0.0));
    assert_eq!(e_const_pow.eval_with_grad(&[]), Some((0.0, vec![])));

    let e_const_pwr = BehavioralExpr::parse("pwr(0, 0.5)").unwrap();
    assert_eq!(e_const_pwr.eval(&[]), Some(0.0));
    assert_eq!(e_const_pwr.eval_with_grad(&[]), Some((0.0, vec![])));

    let e_abs_pow = BehavioralExpr::parse("abs(V(a)) ** 0.5").unwrap();
    assert_eq!(e_abs_pow.eval(&[0.0]), Some(0.0));
    assert_eq!(e_abs_pow.eval(&[4.0]), Some(2.0));
    // Derivative at 0 is +inf so eval_with_grad rejects at 0 while succeeding away from 0.
    assert_eq!(e_abs_pow.eval_with_grad(&[0.0]), None);
    let (v, g) = e_abs_pow.eval_with_grad(&[4.0]).unwrap();
    assert!((v - 2.0).abs() < 1e-12 && (g[0] - 0.25).abs() < 1e-12);

    let e_zero_mul = BehavioralExpr::parse("0 * pwr(V(a), 0.5)").unwrap();
    assert_eq!(e_zero_mul.eval(&[0.0]), Some(0.0));
    assert_eq!(e_zero_mul.eval_with_grad(&[0.0]), Some((0.0, vec![0.0])));

    // Negative exponent at 0 (0^-0.5 = +inf) must still return None.
    let e_neg = BehavioralExpr::parse("0 ** -0.5").unwrap();
    assert_eq!(e_neg.eval(&[]), None);
    let e_neg_pwr = BehavioralExpr::parse("pwr(0, -0.5)").unwrap();
    assert_eq!(e_neg_pwr.eval(&[]), None);
}
