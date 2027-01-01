//! Range, invalid inputs and equal physical stamps across the dispatch boundary (#526).
use electra_va::{Dual, VaCompiledModule};
type D = Dual<1>;
#[test]
fn invalid_inputs() {
    assert_eq!(D::var(f64::INFINITY, 0).checked_recip(), None);
    assert_eq!(
        Dual::<0>::ONE.checked_div(Dual::constant(f64::INFINITY)),
        None
    );
}
#[test]
fn quotient() {
    for a in [2f64.powi(-600), 2f64.powi(600)] {
        let x = D::var(1., 0) * a;
        assert_eq!(
            x.checked_recip(),
            Some(D {
                v: a.recip(),
                d: [-a.recip()]
            })
        );
        assert_eq!(x.checked_div(D::constant(a)), Some(D::var(1., 0)));
        assert_eq!(
            (D::var(0., 0) * a).checked_atan2(D::constant(a)),
            Some(D::var(0., 0))
        );
    }
}
#[test]
fn scalar_quotient() {
    let a = f64::from_bits(1);
    assert_eq!((D::var(1., 0) * a) / a, D::var(1., 0));
}
#[test]
fn powered() {
    let x = 2f64.powi(-600);
    assert_eq!(
        D::var(x, 0).checked_powf(2.),
        Some(D { v: 0., d: [2. * x] })
    );
}
#[test]
fn smooth() {
    let x = 1e308;
    assert_eq!(D::var(x, 0).smooth_pos(1.), D::var(x, 0));
}
#[test]
fn tanh() {
    let d = (D::var(0., 0) * 1e17 + 20.).tanh().d[0];
    // 1e17 / cosh(20)^2. Allow two roundings in the exponential,
    // doubled when squared, plus the final two products.
    let expected = 1.6993417021166355;
    assert!((d - expected).abs() <= 6. * f64::EPSILON * expected, "{d}");
}
fn check(expr: &str, bias: f64, expected: (f64, f64)) {
    for n in [2, 16, 17] {
        let mut ports = String::from("a,b");
        for j in 2..n {
            ports.push_str(&format!(",p{j}"));
        }
        let src = format!(
            "module demo({ports}); inout {ports}; electrical {ports}; analog begin I(a,b)<+{expr}; I(a,b)<+ddt({expr}); I(a,b)<+white_noise({expr},\"sample\"); end endmodule"
        );
        let inst = VaCompiledModule::compile_str(&src)
            .unwrap()
            .instantiate_default(300.15)
            .unwrap();
        let mut volts = vec![0.; n];
        volts[0] = bias;
        let r = inst.eval(&volts).expect(expr);
        let noise = inst.eval_noise(&volts).unwrap()[0].white_psd;
        assert_eq!(noise, expected.0, "noise, {expr}, M{n}");
        for row in 0..n {
            let sign = match row {
                0 => 1.,
                1 => -1.,
                _ => 0.,
            };
            assert_eq!(r.currents[row], sign * expected.0, "I {expr}, M{n}");
            assert_eq!(r.charges[row], sign * expected.0, "Q {expr}, M{n}");
            for col in 0..n {
                let slope = sign
                    * expected.1
                    * match col {
                        0 => 1.,
                        1 => -1.,
                        _ => 0.,
                    };
                assert_eq!(r.conductance[row * n + col], slope, "G {expr}, M{n}");
                assert_eq!(r.capacitance[row * n + col], slope, "C {expr}, M{n}");
            }
        }
    }
}
#[test]
fn identity_vm() {
    check("pow(V(a,b),1.0)", 0., (0., 1.));
}
#[test]
fn smooth_vm() {
    check(
        "1152921504606846976.0*smooth_pos(V(a,b),-9.31322574615478515625e-10*V(a,b))",
        -1.,
        (0.25, -0.25),
    );
}
#[test]
fn quotient_vm() {
    check("1e308/(1e308*V(a,b))", 0.5, (2., -4.));
}
#[test]
fn atan2_vm() {
    check(
        "atan2(1.5e308*V(a,b),1.5e308)",
        1.,
        (std::f64::consts::FRAC_PI_4, 0.5),
    );
}

#[test]
fn small_signals_survive_scaling() {
    let large = 2_f64.powi(600);
    let small = large.recip();
    assert_eq!((D::var(1., 0) * large).atan().d, [small]);
    let sub = f64::from_bits(1);
    assert_eq!((D::var(1., 0) * sub).checked_ln().unwrap().d, [1.]);
    assert!(D::var(0., 0).checked_hypot(D::ZERO).is_none());
    assert_eq!(D::ZERO.checked_hypot(D::ZERO), Some(D::ZERO));
    assert!(D::var(-1., 0).sqrt().abs().checked().is_none());
    for a in [small, large] {
        let s = D::var(-a, 0).smooth_pos(a);
        let expected = 0.5 * (1. - std::f64::consts::FRAC_1_SQRT_2);
        assert!((s.d[0] - expected).abs() <= f64::EPSILON);
    }
}

#[test]
fn dimensionless_ratio() {
    for a in [2f64.powi(-600), 2f64.powi(-60), 2f64.powi(600)] {
        check("V(a,b)/(3.0*V(a,b))", a, (1. / 3., 0.));
    }
}
#[test]
fn angle_tangent() {
    check(
        "atan2(V(a,b),2e-308-V(a,b))",
        1e-308,
        (std::f64::consts::FRAC_PI_4, 1e308),
    );
    assert_eq!(
        D { v: 1., d: [1e308] }
            .checked_atan2(D { v: 1., d: [-1e308] })
            .unwrap()
            .d,
        [1e308]
    );
}
#[test]
fn invalid_reductions() {
    assert!(D::var(f64::NAN, 0).smooth_pos(0.).checked().is_none());
    assert!(D::var(f64::NEG_INFINITY, 0).checked_exp().is_none());
    assert!(
        Dual::<0>::constant(f64::INFINITY)
            .checked_atan2(Dual::ONE)
            .is_none()
    );
}
#[test]
fn scaled_derivatives() {
    let x = D {
        v: 1e-310,
        d: [1e-310],
    };
    assert_eq!(x.checked_log10().unwrap().d, [std::f64::consts::LOG10_E]);
    check("pow(1e-200*V(a,b),-1.0)", 1., (1e200, -1e200));
    check(
        "1e200*smooth_pos(-1e200+1e200*V(a,b),1.0)",
        0.,
        (0.25, 0.25),
    );
    let x = D {
        v: 1e-200,
        d: [1e200],
    };
    // Two products from three inputs, then scaling by the exponent.
    assert!((x.powf(3.).d[0] * 1e200 - 3.).abs() <= 3. * 3. * f64::EPSILON);
    let tail = D {
        v: -750.,
        d: [1e300],
    }
    .exp()
    .d[0];
    // Reference exp(-750) * 10^300 rounded once. Two products, twice the exp error.
    assert!((tail / 1.9016849634750065e-26 - 1.).abs() <= 5. * f64::EPSILON);
}

#[test]
fn exponent_seed_rescues_small_power() {
    let x = 1e-200_f64;
    let actual = D::constant(x)
        .checked_pow(D { v: 2., d: [1e200] })
        .unwrap()
        .d[0];
    // d(x^p)/dp = ln(x)*x^p. Cancel one power against the seed.
    let expected = x.ln() * x;
    assert!((actual / expected - 1.).abs() <= 4. * f64::EPSILON);
}
#[test]
fn subnormal_normalization() {
    let x = f64::from_bits(1);
    let d = D::var(x, 0).checked_hypot(D::constant(x)).unwrap().d[0];
    assert!((d - std::f64::consts::FRAC_1_SQRT_2).abs() <= f64::EPSILON);
}
#[test]
fn invalid_seed_is_not_a_constant() {
    for seed in [f64::NAN, f64::INFINITY] {
        let x = D { v: 0., d: [seed] };
        assert!(x.abs().checked().is_none());
        assert!(x.hypot(D::ZERO).checked().is_none());
        assert!(x.checked_hypot(D::ZERO).is_none());
    }
}

#[test]
fn angle_of_proportional_signals_is_constant() {
    let x = 2f64.powi(-60);
    check("atan2(V(a,b),49.0*V(a,b))", x, (1f64.atan2(49.), 0.));
    for k in 2..=512 {
        let u = D::var(x, 0);
        assert_eq!(u.checked_atan2(u * f64::from(k)).unwrap().d, [0.]);
        assert_eq!((u * f64::from(k)).checked_atan2(u).unwrap().d, [0.]);
    }
}
#[test]
fn smallest_angular_seed() {
    let x = 2f64.powi(-1019);
    let seed = f64::from_bits(1);
    let a = D::constant(x)
        .checked_atan2(D {
            v: 2. * x,
            d: [seed],
        })
        .unwrap();
    assert_eq!(a.d, [-(seed / x) / 5.]);
}
#[test]
fn invalid_ratio() {
    for seed in [f64::NAN, f64::INFINITY] {
        let x = D { v: 1., d: [seed] };
        assert!((x / x).checked().is_none());
    }
}
