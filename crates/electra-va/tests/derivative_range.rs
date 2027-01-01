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
