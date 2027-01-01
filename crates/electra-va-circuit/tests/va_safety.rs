//! Device-domain failures must reach every solver route.
use electra_circuit::semiconductor::CompactModelPlugin;
use electra_va::{VaCompiledModule as Module, VaInstance as Ins};
use electra_va_circuit::VaCompactPlugin as Plugin;
fn compile(n: usize, decl: &str, body: &str) -> Ins {
    let args = (0..n)
        .map(|i| format!("n{i}"))
        .collect::<Vec<_>>()
        .join(",");
    let source = format!(
        "module m({args}); inout {args}; electrical {args}; {decl} analog begin {body} end endmodule"
    );
    Module::compile_str(&source)
        .unwrap()
        .instantiate_default(300.)
        .unwrap()
}
fn standard(n: usize, expr: &str) -> Ins {
    compile(n, "", &format!("I(n0,n1) <+ {expr};"))
}
#[test]
fn unneeded_stores_invalid() {
    let plugin = Plugin::new(standard(2, "V(n0,n1)"));
    for v in [&[1.][..], &[1., f64::NAN], &[1., 0., 1.]] {
        assert!(plugin.load(v).is_none());
        assert!(
            plugin.stored(v).is_none(),
            "input={v:?} result {:?}",
            plugin.stored(v)
        );
    }
}
#[test]
fn noise_temperature() {
    let instance = standard(2, "white_noise($temperature, \"therm\")");
    let t = 300_f64.next_up();
    assert_eq!(
        instance.eval_noise_at_temp(&[0., 0.], t).unwrap()[0].white_psd,
        t
    );
}
#[test]
fn noise_negative() {
    let instance = standard(2, "white_noise(V(n0,n1), \"therm\")");
    let seen = instance.eval_noise(&[-1., 0.]);
    assert!(seen.is_none(), "{seen:?}");
}
#[test]
fn noise_overflow() {
    let ins = compile(
        2,
        "integer k;",
        "for (k=0; k<2; k=k+1) begin I(n0,n1) <+ white_noise(1.0e308, \"therm\"); end",
    );
    let seen = ins.eval_noise(&[1., 0.]);
    assert!(seen.is_none(), "{seen:?}");
}
use electra_circuit::nonlinear::{NewtonOptions, NoiseSpec, NonlinearCircuit as Circuit};
use electra_circuit::{ElectricConductance, parse};
use std::sync::Arc;
fn make_circuit(expr: &str) -> Circuit<'_> {
    let mut c = Circuit::new(parse("VIN in 0 DC 1\nR1 in a 1\n.tran 0.25 1\n").unwrap());
    c.compact_model("M1", &["a", "0"], Arc::new(Plugin::new(standard(2, expr))))
        .unwrap();
    c
}
fn opts() -> NewtonOptions {
    NewtonOptions {
        leakage: ElectricConductance::from_base(0.),
        ..Default::default()
    }
}
#[test]
fn noise_circuit_failure() {
    let c = make_circuit("V(n0,n1)+white_noise(1.0/(301.0-$temperature),\"shot\")");
    let spec = NoiseSpec {
        output_positive: "a".into(),
        output_negative: None,
        input_source: None,
        temperature: T::from_base(301.),
    };
    let ac = c.small_signal(opts()).unwrap();
    let sweep = ac.noise_sweep(&spec, &[electra_ac::Frequency::from_base(1e3)]);
    assert!(sweep.is_err(), "noise accepted: {sweep:?}");
}
use electra_circuit::semiconductor::ThermodynamicTemperature as T;
#[test]
fn time_requires_solver_clock() {
    let m = Module::compile_str(
        "module m(p,n); inout p,n; electrical p,n; analog I(p,n)<+0.5*$abstime; endmodule",
    )
    .unwrap();
    let e = m.instantiate_default(300.).unwrap_err();
    assert!(e.to_string().contains("$abstime"));
}
#[test]
fn output_recovery() {
    for n in [2, 17] {
        let ins = standard(n, "1.0/V(n0,n1)");
        let mut v = vec![0.; n];
        let mut out = electra_va::VaEvalResult::default();
        for x in [2., 0., -4., f64::NAN, 8.] {
            v[0] = x;
            let ok = ins.eval_into(&v, &mut out);
            if x == 0. || !x.is_finite() {
                assert!(ok.is_none());
                assert_eq!(out, Default::default());
            } else {
                ok.unwrap();
                assert_eq!(out.currents[0], 1. / x);
                assert_eq!(out.conductance[0], -1. / (x * x));
            }
        }
    }
}
#[test]
fn malformed_limiter_output_is_untouched() {
    let mut out = [9.];
    standard(2, "V(n0,n1)").limit(&[0., 1.], &[1., 2.], &mut out);
    assert_eq!(out, [9.]);
}
#[test]
fn cache_uses_exact_input_and_instance() {
    for n in [2, 3, 4, 5, 6, 7, 8, 9, 12, 13, 16, 17, 32] {
        let a = Plugin::new(standard(n, "V(n0,n1)+ddt(2.0*V(n0,n1))"));
        let b = Plugin::new(standard(n, "-V(n0,n1)+ddt(-2.0*V(n0,n1))"));
        std::thread::scope(|scope| {
            for first in [1., -1.] {
                let (a, b) = (&a, &b);
                scope.spawn(move || {
                    let mut v = vec![0.; n];
                    for x in [first, first, 1_f64.next_up(), -0., 0., f64::NAN, first] {
                        v[0] = x;
                        for (p, k) in [(a, 1.), (b, -1.)] {
                            if !x.is_finite() {
                                assert!(p.load(&v).is_none());
                                assert!(p.stored(&v).is_none());
                                continue;
                            }
                            let i = p.load(&v).unwrap();
                            let q = p.stored(&v).unwrap();
                            assert_eq!(i.currents[0], k * x);
                            assert_eq!(q.charges[0], k * 2. * x);
                            assert_eq!(i.jacobian[1], -k);
                        }
                    }
                });
            }
        });
    }
}
#[test]
fn sign_bit_changes_quadrant() {
    let p = Plugin::new(standard(2, "atan2(V(n0,n1),-1.0)"));
    for x in [0_f64, -0., 0.] {
        assert_eq!(
            p.load(&[x, 0.]).unwrap().currents[0],
            std::f64::consts::PI.copysign(x)
        );
    }
}
#[test]
fn invalid_noise_before_scaling() {
    for expr in [
        r#"V(n0,n1)*white_noise(-1.0,"w")"#,
        r#"0.0*flicker_noise(-1.0,1.0,"f")"#,
        r#"0.0*flicker_noise(1.0,-1.0,"f")"#,
    ] {
        assert!(standard(2, expr).eval_noise(&[0., 0.]).is_none(), "{expr}");
    }
    let m = standard(2, r#"white_noise((V(n0,n1)>0.0)?1.0:2.0,"thermal")"#);
    assert!(m.eval_noise(&[f64::MAX, -f64::MAX]).is_none());
}
#[test]
fn integrated_noise_range() {
    let spec = NoiseSpec {
        output_positive: "a".into(),
        output_negative: None,
        input_source: None,
        temperature: T::from_base(300.),
    };
    let fs = [1., 2.].map(electra_ac::Frequency::from_base);
    let white = r#"white_noise(1.0e308,"huge")"#;
    let result = make_circuit(white)
        .small_signal(opts())
        .unwrap()
        .noise_sweep(&spec, &fs)
        .unwrap();
    assert_eq!(result.integrated_rms.into_base(), 1e154);
    let overflow = format!(r#"{white}+white_noise(1e308,"huge2")"#);
    assert!(
        make_circuit(&overflow)
            .small_signal(opts())
            .unwrap()
            .noise_sweep(&spec, &fs)
            .is_err()
    );
    for (expr, f, expected) in [
        (r#"flicker_noise(1e-20,2.0,"tiny")"#, 1e-163, 1e306),
        (r#"flicker_noise(1e308,2.0,"big")"#, 1e155, 1e-2),
    ] {
        let result = make_circuit(expr)
            .small_signal(opts())
            .unwrap()
            .noise_sweep(&spec, &[electra_ac::Frequency::from_base(f)])
            .unwrap();
        let out = result.points[0].output.into_base();
        // Two divisions, the input decimal roundings, and the final addition.
        assert!(
            (out / expected - 1.).abs() <= 6. * f64::EPSILON,
            "{expr} {out}"
        );
    }
}
fn build(src: &str) -> Arc<Plugin> {
    Arc::new(Plugin::from_source(src, T::from_base(300.), &[]).unwrap())
}
#[test]
fn one_exposed_terminal() {
    let m = build("module m(a); inout a; electrical a; analog I(a) <+ 0.001*V(a); endmodule");
    let mut c = Circuit::new(parse("V1 in 0 1.0\nR1 in out 1k\n").unwrap());
    c.compact_model("U1", &["out"], m).unwrap();
    assert!(c.ideals().is_empty());
    let got = c
        .operating_point(NewtonOptions::default())
        .unwrap()
        .voltage("out")
        .unwrap()
        .into_base();
    assert!((got - 0.5).abs() < 1e-12);
}
#[test]
fn derived_flicker_name_does_not_hide_explicit_white_noise() {
    let m = build(
        r#"module m(a,b); inout a,b; electrical a,b; analog begin
  I(a,b)<+0.001*V(a,b);
  I(a,b)<+flicker_noise(2e-18,1.0,"ch_th");
  I(a,b)<+flicker_noise(1e-18,1.0,"other");
  I(a,b)<+white_noise(1e-22,"ch_th:flicker");
  I(a,b)<+white_noise(2e-22,"ch_th:flicker:1");
 end endmodule"#,
    );
    let mut c = Circuit::new(parse("V1 in 0 1.0\nR1 in out 1k\n").unwrap());
    c.compact_model("U1", &["out", "0"], m).unwrap();
    let ac = c.small_signal(NewtonOptions::default()).unwrap();
    let s = NoiseSpec {
        output_positive: "out".into(),
        output_negative: None,
        input_source: None,
        temperature: T::from_base(300.),
    };
    let summary = ac
        .noise_sweep(&s, &[electra_ac::Frequency::from_base(10.)])
        .unwrap();
    let parts = &summary.points[0].contributions;
    let mut named = parts
        .iter()
        .filter(|(name, _)| name.starts_with("U1:"))
        .collect::<Vec<_>>();
    assert_eq!(named.len(), 4);
    // A 1 mS shunt in parallel with 1 kohm gives 500 ohms. Allow
    // rounding in the gain, square, density conversion and summation.
    for (label, psd) in [
        ("U1:ch_th:flicker", 1e-22),
        ("U1:ch_th:flicker:1", 2e-22),
        ("U1:ch_th:flicker:2", 2e-19),
        ("U1:other", 1e-19),
    ] {
        let got = named.iter().find(|x| x.0 == label).unwrap().1.into_base();
        let expected = psd * 500. * 500.;
        assert!((got - expected).abs() < 8. * f64::EPSILON * expected);
    }
    let total = named.iter().map(|x| x.1.into_base()).sum::<f64>();
    let want = (3e-22 + 3e-19) * 500. * 500.;
    assert!(
        (total - want).abs() < 8. * f64::EPSILON * want,
        "{total} != {want}"
    );
    named.sort_by_key(|x| &x.0);
    assert!(
        named.windows(2).all(|pair| pair[0].0 != pair[1].0),
        "{named:?}"
    );
}
