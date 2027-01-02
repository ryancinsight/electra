//! #557. Compare public defaults and VM execution with analytic expectations.
use ParamValue::{Int, Real};
use electra_va::{ParamValue, VaCompiledModule as Module};
fn source(n: usize, decl: &str, expr: &str) -> String {
    let ports = (0..n)
        .map(|i| format!("n{i}"))
        .collect::<Vec<_>>()
        .join(",");
    format!(
        "module m({ports}); inout {ports}; electrical {ports}; {decl} analog I(n0,n1)<+{expr}; endmodule"
    )
}
fn current(m: &Module, o: &[(&str, ParamValue)]) -> f64 {
    let i = m.instantiate(300., o).unwrap();
    let r = i.eval(&vec![0.; i.total_nodes()]).unwrap();
    assert_eq!(r.currents[1], -r.currents[0]);
    r.currents[0]
}
#[test]
fn division_is_typed_before_assignment() {
    for n in [2, 16, 17] {
        for (expr, want) in [
            ("1.0+(1/2)", 1.),
            ("1.0+(1.0/2)", 1.5),
            ("-7/2", -3.),
            ("7/(-2)", -3.),
            ("-7/(-2)", 3.),
            ("abs(-7)/2", 3.),
            ("max(5,7)/2", 3.),
            ("(1<<5)/3", 10.),
            ("(-7%3)/2", 0.),
            ("1.0+((5/2)*3)", 7.),
            ("1.0+(0 && (1/0))", 1.),
            ("1 || (1/0)", 1.),
        ] {
            let decl = format!("parameter real P={expr};");
            let m = Module::compile_str(&source(n, &decl, "P")).unwrap();
            assert_eq!(current(&m, &[]), want, "default {expr} M{n}");
            let inline = Module::compile_str(&source(n, "", expr)).unwrap();
            assert_eq!(current(&inline, &[]), want, "inline {expr} M{n}");
        }
    }
}
#[test]
fn derived_defaults_follow_each_instance_and_alias() {
    for n in [2, 17] {
        let m=Module::compile_str(&source(n,"parameter integer A=4; parameter integer B=A/2; localparam real C=1.0+B/2; aliasparam X=A;","C+10.0*B+100.0*$param_given(B)")).unwrap();
        for (o, want) in [
            (vec![], 22.),
            (vec![("X", Int(-7))], -30.),
            (vec![("A", Int(11))], 53.),
            (vec![("B", Int(3)), ("X", Int(11))], 132.),
            (vec![], 22.),
        ] {
            assert_eq!(current(&m, &o), want);
        }
        assert!(m.instantiate(300., &[("C", Int(1))]).is_err());
        assert!(
            m.instantiate(300., &[("A", Int(3)), ("X", Int(4))])
                .is_err()
        );
        let cloned = Module::from_ir(m.ir().clone());
        assert_eq!(current(&cloned, &[("A", Int(-7))]), -30.);
    }
}

#[test]
fn bounds_and_default_use_the_effective_environment() {
    let m = Module::compile_str(&source(
        2,
        "parameter integer A=8; parameter real B=1.0+(A/2) from [0:A/2+1] exclude A/3;",
        "B",
    ))
    .unwrap();
    assert_eq!(current(&m, &[("A", Int(5))]), 3.);
    assert!(
        m.instantiate(300., &[("B", Real(3_f64.next_up())), ("A", Int(5))])
            .is_err()
    );
    assert!(
        m.instantiate(300., &[("A", Int(5)), ("B", Real(1.))])
            .is_err()
    );
    assert_eq!(current(&m, &[("B", Real(6.)), ("A", Int(10))]), 6.);
}
#[test]
fn exact_integers_and_overflow() {
    let m = Module::compile_str(&source(
        2,
        "parameter integer N=9007199254740993 from [9007199254740993:9223372036854775807];",
        "N & 1",
    ))
    .unwrap();
    assert_eq!(current(&m, &[]), 1.);
    assert!(m.instantiate(300., &[("N", Int(1 << 53))]).is_err());
    assert_eq!(current(&m, &[("N", Int(i64::MAX))]), 1.);
    assert!(m.instantiate(300., &[("N", Real(2_f64.powi(63)))]).is_err());
    for expr in [
        "9223372036854775808.0",
        "1.0/0.0",
        "1/0",
        "1.0e308*2.0",
        "sqrt(-1.0)",
        "0.5",
    ] {
        assert!(
            Module::compile_str(&source(2, &format!("parameter integer N={expr};"), "N")).is_err(),
            "{expr}"
        );
    }
}
#[test]
fn division_domain_is_instance_specific() {
    let m = Module::compile_str(&source(
        17,
        "parameter integer A=2; parameter integer B=10/A;",
        "B",
    ))
    .unwrap();
    assert!(m.instantiate(300., &[("A", Int(0))]).is_err());
    assert_eq!(current(&m, &[("A", Int(0)), ("B", Int(7))]), 7.);
    assert_eq!(current(&m, &[("A", Int(-3))]), -3.);
}
#[test]
fn signed_boundaries_follow_vm_and_conversion_is_checked() {
    for n in [2, 17] {
        for (expr, want) in [
            ("((9223372036854775807 + 1) < 0)", 1.),
            ("((9223372036854775807 + 1)/(-1)) < 0", 1.),
            ("9007199254740993 == 9007199254740992", 0.),
            ("(1 ? 3 : 4)/2", 1.5),
            ("(1 == 1)/2", 0.5),
        ] {
            let m =
                Module::compile_str(&source(n, &format!("parameter real P={expr};"), "P")).unwrap();
            let inline = Module::compile_str(&source(n, "", expr)).unwrap();
            assert_eq!(current(&m, &[]), want, "{expr}");
            assert_eq!(current(&inline, &[]), want, "{expr}");
        }
        let m=Module::compile_str(&source(n,"parameter integer A=-1 from [-1.5:9223372036854775808.0);parameter real B=0 from (-1:9007199254740993);","A")).unwrap();
        assert!(m.instantiate(300., &[("A", Int(-2))]).is_err());
        assert!(
            m.instantiate(300., &[("A", Int(i64::MAX)), ("B", Real(2_f64.powi(53)))])
                .is_ok()
        );
        assert!(
            m.instantiate(300., &[("B", Real(2_f64.powi(53).next_up()))])
                .is_err()
        );
        let m = Module::compile_str(&source(n, "", "V(n0,n1)&1")).unwrap();
        let inst = m.instantiate_default(300.).unwrap();
        let mut v = vec![0.; n];
        for (value, ok) in [
            (2_f64.powi(63).next_down(), true),
            (2_f64.powi(63), false),
            (-2_f64.powi(63), true),
            ((-2_f64.powi(63)).next_down(), false),
        ] {
            v[0] = value;
            assert_eq!(inst.eval(&v).is_some(), ok);
        }
    }
}
#[test]
fn signed_zero_and_untaken_operands() {
    use std::f64::consts::PI;
    for n in [2, 17] {
        for (expr, want) in [
            ("atan2(-0.0,-1.0)", -PI),
            ("atan2(0.0-0.0,-1.0)", PI),
            ("atan2(-0.0+0.0,-1.0)", PI),
            ("1?3:inf", 3.),
            ("0&&inf", 0.),
        ] {
            for (decl, value) in [
                (format!("parameter real P={expr};"), "P"),
                (String::new(), expr),
            ] {
                let m = Module::compile_str(&source(n, &decl, value)).unwrap();
                assert_eq!(current(&m, &[]), want, "{expr}");
            }
        }
    }
}
#[test]
fn aliases_in_defaults_and_bounds() {
    let m = Module::compile_str(&source(
        17,
        "parameter integer A=9; aliasparam X=A; aliasparam Y=X; parameter real P=X/2 from [0:Y];",
        "P",
    ))
    .unwrap();
    assert_eq!(current(&m, &[]), 4.);
    assert_eq!(current(&m, &[("Y", Int(13))]), 6.);
    assert!(
        m.instantiate(300., &[("X", Int(3)), ("P", Real(4.))])
            .is_err()
    );
}
