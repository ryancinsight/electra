//! Issue #603: implicit real-to-integer conversion rounds to the nearest integer, with ties
//! away from zero (IEEE 1364 / Verilog-AMS), in every VM path: the fixed kernels, the flat
//! slab for more than 16 nodes, the noise evaluator, and compile-time initialization.

use electra_va::VaCompiledModule;

fn current(src: &str, volts: &[f64]) -> Option<f64> {
    let inst = VaCompiledModule::compile_str(src)
        .expect("compile")
        .instantiate_default(300.15)
        .expect("instantiate");
    inst.eval(volts).map(|e| e.currents[0])
}

fn two_port(body: &str) -> String {
    format!("module m(a,b); inout a,b; electrical a,b; {body} endmodule")
}

fn wide(n: usize, body: &str) -> String {
    let ports: Vec<String> = (0..n).map(|i| format!("p{i}")).collect();
    let list = ports.join(",");
    format!("module m({list}); inout {list}; electrical {list}; {body} endmodule")
}

#[test]
fn assignment_rounds_to_nearest_with_ties_away_from_zero() {
    for (expr, want) in [
        ("2.7", 3.0),
        ("-2.7", -3.0),
        ("2.5", 3.0),
        ("-2.5", -3.0),
        ("2.4", 2.0),
        ("-2.4", -2.0),
        ("0.5", 1.0),
        ("-0.5", -1.0),
        ("V(a,b) + 0.6", 2.0),
    ] {
        let src = two_port(&format!(
            "integer k; analog begin k = {expr}; I(a,b) <+ k; end"
        ));
        assert_eq!(current(&src, &[1.0, 0.0]), Some(want), "{expr}");
    }
}

#[test]
fn integer_operators_round_real_operands() {
    for (expr, want) in [
        ("5.5 % 2.0", 0.0),
        ("V(a,b) % 2.0", 0.0),
        ("-5.5 % 2.0", 0.0),
        ("5.6 & 3", 2.0),
        ("1 << 2.6", 8.0),
    ] {
        let src = two_port(&format!("analog I(a,b) <+ {expr};"));
        let v = if expr.starts_with("V(") { 5.5 } else { 1.0 };
        assert_eq!(current(&src, &[v, 0.0]), Some(want), "{expr}");
    }
}

#[test]
fn wide_modules_use_the_slab_path_and_round() {
    for n in [17, 20] {
        let src = wide(
            n,
            "integer k; analog begin k = -2.5*V(p0,p1); I(p0,p1) <+ k + (5.6 & 3); end",
        );
        let mut v = vec![0.0; n];
        v[0] = 1.0;
        assert_eq!(current(&src, &v), Some(-1.0), "{n} nodes");
    }
}

#[test]
fn noise_evaluation_rounds() {
    let src = two_port("integer k; analog begin k = 2.7; I(a,b) <+ white_noise(k); end");
    let inst = VaCompiledModule::compile_str(&src)
        .unwrap()
        .instantiate_default(300.15)
        .unwrap();
    let samples = inst.eval_noise(&[0.0, 0.0]).expect("noise");
    assert_eq!(samples.len(), 1);
    assert_eq!(samples[0].white_psd, 3.0);
}

#[test]
fn initialization_rounds() {
    let src = two_port("parameter real P = 2.7; integer k = P; analog I(a,b) <+ k;");
    assert_eq!(current(&src, &[0.0, 0.0]), Some(3.0));
    let src = two_port("parameter real P = -2.5; integer k = P; analog I(a,b) <+ k;");
    assert_eq!(current(&src, &[0.0, 0.0]), Some(-3.0));
}

#[test]
fn out_of_range_conversions_are_rejected() {
    let src = two_port("integer k; analog begin k = 1.0e19*V(a,b); I(a,b) <+ k; end");
    assert_eq!(current(&src, &[1.0, 0.0]), None);
    let src =
        two_port("integer k; analog begin k = -9223372036854775808.0*V(a,b); I(a,b) <+ k; end");
    assert_eq!(
        current(&src, &[1.0, 0.0]),
        Some(-9_223_372_036_854_775_808.0)
    );
    let src = wide(
        18,
        "integer k; analog begin k = 1.0e19*V(p0,p1); I(p0,p1) <+ k; end",
    );
    let mut v = vec![0.0; 18];
    v[0] = 1.0;
    assert_eq!(current(&src, &v), None);
}
