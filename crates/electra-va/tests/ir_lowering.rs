//! IR lowering, semantic validation, flow-branch synthesis, affine `ddt(...)` splitting,
//! `BiasClass` hoisting, and guarded control-flow tests for `electra-va`.

use electra_va::ir::Op;
use electra_va::{
    DEFAULT_FLOW_R_REF, DEFAULT_TEMPERATURE_K, DiagnosticKind, ParamValue, VaCompiledModule,
    VaInstance, VaInternalNodeKind,
};

fn assert_send_sync<T: Send + Sync>() {}

#[test]
fn compiled_module_and_instance_are_send_and_sync() {
    assert_send_sync::<VaCompiledModule>();
    assert_send_sync::<VaInstance>();
}

#[test]
fn local_real_ddt_splitting_and_reassignment() {
    let src = r#"
module rc_local(a, b);
  inout a, b;
  electrical a, b;
  parameter real G = 2m from (0:inf);
  parameter real C = 5p from [0:inf);
  real ir, ic, itot, v;
  analog begin
    v = V(a, b);
    ir = G * v;
    ic = ddt(C * v);
    itot = ir + ic;
    I(a, b) <+ $mfactor * itot;
    // Reassigning `itot` to a static value clears its ddt component so multiplying by `v` is legal.
    itot = 1e-6 * v;
    I(a, b) <+ v * itot;
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile local real ddt module");
    let ir = compiled.ir();
    assert!(ir.has_reactive);
    assert!(!ir.init_insts.is_empty(), "expected hoisted init_insts");

    let inst = compiled
        .instantiate_with_mfactor(DEFAULT_TEMPERATURE_K, 3.0, &[])
        .expect("instantiate");
    let res = inst.eval(&[1.5, 0.5]).expect("eval");
    // v = 1.0 V; static current = 3 * 2m * 1.0 + 1e-6 * 1.0^2; charge = 3 * 5p * 1.0.
    let expected_i = 3.0 * 2e-3 * 1.0 + 1e-6;
    let expected_q = 3.0 * 5e-12 * 1.0;
    assert!((res.currents[0] - expected_i).abs() < 1e-15);
    assert!((res.currents[1] + expected_i).abs() < 1e-15);
    assert!((res.charges[0] - expected_q).abs() < 1e-26);
    assert!((res.charges[1] + expected_q).abs() < 1e-26);
    assert!((res.capacitance[0] - 15e-12).abs() < 1e-26);
}

#[test]
fn guarded_if_else_ternary_and_short_circuit_avoid_eager_domain_errors() {
    let src = r#"
module guarded_domain(a, b);
  inout a, b;
  electrical a, b;
  real v, y1, y2, y3;
  analog begin
    v = V(a, b);
    if (v > 0.0)
      y1 = ln(v);
    else
      y1 = 0.0;
    // Constant illegal ln(-1.0) in untaken branch must NOT be hoisted or eagerly evaluated.
    if (v > 10.0)
      y2 = ln(-1.0);
    else
      y2 = (v > 0.0) ? sqrt(v) : 0.0;
    // Short-circuit && must skip ln(v) when v <= 0.
    if ((v > 0.0) && (ln(v) > -5.0))
      y3 = 1e-3 * v;
    else
      y3 = 0.0;
    I(a, b) <+ 1e-3 * (y1 + y2) + y3;
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile guarded module");
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate without executing untaken ln(-1.0)");

    // Negative V(a, b): all guarded branches safely skip ln(v), sqrt(v), and ln(-1.0).
    let neg = inst.eval(&[-2.0, 0.0]).expect("negative bias must succeed");
    assert_eq!(neg.currents[0], 0.0);
    assert_eq!(neg.currents[1], 0.0);

    // Moderate positive V(a, b) = 4.0 V: ln(4) and sqrt(4) run; ln(-1.0) is still untaken.
    let pos = inst.eval(&[4.0, 0.0]).expect("moderate positive bias");
    let expected = 1e-3 * (4.0_f64.ln() + 2.0) + 4e-3;
    assert!((pos.currents[0] - expected).abs() < 1e-14);

    // V(a, b) = 12.0 V enters the ln(-1.0) branch and cleanly returns None for Newton step-halving.
    assert!(
        inst.eval(&[12.0, 0.0]).is_none(),
        "taken ln(-1.0) branch must return None"
    );
}

#[test]
fn flow_branch_r_ref_synthesis_kcl_paths_and_voltage_noise_scaling() {
    let src = r#"
module rl_flow(a, b);
  inout a, b;
  electrical a, b;
  parameter real R = 50.0 from [0:inf);
  parameter real L = 2u from [0:inf);
  analog begin
    V(a, b) <+ R * I(a, b) + L * ddt(I(a, b));
    V(a, b) <+ white_noise(4.0 * 1.380649e-23 * $temperature * R, "r_th");
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile RL flow branch");
    let ir = compiled.ir();
    assert!(ir.uses_ground_reference);
    assert_eq!(ir.num_terminals(), 2);
    assert_eq!(ir.internal_nodes.len(), 1);
    assert_eq!(ir.total_nodes(), 4); // [a=0, b=1, flow=2, gnd=3]

    let VaInternalNodeKind::Flow { branch, r_ref } = ir.internal_nodes[0].kind else {
        panic!("expected Flow internal node");
    };
    assert!((r_ref - 50.0).abs() < 1e-12);
    // Automatic paths must include BOTH [a, b] and [f, gnd].
    assert!(
        ir.paths.contains(&[0, 1]),
        "missing [a, b] path: {:?}",
        ir.paths
    );
    assert!(
        ir.paths.contains(&[2, 3]),
        "missing [f, gnd] path: {:?}",
        ir.paths
    );

    // Default instance uses r_ref = 50.0 Ohm.
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate default");
    assert!((inst.branch_r_ref(branch) - 50.0).abs() < 1e-12);

    // Overriding R = 0.0 falls back to DEFAULT_FLOW_R_REF (1e3 Ohm) so pure inductors stay well-scaled.
    let inst_pure_l = compiled
        .instantiate(DEFAULT_TEMPERATURE_K, &[("R", ParamValue::Real(0.0))])
        .expect("instantiate R=0");
    assert!((inst_pure_l.branch_r_ref(branch) - DEFAULT_FLOW_R_REF).abs() < 1e-12);

    // Verify equilibrium: V_a - V_b = 5.0 V, I_br = 0.1 A => u_f = r_ref * I_br = 5.0 V.
    let ev = inst.eval(&[5.0, 0.0, 5.0, 0.0]).expect("eval");
    assert!((ev.currents[0] - 0.1).abs() < 1e-15);
    assert!((ev.currents[1] + 0.1).abs() < 1e-15);
    assert!(
        ev.currents[2].abs() < 1e-15,
        "KCL at flow node must vanish at equilibrium"
    );
    let kcl_sum: f64 = ev.currents.iter().sum();
    let q_sum: f64 = ev.charges.iter().sum();
    assert!(kcl_sum.abs() < 1e-15);
    assert!(q_sum.abs() < 1e-15);
    // Flux on flow node: Phi / r_ref = (L * I_br) / r_ref = 2e-6 * 0.1 / 50 = 4e-9.
    assert!((ev.charges[2] - 4e-9).abs() < 1e-22);

    // Verify voltage noise PSD scaled by 1 / r_ref^2 across [f, gnd].
    let noise = inst.eval_noise(&[5.0, 0.0, 5.0, 0.0]).expect("eval_noise");
    assert_eq!(noise.len(), 1);
    assert_eq!(noise[0].label, "r_th");
    assert_eq!(noise[0].terminals, [2, 3]);
    let expected_si = (4.0 * 1.380649e-23 * DEFAULT_TEMPERATURE_K * 50.0) / (50.0 * 50.0);
    assert!((noise[0].white_psd - expected_si).abs() / expected_si < 1e-14);
}

#[test]
fn rejects_illegal_nested_ddt_and_non_conservative_gv_times_ddt() {
    // 1. Direct nested ddt(ddt(x))
    let nested_direct = r#"
module bad_nested(a, b);
  inout a, b;
  electrical a, b;
  analog begin
    I(a, b) <+ ddt(ddt(V(a, b)));
  end
endmodule
"#;
    let err1 = VaCompiledModule::compile_str(nested_direct)
        .expect_err("direct ddt(ddt(x)) must be rejected");
    assert_eq!(err1.kind, DiagnosticKind::Semantic);
    assert!(
        err1.span.end > err1.span.start,
        "error must carry non-empty span"
    );
    assert!(
        err1.message.contains("ddt(ddt"),
        "unexpected msg: {}",
        err1.message
    );

    // 2. Nested ddt via real local temporary
    let nested_local = r#"
module bad_nested_local(a, b);
  inout a, b;
  electrical a, b;
  real t;
  analog begin
    t = ddt(V(a, b));
    I(a, b) <+ ddt(t);
  end
endmodule
"#;
    let err2 = VaCompiledModule::compile_str(nested_local)
        .expect_err("local-mediated ddt(ddt(x)) must be rejected");
    assert_eq!(err2.kind, DiagnosticKind::Semantic);
    assert!(err2.span.end > err2.span.start);

    // 3. Direct non-conservative g(V) * ddt(x)
    let non_cons_direct = r#"
module bad_noncons(a, b);
  inout a, b;
  electrical a, b;
  analog begin
    I(a, b) <+ (1p + 0.5p * V(a, b)) * ddt(V(a, b));
  end
endmodule
"#;
    let err3 =
        VaCompiledModule::compile_str(non_cons_direct).expect_err("g(V) * ddt(x) must be rejected");
    assert_eq!(err3.kind, DiagnosticKind::Semantic);
    assert!(err3.span.end > err3.span.start);
    assert!(
        err3.message.contains("non-conservative"),
        "unexpected msg: {}",
        err3.message
    );

    // 4. Non-conservative g(V) * ddt(x) through real local variables
    let non_cons_local = r#"
module bad_noncons_local(a, b);
  inout a, b;
  electrical a, b;
  real c_eff, dvdt;
  analog begin
    if (V(a, b) > 0.0)
      c_eff = 2p;
    else
      c_eff = 1p;
    dvdt = ddt(V(a, b));
    I(a, b) <+ c_eff * dvdt;
  end
endmodule
"#;
    let err4 = VaCompiledModule::compile_str(non_cons_local)
        .expect_err("bias-branched local * ddt(x) must be rejected as non-conservative");
    assert_eq!(err4.kind, DiagnosticKind::Semantic);
    assert!(err4.span.end > err4.span.start);
    assert!(err4.message.contains("non-conservative"));
}

#[test]
fn parameter_from_exclude_bounds_and_aliasparam_validation() {
    // Invalid default violates `from (0:inf)`.
    let bad_default = r#"
module bad_def(a, b);
  inout a, b;
  electrical a, b;
  parameter real R = 0.0 from (0:inf);
  analog begin
    I(a, b) <+ V(a, b) / R;
  end
endmodule
"#;
    let err = VaCompiledModule::compile_str(bad_default)
        .expect_err("default outside open bound (0:inf) must fail compilation");
    assert_eq!(err.kind, DiagnosticKind::Semantic);
    assert!(err.message.contains("from"));

    // Valid module with multiple `from` unions, `exclude` single & interval, `localparam`, `aliasparam`.
    let src = r#"
module bounded(a, b);
  inout a, b;
  electrical a, b;
  parameter real R = 10.0 from (0:100] from [200:300] exclude 50.0 exclude [210:220);
  localparam real SCALE = 2.0;
  aliasparam RES = R;
  analog begin
    I(a, b) <+ SCALE * V(a, b) / R;
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile bounded module");

    // Valid overrides in both `from` unions and via aliasparam.
    assert!(
        compiled
            .instantiate(DEFAULT_TEMPERATURE_K, &[("R", ParamValue::Real(100.0))])
            .is_ok()
    );
    assert!(
        compiled
            .instantiate(DEFAULT_TEMPERATURE_K, &[("RES", ParamValue::Real(220.0))])
            .is_ok()
    );

    // Violate open lower bound 0.0, gap 150.0, single exclude 50.0, half-open exclude 210.0, NaN.
    for bad_val in [
        0.0,
        -5.0,
        150.0,
        50.0,
        210.0,
        215.0,
        f64::NAN,
        f64::INFINITY,
    ] {
        assert!(
            compiled
                .instantiate(DEFAULT_TEMPERATURE_K, &[("R", ParamValue::Real(bad_val))])
                .is_err(),
            "expected R={bad_val} to be rejected"
        );
    }

    // Overriding localparam or unknown parameter fails.
    assert!(
        compiled
            .instantiate(DEFAULT_TEMPERATURE_K, &[("SCALE", ParamValue::Real(3.0))])
            .is_err()
    );
    assert!(
        compiled
            .instantiate(DEFAULT_TEMPERATURE_K, &[("NOPE", ParamValue::Real(1.0))])
            .is_err()
    );
}

#[test]
fn analysis_noise_maps_to_is_noise_eval_without_analysis_kind_enum() {
    let src = r#"
module noise_flag(a, b);
  inout a, b;
  electrical a, b;
  parameter real R = 1k from (0:inf);
  analog begin
    I(a, b) <+ V(a, b) / R;
    if (analysis("noise"))
      I(a, b) <+ white_noise(4.0 * 1.380649e-23 * $temperature / R, "th");
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile noise_flag");
    assert!(
        compiled
            .ir()
            .eval_insts
            .iter()
            .any(|i| matches!(i.op, Op::IsNoiseEval)),
        "expected Op::IsNoiseEval in eval_insts"
    );
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate");
    let ev = inst.eval(&[1.0, 0.0]).expect("eval");
    assert!((ev.currents[0] - 1e-3).abs() < 1e-15);

    let noise = inst.eval_noise(&[1.0, 0.0]).expect("eval_noise");
    assert_eq!(noise.len(), 1);
    assert_eq!(noise[0].label, "th");
    let expected = 4.0 * 1.380649e-23 * DEFAULT_TEMPERATURE_K / 1e3;
    assert!((noise[0].white_psd - expected).abs() / expected < 1e-14);

    // Temperature-shifted noise evaluation matches 4kT/R at T = 400 K.
    let noise_400 = inst
        .eval_noise_at_temp(&[1.0, 0.0], 400.0)
        .expect("eval_noise_at_temp");
    let expected_400 = 4.0 * 1.380649e-23 * 400.0 / 1e3;
    assert!((noise_400[0].white_psd - expected_400).abs() / expected_400 < 1e-14);
}
