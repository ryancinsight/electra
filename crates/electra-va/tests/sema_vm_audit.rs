//! Adversarial regression tests for `electra-va` IR lowering, semantic analysis, and VM evaluation.

use electra_va::{DEFAULT_FLOW_R_REF, DEFAULT_TEMPERATURE_K, ParamValue, VaCompiledModule};

#[test]
fn flow_branch_with_local_var_resistance_compiles_and_evaluates() {
    // Bug 1: `is_static_param_expr` treated any `Ident` (including local variables) as a
    // compile-time parameter expression, causing `lower_branch_r_ref` to fail with
    // `undeclared identifier` before `lower_module_body`.
    let src = r#"
module local_r_flow(a, b);
  inout a, b;
  electrical a, b;
  parameter real R = 50.0 from (0:inf);
  real reff;
  analog begin
    reff = R * (1.0 + 0.01 * V(a, b));
    V(a, b) <+ reff * I(a, b);
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src)
        .expect("flow branch with local resistance variable must compile");
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate");
    // Falls back to DEFAULT_FLOW_R_REF since `reff` is a local variable.
    assert!((inst.branch_r_ref(compiled.ir().branches[0].id) - DEFAULT_FLOW_R_REF).abs() < 1e-12);
    // At V(a, b) = 10.0, reff = 55.0 Ohm => equilibrium I = 10 / 55 A, u_f = 1000 * I.
    let i_eq = 10.0 / 55.0;
    let u_f = DEFAULT_FLOW_R_REF * i_eq;
    let res = inst.eval(&[10.0, 0.0, u_f, 0.0]).expect("eval");
    assert!((res.currents[0] - i_eq).abs() < 1e-14);
    assert!(res.currents[2].abs() < 1e-14);
}

#[test]
fn analog_function_with_if_else_called_with_param_args_returns_branch_value() {
    // Bug 2: `inline_analog_function` emitted `LoadLocal(ret_local)` using `ret_slot.bias` (Init)
    // ignoring `ret_slot.written_in_eval == true`, reading the initial 0.0 from `init_insts`
    // before `eval_insts` executed the `if/else`.
    let src = r#"
module fn_param_if(a, b);
  inout a, b;
  electrical a, b;
  parameter real P = 2.0;

  analog function real my_abs(input real x);
    begin
      if (x >= 0.0)
        my_abs = x;
      else
        my_abs = -x;
    end
  endfunction

  real g;
  analog begin
    g = my_abs(-P);
    I(a, b) <+ g * V(a, b);
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile");
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate");
    let res = inst.eval(&[1.5, 0.0]).expect("eval");
    assert!(
        (res.currents[0] - 3.0).abs() < 1e-14,
        "expected I = 2.0 * 1.5 = 3.0, got {}",
        res.currents[0]
    );
}

#[test]
fn loop_ddt_read_before_assign_indirect_accum_and_zero_trip_while() {
    // Bug 3a: reading a `real` local before assigning `ddt(...)` inside a loop.
    let src_read_before = r#"
module loop_read_before_ddt(a, b);
  inout a, b;
  electrical a, b;
  parameter real C = 1e-12 from (0:inf);
  real x;
  integer k;
  analog begin
    x = 0.0;
    for (k = 0; k < 2; k = k + 1) begin
      I(a, b) <+ x;
      x = C * ddt(V(a, b));
    end
  end
endmodule
"#;
    let c1 = VaCompiledModule::compile_str(src_read_before).expect("compile 3a");
    let i1 = c1
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("inst 3a");
    let r1 = i1.eval(&[2.0, 0.0]).expect("eval 3a");
    assert!(
        (r1.charges[0] - 2e-12).abs() < 1e-26,
        "3a: expected Q = 2pC, got {}",
        r1.charges[0]
    );

    // Bug 3b: accumulating an existing `ddt` local inside a loop with no syntactic `ddt(...)`
    // in the loop body, plus clearing `q_slot` across conditional iterations.
    let src_indirect_accum = r#"
module loop_indirect_ddt(a, b);
  inout a, b;
  electrical a, b;
  parameter real C = 1e-12 from (0:inf);
  real q, acc, tmp;
  integer k;
  analog begin
    q = C * ddt(V(a, b));
    acc = 0.0;
    tmp = 0.0;
    for (k = 0; k < 3; k = k + 1) begin
      acc = acc + q;
      if (k == 2)
        tmp = 1e-3 * V(a, b);
      else
        tmp = q;
    end
    I(a, b) <+ acc + tmp;
  end
endmodule
"#;
    let c2 = VaCompiledModule::compile_str(src_indirect_accum).expect("compile 3b");
    let i2 = c2
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("inst 3b");
    let r2 = i2.eval(&[2.0, 0.0]).expect("eval 3b");
    // acc has 3 * C * V = 6pC; on final iter k==2, tmp was overwritten with static 1e-3*V (0 charge).
    assert!(
        (r2.charges[0] - 6e-12).abs() < 1e-26,
        "3b: expected Q = 6pC (no stale tmp$ddt, 3x accum), got {}",
        r2.charges[0]
    );
    assert!((r2.currents[0] - 2e-3).abs() < 1e-15);

    // Bug 3c: zero-trip `while` loop whose body clears a `ddt` variable must preserve `ddt`
    // when the loop does not execute.
    let src_zero_trip = r#"
module while_zero_trip_ddt(a, b);
  inout a, b;
  electrical a, b;
  parameter real C = 2e-12 from (0:inf);
  real x;
  analog begin
    x = C * ddt(V(a, b));
    while (V(a, b) < -10.0) begin
      x = 0.0;
    end
    I(a, b) <+ x;
  end
endmodule
"#;
    let c3 = VaCompiledModule::compile_str(src_zero_trip).expect("compile 3c");
    let i3 = c3
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("inst 3c");
    let r3 = i3.eval(&[1.5, 0.0]).expect("eval 3c");
    assert!(
        (r3.charges[0] - 3e-12).abs() < 1e-26,
        "3c: expected Q = 3pC on zero-trip while, got {}",
        r3.charges[0]
    );

    // Non-ddt local mutated alongside a ddt local in the same loop must remain usable in `exp(...)`.
    let src_mixed = r#"
module loop_mixed_pure_and_ddt(a, b);
  inout a, b;
  electrical a, b;
  parameter real C = 1e-12 from (0:inf);
  real y, q;
  integer k;
  analog begin
    y = 0.0;
    q = 0.0;
    for (k = 0; k < 2; k = k + 1) begin
      y = y + 0.5;
      q = q + 1e-3 * exp(y) + C * ddt(V(a, b));
    end
    I(a, b) <+ q;
  end
endmodule
"#;
    let c4 = VaCompiledModule::compile_str(src_mixed).expect("compile mixed pure+ddt loop");
    let i4 = c4
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("inst mixed");
    let r4 = i4.eval(&[1.0, 0.0]).expect("eval mixed");
    assert!((r4.charges[0] - 2e-12).abs() < 1e-26);
    let expected_i = 1e-3 * (0.5_f64.exp() + 1.0_f64.exp());
    assert!((r4.currents[0] - expected_i).abs() < 1e-14);
}

#[test]
fn ternary_preserves_ddt_from_local_variables() {
    // Bug 4: `lower_ternary` checked syntactic `expr_contains_ddt` and silently dropped `ddt`
    // held in `real` local variables.
    let src = r#"
module ternary_local_ddt(a, b);
  inout a, b;
  electrical a, b;
  parameter real C1 = 1e-12 from (0:inf);
  parameter real C2 = 3e-12 from (0:inf);
  real q1, q2;
  analog begin
    q1 = C1 * ddt(V(a, b));
    q2 = C2 * ddt(V(a, b));
    I(a, b) <+ (V(a, b) > 0.0) ? q1 : q2;
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile");
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate");
    let pos = inst.eval(&[2.0, 0.0]).expect("eval pos");
    assert!(
        (pos.charges[0] - 2e-12).abs() < 1e-26,
        "expected Q = 2pC for V>0, got {}",
        pos.charges[0]
    );
    let neg = inst.eval(&[-2.0, 0.0]).expect("eval neg");
    assert!(
        (neg.charges[0] + 6e-12).abs() < 1e-26,
        "expected Q = -6pC for V<0, got {}",
        neg.charges[0]
    );
}

#[test]
fn param_only_ternary_and_if_derived_factors_can_scale_ddt_conservatively() {
    // Bug 5: parameter-only ternary, short-circuit `&&`, and arithmetic on a variable set in a
    // parameter-only `if` were falsely marked semantically bias-dependent and rejected when
    // scaling `ddt(...)`.
    let src = r#"
module param_scale_ddt(a, b);
  inout a, b;
  electrical a, b;
  parameter real TYPE = 1.0;
  parameter real FLAG = 1.0;
  parameter real C = 1e-12 from (0:inf);
  real k1, k2;
  analog begin
    k1 = (TYPE > 0.0) ? 2.0 : 1.0;
    if ((TYPE > 0.0) && (FLAG > 0.0))
      k2 = C * 3.0;
    else
      k2 = C;
    I(a, b) <+ (k1 * k2) * ddt(V(a, b));
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src)
        .expect("parameter-only ternary/if factor scaling ddt must compile");
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate");
    let res = inst.eval(&[1.0, 0.0]).expect("eval");
    assert!(
        (res.charges[0] - 6e-12).abs() < 1e-26,
        "expected Q = 6pC, got {}",
        res.charges[0]
    );
}

#[test]
fn top_level_init_assign_after_eval_read_does_not_corrupt_earlier_read() {
    // Bug 6: uninitialized `real x;` read inside `if (V(a, b) > 0)` emitted `LoadLocal(x)` in
    // `eval_insts`, and a later top-level `x = 5.0` hoisted `StoreLocal(x, 5.0)` into `init_insts`,
    // making the earlier read observe `5.0` instead of `0.0`.
    let src = r#"
module read_before_top_init(a, b);
  inout a, b;
  electrical a, b;
  real x;
  analog begin
    if (V(a, b) > 0.0)
      I(a, b) <+ x;
    x = 5.0;
    I(a, b) <+ x;
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile");
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate");
    let res = inst.eval(&[1.0, 0.0]).expect("eval");
    assert!(
        (res.currents[0] - 5.0).abs() < 1e-14,
        "expected I = 0.0 + 5.0 = 5.0 (not 10.0 from time-travel init hoist), got {}",
        res.currents[0]
    );

    // Same pattern for `integer` local (exercises `read_in_eval` guard directly without `static_const_zero`).
    let int_src = r#"
module read_int_before_top_init(a, b);
  inout a, b;
  electrical a, b;
  integer n;
  analog begin
    if (V(a, b) > 0.0)
      I(a, b) <+ n;
    n = 5;
    I(a, b) <+ n;
  end
endmodule
"#;
    let c_int = VaCompiledModule::compile_str(int_src).expect("compile int");
    let i_int = c_int
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("inst int");
    let r_int = i_int.eval(&[1.0, 0.0]).expect("eval int");
    assert!(
        (r_int.currents[0] - 5.0).abs() < 1e-14,
        "expected integer I = 0 + 5 = 5, got {}",
        r_int.currents[0]
    );
}

#[test]
fn pure_capacitive_and_noise_contributions_do_not_add_fake_dc_paths() {
    // Bug 7: `C * ddt(V)`, `-ddt(Q)`, `ddt(Q1) + ddt(Q2)`, `white_noise + flicker_noise`,
    // and `ic = C * ddt(V); I(g, s) <+ ic;` emitted non-ConstReal zero static terms and
    // falsely registered DC conduction paths on insulated nodes!
    let src = r#"
module insulated_gate(d, g, s);
  inout d, g, s;
  electrical d, g, s;
  parameter real CGS = 1e-12 from (0:inf);
  parameter real CGD = 2e-12 from (0:inf);
  real ic_gs;
  analog begin
    I(d, s) <+ 1e-3 * V(d, s);
    ic_gs = CGS * ddt(V(g, s));
    I(g, s) <+ ic_gs;
    I(g, d) <+ -CGD * ddt(V(d, g)) + ddt(0.5 * CGD * V(g, d));
    I(g, d) <+ white_noise(1e-24, "w1") + flicker_noise(1e-24, 1.0, "f1");
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile");
    assert_eq!(
        compiled.ir().paths,
        vec![[0, 2]],
        "only [d, s] has DC conduction; pure capacitive/noise branches must not add DC paths: {:?}",
        compiled.ir().paths
    );
}

#[test]
fn dynamic_slab_pow_at_zero_base_exponent_one_matches_exact_derivative() {
    // Bug 8: `eval_binary_slab` returned derivative 0.0 instead of 1.0 for `pow(V, 1.0)` at V == 0
    // when M > 16.
    let mut ports = Vec::new();
    let mut stmts = String::new();
    for i in 0..18 {
        ports.push(format!("n{i}"));
    }
    stmts.push_str("    I(n0, n1) <+ pow(V(n0, n1), 1.0);\n");
    for i in 1..17 {
        stmts.push_str(&format!(
            "    I(n{i}, n{j}) <+ 1e-3 * V(n{i}, n{j});\n",
            j = i + 1
        ));
    }
    let port_list = ports.join(", ");
    let src = format!(
        "module slab_pow1({port_list});\n  inout {port_list};\n  electrical {port_list};\n  analog begin\n{stmts}  end\nendmodule\n"
    );
    let compiled = VaCompiledModule::compile_str(&src).expect("compile");
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate");
    let volts = vec![0.0; 18];
    let res = inst.eval(&volts).expect("eval");
    let g00 = res.conductance[0];
    let g01 = res.conductance[1];
    assert!(
        (g00 - 1.0).abs() < 1e-14 && (g01 + 1.0).abs() < 1e-14,
        "expected dI0/dV0 = 1.0, dI0/dV1 = -1.0 at V=0 for pow(V, 1.0), got g00={g00}, g01={g01}"
    );
}

#[test]
fn fetlim_allows_negative_vto_and_pnjlim_guards_non_positive_vcrit_and_noise_temp_keeps_r_ref() {
    // Bug 9a: `FetLim` with negative VTO (depletion / PMOS) must not discard negative VTO.
    let fet_src = r#"
module dep_fet(g, s);
  inout g, s;
  electrical g, s;
  parameter real VTO = -1.0;
  real vgs;
  analog begin
    vgs = $limit(V(g, s), "fetlim", VTO);
    I(g, s) <+ 1e-6 * vgs;
  end
endmodule
"#;
    let fet_comp = VaCompiledModule::compile_str(fet_src).expect("compile dep_fet");
    let fet_inst = fet_comp
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("inst dep_fet");
    let mut out = [0.0; 2];
    // For VTO = -1.0, vold = -2.0 < VTO, vnew = 1.0 > VTO + 0.5 (-0.5) => fetlim clamps to VTO + 0.5 = -0.5.
    // With Bug 9a (fallback VTO = 0.5), it clamped to 0.5 + 0.5 = +1.0 instead!
    fet_inst.limit(&[1.0, 0.0], &[-2.0, 0.0], &mut out);
    assert!(
        (out[0] - (-0.5)).abs() < 1e-14,
        "expected fetlim with VTO=-1.0 to clamp to -0.5, got {}",
        out[0]
    );

    // Bug 9b: `pnjlim` with non-positive `vcrit` must never produce NaN when vnew <= 0 and vold <= 0.
    let pnj_src = r#"
module bad_vcrit(a, c);
  inout a, c;
  electrical a, c;
  parameter real VCRIT = -1.0;
  real vd;
  analog begin
    vd = $limit(V(a, c), "pnjlim", 0.025, VCRIT);
    I(a, c) <+ 1e-6 * vd;
  end
endmodule
"#;
    let pnj_comp = VaCompiledModule::compile_str(pnj_src).expect("compile bad_vcrit");
    let pnj_inst = pnj_comp
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("inst bad_vcrit");
    let mut pnj_out = [0.0; 2];
    pnj_inst.limit(&[-0.5, 0.0], &[-2.0, 0.0], &mut pnj_out);
    assert!(
        pnj_out[0].is_finite(),
        "pnjlim must never poison node voltage with NaN, got {:?}",
        pnj_out
    );

    // Bug 9c: `eval_noise_at_temp` on a flow branch with temperature-dependent R must keep
    // the instance's `branch_r_ref` consistent with `volts[f] = r_ref_dc * I_br`.
    let r_temp_src = r#"
module r_temp_flow(a, b);
  inout a, b;
  electrical a, b;
  parameter real R0 = 100.0 from (0:inf);
  analog begin
    V(a, b) <+ (R0 * ($temperature / 300.0)) * I(a, b);
    V(a, b) <+ white_noise(4.0 * 1.380649e-23 * $temperature * R0, "r_th");
  end
endmodule
"#;
    let rt_comp = VaCompiledModule::compile_str(r_temp_src).expect("compile r_temp_flow");
    let rt_inst = rt_comp
        .instantiate(300.0, &[("R0", ParamValue::Real(100.0))])
        .expect("inst at 300K");
    let r_ref_dc = rt_inst.branch_r_ref(rt_comp.ir().branches[0].id);
    assert!((r_ref_dc - 100.0).abs() < 1e-12);
    let noise_600 = rt_inst
        .eval_noise_at_temp(&[1.0, 0.0, 1.0, 0.0], 600.0)
        .expect("noise at 600K");
    let expected_si = (4.0 * 1.380649e-23 * 600.0 * 100.0) / (r_ref_dc * r_ref_dc);
    assert!(
        (noise_600[0].white_psd - expected_si).abs() / expected_si < 1e-14,
        "noise PSD must divide by DC r_ref^2 ({r_ref_dc}^2): got {}, expected {expected_si}",
        noise_600[0].white_psd
    );
}

#[test]
fn dynamic_slab_transcendentals_fd_jacobian_and_domain_guards() {
    let mut ports = Vec::new();
    for i in 0..18 {
        ports.push(format!("n{i}"));
    }
    let port_list = ports.join(", ");
    let src = format!(
        r#"
module slab_trans({port_list});
  inout {port_list};
  electrical {port_list};
  real v0, v1, y;
  analog begin
    v0 = V(n0, n1);
    v1 = V(n2, n3);
    y = atan2(v0 + 0.3, v1 + 0.7)
      + acosh(1.5 + 0.1 * v0)
      + atanh(0.2 * v0)
      + asin(0.25 * v1)
      + acos(0.3 * v1)
      + smooth_pos(v0 - 100.0, 1e-3 * (1.0 + 0.1 * v1));
    I(n0, n1) <+ 1e-3 * y;
    I(n2, n3) <+ 1e-3 * pow(v1, 0.0) + 1e-3 * pow(v1, 1.0);
  end
endmodule
"#
    );
    let compiled = VaCompiledModule::compile_str(&src).expect("compile slab_trans");
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("inst slab_trans");
    let mut volts = vec![0.0; 18];
    volts[0] = 0.4;
    volts[1] = -0.1;
    volts[2] = 0.2;
    volts[3] = 0.0;
    let base = inst.eval(&volts).expect("base eval");
    let h = 1e-6;
    for c in 0..4 {
        let mut vp = volts.clone();
        let mut vm = volts.clone();
        vp[c] += h;
        vm[c] -= h;
        let ep = inst.eval(&vp).expect("+h");
        let em = inst.eval(&vm).expect("-h");
        for r in 0..4 {
            let g_ad = base.conductance[r * 18 + c];
            let g_fd = (ep.currents[r] - em.currents[r]) / (2.0 * h);
            assert!(
                (g_ad - g_fd).abs() <= 1e-7 * g_ad.abs().max(g_fd.abs()) + 1e-13,
                "slab_trans[{r},{c}]: ad={g_ad:e} fd={g_fd:e}"
            );
        }
    }
    // Out-of-domain acosh(<1.0) when v0 = -10.0 must cleanly return None.
    volts[0] = -10.0;
    assert!(inst.eval(&volts).is_none());
}

#[test]
fn smooth_pos_non_constant_eps_avoids_cancellation_at_large_negative_x() {
    let src = r#"
module smooth_pos_cancel(a, b, c);
  inout a, b, c;
  electrical a, b, c;
  real x, eps, sp;
  analog begin
    x = V(a, c);
    eps = 1e-4 * (1.0 + 0.1 * V(b, c));
    sp = smooth_pos(x, eps);
    I(a, c) <+ sp;
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile");
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("inst");
    // At x = -1e6, eps = 1e-4: exact 0.5*(x + sqrt(x^2 + eps^2)) ≈ eps^2 / (4*|x|) = 2.5e-15.
    // Naive (x + hypot(x, eps)) * 0.5 catastrophically cancels to 0.0 in IEEE f64!
    let res = inst.eval(&[-1e6, 0.0, 0.0]).expect("eval");
    let expected = 0.25 * 1e-8 / 1e6;
    assert!(
        (res.currents[0] - expected).abs() / expected < 1e-12,
        "smooth_pos cancelled: got {:e}, expected {:e}",
        res.currents[0],
        expected
    );
}

#[test]
fn flow_branch_reversed_polarity_and_if_else_split() {
    let src = r#"
module rev_flow(a, b);
  inout a, b;
  electrical a, b;
  parameter real R = 20.0 from (0:inf);
  analog begin
    if (V(a, b) >= 0.0)
      V(a, b) <+ 1.0 + R * I(a, b);
    else
      V(b, a) <+ -1.0 + R * I(b, a);
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile");
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("inst");
    // Both branches represent V(a, b) = 1.0 + 20 * I(a, b).
    // At V(a, b) = -3.0 V: I(a, b) = (-3.0 - 1.0) / 20.0 = -0.2 A, u_f = 20 * (-0.2) = -4.0 V.
    let res = inst.eval(&[-3.0, 0.0, -4.0, 0.0]).expect("eval neg");
    assert!((res.currents[0] - (-0.2)).abs() < 1e-14);
    assert!(res.currents[2].abs() < 1e-14);
}
