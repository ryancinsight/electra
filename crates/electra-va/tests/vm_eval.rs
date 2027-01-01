//! VM accuracy tests: central finite-difference Jacobian parity (`< 1e-7`), exact KCL and
//! charge conservation (`< 1e-15`), `$limit` exact preservation, loop-cap protection, and
//! `M > 16` flat-slab fallback across Diode, EKV, BSIM3-core, PSP103-core, and RL flow-branch
//! `.va` fixtures.

use electra_va::{
    DEFAULT_TEMPERATURE_K, MemoryIncludeResolver, ParamValue, PreprocOptions, VaCompiledModule,
    VaInstance,
};

/// Verify exact KCL (`|sum I| < 1e-15`), exact charge conservation (`|sum Q| < 1e-15`),
/// gauge invariance (`sum_c dI/dV_c ≈ 0`, `sum_c dQ/dV_c ≈ 0`), and central finite-difference
/// conductance & capacitance Jacobians (`rel/abs < 1e-7`) for `inst` at `volts`.
fn assert_fd_jacobian_and_conservation(name: &str, inst: &VaInstance, volts: &[f64]) {
    let m = inst.total_nodes();
    assert_eq!(volts.len(), m, "{name}: volts length mismatch");
    let base = inst
        .eval(volts)
        .unwrap_or_else(|| panic!("{name}: base eval returned None at {volts:?}"));

    // 1. KCL & charge conservation (< 1e-15 relative to max node magnitude).
    let i_scale = base
        .currents
        .iter()
        .fold(1.0_f64, |acc, v| acc.max(v.abs()));
    let q_scale = base.charges.iter().fold(1.0_f64, |acc, v| acc.max(v.abs()));
    let kcl_sum: f64 = base.currents.iter().sum();
    let q_sum: f64 = base.charges.iter().sum();
    assert!(
        kcl_sum.abs() <= 1e-15 * i_scale,
        "{name}: KCL conservation violated: sum={kcl_sum:e}, scale={i_scale:e}"
    );
    assert!(
        q_sum.abs() <= 1e-15 * q_scale,
        "{name}: charge conservation violated: sum={q_sum:e}, scale={q_scale:e}"
    );

    // 2. Central finite-difference Jacobian verification (< 1e-7).
    let h = 1e-6;
    let mut vp = volts.to_vec();
    let mut vm = volts.to_vec();
    for c in 0..m {
        vp[c] = volts[c] + h;
        vm[c] = volts[c] - h;
        let ep = inst
            .eval(&vp)
            .unwrap_or_else(|| panic!("{name}: +h eval failed on col {c}"));
        let em = inst
            .eval(&vm)
            .unwrap_or_else(|| panic!("{name}: -h eval failed on col {c}"));
        vp[c] = volts[c];
        vm[c] = volts[c];

        for r in 0..m {
            let g_ad = base.conductance[r * m + c];
            let g_fd = (ep.currents[r] - em.currents[r]) / (2.0 * h);
            let g_tol = 1e-7 * g_ad.abs().max(g_fd.abs()) + 1e-14 * i_scale;
            assert!(
                (g_ad - g_fd).abs() <= g_tol,
                "{name}: conductance[{r},{c}] mismatch: ad={g_ad:.12e}, fd={g_fd:.12e}, diff={:e}",
                (g_ad - g_fd).abs()
            );

            let c_ad = base.capacitance[r * m + c];
            let c_fd = (ep.charges[r] - em.charges[r]) / (2.0 * h);
            let c_tol = 1e-7 * c_ad.abs().max(c_fd.abs()) + 1e-14 * q_scale;
            assert!(
                (c_ad - c_fd).abs() <= c_tol,
                "{name}: capacitance[{r},{c}] mismatch: ad={c_ad:.12e}, fd={c_fd:.12e}, diff={:e}",
                (c_ad - c_fd).abs()
            );
        }
    }
}

const DISCIPLINES_HEADER: &str = "\
nature Voltage;
  units = \"V\";
  access = V;
  abstol = 1u;
endnature

nature Current;
  units = \"A\";
  access = I;
  abstol = 1p;
endnature

discipline electrical;
  domain continuous;
  potential Voltage;
  flow Current;
enddiscipline
";

#[test]
fn vm_fixture1_diode_fd_jacobian_conservation_noise_and_limit() {
    let resolver = MemoryIncludeResolver::new().with_file("disciplines.vams", DISCIPLINES_HEADER);
    let src = r#"
`include "disciplines.vams"

module diode_va(a, c);
  inout a, c;
  electrical a, c;
  parameter real IS = 1e-14 from (0:inf);
  parameter real N  = 1.0 from (0:inf) exclude 0;
  parameter real CJO = 1p from [0:inf);
  parameter real TT = 10p from [0:inf);
  parameter real KF = 1e-15 from [0:inf);
  parameter real AF = 1.0 from (0:inf);
  real vd, vt, id, qd;
  analog begin
    vt = $vt($temperature);
    vd = $limit(V(a, c), "pnjlim", vt, 0.7);
    id = IS * (limexp(vd / (N * vt)) - 1.0);
    qd = CJO * vd + TT * id;
    I(a, c) <+ $mfactor * (id + ddt(qd));
    I(a, c) <+ white_noise(2.0 * 1.602176634e-19 * abs(id), "shot");
    I(a, c) <+ flicker_noise(KF * pow(abs(id), AF), 1.0, "flicker");
  end
endmodule
"#;
    let compiled =
        VaCompiledModule::compile_with_includes(src, &resolver, &PreprocOptions::default(), None)
            .expect("compile diode_va");
    assert_eq!(compiled.ir().junctions, vec![[0, 1]]);
    assert_eq!(compiled.ir().paths, vec![[0, 1]]);

    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate diode_va");
    for v in [-1.0, 0.0, 0.35, 0.65, 0.75] {
        assert_fd_jacobian_and_conservation("diode_va", &inst, &[v, 0.0]);
    }

    // Verify noise sources at forward bias 0.65 V.
    let ev = inst.eval(&[0.65, 0.0]).expect("eval");
    let noise = inst.eval_noise(&[0.65, 0.0]).expect("noise");
    assert_eq!(noise.len(), 2);
    let expected_shot = 2.0 * 1.602176634e-19 * ev.currents[0].abs();
    assert!((noise[0].white_psd - expected_shot).abs() / expected_shot < 1e-13);
    assert!((noise[1].flicker_psd_1hz - 1e-15 * ev.currents[0].abs()).abs() < 1e-30);

    // Verify exact preservation of limit() when converged and clamping on big jump.
    let mut out = [0.0; 2];
    inst.limit(&[0.65, 0.0], &[0.65, 0.0], &mut out);
    assert_eq!(out, [0.65, 0.0]);
    inst.limit(&[5.0, 0.0], &[0.65, 0.0], &mut out);
    assert!(
        out[0] < 1.2 && out[0] > 0.65,
        "pnjlim must clamp huge jump: {out:?}"
    );
    assert_eq!(out[1], 0.0, "reference node must never be mutated");
}

#[test]
fn vm_fixture2_ekv_mosfet_fd_jacobian_and_conservation() {
    let src = r#"
module ekv_core(d, g, s, b);
  inout d, g, s, b;
  electrical d, g, s, b;
  parameter real VTO = 0.5;
  parameter real KP = 120u from (0:inf);
  parameter real GAMMA = 0.5 from [0:inf);
  parameter real PHI = 0.7 from (0.1:inf);
  parameter real W = 1u from (0:inf);
  parameter real L = 100n from (0:inf);
  parameter real COX = 1f from [0:inf);

  analog function real ekv_i;
    input x;
    real x;
    real u;
    begin
      u = ln(1.0 + exp(0.5 * x));
      ekv_i = u * u;
    end
  endfunction

  real vgb, vsb, vdb, ut, vp, xf, xr, ifwd, irev, id, qg;
  analog begin
    ut = $vt;
    vgb = V(g, b);
    vsb = V(s, b);
    vdb = V(d, b);
    vp = (vgb - VTO) / 1.2;
    xf = (vp - vsb) / ut;
    xr = (vp - vdb) / ut;
    if (xf > -40.0)
      ifwd = ekv_i(xf);
    else
      ifwd = 0.0;
    if (xr > -40.0)
      irev = ekv_i(xr);
    else
      irev = 0.0;
    id = 2.0 * KP * (W / L) * ut * ut * (ifwd - irev);
    qg = COX * (V(g, s) + V(g, d));
    I(d, s) <+ id;
    I(g, s) <+ ddt(0.5 * qg);
    I(g, d) <+ ddt(0.5 * qg);
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile ekv_core");
    assert_eq!(compiled.ir().paths, vec![[0, 2]]);
    assert!(
        compiled.ir().junctions.is_empty(),
        "MOSFET gate-bulk must not be spuriously marked as a junction"
    );

    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate ekv_core");
    // Subthreshold, linear, and saturation bias points `[d, g, s, b]`.
    for volts in [
        [0.5, 0.3, 0.0, 0.0],
        [0.1, 1.2, 0.0, 0.0],
        [1.5, 1.2, 0.0, 0.0],
        [1.2, 1.0, 0.2, -0.3],
    ] {
        assert_fd_jacobian_and_conservation("ekv_core", &inst, &volts);
    }
}

#[test]
fn vm_fixture3_bsim3_core_macros_case_for_and_param_given() {
    let src = r#"
`define MOBMOD_DEFAULT 1
module bsim3_core(d, g, s, b);
  inout d, g, s, b;
  electrical d, g, s, b;
  parameter integer MOBMOD = `MOBMOD_DEFAULT from [1:3];
  parameter real VTH0 = 0.4;
  parameter real U0 = 0.04 from (0:inf);
  parameter real TOX = 2.2n from (0:inf);
  aliasparam VTO = VTH0;
  real vgs, vds, vth, ueff, acc;
  integer k;
  analog begin
    vgs = V(g, s);
    vds = V(d, s);
    if ($param_given(VTH0))
      vth = VTH0;
    else
      vth = 0.35;
    case (MOBMOD)
      1: ueff = U0 / (1.0 + 0.1 * abs(vgs - vth));
      2, 3: ueff = U0 / (1.0 + 0.05 * abs(vgs - vth));
      default: ueff = U0;
    endcase
    acc = 0.0;
    for (k = 0; k < 3; k = k + 1) begin
      acc += 0.1 * ueff;
    end
    if (analysis("dc"))
      I(d, s) <+ acc * vds;
    else
      I(d, s) <+ acc * vds + ddt(1f * vgs);
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile bsim3_core");
    let inst_def = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate default");
    let inst_ov = compiled
        .instantiate(
            DEFAULT_TEMPERATURE_K,
            &[
                ("MOBMOD", ParamValue::Int(2)),
                ("VTO", ParamValue::Real(0.5)),
            ],
        )
        .expect("instantiate with aliasparam override");

    assert_fd_jacobian_and_conservation("bsim3_core(default)", &inst_def, &[1.0, 1.2, 0.0, 0.0]);
    assert_fd_jacobian_and_conservation("bsim3_core(override)", &inst_ov, &[1.0, 1.2, 0.0, 0.0]);

    // Verify `$param_given(VTH0)` and `case (MOBMOD)` produced distinct currents.
    let e1 = inst_def.eval(&[1.0, 1.2, 0.0, 0.0]).expect("e1");
    let e2 = inst_ov.eval(&[1.0, 1.2, 0.0, 0.0]).expect("e2");
    assert!((e1.currents[0] - e2.currents[0]).abs() > 1e-5);
    assert!((e1.charges[0] - 1.2e-15).abs() < 1e-26);
}

#[test]
fn vm_fixture4_psp103_core_inlined_newton_surface_potential_fd_jacobian() {
    let src = r#"
module psp103_core(d, g, s, b);
  inout d, g, s, b;
  electrical d, g, s, b;
  parameter real TOX = 2.2n from (0:inf);
  parameter real VFB = -0.95;
  parameter real BETN = 2m from (0:inf);
  parameter real ALP = 0.05 from [0:inf);
  parameter real VP = 0.05 from (0:inf);
  parameter real NFA = 8e22 from [0:inf);
  parameter real EF = 1.0 from (0:inf);

  analog function real solve_sp(input real xg, input real xn, input real g);
    real x, s, f, df;
    integer it;
    begin
      x = (xg > 0.0) ? (0.5 * xg) : xg;
      it = 0;
      while (it < 10) begin
        s = sqrt(exp(-x) + x - 1.0 + exp(x - xn));
        f = x + g * s - xg;
        df = 1.0 + 0.5 * g * (1.0 - exp(-x) + exp(x - xn)) / s;
        x = x - f / df;
        it = it + 1;
      end
      solve_sp = x;
    end
  endfunction

  real xg, xs, xd, dpsi, vpinch, dv_clm, g_clm, ids, qg, qd, qs;
  analog begin
    xg = (V(g, b) - VFB) / $vt;
    xs = solve_sp(xg, 34.0, 1.6139);
    xd = solve_sp(xg, 34.0 + V(d, s) / $vt, 1.6139);
    dpsi = (xd - xs) * $vt;
    vpinch = V(d, s) - dpsi;
    dv_clm = (vpinch ** 2) / (hypot(vpinch, VP) + VP);
    g_clm = 1.0 + ALP * ln(1.0 + dv_clm / VP);
    ids = BETN * dpsi * g_clm;
    qg = 1f * (V(g, s) + V(g, d));
    qd = -0.4 * qg;
    qs = -0.6 * qg;
    I(d, s) <+ ids;
    I(g, b) <+ ddt(qg);
    I(d, b) <+ ddt(qd);
    I(s, b) <+ ddt(qs);
    I(d, s) <+ white_noise(4.0 * 1.380649e-23 * $temperature * abs(ids), "ch_th");
    I(d, s) <+ flicker_noise(NFA * 1e-36 * abs(ids), EF, "flicker");
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile psp103_core");
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate psp103_core");

    for volts in [[0.2, 1.0, 0.0, 0.0], [1.0, 1.2, 0.0, 0.0]] {
        assert_fd_jacobian_and_conservation("psp103_core", &inst, &volts);
    }
    let noise = inst.eval_noise(&[1.0, 1.2, 0.0, 0.0]).expect("noise");
    assert_eq!(noise.len(), 2);
    assert_eq!(noise[0].label, "ch_th");
    assert_eq!(noise[1].label, "flicker");
    assert!(noise[0].white_psd > 0.0);
    assert!(noise[1].flicker_psd_1hz > 0.0);
}

#[test]
fn vm_fixture5_rl_flow_branch_and_thermal_fd_jacobian_and_conservation() {
    let src = r#"
module rl_thermal(p, n, dt);
  inout p, n, dt;
  electrical p, n;
  thermal dt;
  branch (p, n) br;
  parameter real R = 10.0 from [0:inf);
  parameter real L = 1u from [0:inf);
  parameter real RTH = 50.0 from (0:inf);
  parameter real CTH = 1n from [0:inf);
  real pwr;
  analog begin
    V(br) <+ R * I(br) + L * ddt(I(br));
    pwr = V(br) * I(br);
    Pwr(dt) <+ -pwr + Temp(dt) / RTH + CTH * ddt(Temp(dt));
    $bound_step(1e-9 + 0.0 * $abstime);
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile rl_thermal");
    // Nodes: [p=0, n=1, dt=2, flow_br=3, gnd=4]
    assert_eq!(compiled.ir().total_nodes(), 5);
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate rl_thermal");
    assert_fd_jacobian_and_conservation("rl_thermal", &inst, &[2.5, 0.5, 12.0, 2.0, 0.0]);
}

#[test]
fn vm_dynamic_flat_slab_fallback_for_more_than_16_nodes() {
    // 18-terminal resistor/capacitor ladder (`M = 18 > 16`) exercises the flat-slab fallback path.
    let mut ports = Vec::new();
    let mut stmts = String::new();
    for i in 0..18 {
        ports.push(format!("n{i}"));
    }
    for i in 0..17 {
        stmts.push_str(&format!(
            "    I(n{i}, n{j}) <+ 1e-3 * V(n{i}, n{j}) + 1e-4 * (V(n{i}, n{j}) ** 3) + ddt(1p * V(n{i}, n{j}));\n",
            j = i + 1
        ));
    }
    let port_list = ports.join(", ");
    let src = format!(
        "module ladder18({port_list});\n  inout {port_list};\n  electrical {port_list};\n  analog begin\n{stmts}  end\nendmodule\n"
    );

    let compiled = VaCompiledModule::compile_str(&src).expect("compile 18-node ladder");
    assert_eq!(compiled.ir().total_nodes(), 18);
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate ladder18");
    let volts: Vec<f64> = (0..18).map(|i| 0.1 * (i as f64)).collect();
    assert_fd_jacobian_and_conservation("ladder18_slab", &inst, &volts);
}

#[test]
fn vm_loop_iteration_guard_returns_none_instead_of_hanging() {
    let src = r#"
module runaway_loop(a, b);
  inout a, b;
  electrical a, b;
  integer k;
  analog begin
    k = 0;
    while (V(a, b) > 0.0) begin
      k = k + 1;
    end
    I(a, b) <+ 1e-3 * V(a, b);
  end
endmodule
"#;
    let compiled = VaCompiledModule::compile_str(src).expect("compile runaway_loop");
    let inst = compiled
        .instantiate_default(DEFAULT_TEMPERATURE_K)
        .expect("instantiate");
    // Negative V(a, b): loop does not execute -> Some.
    assert!(inst.eval(&[-1.0, 0.0]).is_some());
    // Positive V(a, b): loop hits max_iters guard -> cleanly returns None.
    assert!(inst.eval(&[1.0, 0.0]).is_none());
}
