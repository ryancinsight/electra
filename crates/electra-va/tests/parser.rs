//! Parser, AST round-trip, operator-precedence, and span-accurate negative diagnostic tests on
//! realistic compact-model Verilog-A fixtures (Diode, EKV, BSIM3-core, PSP103-core, RL flow branch).

use electra_va::ast::{
    BinaryOp, BoundKind, Expr, ExprKind, ModuleDecl, SourceFile, Stmt, TopItem, UnaryOp,
};
use electra_va::{
    DiagnosticKind, MemoryIncludeResolver, PreprocOptions, Span, format_source_file, parse_str,
    parse_with_includes,
};

#[path = "parser/round_trip.rs"]
mod round_trip;
use round_trip::assert_round_trip;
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
fn fixture1_diode_with_disciplines_bounds_noise_and_round_trip() {
    let resolver = MemoryIncludeResolver::new().with_file("disciplines.vams", DISCIPLINES_HEADER);
    let src = r#"
`include "disciplines.vams"

(* desc="PN Junction Diode" *)
module diode_va(a, c);
  inout a, c;
  electrical a, c;
  (* desc="Saturation current", units="A" *)
  parameter real IS = 1e-14 from (0:inf);
  parameter real N  = 1.0 from (0:inf) exclude 0;
  parameter real RS = 0.0 from [0:inf);
  parameter real CJO = 1p from [0:inf);
  parameter real KF = 1e-15 from [0:inf);
  parameter real AF = 1.0 from (0:inf);
  real vd, vt, id, qd;
  analog begin
    vt = $vt($temperature);
    vd = $limit(V(a, c), "pnjlim", vt, 0.7);
    id = IS * (limexp(vd / (N * vt)) - 1.0);
    qd = CJO * vd;
    I(a, c) <+ $mfactor * (id + ddt(qd));
    I(a, c) <+ white_noise(2.0 * 1.602176634e-19 * abs(id), "shot");
    I(a, c) <+ flicker_noise(KF * pow(abs(id), AF), 1.0, "flicker");
  end
endmodule
"#;
    let ast = parse_with_includes(src, &resolver, &PreprocOptions::default())
        .expect("parse diode fixture");
    assert_eq!(ast.items.len(), 4); // 2 natures, 1 discipline, 1 module
    let TopItem::Module(m) = &ast.items[3] else {
        panic!("expected module");
    };
    assert_eq!(m.name, "diode_va");
    assert_eq!(m.ports, vec!["a", "c"]);
    assert_eq!(m.params.len(), 6);
    assert_eq!(m.params[1].bounds.len(), 2);
    assert_eq!(m.params[1].bounds[0].kind, BoundKind::From);
    assert_eq!(m.params[1].bounds[1].kind, BoundKind::Exclude);
    assert_round_trip("diode_va", ast);
}

#[test]
fn fixture2_ekv_mosfet_with_analog_function_and_round_trip() {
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

  analog function real ekv_i;
    input x;
    real x;
    real u;
    begin
      u = ln(1.0 + exp(0.5 * x));
      ekv_i = u * u;
    end
  endfunction

  real vgb, vsb, vdb, ut, vp, xf, xr, ifwd, irev, id;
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
    irev = ekv_i(xr);
    id = 2.0 * KP * (W / L) * ut * ut * (ifwd - irev);
    I(d, s) <+ id;
  end
endmodule
"#;
    let ast = parse_str(src).expect("parse EKV fixture");
    let TopItem::Module(m) = &ast.items[0] else {
        panic!("expected module");
    };
    assert_eq!(m.functions.len(), 1);
    assert_eq!(m.functions[0].name, "ekv_i");
    assert_round_trip("ekv_core", ast);
}

#[test]
fn fixture3_bsim3_core_with_macros_case_for_and_analysis() {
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
      1: ueff = U0 / (1.0 + 0.1 * vgs);
      2, 3: ueff = U0 / (1.0 + 0.05 * vgs);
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
    let ast = parse_str(src).expect("parse BSIM3 fixture");
    let TopItem::Module(m) = &ast.items[0] else {
        panic!("expected module");
    };
    assert_eq!(m.aliases.len(), 1);
    assert_eq!(m.aliases[0].alias, "VTO");
    assert_eq!(m.aliases[0].target, "VTH0");
    assert_round_trip("bsim3_core", ast);
}

#[test]
fn fixture4_psp103_core_surface_potential_and_noise() {
    let src = r#"
module psp103_core(d, g, s, b);
  inout d, g, s, b;
  electrical d, g, s, b;
  parameter real TOX = 2.2n from (0:inf);
  parameter real VFB = -0.95;
  parameter real BETN = 2m from (0:inf);
  parameter real MUE = 0.5 from [0:inf);
  parameter real THEMU = 1.5 from [0:inf);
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
      while (it < 8) begin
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
    let ast = parse_str(src).expect("parse PSP103 fixture");
    assert_round_trip("psp103_core", ast);
}

#[test]
fn fixture5_rl_flow_branch_and_thermal_discipline() {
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
    let ast = parse_str(src).expect("parse RL flow-branch fixture");
    let TopItem::Module(m) = &ast.items[0] else {
        panic!("expected module");
    };
    assert_eq!(m.branches.len(), 1);
    assert_eq!(m.branches[0].name, "br");
    assert_eq!(m.branches[0].pos, "p");
    assert_eq!(m.branches[0].neg.as_deref(), Some("n"));
    assert_eq!(m.nets.len(), 2);
    assert_eq!(m.nets[1].discipline, "thermal");
    assert_round_trip("rl_thermal", ast);
}

#[test]
fn pratt_operator_precedence_and_associativity() {
    let src = "\
module prec(a, b);
  inout a, b;
  electrical a, b;
  real r1, r2, r3;
  analog begin
    r1 = -2.0 ** 3.0 ** 2.0;
    r2 = 1.0 + 2.0 * 3.0;
    r3 = a ? b : c ? d : e;
  end
endmodule
";
    let ast = parse_str(src).expect("parse precedence");
    let TopItem::Module(m) = &ast.items[0] else {
        panic!("expected module");
    };
    let Stmt::Block { stmts, .. } = &m.analog_blocks[0] else {
        panic!("expected block");
    };

    // Verilog-AMS §4.2.2 requires ((-2.0) ** 3.0) ** 2.0.
    let Stmt::Assign { value: outer, .. } = &stmts[0] else {
        panic!("expected assignment")
    };
    let ExprKind::Binary {
        op: BinaryOp::Pow,
        lhs: inner,
        ..
    } = &outer.kind
    else {
        panic!("expected outer power")
    };
    let ExprKind::Binary {
        op: BinaryOp::Pow,
        lhs: base,
        ..
    } = &inner.kind
    else {
        panic!("expected inner power")
    };
    assert!(matches!(
        base.kind,
        ExprKind::Unary {
            op: UnaryOp::Neg,
            ..
        }
    ));

    // r2 = 1.0 + (2.0 * 3.0)
    let Stmt::Assign { value: e2, .. } = &stmts[1] else {
        panic!("expected assign");
    };
    assert!(matches!(
        &e2.kind,
        ExprKind::Binary {
            op: BinaryOp::Add,
            rhs,
            ..
        } if matches!(rhs.kind, ExprKind::Binary { op: BinaryOp::Mul, .. })
    ));

    // r3 = a ? b : (c ? d : e)
    let Stmt::Assign { value: e3, .. } = &stmts[2] else {
        panic!("expected assign");
    };
    assert!(matches!(
        &e3.kind,
        ExprKind::Ternary { else_expr, .. }
            if matches!(else_expr.kind, ExprKind::Ternary { .. })
    ));
}

#[test]
fn parser_negative_diagnostics_have_accurate_line_and_column() {
    let bad_cases = [
        (
            "module m(a);\n  inout a;\n  analog begin\n    x = 1.0\n  end\nendmodule\n",
            5,
            "expected `;`",
        ),
        (
            "module m(a);\n  inout a;\n  analog begin\n    (a + b) <+ 1.0;\n  end\nendmodule\n",
            4,
            "branch access",
        ),
        (
            "module m(a);\n  parameter real X = 1.0 from 0;\nendmodule\n",
            2,
            "starting `from` range interval",
        ),
        (
            "module m(a);\n  analog begin\n    I(a) <+ 1.0;\n",
            4,
            "expected `end`",
        ),
    ];

    for (src, exp_line, expected_msg) in bad_cases {
        let err = parse_str(src).expect_err(&format!("expected parse failure for:\n{src}"));
        assert_eq!(err.kind, DiagnosticKind::Parser);
        let lc = err.line_col.expect("diagnostic must carry line_col");
        assert_eq!(
            lc.line, exp_line,
            "wrong error line for `{expected_msg}`: got {lc}, err={err}"
        );
        assert!(
            err.message.contains(expected_msg),
            "expected `{expected_msg}` in `{}`",
            err.message
        );
        let rendered = err.format_with_source(src);
        assert!(rendered.contains('^'), "rendered={rendered}");
    }
}

#[test]
fn parser_regressions_exclude_roundtrip_classic_analog_fn_and_stray_rparen() {
    // 1. Single-value `exclude -1.0` and parenthesized `exclude (-1.0)` round-trip identically,
    //    while interval `exclude (-1.0:1.0)` still parses as a range interval.
    let exc_src = "\
module m;
  parameter real a = 2.0 exclude -1.0;
  parameter real b = 2.0 exclude (-1.0);
  parameter real c = 2.0 exclude (-1.0:1.0);
endmodule
";
    let ast1 = parse_str(exc_src).expect("parse exclude forms");
    let formatted = format_source_file(&ast1);
    let ast2 =
        parse_str(&formatted).unwrap_or_else(|e| panic!("round-trip failed ({e}):\n{formatted}"));
    let TopItem::Module(m) = &ast2.items[0] else {
        panic!("expected module");
    };
    assert!(m.params[0].bounds[0].is_single);
    assert!(m.params[1].bounds[0].is_single);
    assert!(!m.params[2].bounds[0].is_single);

    // 2. Classic + mixed `analog function` parameter declarations (`input real x, eps;` and
    //    header `(x, eps); input x, eps; real x, eps;`) parse without error or duplication.
    let fn_src = "\
module m;
  analog function real hyp1(x, eps);
    input real x, eps;
    hyp1 = 0.5 * (x + sqrt(x*x + eps*eps));
  endfunction
  analog function real hyp2(x, eps);
    input x, eps;
    real x, eps;
    hyp2 = 0.5 * (x + sqrt(x*x + eps*eps));
  endfunction
endmodule
";
    let fn_ast = parse_str(fn_src).expect("parse classic/mixed analog functions");
    let TopItem::Module(fm) = &fn_ast.items[0] else {
        panic!("expected module");
    };
    assert_eq!(fm.functions[0].params.len(), 2);
    assert_eq!(fm.functions[1].params.len(), 2);

    // 3. `for` loop with non-assignment init/step preserves init/step through round-trip.
    let for_src = "\
module m;
  integer i;
  analog begin
    for ($strobe(\"init\"); i < 2; i = i + 1)
      ;
  end
endmodule
";
    let for_ast = parse_str(for_src).expect("parse for with ExprStmt init");
    let for_fmt = format_source_file(&for_ast);
    assert!(for_fmt.contains("$strobe(\"init\")"), "formatted={for_fmt}");
    let _ = parse_str(&for_fmt).expect("round-trip for loop");

    // 4. Stray `)` without matching `(` on module or analog function is rejected.
    assert!(parse_str("module bad ); endmodule\n").is_err());
    assert!(
        parse_str("module m; analog function real f ); f = 1.0; endfunction endmodule\n").is_err()
    );
}

#[test]
fn r20_8_9_11_empty_or_no_eof_tokens_block_var_attrs_and_analog_fn_param_migration() {
    use electra_va::ast::{PortDirection, VarType};
    use electra_va::lexer::{Token, TokenKind};
    use electra_va::parser::parse_tokens;
    use electra_va::span::{SourceMap, Span};

    // R20-8: empty token slice must not panic; missing trailing Eof must not loop forever.
    let map = SourceMap::new("empty.va", "");
    assert!(parse_tokens(&[], &map, "").is_err());

    let no_eof = vec![Token {
        kind: TokenKind::Module,
        span: Span::new(0, 6),
    }];
    let map2 = SourceMap::new("no_eof.va", "module");
    assert!(parse_tokens(&no_eof, &map2, "module").is_err());

    // R20-9: (* ... *) attributes on block-local variables in parse_block.
    let blk_src = "\
module m(a, b);
  inout a, b;
  electrical a, b;
  analog begin : main
    (* desc = \"temp real\" *) real t;
    (* units = \"1\" *) integer n;
    t = 1.0;
    I(a, b) <+ t * n;
  end
endmodule
";
    let blk_ast = parse_str(blk_src).expect("block-local var attributes parse");
    let TopItem::Module(bm) = &blk_ast.items[0] else {
        panic!("expected module");
    };
    let Stmt::Block { vars, stmts, .. } = &bm.analog_blocks[0] else {
        panic!("expected block");
    };
    assert_eq!(vars.len(), 2);
    assert_eq!(vars[0].attributes.len(), 1);
    assert_eq!(vars[0].attributes[0].name, "desc");
    assert_eq!(vars[1].attributes.len(), 1);
    assert_eq!(vars[1].attributes[0].name, "units");
    assert_eq!(stmts.len(), 2);

    // R20-11: type-before-direction in analog function migrates prior vars into params,
    // preserving VarType without duplication.
    let fn_src = "\
module m;
  analog function real f;
    integer k;
    real x, tmp;
    input k, x;
    begin
      tmp = x * k;
      f = tmp;
    end
  endfunction
endmodule
";
    let fn_ast = parse_str(fn_src).expect("type-before-direction analog function parses");
    let TopItem::Module(fm) = &fn_ast.items[0] else {
        panic!("expected module");
    };
    let f = &fm.functions[0];
    assert_eq!(f.params.len(), 2);
    assert_eq!(f.params[0].name, "k");
    assert_eq!(f.params[0].direction, PortDirection::Input);
    assert_eq!(f.params[0].ty, VarType::Integer);
    assert_eq!(f.params[1].name, "x");
    assert_eq!(f.params[1].direction, PortDirection::Input);
    assert_eq!(f.params[1].ty, VarType::Real);
    assert_eq!(f.vars.len(), 1);
    assert_eq!(f.vars[0].decls.len(), 1);
    assert_eq!(f.vars[0].decls[0].name, "tmp");
}
