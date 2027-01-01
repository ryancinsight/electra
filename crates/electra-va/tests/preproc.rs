//! Comprehensive preprocessor tests for `electra-va` (`#433` Phase 1a).

use std::collections::BTreeMap;

use electra_va::{
    DiagnosticKind, MemoryIncludeResolver, NoIncludes, PreprocOptions, preprocess, preprocess_str,
    strip_comments,
};

#[test]
fn object_and_function_macros_and_line_continuations() {
    let src = "\
`define SCALE 2.0
`define MUL(a, b) ((a) * (b))
`define POLY(x) \\
    (`SCALE * (x) + `MUL(x, x))
real y = `POLY(vgs + 1.0);
";
    let out = preprocess_str(src).expect("preprocess succeeds");
    assert!(
        out.contains("real y = (2.0 * (vgs + 1.0) + ((vgs + 1.0) * (vgs + 1.0)));"),
        "unexpected expansion: {out}"
    );
    // Line count preserved.
    assert_eq!(out.lines().count(), src.lines().count());
}

#[test]
fn macro_parameter_substitution_respects_token_boundaries_and_strings() {
    let src = "\
`define F(x) x + x_suffix + \"x\" + prefix_x
real r = `F(42.0);
";
    let out = preprocess_str(src).expect("preprocess succeeds");
    assert!(
        out.contains("real r = 42.0 + x_suffix + \"x\" + prefix_x;"),
        "unexpected boundary substitution: {out}"
    );
}

#[test]
fn macro_balanced_parens_in_arguments() {
    let src = "\
`define MAX2(a, b) ((a) > (b) ? (a) : (b))
real m = `MAX2(pow(x, 2), ln(1.0 + exp(y)));
";
    let out = preprocess_str(src).expect("preprocess succeeds");
    assert!(
        out.contains(
            "real m = ((pow(x, 2)) > (ln(1.0 + exp(y))) ? (pow(x, 2)) : (ln(1.0 + exp(y))));"
        ),
        "unexpected balanced-paren macro expansion: {out}"
    );
}

#[test]
fn nested_conditionals_ifdef_ifndef_elsif_else_undef() {
    let src = "\
`define A
`ifdef A
  `ifdef B
    int bad1 = 1;
  `elsif A
    `ifndef C
      real good1 = 1.0;
    `else
      int bad2 = 2;
    `endif
  `else
    int bad3 = 3;
  `endif
`endif
`undef A
`ifdef A
  int bad4 = 4;
`elsif B
  int bad5 = 5;
`else
  real good2 = 2.0;
`endif
";
    let out = preprocess_str(src).expect("preprocess succeeds");
    assert!(out.contains("real good1 = 1.0;"));
    assert!(out.contains("real good2 = 2.0;"));
    for bad in ["bad1", "bad2", "bad3", "bad4", "bad5"] {
        assert!(!out.contains(bad), "inactive branch leaked {bad}: {out}");
    }
}

#[test]
fn includes_via_memory_resolver_and_cycle_guard() {
    let resolver = MemoryIncludeResolver::new()
        .with_file(
            "constants.vams",
            "`define P_Q 1.602176634e-19\n`include <inner.vams>\n",
        )
        .with_file("inner.vams", "`define P_K 1.380649e-23\n");

    let src = "\
`include \"constants.vams\"
real vt = `P_K * 300.15 / `P_Q;
";
    let out = preprocess(src, &resolver, &PreprocOptions::default()).expect("include succeeds");
    assert!(out.contains("real vt = 1.380649e-23 * 300.15 / 1.602176634e-19;"));

    // NoIncludes rejects includes cleanly.
    let err = preprocess(src, &NoIncludes, &PreprocOptions::default()).unwrap_err();
    assert_eq!(err.kind, DiagnosticKind::Preprocessor);
    assert_eq!(err.line_col.unwrap().line, 1);

    // Circular include hits max_include_depth cleanly.
    let cyclic = MemoryIncludeResolver::new()
        .with_file("a.va", "`include \"b.va\"\n")
        .with_file("b.va", "`include \"a.va\"\n");
    let opts = PreprocOptions {
        max_include_depth: 4,
        ..PreprocOptions::default()
    };
    let err = preprocess("`include \"a.va\"\n", &cyclic, &opts).unwrap_err();
    assert_eq!(err.kind, DiagnosticKind::Preprocessor);
    assert!(err.message.contains("depth"), "unexpected error: {err}");
}

#[test]
fn macro_recursion_guard_catches_direct_and_mutual_cycles() {
    // Direct self-recursion
    let direct = "`define LOOP `LOOP\nreal x = `LOOP;\n";
    let err = preprocess_str(direct).unwrap_err();
    assert_eq!(err.kind, DiagnosticKind::Preprocessor);
    assert!(err.message.contains("recursive"), "got: {err}");

    // Mutual recursion
    let mutual = "`define A `B\n`define B `A\nreal x = `A;\n";
    let err = preprocess_str(mutual).unwrap_err();
    assert_eq!(err.kind, DiagnosticKind::Preprocessor);
    assert!(err.message.contains("recursive"), "got: {err}");
}

#[test]
fn comment_stripping_preserves_line_numbers_and_string_literals() {
    let src = "\
// header comment
real a = 1.0; /* multi-line
   block
   comment */ real b = 2.0;
string s = \"keep // and /* inside */ string\";
";
    let stripped = strip_comments(src).expect("strip comments");
    assert_eq!(stripped.lines().count(), src.lines().count());
    let lines: Vec<&str> = stripped.lines().collect();
    assert_eq!(lines[0].trim(), "");
    assert!(lines[1].contains("real a = 1.0;"));
    assert!(lines[3].contains("real b = 2.0;"));
    assert!(lines[4].contains("\"keep // and /* inside */ string\""));

    // Unterminated block comment reports line/col.
    let bad = "real ok = 1.0;\n/* unterminated\nstill going";
    let err = strip_comments(bad).unwrap_err();
    assert_eq!(err.kind, DiagnosticKind::Preprocessor);
    assert_eq!(err.line_col.unwrap().line, 2);
}

#[test]
fn malformed_conditionals_and_initial_defines() {
    let mut initial = BTreeMap::new();
    initial.insert("ENABLE_NOISE".to_owned(), "1".to_owned());
    let opts = PreprocOptions {
        initial_defines: initial,
        file_name: "model.va".to_owned(),
        ..PreprocOptions::default()
    };
    let out = preprocess(
        "`ifdef ENABLE_NOISE\nreal n = `ENABLE_NOISE;\n`endif\n",
        &NoIncludes,
        &opts,
    )
    .unwrap();
    assert!(out.contains("real n = 1;"));

    // Unmatched `else
    let err = preprocess_str("`else\n").unwrap_err();
    assert_eq!(err.kind, DiagnosticKind::Preprocessor);
    assert_eq!(err.line_col.unwrap().line, 1);

    // Unclosed `ifdef
    let err = preprocess_str("`ifdef FOO\nreal x = 1.0;\n").unwrap_err();
    assert_eq!(err.kind, DiagnosticKind::Preprocessor);
    assert_eq!(err.line_col.unwrap().line, 1);

    // Duplicate `else
    let err = preprocess_str("`ifdef FOO\n`else\n`else\n`endif\n").unwrap_err();
    assert_eq!(err.kind, DiagnosticKind::Preprocessor);
    assert_eq!(err.line_col.unwrap().line, 3);
}

#[test]
fn multiline_macro_invocations_empty_args_and_lexical_param_substitution() {
    // 1. Multiline function-like macro invocation preserves line numbers.
    let multiline = "\
`define ADD(a, b) ((a) + (b))
real x = `ADD(
    1.0,
    2.0
);
real after = 3.0;
";
    let out = preprocess_str(multiline).expect("multiline macro invocation succeeds");
    assert!(out.contains("real x = ((1.0) + (2.0));"), "got: {out}");
    assert_eq!(out.lines().count(), multiline.lines().count());
    let after_line = out
        .lines()
        .enumerate()
        .find(|(_, l)| l.contains("real after"))
        .map(|(i, _)| i + 1)
        .expect("after line present");
    assert_eq!(after_line, 6);

    // 2. Parameter names matching numeric exponent `e`, SPICE scale `u`/`m`, `$vt`, or `` `FOO ``
    //    must NOT corrupt numeric literals, system functions, or nested macro names.
    let lex_src = "\
`define INNER 7.0
`define SCALE(e, u, vt, INNER) (1.0e-3 * e + 10u * u + $vt * vt + `INNER + INNER)
real r = `SCALE(2.0, 3.0, 4.0, 5.0);
";
    let out_lex = preprocess_str(lex_src).expect("lexical-aware substitution succeeds");
    assert!(
        out_lex.contains("(1.0e-3 * 2.0 + 10u * 3.0 + $vt * 4.0 + 7.0 + 5.0)"),
        "unexpected substitution: {out_lex}"
    );

    // 3. Single-parameter macro with empty argument `` `OPT() `` vs zero-parameter `` `ZERO() ``.
    let empty_arg = "\
`define OPT(x) x
`define ZERO() 42
real y = 1.0 `OPT() + `ZERO();
";
    let out_empty = preprocess_str(empty_arg).expect("empty single arg succeeds");
    assert!(
        out_empty.contains("real y = 1.0  + 42;"),
        "got: {out_empty}"
    );

    // 4. Backslash line continuation followed by comment/spaces still joins cleanly.
    let cont_src = "\
`define SUM(a, b) \\ // trailing comment after continuation
    ((a) + (b))
real z = `SUM(1, 2);
";
    let out_cont = preprocess_str(cont_src).expect("commented continuation succeeds");
    assert!(
        out_cont.contains("real z = ((1) + (2));"),
        "got: {out_cont}"
    );
}
