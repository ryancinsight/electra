//! Comprehensive lexer tests for `electra-va` (`#433` Phase 1a).

use electra_va::{DiagnosticKind, SourceMap, TokenKind, lex, lex_with_map};

#[test]
fn spice_scale_suffixes_and_numeric_formats() {
    let src = "1T 2.5G 3M 4k 5K 6m 7u 8.5n 9p 10f 11a 1_000 0x1A 1.25e-3 .5";
    let tokens = lex(src).expect("lex numeric literals");
    let kinds: Vec<&TokenKind> = tokens.iter().map(|t| &t.kind).collect();

    let expected_reals = [
        1e12, 2.5e9, 3e6, 4e3, 5e3, 6e-3, 7e-6, 8.5e-9, 9e-12, 10e-15, 11e-18,
    ];
    for (idx, &exp) in expected_reals.iter().enumerate() {
        match kinds[idx] {
            TokenKind::RealLit(v) => {
                assert!(
                    (*v - exp).abs() <= 1e-12 * exp.abs(),
                    "idx={idx}: got {v}, expected {exp}"
                );
            }
            other => panic!("expected RealLit at idx={idx}, got {other:?}"),
        }
    }
    assert_eq!(kinds[11], &TokenKind::IntLit(1000));
    assert_eq!(kinds[12], &TokenKind::IntLit(0x1A));
    assert_eq!(kinds[13], &TokenKind::RealLit(1.25e-3));
    assert_eq!(kinds[14], &TokenKind::RealLit(0.5));
    assert_eq!(kinds[15], &TokenKind::Eof);
}

#[test]
fn attributes_system_functions_and_operators() {
    let src = r#"
(* desc="Drain current", units="A" *)
I(d, s) <+ $mfactor * ($param_given(VFB) ? $vt($temperature) : $limit(V(d, s), "pnjlim")) + $abstime;
a ** b && c || !d == e != f <= g >= h += 1;
"#;
    let tokens = lex(src).expect("lex rich VA snippet");
    let kinds: Vec<&TokenKind> = tokens.iter().map(|t| &t.kind).collect();

    assert!(kinds.contains(&&TokenKind::AttrStart));
    assert!(kinds.contains(&&TokenKind::AttrEnd));
    assert!(kinds.contains(&&TokenKind::Contribute));
    assert!(kinds.contains(&&TokenKind::SysIdent("mfactor".to_owned())));
    assert!(kinds.contains(&&TokenKind::SysIdent("param_given".to_owned())));
    assert!(kinds.contains(&&TokenKind::SysIdent("vt".to_owned())));
    assert!(kinds.contains(&&TokenKind::SysIdent("temperature".to_owned())));
    assert!(kinds.contains(&&TokenKind::SysIdent("limit".to_owned())));
    assert!(kinds.contains(&&TokenKind::SysIdent("abstime".to_owned())));
    assert!(kinds.contains(&&TokenKind::Question));
    assert!(kinds.contains(&&TokenKind::Colon));
    assert!(kinds.contains(&&TokenKind::StarStar));
    assert!(kinds.contains(&&TokenKind::AmpAmp));
    assert!(kinds.contains(&&TokenKind::PipePipe));
    assert!(kinds.contains(&&TokenKind::EqEq));
    assert!(kinds.contains(&&TokenKind::BangEq));
    assert!(kinds.contains(&&TokenKind::Le));
    assert!(kinds.contains(&&TokenKind::Ge));
    assert!(kinds.contains(&&TokenKind::PlusEq));
}

#[test]
fn lexer_error_spans_and_diagnostics() {
    let cases = [
        ("real x = 1.5z;", 1, 10, "unknown numeric scale suffix"),
        ("real x = 1e+;", 1, 10, "expected exponent digits"),
        ("real x = \"unterminated\n;", 1, 10, "unterminated string"),
        ("real x = $;", 1, 10, "expected system function identifier"),
        ("real x = @;", 1, 10, "unexpected character"),
        (
            "real x = 1;\n/* unclosed",
            2,
            1,
            "unterminated block comment",
        ),
    ];
    for (src, exp_line, exp_col, msg_part) in cases {
        let map = SourceMap::new("err.va", src);
        let err = lex_with_map(src, &map).expect_err(&format!("expected error for `{src}`"));
        assert_eq!(err.kind, DiagnosticKind::Lexer);
        let lc = err.line_col.expect("resolved line_col");
        assert_eq!(
            (lc.line, lc.col),
            (exp_line, exp_col),
            "span mismatch for `{src}`: got {lc}, err={err}"
        );
        assert!(
            err.message.contains(msg_part),
            "expected `{msg_part}` in `{}`",
            err.message
        );
        let rendered = err.format_with_source(src);
        assert!(rendered.contains("err.va:"), "rendered={rendered}");
        assert!(rendered.contains('^'), "rendered={rendered}");
    }
}

#[test]
fn non_ascii_escape_in_string_literal_does_not_panic() {
    let toks = lex("string s = \"\\é\";").expect("non-ASCII escape should lex cleanly");
    assert!(matches!(&toks[3].kind, TokenKind::StringLit(s) if s == "é"));
}

#[test]
fn r20_6_and_r20_7_hex_trailing_ident_and_overflowing_reals_rejected() {
    // R20-6: stray trailing identifier characters on hex literals are rejected.
    for bad_hex in ["0x1g", "0x10foo", "0Xff_z", "0xZ"] {
        let err = lex(bad_hex).unwrap_err();
        assert_eq!(err.kind, DiagnosticKind::Lexer, "bad_hex={bad_hex}");
    }

    // R20-7: overflowing non-finite real literals (plain scientific and scaled) are rejected.
    for bad_real in ["1e400", "9.9e308", "1e305T", "1e308K"] {
        let err = lex(bad_real).unwrap_err();
        assert_eq!(err.kind, DiagnosticKind::Lexer, "bad_real={bad_real}");
    }
}
