//! Public progress and expression semantics (#524, #525).
use electra_va::{
    DiagnosticKind, SourceMap, TokenKind, VaCompiledModule, format_source_file, lex, parse_str,
    parse_tokens, preprocess_str,
};

#[test]
fn one_terminal_eof_is_required() {
    let map = SourceMap::new("input", ";");
    let t = lex(";").unwrap();
    for bad in [
        &[][..],
        &[t[1].clone(), t[0].clone()],
        &[t[1].clone(), t[1].clone()],
    ] {
        let e = parse_tokens(bad, &map, ";").unwrap_err();
        assert_eq!(e.kind, DiagnosticKind::Parser);
        assert_eq!(e.file.as_deref(), Some("input"));
    }
    assert!(parse_tokens(&t, &map, ";").unwrap().items.is_empty());
    assert!(parse_str("").unwrap().items.is_empty());
    let unicode = parse_str(r#"module m; parameter string name="\é"; endmodule"#).unwrap();
    assert!(format_source_file(&unicode).contains("\"é\""));
}
#[test]
fn missing_eof_cannot_stall_advancement() {
    assert!(parse_tokens(&lex(";").unwrap()[..1], &SourceMap::new("input", ";"), ";").is_err());
}
#[test]
fn power_grouping() {
    for (expr, want) in [
        ("-2 ** 2", 4.),
        ("2 ** 3 ** 2", 64.),
        ("-2.0 ** 2.0", 4.),
        ("2.0 ** 3.0 ** 2.0", 64.),
        ("-(2.0 ** 2.0)", -4.),
        ("2.0 ** (3.0 ** 2.0)", 512.),
        ("2.0 ** -2.0", 0.25),
    ] {
        for term in [expr, "gain"] {
            let src = format!(
                "module m(p,n); inout p,n; electrical p,n; parameter real gain={expr}; analog I(p,n)<+({term})*V(p,n); endmodule"
            );
            for text in [&src, &format_source_file(&parse_str(&src).unwrap())] {
                let inst = VaCompiledModule::compile_str(text)
                    .unwrap()
                    .instantiate_default(300.)
                    .unwrap();
                let r = inst.eval(&[1., 0.]).unwrap();
                assert_eq!(r.currents, [want, -want], "{text}");
                assert_eq!(r.conductance, [want, -want, -want, want], "{text}");
            }
        }
    }
}
#[test]
fn decimal_scaling() {
    for bad in [
        "1e999",
        "1.0e-999",
        "2e-324",
        "1.7976931348623159e308",
        &format!("1{}T", "0".repeat(297)),
    ] {
        assert_eq!(lex(bad).unwrap_err().kind, DiagnosticKind::Lexer, "{bad}");
    }
    for (src, want) in [
        ("0e-999", 0.),
        ("5e-324", f64::from_bits(1)),
        ("1.7976931348623157e308", f64::MAX),
        ("3n", 3e-9),
        (&format!("1{}a", "0".repeat(310)), 1e292),
    ] {
        assert_eq!(lex(src).unwrap()[0].kind, TokenKind::RealLit(want), "{src}");
    }
}
#[test]
fn syntax_cannot_disappear() {
    for bad in [
        "`define ADD(x,x) (x+x)\nmodule m; parameter real a=`ADD(1,5); endmodule",
        "module m; analog case(x) default: x=1; default: x=2; endcase endmodule",
        "module m; analog begin (* keep=1 *) x=1; end endmodule",
        "module m; (* keep=1 *) electrical n; endmodule",
        "module m); endmodule",
        "discipline d; potential Voltage; potential Temperature; enddiscipline",
        "module m; analog function real f; input x; output x; begin f=x; end endfunction endmodule",
        "module m; analog function real f; input x; real x=3; begin f=x; end endfunction endmodule",
        "module m; analog function real f; input x; (* keep=1 *) begin f=x; end endfunction endmodule",
    ] {
        assert!(parse_str(bad).is_err(), "{bad}");
    }
    let macros=preprocess_str("`define ADD(m) 1m + m\n`define EXP(e) 1e-3 + e\n`define KEEP(foo) foo$bar + foo\n`ADD(2)\n`EXP(2)\n`KEEP(2)").unwrap();
    for expected in ["1m + 2", "1e-3 + 2", "foo$bar + 2"] {
        assert!(macros.contains(expected), "{macros}");
    }
    let text = "module m; analog begin for($display(1);1;$display(2)) begin end end endmodule";
    let formatted = format_source_file(&parse_str(text).unwrap());
    assert_eq!(formatted.matches("$display").count(), 2);
    assert_eq!(
        format_source_file(&parse_str(&formatted).unwrap()),
        formatted
    );
}

#[test]
fn deep_inputs_are_diagnostics() {
    for text in [
        format!(
            "module m; parameter real r={}1{}; endmodule",
            "(".repeat(4096),
            ")".repeat(4096)
        ),
        format!(
            "module m; parameter real r={}1; endmodule",
            "-".repeat(4096)
        ),
        format!(
            "module m; parameter real r={}1; endmodule",
            "1+".repeat(32768)
        ),
        format!(
            "module m; analog {} ; {} endmodule",
            "begin ".repeat(4096),
            "end ".repeat(4096)
        ),
    ] {
        let e = parse_str(&text).unwrap_err();
        assert_eq!(e.kind, DiagnosticKind::Parser);
        assert!(e.message.contains("nesting"), "{e}");
    }
}

#[test]
fn canonical_depth_bound_includes_left_chains_and_call_operands() {
    for expr in ["1+".repeat(64) + "1", "-".repeat(64) + "1"] {
        let text = format!("module m; parameter real r={expr}; endmodule");
        let canonical = format_source_file(&parse_str(&text).unwrap());
        let parsed = parse_str(&canonical).unwrap();
        assert_eq!(format_source_file(&parsed), canonical);
        let over = format!("module m; parameter real r=max({expr},0); endmodule");
        assert!(parse_str(&over).is_err());
    }
}

#[test]
fn function_formals_resolve_independently_of_order() {
    let module = |header: &str| {
        format!("module m; analog function real f{header} begin f=x; end endfunction endmodule")
    };
    for bad in [
        "; real x=3; input x;",
        "; input x; real x=3;",
        "; input real x; integer x;",
        "(input real x); integer x;",
        "; integer x; input real x;",
        "; input x; real x; integer x;",
    ] {
        assert!(parse_str(&module(bad)).is_err(), "{bad}");
    }
    assert!(parse_str("module m; analog (* *) x=1; endmodule").is_err());
    let expected = format_source_file(&parse_str(&module("(input real x);")).unwrap());
    for form in [
        "; input x; real x;",
        "; real x; input x;",
        "(x); input x; real x;",
    ] {
        let text = format_source_file(&parse_str(&module(form)).unwrap());
        assert_eq!(text, expected);
        assert_eq!(format_source_file(&parse_str(&text).unwrap()), text);
    }
}
