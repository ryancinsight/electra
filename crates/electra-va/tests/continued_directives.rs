//! Physical line accounting and strings across logical directives (#559).
use electra_va::{ParamValue, VaCompiledModule, parse_str, preprocess_str, strip_comments};
#[test]
fn escaped_quote_survives_splicing() {
    for tail in ["bc", "bc//d", "bc/* hi */d"] {
        let src = format!(
            r#"`define MSG "a\\
"{tail}\
def"
module m; parameter string s=`MSG; endmodule"#
        );
        let m = VaCompiledModule::compile_str(&src).unwrap();
        assert_eq!(
            m.ir().params[0].default,
            ParamValue::Str(format!("a\"{tail}def"))
        );
    }
}
#[test]
fn comments_at_end_keep_physical_lines() {
    for end in ["", "\n"] {
        let src = format!("`define X 1 /* a\nb */{end}");
        for out in [strip_comments(&src).unwrap(), preprocess_str(&src).unwrap()] {
            assert_eq!(out.matches('\n').count(), src.matches('\n').count());
        }
    }
}
#[test]
fn leading_whitespace_does_not_hide_directives() {
    for ch in ['\x0c', '\x0b', '\u{2003}'] {
        let src = format!("{ch}`define X /*a\nb*/ 2\nmodule m; parameter integer x=`X; endmodule");
        parse_str(&src).unwrap();
    }
}
#[test]
fn multi_line_call_preserves_nesting_and_line_count() {
    let src = format!(
        "`define F(a) (a)\n`F\n{}(foo(\")\",\n(3))) + `F\n(2)\n",
        "\n".repeat(32768)
    );
    let out = preprocess_str(&src).unwrap();
    assert_eq!(src.matches('\n').count(), out.matches('\n').count());
    assert_eq!(
        out.split_whitespace().collect::<String>(),
        r#"(foo(")",(3)))+(2)"#
    );
}
