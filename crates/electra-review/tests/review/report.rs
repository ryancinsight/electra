//! Accepted findings, the formats and the command line.

use crate::sheet::Sheet;
use electra_review::{Conditions, Level, RULES, find, review};
use std::process::Command;

const C0805: &str = "Capacitor_SMD:C_0805_2012Metric";

fn risky() -> Sheet {
    Sheet::default().two("C1", "10uF 6V3", C0805, ["+12V", "GND"])
}

fn written(write: impl FnOnce(&mut Vec<u8>) -> std::io::Result<()>) -> String {
    let mut out = Vec::new();
    write(&mut out).unwrap();
    String::from_utf8(out).unwrap()
}

#[test]
fn rules_have_names_and_reasons() {
    for (at, rule) in RULES.iter().enumerate() {
        assert!(std::ptr::eq(find(rule.id).unwrap(), *rule));
        assert!(RULES[..at].iter().all(|other| other.id != rule.id));
        assert!(
            rule.id
                .bytes()
                .all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'-')
        );
        assert!(rule.title.ends_with('.') && !rule.keep.is_empty() && !rule.risks.is_empty());
    }
}

#[test]
fn a_finding_can_be_accepted_with_a_reason() {
    let design = risky().design();
    let accept = "accept capacitor-voltage C1: bench supply, 5 V in use";
    let conditions: Conditions = accept.parse().unwrap();
    let report = review(&design, &conditions);
    assert!(
        report
            .findings
            .iter()
            .all(|f| f.rule != "capacitor-voltage")
    );
    assert_eq!(report.accepted[0].reason, "bench supply, 5 V in use");
    assert!(!report.accepted[0].in_schematic);
    // Another part does not accept it.
    let other: Conditions = "accept capacitor-voltage C2: x".parse().unwrap();
    assert_eq!(review(&design, &other).worst(), Some(Level::Error));

    let fields = [
        ("Footprint", C0805),
        ("Electra.Accept", "odd-value: a; capacitor-voltage: tested"),
    ];
    let pins = [("1", "~", "+12V"), ("2", "~", "GND")];
    let field = Sheet::default()
        .part("C1", "10uF 6V3", &fields, &pins)
        .design();
    let report = review(&field, &Conditions::default());
    assert_eq!(
        (
            report.accepted[0].reason.as_str(),
            report.accepted[0].in_schematic
        ),
        ("tested", true)
    );
}

#[test]
fn a_net_that_is_not_there_is_named() {
    let conditions: Conditions = "net VBUZ voltage 5".parse().unwrap();
    let report = review(&risky().design(), &conditions);
    assert_eq!(report.unknown_nets, ["VBUZ"]);
    assert!(written(|out| report.write_text(out)).contains("VBUZ"));
    let sarif = written(|out| report.write_sarif("a.kicad_sch", out));
    assert!(sarif.contains("name the net VBUZ"), "{sarif}");
}

#[test]
fn formats_hold_the_same_finding() {
    let report = review(&risky().design(), &Conditions::default());
    let text = written(|out| report.write_text(out));
    assert!(
        text.contains(
            "- error [found] C1 (10 µF, 6.3 V rated) at 12 V: 190.5 % of the rated voltage."
        ),
        "{text}"
    );
    assert!(text.contains("1 errors, 0 warnings, 0 notes"), "{text}");
    let json = written(|out| report.write_json(out));
    assert!(
        json.contains(r#""level":"error","verdict":"found","parts":["C1"],"nets":["+12V","0"]"#),
        "{json}"
    );
    let sarif = written(|out| report.write_sarif("a \"b\".kicad_sch", out));
    assert!(
        sarif.contains(r#""uri":"a%20%22b%22.kicad_sch""#),
        "{sarif}"
    );
    assert!(
        sarif.contains(r#""ruleId":"capacitor-voltage","kind":"fail","level":"error""#),
        "{sarif}"
    );
}

#[test]
fn the_command_reports_and_fails_as_asked() {
    let folder = std::env::temp_dir().join(format!("electra-review-{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let file = folder.join("design.kicad_sch");
    std::fs::write(&file, risky().text()).unwrap();
    let with = folder.join("conditions.txt");
    std::fs::write(&with, "net +12V voltage 3").unwrap();
    let run = |args: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_electra-review"));
        let out = command.arg(&file).args(args).output().unwrap();
        (
            out.status.code().unwrap(),
            String::from_utf8(out.stdout).unwrap(),
            String::from_utf8(out.stderr).unwrap(),
        )
    };
    assert_eq!(run(&[]).0, 0);
    assert_eq!(run(&["--deny", "error"]).0, 1);
    assert_eq!(
        run(&["--deny", "error", "--with", with.to_str().unwrap()]).0,
        0
    );
    assert_eq!(run(&["--deny", "error", "--rule", "odd-value"]).0, 0);
    assert!(run(&["--format", "json"]).1.starts_with(r#"{"version":1,"#));
    assert!(run(&["--list"]).1.contains("i2c-pull-up (robustness)"));
    for (args, part) in [
        (&["--rule", "none"][..], "unknown rule"),
        (&["--format", "xml"], "unknown format"),
        (&["--deny"], "needs a value"),
        (&["--with", "no-such-file"], "no-such-file"),
        (&["second.kicad_sch"], "unexpected"),
    ] {
        let (code, _, error) = run(args);
        assert!(code == 2 && error.contains(part), "{args:?}: {error}");
    }
    std::fs::remove_dir_all(&folder).unwrap();
}
