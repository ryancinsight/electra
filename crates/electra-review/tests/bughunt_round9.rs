//! Round-9 bug-hunt regression tests for `electra-review` (#392):
//! - R9-4: Signed signal/control nets (`+3V3_EN`, `+5V_PGOOD`, `-5V_EN`, ...) are not classified as supplies.
//! - R9-6: `Report::write_text` prints the rule ID for accepted board-review and switching-review findings.
//! - R9-9: `review_switching` reports zero-capacitance stranded coils even without a boundary switch/diode.

use aequitas::systems::si::quantities::{ElectricCurrent, ElectricPotential, Inductance, Time};
use electra_circuit::transient::circuit::qualify::{Timeline, Wiring};
use electra_circuit::transient::circuit::{GROUND, SwitchedNetlist};
use electra_review::{
    Accepted, Finding, Level, Report, SwitchingSubject, Verdict, review_switching,
};

/// R9-6 (#392): `Report::write_text` must print `entry.finding.rule` directly for accepted
/// findings from switching-review and board-review rules (not in the schematic `RULES` table).
#[test]
fn r9_6_text_report_prints_rule_id_for_accepted_non_schematic_rules() {
    let finding = Finding {
        rule: "coil-without-path",
        level: Level::Error,
        verdict: Verdict::Found,
        parts: vec!["L1".into()],
        nets: Vec::new(),
        message: "The current of L1 has no path when every switch opens.".into(),
        advice: "Add a clamp.".into(),
        gains: Vec::new(),
        evidence: Vec::new(),
    };
    let report = Report {
        parts: 1,
        nets: 2,
        unknown_nets: Vec::new(),
        unknown_parts: Vec::new(),
        findings: Vec::new(),
        accepted: vec![Accepted {
            finding,
            reason: "current is zero before turn-off".into(),
            in_schematic: false,
        }],
    };
    let mut buf = Vec::new();
    report.write_text(&mut buf).unwrap();
    let text = String::from_utf8(buf).unwrap();
    assert!(
        text.contains("  coil-without-path L1: current is zero before turn-off"),
        "expected accepted rule ID in text report, got:\n{text}"
    );
}

/// R9-9 (#392): A stranded zero-capacitance coil carrying positive current with no switch or diode
/// crossing the island boundary must still be reported as a `coil-without-path` error (and a `0 A`
/// coil at `C = 0` must not produce `NaN` or a false finding).
#[test]
fn r9_9_switching_coils_reports_zero_c_stranded_coil_without_boundary_device() {
    let mut net = SwitchedNetlist::new();
    let bus = net.node();
    let end = net.node();
    net.voltage(bus, GROUND, ElectricPotential::from_base(24.0))
        .unwrap();
    let coil = net
        .inductor(bus, end, Inductance::from_base(10e-6))
        .unwrap();
    // No capacitor, no switch, no diode on `end` -> C = 0, no rated/unrated boundary devices!
    let gates = Timeline::periodic(&[], Time::from_base(1e-6), 1).unwrap();

    // Positive current -> infinite rise -> must emit coil-without-path Error/Found!
    let report_pos = review_switching(&SwitchingSubject {
        net: &net,
        gates: &gates,
        name: &|_| "S".to_owned(),
        wiring: Wiring::default(),
        driver: None,
        interlock: &[],
        coils: &[(coil, "L1", ElectricCurrent::from_base(2.0))],
        devices: &[],
        closings: None,
        faults: None,
    });
    let found = report_pos
        .findings
        .iter()
        .find(|f| f.rule == "coil-without-path")
        .expect("zero-C stranded coil with 2 A must not be silently dropped");
    assert_eq!((found.level, found.verdict), (Level::Error, Verdict::Found));

    // Zero current at C = 0 -> rise is 0 V (not NaN) -> no coil-without-path finding!
    let report_zero = review_switching(&SwitchingSubject {
        net: &net,
        gates: &gates,
        name: &|_| "S".to_owned(),
        wiring: Wiring::default(),
        driver: None,
        interlock: &[],
        coils: &[(coil, "L1", ElectricCurrent::from_base(0.0))],
        devices: &[],
        closings: None,
        faults: None,
    });
    assert!(
        !report_zero
            .findings
            .iter()
            .any(|f| f.rule == "coil-without-path"),
        "0 A coil at C = 0 must not emit coil-without-path: {:?}",
        report_zero.findings
    );
}
