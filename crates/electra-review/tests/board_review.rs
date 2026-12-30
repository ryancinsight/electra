//! Integration tests for `electra_review::board` (`BoardReviewSubject` and `review_board`).

use std::collections::HashMap;

use aequitas::systems::si::{
    quantities::{
        Capacitance, Dimensionless, ElectricCurrent, ElectricalImpedance, Length,
        TemperatureDifference,
    },
    units::{Millimeter, Ohm},
};
use electra_board::{
    audit::AuditPolicy,
    board::{Board, LayerId, NetClassKind, Pad, Track},
    geom::{GridSpec, Nm, Point},
    place::{Component, FootprintDef, IsolationDomain, PadDef, Placement, Role, Rot},
    rules::DesignRules,
    verify::{AcCouplingViolation, AssemblySideViolation, PinList},
};
use electra_board_field::{
    validate::{Bound, Check, PhysicsReport},
    verify::verify_all,
};
use electra_review::{BoardReviewSubject, Level, Verdict, review_board};
use electra_schematic::kicad::{Document, ExtractedSchematic};

fn two_pad_fp(name: &str, role: Role) -> FootprintDef {
    FootprintDef::new(
        name,
        (Nm::from_mm(2.0), Nm::from_mm(1.0)),
        role,
        vec![
            PadDef {
                offset: Point::new(Nm::from_mm(-0.5), Nm(0)),
                size: (Nm::from_mm(0.4), Nm::from_mm(0.4)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(0.5), Nm(0)),
                size: (Nm::from_mm(0.4), Nm::from_mm(0.4)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
        ],
    )
    .with_pad_names(vec!["1".into(), "2".into()])
    .with_model("resistor_2.0x1.0mm.step", (0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
}

fn clean_board_fixture() -> (
    Board<GridSpec>,
    Vec<Component>,
    Vec<FootprintDef>,
    DesignRules,
) {
    let spec = GridSpec::cover(Nm::from_mm(30.0), Nm::from_mm(30.0), Nm::from_mm(0.5), 4).unwrap();
    let mut board = Board::new(spec);
    let sig = board.add_net("SIG", NetClassKind::Signal);
    let gnd = board.add_net("GND", NetClassKind::Ground);

    let lib = vec![two_pad_fp("R_0603", Role::Passive)];
    let comps = vec![
        Component {
            fp: 0,
            nets: vec![Some(sig), Some(gnd)],
            refdes: "R1".into(),
            placement: Placement {
                pos: Point::new(Nm::from_mm(10.0), Nm::from_mm(10.0)),
                rot: Rot::R90,
            },
            assoc_ic: None,
            locked: false,
            isolation_domain: IsolationDomain::Lv,
        },
        Component {
            fp: 0,
            nets: vec![Some(sig), Some(gnd)],
            refdes: "R2".into(),
            placement: Placement {
                pos: Point::new(Nm::from_mm(20.0), Nm::from_mm(10.0)),
                rot: Rot::R90,
            },
            assoc_ic: None,
            locked: false,
            isolation_domain: IsolationDomain::Lv,
        },
    ];

    for c in &comps {
        for (pos, layers, net) in c.placed_pads(&lib) {
            board.add_pad(Pad {
                pos,
                layers: layers.to_vec(),
                net,
            });
        }
    }

    let rules = DesignRules::default_four_layer();
    // Connect R1.1 <-> R2.1 (SIG at y=9.5) and R1.2 <-> R2.2 (GND at y=10.5) cleanly
    board.tracks.push(Track {
        start: comps[0].pad_pos(&lib, 0),
        end: comps[1].pad_pos(&lib, 0),
        width: rules.signal_track,
        layer: LayerId(0),
        net: sig,
    });
    board.tracks.push(Track {
        start: comps[0].pad_pos(&lib, 1),
        end: comps[1].pad_pos(&lib, 1),
        width: rules.power_track,
        layer: LayerId(0),
        net: gnd,
    });

    (board, comps, lib, rules)
}

fn parse_schematic(body: &str) -> ExtractedSchematic {
    let text = format!(
        "(kicad_sch (version 20250114) (generator \"test\") (uuid \"root\") (paper \"A4\")
          (lib_symbols
            (symbol \"Device:R\"
              (symbol \"R_1_1\"
                (pin passive line (at 0 0 0) (length 0) (name \"~\") (number \"1\"))
                (pin passive line (at 0 -2.54 0) (length 0) (name \"~\") (number \"2\")))))
          {body})"
    );
    Document::parse(&text).unwrap().extract_schematic().unwrap()
}

#[test]
fn clean_board_produces_empty_findings_and_valid_reports() {
    let (board, comps, lib, rules) = clean_board_fixture();
    let pin_maps: HashMap<String, PinList> = HashMap::new();
    let verification = verify_all(
        &board,
        &comps,
        &lib,
        &rules,
        PhysicsReport::new(vec![Check::Rise(Bound::upper(
            "thermal rise",
            TemperatureDifference::from_base(12.0),
            TemperatureDifference::from_base(40.0),
        ))]),
        &pin_maps,
        &AuditPolicy::default(),
    );
    assert!(
        verification.all_pass,
        "expected clean verification: {verification:#?}"
    );

    let sch = parse_schematic(
        r#"
        (symbol (lib_id "Device:R") (at 10 10 0) (unit 1) (uuid "u1")
          (property "Reference" "R1" (at 0 0 0))
          (property "Value" "1k" (at 0 0 0))
          (property "Footprint" "Resistor_SMD:R_0603" (at 0 0 0)))
        (global_label "SIG" (shape input) (at 10 10 0) (uuid "l1"))
        (global_label "GND" (shape input) (at 10 12.54 0) (uuid "l2"))
        (symbol (lib_id "Device:R") (at 50 10 0) (unit 1) (uuid "u2")
          (property "Reference" "R2" (at 0 0 0))
          (property "Value" "1k" (at 0 0 0))
          (property "Footprint" "R_0603" (at 0 0 0)))
        (global_label "SIG" (shape input) (at 50 10 0) (uuid "l3"))
        (global_label "GND" (shape input) (at 50 12.54 0) (uuid "l4"))
        "#,
    );

    let report = review_board(&BoardReviewSubject {
        board: &board,
        comps: &comps,
        lib: &lib,
        rules: &rules,
        verification: &verification,
        schematic: Some(&sch),
    });

    assert!(
        report.findings.is_empty(),
        "unexpected findings: {:#?}",
        report.findings
    );
    assert_eq!(report.worst(), None);
    assert_eq!(report.parts, 2);
    assert_eq!(report.nets, 2);

    let json = report.to_json();
    let sarif = report.to_sarif("board.kicad_pcb");
    let text = report.to_text();
    assert!(json.starts_with(r#"{"version":1,"parts":2,"nets":2,"#));
    assert!(sarif.contains(r#""version":"2.1.0""#));
    assert!(text.contains("2 parts and 2 nets"));
}

#[test]
fn review_board_emits_all_verification_and_field_coupled_findings() {
    let (mut board, mut comps, mut lib, rules) = clean_board_fixture();
    let hv = board.add_net("HV_TX", NetClassKind::Hv);
    let ant = board.add_net("ANT_OUT", NetClassKind::Signal);
    let pwr = board.add_net("VDD_3V3", NetClassKind::Power);
    let gnd = board.net_by_name("GND").unwrap();

    // Add an active IC requiring I_dd = 10 A, paired with an undersized & far decoupling cap,
    // triggering real ElectraFieldAudit charge_reservoir, decoupling_loop_area, and decoupling_proximity.
    let ic_fp = FootprintDef::new(
        "U_IC",
        (Nm::from_mm(4.0), Nm::from_mm(4.0)),
        Role::ActiveIc,
        vec![
            PadDef {
                offset: Point::new(Nm::from_mm(-1.0), Nm(0)),
                size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
                layers: vec![LayerId(0)],
                power_pin: true,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
        ],
    )
    .with_i_dd(ElectricCurrent::from_base(10.0))
    .with_model("U_IC_4.0x4.0mm.step", (0.0, 0.0, 0.0), (0.0, 0.0, 0.0));
    lib.push(ic_fp);

    let cap_fp = FootprintDef::new(
        "C_0603",
        (Nm::from_mm(2.0), Nm::from_mm(1.0)),
        Role::Decoupling,
        vec![
            PadDef {
                offset: Point::new(Nm::from_mm(-0.5), Nm(0)),
                size: (Nm::from_mm(0.4), Nm::from_mm(0.4)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(0.5), Nm(0)),
                size: (Nm::from_mm(0.4), Nm::from_mm(0.4)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
        ],
    )
    .with_capacitance(Capacitance::from_base(1.0e-9))
    .with_model("C_0603_2.0x1.0mm.step", (0.0, 0.0, 0.0), (0.0, 0.0, 0.0));
    lib.push(cap_fp);

    let ic_idx = comps.len();
    comps.push(Component {
        fp: 1,
        nets: vec![Some(pwr), Some(gnd)],
        refdes: "U1".into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(5.0), Nm::from_mm(20.0)),
            rot: Rot::R90,
        },
        assoc_ic: None,
        locked: false,
        isolation_domain: IsolationDomain::Lv,
    });
    comps.push(Component {
        fp: 2,
        nets: vec![Some(pwr), Some(gnd)],
        refdes: "C1".into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(20.0), Nm::from_mm(20.0)),
            rot: Rot::R90,
        },
        assoc_ic: Some(ic_idx),
        locked: false,
        isolation_domain: IsolationDomain::Lv,
    });

    // Add an antenna trace with wrong width for 50 Ohm microstrip (wide trace -> ~15 Ohm)
    board.tracks.push(Track {
        start: Point::new(Nm::from_mm(5.0), Nm::from_mm(5.0)),
        end: Point::new(Nm::from_mm(15.0), Nm::from_mm(5.0)),
        width: Nm::from_mm(1.5),
        layer: LayerId(0),
        net: ant,
    });
    // Add an HV track near ground to trigger real AC coupling or DRC checks
    board.tracks.push(Track {
        start: Point::new(Nm::from_mm(5.0), Nm::from_mm(25.0)),
        end: Point::new(Nm::from_mm(25.0), Nm::from_mm(25.0)),
        width: Nm::from_mm(0.25),
        layer: LayerId(0),
        net: hv,
    });

    let pin_maps: HashMap<String, PinList> = HashMap::new();
    let mut verification = verify_all(
        &board,
        &comps,
        &lib,
        &rules,
        PhysicsReport::new(vec![
            Check::Rise(Bound::upper(
                "thermal rise",
                TemperatureDifference::from_base(65.0),
                TemperatureDifference::from_base(40.0),
            )),
            Check::Length(Bound::lower(
                "ampacity headroom",
                Length::from_unit::<Millimeter>(-0.1),
                Length::default(),
            )),
            Check::Fraction(Bound::upper(
                "copper imbalance",
                Dimensionless::from_base(0.35),
                Dimensionless::from_base(0.15),
            )),
        ]),
        &pin_maps,
        &AuditPolicy::default(),
    );

    // Augment verification reports so every single axis is exercised cleanly
    verification.drc.clearance_violations = 2;
    verification.drc.near_shorts = 3;
    verification.drc.crosstalk = 1;
    verification.lvs.opens.push(("SIG".into(), 2));
    verification.lvs.shorts.push(("SIG".into(), "GND".into()));
    verification.erc.unconnected_pads.push(("R1".into(), 0));
    verification.erc.floating_nets.push("FLOAT_NET".into());
    verification
        .erc
        .power_pin_on_signal
        .push(("U1".into(), 0, "SIG".into()));
    verification.assembly.oversized_models.push((
        "R_0603".into(),
        (
            Length::from_unit::<Millimeter>(3.0),
            Length::from_unit::<Millimeter>(2.0),
        ),
        (
            Length::from_unit::<Millimeter>(2.0),
            Length::from_unit::<Millimeter>(1.0),
        ),
    ));
    verification
        .assembly
        .side_violations
        .push(AssemblySideViolation {
            refdes: "R2".into(),
            footprint: "R_0603".into(),
            reason: "SMD pads must be on the top assembly side".into(),
        });
    verification
        .keepin
        .edge_violations
        .push(("R1".into(), Length::from_unit::<Millimeter>(0.4)));
    verification
        .keepin
        .copper_edge_violations
        .push(("track[0]".into(), Length::from_unit::<Millimeter>(0.25)));
    verification
        .ac_coupling
        .violations
        .push(AcCouplingViolation {
            switching_net: "HV_TX".into(),
            ground_net: "GND".into(),
            capacitance: Capacitance::from_base(20.0e-12),
            impedance: ElectricalImpedance::from_unit::<Ohm>(682.1),
        });
    verification
        .isolation
        .violations
        .push(electra_board::verify::IsolationViolation {
            control_net: "SIG".into(),
            hv_net: "HV_TX".into(),
            path: vec!["SIG".into(), "R9".into(), "HV_TX".into()],
        });
    verification.bom.duplicate_refdes.push("R1".into());
    verification.bom.missing_model.push("C1".into());

    let report = review_board(&BoardReviewSubject {
        board: &board,
        comps: &comps,
        lib: &lib,
        rules: &rules,
        verification: &verification,
        schematic: None,
    });

    assert_eq!(report.worst(), Some(Level::Error));
    assert!(report.findings.iter().all(|f| f.verdict == Verdict::Found));
    assert!(report.findings.iter().all(|f| !f.evidence.is_empty()));

    let has_rule = |id: &str| report.findings.iter().any(|f| f.rule == id);
    assert!(has_rule("board-drc-clearance"));
    assert!(has_rule("board-drc-antenna-impedance"));
    assert!(has_rule("board-drc-decoupling-loop-area"));
    assert!(has_rule("board-drc-charge-reservoir"));
    assert!(has_rule("board-drc-near-shorts"));
    assert!(has_rule("board-drc-crosstalk"));
    assert!(has_rule("board-lvs-open"));
    assert!(has_rule("board-lvs-short"));
    assert!(has_rule("board-erc-unconnected-pad"));
    assert!(has_rule("board-erc-floating-net"));
    assert!(has_rule("board-erc-power-pin-on-signal"));
    assert!(has_rule("board-assembly-oversized-model"));
    assert!(has_rule("board-assembly-side"));
    assert!(has_rule("board-keepin-component"));
    assert!(has_rule("board-keepin-copper"));
    assert!(has_rule("board-decoupling-proximity"));
    assert!(has_rule("board-ac-coupling"));
    assert!(has_rule("board-isolation"));
    assert!(has_rule("board-bom-duplicate-refdes"));
    assert!(has_rule("board-bom-missing-model"));
    assert!(has_rule("board-physics"));

    // Verify JSON, SARIF, and text serializers run cleanly and include the findings
    let json = report.to_json();
    assert!(json.contains("board-drc-antenna-impedance"));
    assert!(json.contains("board-lvs-short"));
    assert!(json.contains("board-isolation"));

    let sarif = report.to_sarif("pcb/main.kicad_pcb");
    assert!(sarif.contains(r#""ruleId":"board-ac-coupling""#));
    assert!(sarif.contains(r#""ruleId":"board-physics""#));
    assert!(sarif.contains(r#""ruleId":"board-decoupling-proximity""#));

    let text = report.to_text();
    assert!(text.contains("errors,"));
    assert!(text.contains("board-drc-antenna-impedance"));
    assert!(text.contains("Field-coupled DRC found"));
    assert!(text.contains("board-lvs-short"));
    assert!(text.contains("LVS short between nets 'SIG' and 'GND'."));
    assert!(text.contains("board-isolation"));
    assert!(text.contains("Galvanic isolation breach from control net 'SIG' to HV net 'HV_TX'"));
    assert!(text.contains("board-physics"));
    assert!(text.contains("Physics check 'thermal rise' failed"));
}

#[test]
fn schematic_cross_check_detects_missing_extra_footprint_and_net_mismatches() {
    let (board, comps, lib, rules) = clean_board_fixture();
    let pin_maps: HashMap<String, PinList> = HashMap::new();
    let verification = verify_all(
        &board,
        &comps,
        &lib,
        &rules,
        PhysicsReport::new(vec![]),
        &pin_maps,
        &AuditPolicy::default(),
    );

    // Schematic has:
    // - R1 with swapped net on pin 1 ("WRONG_NET" instead of "SIG") and wrong footprint ("R_0805")
    // - R3 present in schematic (not on board)
    // - R2 omitted from schematic (extra on board)
    let sch = parse_schematic(
        r#"
        (symbol (lib_id "Device:R") (at 10 10 0) (unit 1) (uuid "u1")
          (property "Reference" "R1" (at 0 0 0))
          (property "Value" "1k" (at 0 0 0))
          (property "Footprint" "Resistor_SMD:R_0805" (at 0 0 0)))
        (global_label "WRONG_NET" (shape input) (at 10 10 0) (uuid "l1"))
        (global_label "GND" (shape input) (at 10 12.54 0) (uuid "l2"))
        (symbol (lib_id "Device:R") (at 50 10 0) (unit 1) (uuid "u3")
          (property "Reference" "R3" (at 0 0 0))
          (property "Value" "1k" (at 0 0 0))
          (property "Footprint" "R_0603" (at 0 0 0)))
        (global_label "WRONG_NET" (shape input) (at 50 10 0) (uuid "l3"))
        (global_label "GND" (shape input) (at 50 12.54 0) (uuid "l4"))
        "#,
    );

    let report = review_board(&BoardReviewSubject {
        board: &board,
        comps: &comps,
        lib: &lib,
        rules: &rules,
        verification: &verification,
        schematic: Some(&sch),
    });

    let has_rule = |id: &str| report.findings.iter().any(|f| f.rule == id);
    assert!(
        has_rule("board-sch-missing-component"),
        "{:#?}",
        report.findings
    );
    assert!(
        has_rule("board-sch-extra-component"),
        "{:#?}",
        report.findings
    );
    assert!(
        has_rule("board-sch-footprint-mismatch"),
        "{:#?}",
        report.findings
    );
    assert!(has_rule("board-sch-net-mismatch"), "{:#?}", report.findings);
    assert!(has_rule("board-sch-missing-net"), "{:#?}", report.findings);
}

/// R7-14 (#369): `board-sch-*` checks every duplicate footprint pad with the same name, does not
/// skip duplicate stacked schematic pins on different nets, and treats SPICE `"0"` <-> `"GND"`
/// symmetrically.
#[test]
fn r7_14_schematic_duplicate_pads_stacked_pins_and_symmetric_ground() {
    let spec = GridSpec::cover(Nm::from_mm(30.0), Nm::from_mm(30.0), Nm::from_mm(0.5), 2).unwrap();
    let mut board = Board::new(spec);
    let gnd0 = board.add_net("0", NetClassKind::Ground);
    let vcc = board.add_net("VCC", NetClassKind::Power);

    // Footprint with TWO pads both named "1" (e.g. dual/thermal pad) plus pad "2".
    let fp = FootprintDef::new(
        "DUAL_PAD",
        (Nm::from_mm(3.0), Nm::from_mm(2.0)),
        Role::Passive,
        vec![
            PadDef {
                offset: Point::new(Nm::from_mm(-1.0), Nm(0)),
                size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(0.0), Nm(0)),
                size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
        ],
    )
    .with_pad_names(vec!["1".into(), "1".into(), "2".into()]);
    let lib = vec![fp];
    // First pad "1" is on board net "0" (matches schematic "GND"), SECOND pad "1" is miswired to VCC!
    let comps = vec![Component {
        fp: 0,
        nets: vec![Some(gnd0), Some(vcc), Some(vcc)],
        refdes: "U1".into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(10.0), Nm::from_mm(10.0)),
            rot: Rot::R0,
        },
        assoc_ic: None,
        locked: false,
        isolation_domain: IsolationDomain::Lv,
    }];
    let rules = DesignRules::default_four_layer();
    let pin_maps: HashMap<String, PinList> = HashMap::new();
    let verification = verify_all(
        &board,
        &comps,
        &lib,
        &rules,
        PhysicsReport::new(vec![]),
        &pin_maps,
        &AuditPolicy::default(),
    );

    // Schematic has symmetric ground "GND" (matches board "0"!) on pin "1", and "VCC" on pin "2".
    let sch_dup_pad = parse_schematic(
        r#"
        (symbol (lib_id "Device:R") (at 10 10 0) (unit 1) (uuid "u1")
          (property "Reference" "U1" (at 0 0 0))
          (property "Value" "IC" (at 0 0 0))
          (property "Footprint" "DUAL_PAD" (at 0 0 0)))
        (global_label "GND" (shape input) (at 10 10 0) (uuid "l1"))
        (global_label "VCC" (shape input) (at 10 12.54 0) (uuid "l2"))
        "#,
    );
    let rep_dup = review_board(&BoardReviewSubject {
        board: &board,
        comps: &comps,
        lib: &lib,
        rules: &rules,
        verification: &verification,
        schematic: Some(&sch_dup_pad),
    });
    let mismatches: Vec<_> = rep_dup
        .findings
        .iter()
        .filter(|f| f.rule == "board-sch-net-mismatch")
        .collect();
    assert_eq!(
        mismatches.len(),
        1,
        "must flag ONLY the second duplicate pad '1' wired to VCC (first matches GND<->0): {mismatches:#?}"
    );
    assert!(
        !rep_dup
            .findings
            .iter()
            .any(|f| f.rule == "board-sch-missing-net"),
        "board net '0' must match schematic net 'GND' symmetrically: {:#?}",
        rep_dup.findings
    );

    // Now wire both pads "1" to board "0", and put two stacked schematic pins "1" on DIFFERENT nets
    // ("GND" and "VCC"): the second stacked pin must NOT be skipped!
    let comps_ok = vec![Component {
        nets: vec![Some(gnd0), Some(gnd0), Some(vcc)],
        ..comps[0].clone()
    }];
    let stacked_text = r#"
        (kicad_sch (version 20250114) (generator "test") (uuid "root") (paper "A4")
          (lib_symbols
            (symbol "Lib:Stacked"
              (symbol "Stacked_1_1"
                (pin passive line (at 0 0 0) (length 0) (name "GND") (number "1"))
                (pin passive line (at 0 -2.54 0) (length 0) (name "VCC_ALT") (number "1"))
                (pin passive line (at 0 -5.08 0) (length 0) (name "VCC") (number "2")))))
          (symbol (lib_id "Lib:Stacked") (at 10 10 0) (unit 1) (uuid "u1")
            (property "Reference" "U1" (at 0 0 0))
            (property "Value" "IC" (at 0 0 0))
            (property "Footprint" "DUAL_PAD" (at 0 0 0)))
          (global_label "GND" (shape input) (at 10 10 0) (uuid "l1"))
          (global_label "VCC" (shape input) (at 10 12.54 0) (uuid "l2"))
          (global_label "VCC" (shape input) (at 10 15.08 0) (uuid "l3")))
    "#;
    let sch_stacked = Document::parse(stacked_text)
        .unwrap()
        .extract_schematic()
        .unwrap();
    let rep_stacked = review_board(&BoardReviewSubject {
        board: &board,
        comps: &comps_ok,
        lib: &lib,
        rules: &rules,
        verification: &verification,
        schematic: Some(&sch_stacked),
    });
    assert!(
        rep_stacked
            .findings
            .iter()
            .any(|f| f.rule == "board-sch-net-mismatch"),
        "duplicate stacked schematic pin '1' on conflicting net VCC must be flagged: {:#?}",
        rep_stacked.findings
    );
}
