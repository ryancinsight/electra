//! Integration tests for KiCad S-expression AST, `.kicad_mod` import, KiCad v6–v10 PCB grid
//! conversion, KiCad project export, SVG board rendering, fabrication readiness, and `KiCadCli`.

use std::path::PathBuf;

use electra_board::board::{Board, LayerId, NetClassKind, Track, Via, ViaKind, Zone, ZoneFill};
use electra_board::fabrication::kicad_cli::cli::{drc_args, locate_on_path};
use electra_board::fabrication::kicad_cli::drc::parse_drc_json;
use electra_board::fabrication::{
    DrcDefectCount, DrcOptions, DrcReport, FabBundle, KiCadCli, fabrication_readiness,
    is_exact_footprint,
};
use electra_board::geom::{GridSpec, Nm, Point};
use electra_board::kicad::export::{
    KiCadExportOptions, escape_json_string, save_kicad_pcb_flagged, save_kicad_project,
    save_kicad_project_flagged, write_kicad_dru, write_kicad_pcb, write_kicad_pcb_with_options,
    write_kicad_pro, write_kicad_sch, write_kicad_sch_with_options,
};
use electra_board::kicad::sexpr::{child, parse_sexpr, xyz_child};
use electra_board::kicad::{
    ImportError, KicadPcb, duplicate_pcb_uuids, import_kicad_mod, parse_kicad_mod,
    parse_kicad_pcb_on_grid,
};
use electra_board::place::{Component, FootprintDef, PadDef, Placement, Role, Rot};
use electra_board::render::{render_board_svg, save_board_svg};
use electra_board::rules::{CreepageRule, DesignRules, ViaPolicy};

#[test]
fn sexpr_parser_tracks_exact_utf8_byte_offsets() {
    let rogue = "a)";
    let err = parse_sexpr(rogue).unwrap_err();
    assert_eq!(err.offset, 1);
    assert!(err.message.contains("unexpected closing paren"));

    let unicode = "\u{03bc})"; // 2-byte µ + 1-byte ')'
    assert_eq!(unicode.len(), 3);
    let err = parse_sexpr(unicode).unwrap_err();
    assert_eq!(
        err.offset, 2,
        "must report byte offset 2, not char ordinal 1"
    );

    let unclosed_str = r#"(pad "abc"#;
    let err = parse_sexpr(unclosed_str).unwrap_err();
    assert_eq!(err.offset, unclosed_str.len());
    assert!(err.message.contains("unclosed string literal"));

    let eof = "(footprint";
    let err = parse_sexpr(eof).unwrap_err();
    assert_eq!(err.offset, eof.len());

    let ast = parse_sexpr(
        r#"(footprint "A B" (pad "1" smd (at 1 2)) (model "m.step" (offset (xyz 3 2.5 0)) (rotate (xyz 0 0 90))))"#,
    )
    .unwrap();
    assert_eq!(ast.head(), Some("footprint"));
    let pad = child(&ast, "pad").unwrap();
    assert_eq!(pad.as_list().unwrap()[1].as_atom(), Some("1"));
    let model = child(&ast, "model").unwrap();
    assert_eq!(xyz_child(model, "offset"), Some((3.0, 2.5, 0.0)));
    assert_eq!(xyz_child(model, "rotate"), Some((0.0, 0.0, 90.0)));
}

#[test]
fn kicad_mod_import_recenters_courtyard_pads_and_model() {
    let mod_src = r#"(footprint "TestPkg" (version 20211014) (generator pcbnew)
      (fp_line (start -1 -2) (end 5 4) (layer "F.CrtYd"))
      (pad "1" smd rect (at 0 0 90) (size 0.4 1.6) (layers "F.Cu"))
      (pad "2" thru_hole circle (at 4 2) (size 1.2 1.2) (drill 0.6) (layers "*.Cu"))
      (pad "None" np_thru_hole circle (at 2 1) (size 1.0 1.0) (drill 1.0) (layers "*.Cu"))
      (model "part.step" (offset (xyz 2 1 0)) (rotate (xyz 0 0 90)))
    )"#;
    let fp = parse_kicad_mod(mod_src, Role::ActiveIc, &["2"]).unwrap();
    // F.CrtYd is [-1..5] x [-2..4] -> size 6x6, centre (2, 1).
    assert_eq!(fp.courtyard, (Nm::from_mm(6.0), Nm::from_mm(6.0)));
    assert_eq!(fp.pads.len(), 3);
    assert_eq!(fp.pad_names, vec!["1", "2", ""]);
    assert_eq!(fp.pad_index("1"), Some(0));
    assert!(!fp.pads[0].power_pin);
    assert!(fp.pads[1].power_pin);
    // Pad 1 had 90 deg rotation -> size swaps from (0.4, 1.6) to (1.6, 0.4), offset (-2, -1).
    assert_eq!(fp.pads[0].size, (Nm::from_mm(1.6), Nm::from_mm(0.4)));
    assert_eq!(
        fp.pads[0].offset,
        Point::new(Nm::from_mm(-2.0), Nm::from_mm(-1.0))
    );
    // Model offset shifted by (-2, -1) -> (0, 0, 0).
    let (_, off, rot, _) = fp.model.as_ref().unwrap();
    assert!((off.0 - 0.0).abs() < 1e-9 && (off.1 - 0.0).abs() < 1e-9);
    assert_eq!(*rot, (0.0, 0.0, 90.0));

    // Disk import + NoPads error handling.
    let tmp = std::env::temp_dir().join(format!("electra_mod_test_{}", std::process::id()));
    std::fs::create_dir_all(&tmp).unwrap();
    let mod_path = tmp.join("pkg.kicad_mod");
    std::fs::write(&mod_path, mod_src).unwrap();
    let disk_fp = import_kicad_mod(&mod_path, Role::ActiveIc, &["2"]).unwrap();
    assert_eq!(disk_fp.pads.len(), 3);

    let no_pads = tmp.join("empty.kicad_mod");
    std::fs::write(&no_pads, "(footprint \"Empty\")").unwrap();
    let err = import_kicad_mod(&no_pads, Role::Passive, &[]).unwrap_err();
    assert!(matches!(err, ImportError::NoPads { path: Some(_) }));
    let _ = std::fs::remove_dir_all(&tmp);
}

#[test]
fn kicad_v6_through_v10_pcb_parses_onto_board_grid() {
    let template = r#"(kicad_pcb
      (version VERSION)
      (layers
        (0 "F.Cu" signal)
        (31 "B.Cu" signal)
        (44 "Edge.Cuts" user)
      )
      (net 0 "")
      (net 1 "GND")
      (net 2 "VPP")
      (footprint "Test:U"
        (layer "F.Cu")
        (at 15 20 90)
        (fp_text reference "U1" (at 0 0) (layer "F.Fab"))
        (pad "1" smd rect (at 2 0) (size 1 1) (layers "F.Cu") (net 1 "GND"))
        (pad "" np_thru_hole circle (at 0 0) (size 3 3) (drill 3) (layers "*.Cu"))
      )
      (segment (start 15 18) (end 20 18) (width 0.25) (layer "F.Cu") (net 2))
      (via (at 20 18) (size 0.8) (drill 0.4) (layers "F.Cu" "B.Cu") (net 2))
      (gr_line (start 10 10) (end 30 10) (layer "Edge.Cuts"))
      (gr_line (start 30 10) (end 30 30) (layer "Edge.Cuts"))
      (gr_line (start 30 30) (end 10 30) (layer "Edge.Cuts"))
      (gr_line (start 10 30) (end 10 10) (layer "Edge.Cuts"))
    )"#;

    for (ver, major) in [
        ("20211014", 6),
        ("20221018", 7),
        ("20240108", 8),
        ("20241229", 9),
        ("20260206", 10),
    ] {
        let src = template.replace("VERSION", ver);
        let pcb = KicadPcb::parse(&src).unwrap();
        assert_eq!(pcb.major_version, major);
        assert_eq!(pcb.footprints[0].reference.as_deref(), Some("U1"));
        let board = parse_kicad_pcb_on_grid(&src, Nm::from_mm(0.25)).unwrap();
        assert_eq!(
            board.spec.origin,
            Point::new(Nm::from_mm(10.0), Nm::from_mm(10.0))
        );
        assert_eq!(board.spec.nlayers, 2);
        assert_eq!(board.pads.len(), 1);
        assert_eq!(board.tracks.len(), 1);
        assert_eq!(board.vias.len(), 1);
        assert_eq!(board.vias[0].kind, ViaKind::Through);
    }

    assert!(parse_kicad_pcb_on_grid(&template.replace("VERSION", "20241229"), Nm(0)).is_err());
}

#[test]
fn kicad_export_roundtrips_and_writes_sidecars() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 4).unwrap();
    let mut board = Board::new(spec);
    let n = board.add_net("VPP", NetClassKind::Hv);
    let gnd = board.add_net("GND", NetClassKind::Ground);
    let lib = vec![FootprintDef::new(
        "PART",
        (Nm::from_mm(4.0), Nm::from_mm(4.0)),
        Role::ActiveIc,
        vec![PadDef {
            offset: Point::new(Nm::from_mm(1.0), Nm::from_mm(0.0)),
            size: (Nm::from_mm(0.6), Nm::from_mm(0.6)),
            layers: vec![LayerId(0)],
            power_pin: true,
        }],
    )];
    let comps = vec![Component {
        fp: 0,
        nets: vec![Some(n)],
        refdes: "U1".into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(10.0), Nm::from_mm(10.0)),
            rot: Rot::R0,
        },
        ..Default::default()
    }];
    board.tracks.push(Track {
        start: Point::new(Nm::from_mm(11.0), Nm::from_mm(10.0)),
        end: Point::new(Nm::from_mm(15.0), Nm::from_mm(10.0)),
        width: Nm::from_mm(0.3),
        layer: LayerId(0),
        net: n,
    });
    board.vias.push(Via {
        pos: Point::new(Nm::from_mm(15.0), Nm::from_mm(10.0)),
        drill: Nm::from_mm(0.2),
        diameter: Nm::from_mm(0.46),
        net: n,
        from: LayerId(0),
        to: LayerId(3),
        kind: ViaKind::Through,
        filled: false,
    });
    board.zones.push(Zone {
        net: gnd,
        layer: LayerId(1),
        polygon: vec![
            Point::new(Nm::from_mm(1.0), Nm::from_mm(1.0)),
            Point::new(Nm::from_mm(19.0), Nm::from_mm(1.0)),
            Point::new(Nm::from_mm(19.0), Nm::from_mm(19.0)),
            Point::new(Nm::from_mm(1.0), Nm::from_mm(19.0)),
        ],
        fill: ZoneFill::ThermalRelief,
    });

    let pcb_text = write_kicad_pcb(&board, &comps, &lib, &DesignRules::holohv());
    assert_eq!(pcb_text.matches('(').count(), pcb_text.matches(')').count());
    assert!(duplicate_pcb_uuids(&pcb_text).is_empty());
    assert!(pcb_text.contains("(generator \"electra\")"));
    assert!(pcb_text.contains("\"electra:PART\""));
    assert!(pcb_text.contains("(connect_pads (clearance 0.130))"));
    let parsed_back = KicadPcb::parse(&pcb_text).unwrap();
    assert_eq!(parsed_back.segments.len(), 1);
    assert_eq!(parsed_back.vias.len(), 1);
    assert_eq!(parsed_back.zones.len(), 1);
    assert_eq!(
        parsed_back.zones[0].connection,
        electra_board::kicad::KicadConnection::Thermal
    );

    let kw_opts = KiCadExportOptions {
        generator: "kicad-routing".to_owned(),
        pcb_version: "20240108".to_owned(),
        sch_version: "20231120".to_owned(),
    };
    let kw_pcb =
        write_kicad_pcb_with_options(&board, &comps, &lib, &DesignRules::holohv(), &kw_opts);
    assert!(kw_pcb.contains("(kicad_pcb (version 20240108) (generator \"kicad-routing\")\n"));
    assert!(kw_pcb.contains("\"kicad-routing:PART\""));

    let dru_std = write_kicad_dru(&DesignRules::holohv(), &CreepageRule::holohv());
    assert!(dru_std.contains("(rule \"HV_creepage\""));
    assert!(dru_std.contains("0.130mm"));

    let mut hdi_rules = DesignRules::holohv();
    hdi_rules.via_policy = ViaPolicy::Hdi;
    let dru_hdi = write_kicad_dru(&hdi_rules, &CreepageRule::holohv());
    assert!(dru_hdi.contains("microvia_hole_min"));

    assert_eq!(
        escape_json_string("tile\"a\\b\n\x07"),
        "\"tile\\\"a\\\\b\\n\\u0007\""
    );
    let pro = write_kicad_pro("tile\"1", &DesignRules::holohv());
    assert!(pro.contains("\"tile\\\"1.kicad_pro\""));
    assert!(pro.contains("\"lib_footprint_issues\": \"ignore\""));

    let sch = write_kicad_sch(&board, &comps, &lib);
    assert_eq!(sch.matches('(').count(), sch.matches(')').count());
    assert!(sch.contains("(global_label \"VPP\""));
    let kw_sch = write_kicad_sch_with_options(&board, &comps, &lib, &kw_opts);
    assert!(kw_sch.contains("(kicad_sch (version 20231120) (generator \"kicad-routing\")"));

    let tmp = std::env::temp_dir().join(format!("electra_proj_test_{}", std::process::id()));
    std::fs::create_dir_all(&tmp).unwrap();
    let pcb_path = tmp.join("tile.kicad_pcb");
    save_kicad_project(
        &pcb_path,
        &board,
        &comps,
        &lib,
        &DesignRules::holohv(),
        &CreepageRule::holohv(),
    )
    .unwrap();
    assert!(pcb_path.exists());
    assert!(tmp.join("tile.kicad_dru").exists());
    assert!(tmp.join("tile.kicad_pro").exists());

    let flagged_path = tmp.join("flagged.kicad_pcb");
    save_kicad_pcb_flagged(
        &flagged_path,
        &board,
        &comps,
        &lib,
        &DesignRules::holohv(),
        "fail",
    )
    .unwrap();
    let flagged_text = std::fs::read_to_string(&flagged_path).unwrap();
    assert!(flagged_text.contains("DRC FAIL"));
    assert!(duplicate_pcb_uuids(&flagged_text).is_empty());

    let flagged_proj = tmp.join("flagged_proj.kicad_pcb");
    save_kicad_project_flagged(
        &flagged_proj,
        &board,
        &comps,
        &lib,
        &DesignRules::holohv(),
        &CreepageRule::holohv(),
        "fail",
    )
    .unwrap();
    assert!(tmp.join("flagged_proj.kicad_dru").exists());
    let _ = std::fs::remove_dir_all(&tmp);
}

#[test]
fn svg_renderer_handles_rotated_pads_escaping_and_save() {
    let spec = GridSpec::cover(Nm::from_mm(12.0), Nm::from_mm(12.0), Nm::from_mm(1.0), 2).unwrap();
    let mut board = Board::new(spec);
    let net = board.add_net("PWR", NetClassKind::Power);
    let fp = FootprintDef::new(
        "J",
        (Nm::from_mm(4.0), Nm::from_mm(4.0)),
        Role::Connector,
        vec![PadDef {
            offset: Point::new(Nm(0), Nm(0)),
            size: (Nm::from_mm(3.0), Nm::from_mm(1.0)),
            layers: vec![LayerId(0)],
            power_pin: false,
        }],
    );
    let comps = vec![Component {
        fp: 0,
        nets: vec![Some(net)],
        refdes: "J<1>".into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(5.0), Nm::from_mm(5.0)),
            rot: Rot::R90,
        },
        locked: true,
        ..Default::default()
    }];
    let svg = render_board_svg(&board, &comps, std::slice::from_ref(&fp));
    assert!(svg.contains("width=\"1.0000\" height=\"3.0000\""));
    assert!(svg.contains("<title>J&lt;1&gt; pad ? at 5.000,5.000 mm</title>"));
    assert!(svg.contains("F.Cu"));
    assert!(svg.contains("B.Cu"));

    let tmp = std::env::temp_dir().join(format!("electra_svg_test_{}", std::process::id()));
    let svg_path = tmp.join("nested").join("board.svg");
    save_board_svg(&svg_path, &board, &comps, &[fp]).unwrap();
    assert!(std::fs::read_to_string(&svg_path).unwrap().contains("<svg"));
    let _ = std::fs::remove_dir_all(&tmp);
}

#[test]
fn fabrication_readiness_and_kicad_cli_contracts() {
    let abs = FootprintDef::new(
        "ABS",
        (Nm::from_mm(2.0), Nm::from_mm(2.0)),
        Role::ActiveIc,
        vec![PadDef {
            offset: Point::default(),
            size: (Nm::from_mm(0.4), Nm::from_mm(0.4)),
            layers: vec![LayerId(0)],
            power_pin: false,
        }],
    );
    let exact = abs.clone().with_pad_names(vec!["1".to_owned()]);
    assert!(!is_exact_footprint(&abs));
    assert!(is_exact_footprint(&exact));

    let lib = vec![abs, exact];
    let c0 = Component {
        fp: 0,
        nets: vec![None],
        refdes: "U1".into(),
        ..Default::default()
    };
    let c1 = Component {
        fp: 1,
        nets: vec![None],
        refdes: "U2".into(),
        ..Default::default()
    };
    let mixed = fabrication_readiness(&[c0, c1.clone()], &lib);
    assert!(!mixed.ready);
    assert_eq!(mixed.exact, 1);
    assert_eq!(mixed.abstraction, 1);
    assert_eq!(mixed.abstraction_footprints, vec!["ABS"]);

    let ready = fabrication_readiness(&[c1], &lib);
    assert!(ready.ready);

    // KiCadCli construction & DRC arg/JSON parsing.
    let cli = KiCadCli::with_path("/nonexistent/kicad-cli");
    assert_eq!(cli.path, PathBuf::from("/nonexistent/kicad-cli"));
    assert!(locate_on_path("definitely-not-a-real-binary-987654321").is_none());

    let args = drc_args(
        "board.kicad_pcb",
        "drc.json",
        DrcOptions {
            refill_zones: true,
            save_board: true,
        },
    )
    .unwrap();
    assert!(args.contains(&"--refill-zones".to_owned()));
    assert!(args.contains(&"--save-board".to_owned()));
    assert!(
        drc_args(
            "board.kicad_pcb",
            "drc.json",
            DrcOptions {
                refill_zones: false,
                save_board: true,
            }
        )
        .is_err()
    );

    let r = parse_drc_json(
        r#"{"violations":[{"severity":"error","type":"clearance"},{"severity":"warning","type":"silk"}],"unconnected_items":[],"warnings":[]}"#,
    );
    assert_eq!(r.violations, 1);
    assert_eq!(r.warnings, 1);
    assert!(!r.passes());
    assert_eq!(
        r.defect_counts,
        vec![
            DrcDefectCount {
                kind: "clearance".into(),
                count: 1,
            },
            DrcDefectCount {
                kind: "silk".into(),
                count: 1,
            },
        ]
    );

    let clean = DrcReport {
        violations: 0,
        unconnected_items: 0,
        warnings: 2,
        ..Default::default()
    };
    assert!(clean.passes());

    let bundle = FabBundle {
        gerber_dir: PathBuf::from("g"),
        drill_dir: PathBuf::from("d"),
        position_csv: PathBuf::from("p.csv"),
        render_png: Some(PathBuf::from("r.png")),
        bom_csv: Some(PathBuf::from("b.csv")),
    };
    assert_eq!(bundle.summary_lines().len(), 5);
}
