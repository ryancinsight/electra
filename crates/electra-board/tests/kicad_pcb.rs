//! Native KiCad 9/10 `.kicad_pcb` parser, writer round-trip, and `Board<S>` DRC tests.
use electra_board::geom::Nm;
use electra_board::kicad::KicadPcb;

const SAMPLE_PCB: &str = r#"(kicad_pcb
  (version 20241229)
  (layers
    (0 "F.Cu" signal)
    (31 "B.Cu" signal)
    (44 "Edge.Cuts" user)
  )
  (net 0 "")
  (net 1 "GND")
  (net 2 "SIG")
  (footprint "Resistor_SMD:R_0603"
    (layer "F.Cu")
    (at 10 10 0)
    (property "Reference" "R1")
    (pad "1" smd rect (at -0.8 0) (size 0.8 0.95) (layers "F.Cu") (net 1 "GND"))
    (pad "2" smd rect (at 0.8 0) (size 0.8 0.95) (layers "F.Cu") (net 2 "SIG"))
  )
  (segment (start 9.2 10) (end 5 10) (width 0.25) (layer "F.Cu") (net 1))
  (segment (start 10.8 10) (end 15 10) (width 0.25) (layer "F.Cu") (net 2))
  (via (at 15 10) (size 0.6) (drill 0.3) (layers "F.Cu" "B.Cu") (net 2))
  (zone (net 1) (layer "B.Cu")
    (polygon (pts (xy 0 0) (xy 20 0) (xy 20 20) (xy 0 20)))
  )
  (gr_line (start 0 0) (end 20 0) (layer "Edge.Cuts"))
  (gr_line (start 20 0) (end 20 15) (layer "Edge.Cuts"))
  (gr_line (start 20 15) (end 0 15) (layer "Edge.Cuts"))
  (gr_line (start 0 15) (end 0 0) (layer "Edge.Cuts"))
)
"#;

#[test]
fn parses_kicad_9_and_10_and_rejects_bad_versions() {
    let pcb9 = KicadPcb::parse(SAMPLE_PCB).unwrap();
    assert_eq!(pcb9.major_version, 9);
    assert_eq!(pcb9.copper_layer_count(), 2);
    let (w, h) = pcb9.outline_size().unwrap();
    assert!((w.into_base() - 0.020).abs() < 1e-12);
    assert!((h.into_base() - 0.015).abs() < 1e-12);

    let pcb10 = KicadPcb::parse(&SAMPLE_PCB.replace("20241229", "20260206")).unwrap();
    assert_eq!(pcb10.major_version, 10);

    for version in ["20210101", "20260624", "2026"] {
        assert!(KicadPcb::parse(&SAMPLE_PCB.replace("20241229", version)).is_err());
    }
    assert!(KicadPcb::parse("(kicad_sch (version 20250114))").is_err());
}

#[test]
fn converts_to_board_and_round_trips_through_write() {
    let pcb = KicadPcb::parse(SAMPLE_PCB).unwrap();
    let board = pcb.to_board(()).unwrap();
    assert_eq!(board.nets.len(), 2);
    assert_eq!(board.pads.len(), 2);
    assert_eq!(board.tracks.len(), 2);
    assert_eq!(board.vias.len(), 1);
    assert_eq!(board.zones.len(), 1);
    assert_eq!(board.tracks[0].width, Nm::from_mm(0.25));
    assert_eq!(board.vias[0].drill, Nm::from_mm(0.3));

    let mut out = Vec::new();
    pcb.write(&mut out).unwrap();
    let reparsed = KicadPcb::parse(std::str::from_utf8(&out).unwrap()).unwrap();
    assert_eq!(reparsed.nets, pcb.nets);
    assert_eq!(reparsed.segments, pcb.segments);
    assert_eq!(reparsed.vias, pcb.vias);
    assert_eq!(reparsed.zones, pcb.zones);
    assert_eq!(reparsed.outline, pcb.outline);
}

#[test]
fn rotated_footprint_pads_round_trip() {
    let rotated = SAMPLE_PCB.replace("(at 10 10 0)", "(at 10 10 35)");
    let pcb = KicadPcb::parse(&rotated).unwrap();
    let mut out = Vec::new();
    pcb.write(&mut out).unwrap();
    let reparsed = KicadPcb::parse(std::str::from_utf8(&out).unwrap()).unwrap();
    assert_eq!(reparsed.footprints.len(), 1);
    for (a, b) in pcb.footprints[0]
        .pads
        .iter()
        .zip(&reparsed.footprints[0].pads)
    {
        assert!((a.pos.x.0 - b.pos.x.0).abs() <= 2);
        assert!((a.pos.y.0 - b.pos.y.0).abs() <= 2);
    }
}

#[test]
fn converted_board_runs_native_contact_drc() {
    use electra_board::rules::contact::{Conductor, Finding, check};
    use std::collections::BTreeSet;

    let pcb = KicadPcb::parse(SAMPLE_PCB).unwrap();
    let board = pcb.to_board(()).unwrap();
    let to_conductors = |b: &electra_board::board::Board<()>| -> Vec<Conductor> {
        let mut items = Vec::new();
        for t in &b.tracks {
            items.push(Conductor {
                net: t.net,
                axis: [t.start, t.end],
                width: t.width,
                layers: [t.layer.0, t.layer.0],
                terminal: false,
                drill: None,
            });
        }
        for v in &b.vias {
            items.push(Conductor {
                net: v.net,
                axis: [v.pos, v.pos],
                width: v.diameter,
                layers: [v.from.0, v.to.0],
                terminal: false,
                drill: Some(v.drill),
            });
        }
        items
    };

    let clean = to_conductors(&board);
    let mut findings = Vec::new();
    check(
        &clean,
        Nm::from_mm(0.2),
        Nm::from_mm(0.2),
        Nm::from_mm(0.1),
        &BTreeSet::new(),
        |f| findings.push(f),
    )
    .unwrap();
    assert!(findings.is_empty(), "expected clean DRC, got {findings:?}");

    // Bring net 1 segment too close to net 2 segment to trigger a clearance/short finding.
    let close_pcb = SAMPLE_PCB.replace(
        "(segment (start 9.2 10) (end 5 10)",
        "(segment (start 10.6 10) (end 12 10)",
    );
    let close_board = KicadPcb::parse(&close_pcb).unwrap().to_board(()).unwrap();
    let bad = to_conductors(&close_board);
    findings.clear();
    check(
        &bad,
        Nm::from_mm(0.2),
        Nm::from_mm(0.2),
        Nm::from_mm(0.1),
        &BTreeSet::new(),
        |f| findings.push(f),
    )
    .unwrap();
    assert!(
        findings
            .iter()
            .any(|f| matches!(f, Finding::Short(_, _) | Finding::Clearance(_, _))),
        "expected Short/Clearance finding, got {findings:?}"
    );
}

/// A board of four layers in the form of KiCad 10, where nets have only names.
const NAMED: &str = r#"(kicad_pcb (version 20260206)
  (layers (0 "F.Cu" signal) (4 "In1.Cu" power) (6 "In2.Cu" signal) (2 "B.Cu" signal) (25 "Edge.Cuts" user))
  (footprint "Lib:A" (layer "F.Cu") (at 10 10 90) (property "Reference" "J1")
    (pad "1" thru_hole oval (at 2 0 90) (size 1 2) (drill oval 0.5 1.5 (offset 0.1 0)) (layers "*.Cu" "*.Mask") (net "GND"))
    (pad "2" smd roundrect (at 0 3 90) (size 1 2) (layers "F.Cu" "F.Paste") (roundrect_rratio 0.2) (net "A \"b\""))
    (pad "" np_thru_hole circle (at 0 0) (size 3 3) (drill 3) (layers "*.Cu" "*.Mask"))
    (pad "" smd rect (at 0 0) (size 1 1) (layers "F.Paste"))
    (fp_line (start 0 0) (end 1 0) (stroke (width 0.1)) (layer "Edge.Cuts")))
  (segment (start 10 8) (end 20 8) (width 0.2) (layer "In2.Cu") (net "GND"))
  (segment (start 0 0) (end 1 0) (width 0.2) (layer "F.Cu"))
  (arc (start 1 0) (mid 0.707107 0.707107) (end 0 1) (width 0.3) (layer "B.Cu") (net "A \"b\""))
  (via blind (at 3 3) (size 0.5) (drill 0.2) (layers "F.Cu" "In1.Cu") (net "GND"))
  (zone (net "GND") (layers "F.Cu" "B.Cu") (priority 7) (polygon (pts (xy 0 0) (xy 9 0) (arc (start 9 0) (mid 10 1) (end 9 2)) (xy 0 9)))
    (filled_polygon (layer "B.Cu") (pts (xy 1 1) (xy 8 1) (xy 1 8))))
  (zone (net "") (layers "*.Cu") (keepout (tracks not_allowed) (vias allowed)) (polygon (pts (xy 0 0) (xy 1 0) (xy 1 1))))
  (gr_circle (center 50 50) (end 60 50) (stroke (width 0.1)) (layer "Edge.Cuts"))
  (gr_rect (start 0 0) (end 5 5) (stroke (width 0.1)) (layer "F.SilkS"))
)"#;

#[test]
fn nets_layers_and_curves_of_kicad_10_reach_the_board() {
    use electra_board::board::{LayerId, ViaKind};
    let pcb = KicadPcb::parse(NAMED).unwrap();
    let names: Vec<_> = pcb.nets.iter().map(|net| net.name.as_str()).collect();
    assert_eq!(names, ["GND", "A \"b\""]);
    let board = pcb.to_board(()).unwrap();
    // The stack runs from the front over the inner layers to the back.
    assert_eq!(board.tracks[0].layer, LayerId(2));
    assert_eq!(board.pads.len(), 2);
    assert_eq!(board.pads[0].layers, [0, 1, 2, 3].map(LayerId));
    assert_eq!(
        board.nets[board.pads[0].net.unwrap().0 as usize].name,
        "GND"
    );
    // Copper without a net has one of its own.
    assert_eq!(board.nets[board.tracks[1].net.0 as usize].name, "");
    assert_eq!(board.vias[0].kind, ViaKind::Micro);
    assert_eq!(board.zones.len(), 2);
    assert_eq!(board.zones[1].layer, LayerId(3));
    let arc = &board.tracks[2..];
    let length: f64 = arc.iter().map(|t| t.start.euclid(t.end).into_base()).sum();
    assert!(
        (length - 1e-3 * std::f64::consts::FRAC_PI_2).abs() < 2e-6,
        "{length}"
    );
    assert!(arc.iter().all(|t| t.layer == LayerId(3)));
    // A turn of 90 degrees takes the right side of a footprint to its top.
    let j1 = &pcb.footprints[0];
    let at = |x, y| electra_board::geom::Point::new(Nm::from_mm(x), Nm::from_mm(y));
    assert_eq!(j1.pads[0].pos, at(10., 8.));
    assert_eq!(j1.pads[1].pos, at(13., 10.));
    assert_eq!(j1.pads[0].drill, Some([Nm::from_mm(0.5), Nm::from_mm(1.5)]));
    assert_eq!(pcb.outline[0], (at(10., 10.), at(10., 9.)));
    let (width, height) = pcb.outline_size().unwrap();
    assert!((width.into_base() - 0.05).abs() < 1e-9 && (height.into_base() - 0.051).abs() < 1e-9);
}

#[test]
fn a_written_board_reads_back_as_it_was() {
    let mut pcb = KicadPcb::parse(NAMED).unwrap();
    let mut out = Vec::new();
    pcb.write(&mut out).unwrap();
    let back = KicadPcb::parse(std::str::from_utf8(&out).unwrap()).unwrap();
    // The file is one of KiCad 9.
    pcb.version = "20241229".into();
    pcb.major_version = 9;
    assert_eq!(back, pcb);
}

#[test]
fn what_a_board_cannot_hold_is_listed_or_refused() {
    let with =
        |more: &str| KicadPcb::parse(&NAMED.replace("  (gr_rect", &format!("{more}\n  (gr_rect")));
    for (more, listed) in [
        (
            "(gr_text \"x\" (at 0 0) (layer \"F.Cu\"))",
            "gr_text on F.Cu",
        ),
        (
            "(gr_poly (pts (xy 0 0) (xy 1 0) (xy 1 1)) (layer \"B.Cu\"))",
            "poly on B.Cu",
        ),
        (
            "(footprint \"x\" (at 0 0) (property \"Reference\" \"U1\") \
             (pad \"1\" smd custom (at 0 0) (size 1 1) (layers \"F.Cu\")))",
            "U1: custom shape of pad 1",
        ),
    ] {
        let pcb = with(more).unwrap();
        assert_eq!(pcb.omitted, [listed]);
        assert!(pcb.write(&mut Vec::new()).is_err());
    }
    let cut = with(
        "(zone (net \"GND\") (layer \"F.Cu\") (polygon (pts (xy 0 0) (xy 9 0) (xy 0 9))) \
         (polygon (pts (xy 1 1) (xy 2 1) (xy 1 2))))",
    );
    assert!(cut.unwrap().to_board(()).is_err());
    for bad in [
        "(segment (start 0 0) (end 1 1) (width 0.1) (layer \"In9.Cu\") (net \"GND\"))",
        "(segment (start 0 0) (end 1 1) (width 0.1) (layer \"F.Cu\") (net 5))",
        "(segment (start 0 0) (end nan 1) (width 0.1) (layer \"F.Cu\") (net \"GND\"))",
        "(segment (start 0 0) (width 0.1) (layer \"F.Cu\") (net \"GND\"))",
        "(via (at 0 0) (size 1) (drill 0.5) (layers \"F.Cu\") (net \"GND\"))",
        "(footprint \"x\" (at 0 0) (pad \"1\" smd star (at 0 0) (size 1 1) (layers \"F.Cu\")))",
    ] {
        assert!(with(bad).is_err(), "{bad}");
    }
}

/// NAMED with more objects.
fn with(more: &str) -> KicadPcb {
    KicadPcb::parse(&NAMED.replace("  (gr_rect", &format!("{more}\n  (gr_rect"))).unwrap()
}

#[test]
fn copper_with_an_opening_in_the_mask_is_read() {
    let base = with("");
    let pcb = with(
        "(segment (start 0 0) (end 1 0) (width 0.2) (layers \"F.Cu\" \"F.Mask\") (net \"GND\")) \
         (gr_line (start 0 0) (end 1 0) (stroke (width 0.2)) (layers \"F.Mask\" \"B.Cu\")) \
         (arc (start 1 0) (mid 0.7 0.7) (end 0 1) (width 0.3) (layers \"B.Cu\" \"B.Mask\"))",
    );
    assert_eq!(pcb.segments.len(), base.segments.len() + 2);
    assert_eq!(pcb.arcs.len(), base.arcs.len() + 1);
    let layers: Vec<_> = pcb.segments.iter().map(|s| s.layer).collect();
    assert_eq!(layers[layers.len() - 2..], [0, 2]);
    for (more, listed) in [
        (
            "(gr_poly (pts (xy 0 0) (xy 1 0) (xy 1 1)) (layers \"F.Cu\" \"F.Mask\"))",
            "poly on F.Cu",
        ),
        (
            "(footprint \"x\" (property \"Reference\" \"U1\") (fp_circle (center 0 0) (end 1 0) \
             (layers \"B.Cu\" \"B.Mask\")))",
            "U1: circle on B.Cu",
        ),
        (
            "(via (at 0 0) (size 1) (drill 0.5) (tertiary_drill (size 0.7)) (layers \"F.Cu\" \"B.Cu\"))",
            "tertiary drill of a via",
        ),
        (
            "(footprint \"x\" (property \"Reference\" \"U1\") (pad \"1\" thru_hole circle (at 0 0) \
             (size 2 2) (drill 1) (backdrill (size 1.5)) (layers \"*.Cu\")))",
            "U1: backdrill of pad 1",
        ),
        (
            "(zone (net \"GND\") (layer \"F.Cu\") (fill yes (mode hatch)) \
             (polygon (pts (xy 0 0) (xy 9 0) (xy 0 9))))",
            "zone: hatched fill",
        ),
    ] {
        assert_eq!(with(more).omitted, [listed]);
    }
}

#[test]
fn a_rounded_edge_has_round_corners() {
    let edge = |more: &str| {
        let before = with("").outline.len();
        with(more).outline.split_off(before)
    };
    let at = |x, y| electra_board::geom::Point::new(Nm::from_mm(x), Nm::from_mm(y));
    let round = edge(
        "(gr_rect (start 0 0) (end 100 80) (radius 5) (stroke (width 0.1)) (layer \"Edge.Cuts\"))",
    );
    let length: f64 = round.iter().map(|(a, b)| a.euclid(*b).into_base()).sum();
    let exact = 1e-3 * (2. * (90. + 70.) + 10. * std::f64::consts::PI);
    assert!((length - exact).abs() < 1e-5, "{length} {exact}");
    assert!(round.iter().all(|(a, _)| *a != at(0., 0.)));
    assert!(round.iter().any(|(a, b)| [*a, *b].contains(&at(5., 0.))));
    assert!(round.windows(2).all(|pair| pair[0].1 == pair[1].0));
    assert_eq!(round[0].0, round[round.len() - 1].1);
    // The radius ends at half of the short side.
    let pill = edge("(gr_rect (start 4 2) (end 0 0) (radius 9) (layer \"Edge.Cuts\"))");
    let length: f64 = pill.iter().map(|(a, b)| a.euclid(*b).into_base()).sum();
    assert!((length - 1e-3 * (4. + 2. * std::f64::consts::PI)).abs() < 1e-5);
}

#[test]
fn rings_and_the_settings_of_a_fill_are_kept() {
    use electra_board::board::ZoneFill;
    use electra_board::kicad::{KicadConnection, KicadRings};
    let mut pcb = with(
        "(via (at 1 1) (size 1) (drill 0.5) (layers \"F.Cu\" \"B.Cu\") (remove_unused_layers yes) \
         (keep_end_layers no) (net \"GND\")) \
         (footprint \"x\" (layer \"F.Cu\") (at 0 0) (property \"Reference\" \"U1\") \
         (pad \"1\" thru_hole circle (at 0 0) (size 2 2) (drill 1) (layers \"*.Cu\") \
         (remove_unused_layers) (keep_end_layers)) \
         (pad \"\" np_thru_hole circle (at 5 0) (size 5 5) (drill 3) (layers \"*.Cu\"))) \
         (zone (net \"GND\") (layer \"F.Cu\") (connect_pads yes (clearance 0.3)) (min_thickness 0.2) \
         (fill yes (thermal_gap 0.4) (thermal_bridge_width 0.6)) \
         (polygon (pts (xy 0 0) (xy 9 0) (xy 0 9))) \
         (filled_polygon (layer \"F.Cu\") (pts (xy 1 1) (xy 8 1) (xy 1 8)))) \
         (zone (net \"\") (layer \"F.Cu\") (placement (enabled yes) (sheetname \"a\")) \
         (polygon (pts (xy 0 0) (xy 9 0) (xy 0 9))))",
    );
    assert_eq!(pcb.vias[1].rings, KicadRings::Connected);
    assert_eq!(
        pcb.footprints[1].pads[0].rings,
        KicadRings::ConnectedAndEnds
    );
    let zone = &pcb.zones[2];
    assert_eq!(zone.connection, KicadConnection::Solid);
    assert_eq!(zone.clearance, Some(Nm::from_mm(0.3)));
    assert_eq!(zone.min_thickness, Some(Nm::from_mm(0.2)));
    assert_eq!(zone.thermal, Some([0.4, 0.6].map(Nm::from_mm)));
    assert!(pcb.zones[3].keepout.is_some());
    let board = pcb.to_board(()).unwrap();
    // The ring around a hole without plating is copper without a net.
    assert_eq!(board.pads.len(), 4);
    assert_eq!(board.pads[3].net, None);
    assert_eq!(board.zones[2].fill, ZoneFill::Solid);

    let mut out = Vec::new();
    pcb.write(&mut out).unwrap();
    let text = std::str::from_utf8(&out).unwrap();
    // KiCad 9 draws a border around fills without this.
    assert!(text.contains("(filled_areas_thickness no) (fill yes "));
    let ends =
        with("(via (at 1 1) (size 1) (drill 0.5) (layers \"F.Cu\" \"B.Cu\") (start_end_only yes))");
    assert_eq!(ends.vias[1].rings, KicadRings::Ends);
    assert!(ends.write(&mut Vec::new()).is_err());
    let area = "(zone (net \"\") (layer \"F.Cu\") (keepout (tracks allowed)) (fill (mode hatch)) \
                (polygon (pts (xy 0 0) (xy 9 0) (xy 0 9))))";
    assert!(with(area).omitted.is_empty());
    let border = KicadPcb::parse(&text.replace("(filled_areas_thickness no)", "")).unwrap();
    assert!(
        border
            .omitted
            .contains(&"zone: border of the fill".to_owned())
    );
    pcb.version = "20241229".into();
    pcb.major_version = 9;
    assert_eq!(KicadPcb::parse(text).unwrap(), pcb);
}
