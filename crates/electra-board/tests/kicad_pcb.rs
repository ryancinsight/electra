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
    (pad "1" smd rect (at -0.8 0) (layers "F.Cu") (net 1 "GND"))
    (pad "2" smd rect (at 0.8 0) (layers "F.Cu") (net 2 "SIG"))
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

    let pcb10 = KicadPcb::parse(&SAMPLE_PCB.replace("20241229", "20260401")).unwrap();
    assert_eq!(pcb10.major_version, 10);

    assert!(KicadPcb::parse(&SAMPLE_PCB.replace("20241229", "20210101")).is_err());
    assert!(KicadPcb::parse("(kicad_sch (version 20250114))").is_err());
}

#[test]
fn converts_to_board_and_round_trips_through_write() {
    let pcb = KicadPcb::parse(SAMPLE_PCB).unwrap();
    let board = pcb.to_board(());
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
    let board = pcb.to_board(());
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
    let close_board = KicadPcb::parse(&close_pcb).unwrap().to_board(());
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
