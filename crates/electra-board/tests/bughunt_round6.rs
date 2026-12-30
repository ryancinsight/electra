//! Bug Hunt Round 6 regression tests for `electra-board` (R6-1–R6-6, R6-12, R6-13).

use aequitas::systems::si::quantities::Length;
use electra_board::board::{Board, LayerId, NetClassKind, Pad, Via, ViaKind};
use electra_board::fabrication::{BoardSnapshot, FabricationError};
use electra_board::geom::{GridSpec, Nm, Point};
use electra_board::kicad::KicadPcb;
use electra_board::place::array_floorplan::{
    ArrayFloorplanSpec, ArrayTopology, FloorplanError, floorplan_array,
};
use electra_board::verify::lvs;

const BASE_PCB: &str = r#"(kicad_pcb (version 20241229)
  (layers
    (0 "F.Cu" signal)
    (31 "B.Cu" signal)
    (44 "Edge.Cuts" user)
  )
  (net 0 "")
  (net 1 "GND")
  __EXTRA__
)"#;

fn parse_with(extra: &str) -> KicadPcb {
    KicadPcb::parse(&BASE_PCB.replace("__EXTRA__", extra)).unwrap()
}

#[test]
fn r6_1_rotated_fp_rect_keeps_fillets_and_degenerate_rect_never_corrupts_outline() {
    // 1. Valid 10x10 mm square with 2 mm corner radius inside a 45-degree rotated footprint.
    let valid = parse_with(
        r#"(footprint "Lib:Sq" (layer "F.Cu") (at 20 20 45)
            (fp_rect (start 0 0) (end 10 10) (radius 2) (layer "Edge.Cuts"))
        )"#,
    );
    // A rounded square has > 4 outline segments (fillet arcs at all 4 corners).
    assert!(
        valid.outline.len() > 8,
        "45-deg rotated fp_rect lost its rounded fillets (got {} segments)",
        valid.outline.len()
    );
    let perimeter: f64 = valid
        .outline
        .iter()
        .map(|(a, b)| a.euclid(*b).into_base())
        .sum();
    let expected = 1e-3 * (4.0 * (10.0 - 4.0) + 2.0 * std::f64::consts::PI * 2.0);
    assert!(
        (perimeter - expected).abs() < 5e-5,
        "rounded rotated perimeter {perimeter} != expected {expected}"
    );

    // 2. Degenerate zero-height fp_rect rotated 45 degrees must NOT produce (0, 0) NaN artifacts.
    let degen = parse_with(
        r#"(footprint "Lib:Deg" (layer "F.Cu") (at 50 50 45)
            (fp_rect (start 0 0) (end 10 0) (radius 1) (layer "Edge.Cuts"))
        )"#,
    );
    assert!(
        degen
            .outline
            .iter()
            .all(|&(a, b)| a != Point::new(Nm(0), Nm(0)) && b != Point::new(Nm(0), Nm(0))),
        "degenerate rotated fp_rect corrupted Edge.Cuts with (0, 0): {:?}",
        degen.outline
    );
}

#[test]
fn r6_2_hidden_texts_in_kicad_6_to_9_are_not_reported_omitted() {
    let pcb = parse_with(
        r#"(footprint "Lib:U" (layer "F.Cu") (at 0 0)
            (fp_text reference "U1" (at 0 0) (layer "F.Cu") hide (effects (font (size 1 1))))
            (property "Value" "R" (at 0 0) (layer "F.Cu") (effects (font (size 1 1)) (hide yes)))
            (fp_text_box "hidden box" (layer "F.Cu") (effects (font (size 1 1)) (hide yes)))
        )
        (gr_text "hidden board text" (at 0 0) (layer "F.Cu") (effects (font (size 1 1)) (hide yes)))
        (gr_text_box "hidden board box" (layer "B.Cu") (effects (font (size 1 1)) (hide yes)))
        (gr_text "bare hide" (at 0 0) (layer "F.Cu") hide (effects (font (size 1 1))))"#,
    );
    assert!(
        pcb.omitted.is_empty(),
        "hidden texts must not be reported in pcb.omitted, got {:?}",
        pcb.omitted
    );

    // Visible text — including literal text "hide" — MUST still be reported omitted.
    let visible = parse_with(
        r#"(gr_text "hide" (at 0 0) (layer "F.Cu") (effects (font (size 1 1)) (hide no)))"#,
    );
    assert_eq!(visible.omitted, ["gr_text on F.Cu"]);
}

#[test]
fn r6_3_single_layer_keepout_with_fb_cu_parses_and_retains_footprint_keepout() {
    let single_layer = r#"(kicad_pcb (version 20241229)
      (layers
        (0 "F.Cu" signal)
        (44 "Edge.Cuts" user)
      )
      (net 0 "")
      (zone (net 0) (layers "F&B.Cu")
        (keepout (tracks not_allowed) (vias not_allowed) (pads allowed) (copperpour not_allowed))
        (polygon (pts (xy 0 0) (xy 5 0) (xy 5 5) (xy 0 5)))
      )
      (footprint "Lib:Ant" (layer "F.Cu") (at 10 20 0)
        (zone (net 0) (layers "F&B.Cu")
          (keepout (tracks not_allowed) (vias allowed) (pads allowed) (copperpour not_allowed))
          (polygon (pts (xy 0 0) (xy 2 0) (xy 2 2) (xy 0 2)))
        )
      )
    )"#;
    let pcb = KicadPcb::parse(single_layer).expect("F&B.Cu keepout on 1-layer board must parse");
    assert_eq!(
        pcb.zones.len(),
        2,
        "both board and footprint keepout zones should be kept"
    );
    assert!(pcb.zones.iter().all(|z| z.keepout.is_some()));
    assert_eq!(pcb.zones[0].layers, [0]);
    assert_eq!(pcb.zones[1].layers, [0]);
    // Footprint keepout polygon should be placed at footprint origin (10, 20) mm.
    assert_eq!(
        pcb.zones[1].vertices[0],
        Point::new(Nm::from_mm(10.0), Nm::from_mm(20.0))
    );

    // Non-keepout copper zone with F&B.Cu on a 1-layer board must still error.
    let bad_copper = r#"(kicad_pcb (version 20241229)
      (layers (0 "F.Cu" signal))
      (net 0 "")
      (zone (net 0) (layers "F&B.Cu")
        (polygon (pts (xy 0 0) (xy 5 0) (xy 5 5)))
      )
    )"#;
    assert!(KicadPcb::parse(bad_copper).is_err());
}

#[test]
fn r6_4_kicad8_copper_table_and_multilayer_drawings_are_not_dropped() {
    // 1. KiCad 8+ table storing (layer "F.Cu") inside (cells (table_cell ...)).
    let tbl = parse_with(
        r#"(table (column_count 1)
            (cells
                (table_cell "A" (layer "F.Cu"))
                (table_cell "B" (layer "F.Cu"))
            )
        )"#,
    );
    assert_eq!(tbl.omitted, ["table on F.Cu"]);

    // 2. Multi-layer copper drawing (layers "F.Cu" "B.Cu") emits both segments.
    let multi_cu = parse_with(
        r#"(gr_line (start 0 0) (end 5 0) (stroke (width 0.2)) (layers "F.Cu" "B.Cu"))"#,
    );
    assert_eq!(multi_cu.segments.len(), 2);
    let layers: Vec<u16> = multi_cu.segments.iter().map(|s| s.layer).collect();
    assert_eq!(layers, [0, 31]);

    // 3. Mixed Edge.Cuts + F.Cu keeps BOTH outline and copper segment.
    let mixed = parse_with(
        r#"(gr_line (start 0 0) (end 5 0) (stroke (width 0.2)) (layers "Edge.Cuts" "F.Cu"))"#,
    );
    assert_eq!(mixed.outline.len(), 1);
    assert_eq!(mixed.segments.len(), 1);
    assert_eq!(mixed.segments[0].layer, 0);
}

#[test]
fn r6_5_board_snapshot_rejects_empty_layer_name() {
    let bad = "\
grid,1
layer,
edge,0,0,1000,0,board
edge,1000,0,1000,1000,board
edge,1000,1000,0,0,board
";
    assert!(matches!(
        BoardSnapshot::parse(bad),
        Err(FabricationError::Invalid { .. })
    ));
}

#[test]
fn r6_6_lvs_detects_via_to_pad_overlap_and_filters_out_of_range_vias_and_pads() {
    let spec = GridSpec {
        nx: 10,
        ny: 10,
        nlayers: 2,
        origin: Point::new(Nm(0), Nm(0)),
        pitch: Nm::from_mm(1.0),
    };

    // 1. Via-to-pad annular-ring overlap on different grid cells must report a short.
    let mut b1 = Board::new(spec);
    let n1 = b1.add_net("NET_A", NetClassKind::Signal);
    let n2 = b1.add_net("NET_B", NetClassKind::Signal);
    // Pad of NET_A at x = 1.45 mm (cell 1), via of NET_B at x = 1.55 mm (cell 2) with diameter 0.4 mm (r = 0.2 mm > 0.1 mm).
    b1.add_pad(Pad {
        pos: Point::new(Nm::from_mm(1.45), Nm::from_mm(1.0)),
        layers: vec![LayerId(0)],
        net: Some(n1),
    });
    b1.add_pad(Pad {
        pos: Point::new(Nm::from_mm(1.55), Nm::from_mm(1.0)),
        layers: vec![LayerId(1)],
        net: Some(n2),
    });
    b1.vias.push(Via {
        pos: Point::new(Nm::from_mm(1.55), Nm::from_mm(1.0)),
        drill: Nm::from_mm(0.2),
        diameter: Nm::from_mm(0.4),
        net: n2,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Through,
        filled: false,
    });
    let rep1 = lvs(&b1);
    assert!(!rep1.pass, "via-to-pad annular overlap must fail LVS");
    assert_eq!(rep1.shorts, [("NET_A".to_owned(), "NET_B".to_owned())]);

    // 2. Out-of-range vias, out-of-range single-layer pads, and empty-layer pads must NOT clamp onto valid layers.
    let mut b2 = Board::new(spec);
    let a = b2.add_net("A", NetClassKind::Signal);
    let b = b2.add_net("B", NetClassKind::Signal);
    let c = b2.add_net("C", NetClassKind::Signal);
    let pos = Point::new(Nm::from_mm(2.0), Nm::from_mm(2.0));
    b2.add_pad(Pad {
        pos,
        layers: vec![LayerId(0)],
        net: Some(a),
    });
    b2.add_pad(Pad {
        pos,
        layers: vec![LayerId(1)],
        net: Some(b),
    });
    // Out-of-range single-layer pad on LayerId(9) and empty-layer pad on C must not short with A or B.
    b2.add_pad(Pad {
        pos,
        layers: vec![LayerId(9)],
        net: Some(c),
    });
    b2.add_pad(Pad {
        pos,
        layers: vec![],
        net: Some(c),
    });
    // Out-of-range via on LayerId(5)..LayerId(6) must not clamp to LayerId(1).
    b2.vias.push(Via {
        pos,
        drill: Nm::from_mm(0.2),
        diameter: Nm::from_mm(0.6),
        net: c,
        from: LayerId(5),
        to: LayerId(6),
        kind: ViaKind::Buried,
        filled: false,
    });
    let rep2 = lvs(&b2);
    assert!(
        rep2.shorts.is_empty(),
        "out-of-range vias/pads must not create phantom shorts, got {:?}",
        rep2.shorts
    );
}

#[test]
fn r6_12_array_floorplan_handles_overflow_subnm_wavelength_and_single_row_hex() {
    // 1. Huge finite pitch must return Err(InvalidSpec), not panic on i64 overflow.
    assert_eq!(
        floorplan_array(ArrayFloorplanSpec {
            topology: ArrayTopology::Rectangular {
                columns: 2,
                rows: 2,
            },
            pitch: Length::from_base(1e10),
            element_diameter: Length::from_base(1e9),
            bond_pad_margin: Length::from_base(1e9),
            wavelength: None,
        })
        .unwrap_err(),
        FloorplanError::InvalidSpec
    );

    // 2. Sub-nm diameter (0.4 nm) must return Err(InvalidSpec) rather than Nm(0) with out-of-bounds pad.
    assert_eq!(
        floorplan_array(ArrayFloorplanSpec {
            topology: ArrayTopology::Rectangular {
                columns: 1,
                rows: 1,
            },
            pitch: Length::from_base(1e-9),
            element_diameter: Length::from_base(0.4e-9),
            bond_pad_margin: Length::from_base(0.0),
            wavelength: None,
        })
        .unwrap_err(),
        FloorplanError::InvalidSpec
    );

    // 3. Invalid wavelength (NaN, <= 0, Inf) must return Err(InvalidSpec).
    for bad_lam in [f64::NAN, 0.0, -1e-3, f64::INFINITY] {
        assert_eq!(
            floorplan_array(ArrayFloorplanSpec {
                topology: ArrayTopology::Rectangular {
                    columns: 2,
                    rows: 2,
                },
                pitch: Length::from_base(100e-6),
                element_diameter: Length::from_base(50e-6),
                bond_pad_margin: Length::from_base(100e-6),
                wavelength: Some(Length::from_base(bad_lam)),
            })
            .unwrap_err(),
            FloorplanError::InvalidSpec
        );
    }

    // 4. Hexagonal with rows == 1 must be centered symmetrically around x == 0.
    let hex1 = floorplan_array(ArrayFloorplanSpec {
        topology: ArrayTopology::Hexagonal {
            columns: 3,
            rows: 1,
        },
        pitch: Length::from_base(100e-6),
        element_diameter: Length::from_base(50e-6),
        bond_pad_margin: Length::from_base(100e-6),
        wavelength: None,
    })
    .unwrap();
    let mean_x: i64 = hex1.elements.iter().map(|e| e.center.x.0).sum::<i64>() / 3;
    assert_eq!(mean_x, 0, "rows==1 hex array must be centered at x=0");
    // Every bond pad lies inside die_bounds.
    let [bx0, by0, bx1, by1] = hex1.die_bounds;
    for el in &hex1.elements {
        assert!(el.bond_pad.x >= bx0 && el.bond_pad.x <= bx1);
        assert!(el.bond_pad.y >= by0 && el.bond_pad.y <= by1);
    }
}

#[test]
fn r6_13_kicad_pcb_huge_circle_is_bounded() {
    let pcb = parse_with(
        r#"(gr_circle (center 0 0) (end 500000 0) (stroke (width 0.1)) (layer "Edge.Cuts"))"#,
    );
    assert!(pcb.outline.len() <= 10_010);
    assert!(pcb.outline.len() >= 100);
}

#[test]
fn r6_3_single_layer_board_fb_cu_drawing_does_not_fail_eagerly() {
    let text = r#"(kicad_pcb (version 20240108) (generator "test")
        (layers
            (0 "F.Cu" signal)
            (44 "Edge.Cuts" user)
        )
        (net 0 "")
        (gr_line (start 0 0) (end 10 0) (stroke (width 0.2)) (layers "F&B.Cu"))
    )"#;
    let pcb = KicadPcb::parse(text).expect("single-layer board with F&B.Cu drawing parses");
    assert_eq!(pcb.segments.len(), 1);
}
