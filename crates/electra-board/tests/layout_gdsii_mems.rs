//! Verification of Track 3 curved/Euler geometry, active meanders, coupled differential pairs,
//! pure-Rust GDSII v6.0 binary I/O, MEMS/quantum mask DRC, and parametric array floorplanning.
use aequitas::systems::si::quantities::{Angle, Dimensionless, Length};
use aequitas::systems::si::units::Degree;
use electra_board::fabrication::gdsii::{
    GdsCell, GdsElement, GdsLibrary, GdsPathType, GdsTransform, decode_ibm_real8, encode_ibm_real8,
};
use electra_board::geom::{CircularArc, EulerBend, Nm, Point};
use electra_board::place::array_floorplan::{ArrayFloorplanSpec, ArrayTopology, floorplan_array};
use electra_board::route::{
    BendStyle, DiffPairRouteSpec, MeanderSpec, polyline_length, route_diff_pair,
    synthesize_cpw_resonator, synthesize_meander,
};
use electra_board::rules::mask_drc::{
    EnclosureRule, EtchReleaseRule, MaskDesignRules, MaskViolationKind, check_mask_drc,
};
use std::f64::consts::{FRAC_PI_2, PI};

#[test]
fn circular_arc_and_euler_bend_preserve_exact_length_curvature_and_chord_error() {
    let r = Nm(100_000); // 100 um
    let arc = CircularArc::tangent_turn(
        Point::new(Nm(0), Nm(0)),
        Angle::from_base(0.0),
        Angle::from_base(FRAC_PI_2),
        r,
    )
    .unwrap();
    let expected_arc_m = FRAC_PI_2 * 100e-6;
    assert!((arc.arc_length().into_base() - expected_arc_m).abs() < 1e-12);
    let arc_pts = arc.tessellate(Nm(50)); // 50 nm sagitta tolerance
    let arc_poly_len = polyline_length(&arc_pts).into_base();
    assert!((arc_poly_len - expected_arc_m).abs() / expected_arc_m < 1e-3);
    assert_eq!(arc.end_point(), Point::new(Nm(100_000), Nm(100_000)));

    // Euler bend: exact length L = 2 R_min * |turn|, zero curvature at entry & exit (G^2),
    // max curvature 1 / R_min at midpoint t = 0.5!
    let euler = EulerBend::new(
        Point::new(Nm(0), Nm(0)),
        Angle::from_base(0.0),
        Angle::from_base(FRAC_PI_2),
        r,
    )
    .unwrap();
    let expected_euler_m = 2.0 * FRAC_PI_2 * 100e-6;
    assert!((euler.arc_length().into_base() - expected_euler_m).abs() < 1e-12);
    assert!(euler.curvature(0.0).into_base().abs() < 1e-12);
    assert!(euler.curvature(1.0).into_base().abs() < 1e-12);
    assert!((euler.curvature(0.5).into_base() - 1.0 / 100e-6).abs() < 1e-6);
    assert!((euler.tangent_angle(1.0).into_base() - FRAC_PI_2).abs() < 1e-12);
    // Symmetric 90-deg Euler bend ends at x == y!
    let ep = euler.end_point();
    assert!(
        (ep.x.0 - ep.y.0).abs() <= 2,
        "expected x == y for 90-deg Euler bend, got {ep:?}"
    );
    let euler_pts = euler.tessellate(Nm(50));
    let euler_poly_len = polyline_length(&euler_pts).into_base();
    assert!(
        (euler_poly_len - expected_euler_m).abs() / expected_euler_m < 1e-3,
        "euler poly len {euler_poly_len} vs exact {expected_euler_m}"
    );
}

#[test]
fn active_meander_cpw_resonator_and_coupled_diff_pair_match_target_lengths() {
    // 1. Active serpentine delay-line with Euler bends hitting 5.0 mm across a 2.0 mm span.
    let meander = synthesize_meander(MeanderSpec {
        start: Point::new(Nm(0), Nm(0)),
        end: Point::new(Nm(2_000_000), Nm(0)),
        target_length: Length::from_base(5.0e-3),
        bend_radius: Nm(50_000),
        max_amplitude: Nm(600_000),
        lead_margin: Nm(100_000),
        bend_style: BendStyle::Euler,
        chord_error: Nm(100),
    })
    .unwrap();
    assert!(meander.lobes >= 2);
    assert!(
        meander.length_error.into_base().abs() < 1e-6,
        "meander length error {} m",
        meander.length_error.into_base()
    );
    assert_eq!(*meander.points.first().unwrap(), Point::new(Nm(0), Nm(0)));
    assert_eq!(
        *meander.points.last().unwrap(),
        Point::new(Nm(2_000_000), Nm(0))
    );

    // 2. Folded 5.0 mm quarter-wave superconducting CPW resonator inside a 1.0 mm box.
    let cpw = synthesize_cpw_resonator(
        Point::new(Nm(0), Nm(0)),
        Length::from_base(5.0e-3),
        Length::from_base(400e-6),
        Nm(1_000_000),
        Nm(50_000),
        BendStyle::Circular,
        Nm(100),
    )
    .unwrap();
    assert!(cpw.lobes >= 4);
    assert!(cpw.length_error.into_base().abs() < 1e-6);
    for p in &cpw.points {
        assert!(
            p.x.0 >= -5 && p.x.0 <= 1_000_005,
            "CPW point {p:?} escaped [0, 1_000_000] box!"
        );
    }

    // 3. Coupled differential pair around a 90-degree bend: inner rail is initially shorter by
    //    2 * (w + s) ~ 400 um; router automatically phase-matches skew down to <= 2 um!
    let pair = route_diff_pair(&DiffPairRouteSpec {
        centerline: vec![
            Point::new(Nm(0), Nm(0)),
            Point::new(Nm(3_000_000), Nm(0)),
            Point::new(Nm(3_000_000), Nm(3_000_000)),
        ],
        trace_width: Nm(100_000),
        pair_gap: Nm(100_000),
        max_skew: Nm(2_000),
        bump_radius: Nm(80_000),
        max_bump_amplitude: Nm(400_000),
        bend_style: BendStyle::Circular,
        chord_error: Nm(100),
    })
    .unwrap();
    assert!(pair.initial_skew.into_base() > 150e-6);
    assert!(pair.phase_matched);
    assert!(
        pair.final_skew.into_base() <= 2.1e-6,
        "final skew {} m",
        pair.final_skew.into_base()
    );
}

#[test]
fn gdsii_binary_ibm_real8_and_hierarchical_round_trip() {
    // Verify exact IBM System/360 64-bit Excess-64 float encoding/decoding!
    for &val in &[
        0.0,
        1.0,
        -1.0,
        1e-3,
        1e-9,
        90.0,
        180.0,
        1.5,
        12345.6789,
        -0.000_000_125,
    ] {
        let enc = encode_ibm_real8(val);
        let dec = decode_ibm_real8(enc);
        if val == 0.0 {
            assert_eq!(dec, 0.0);
        } else {
            assert!(
                (dec - val).abs() / val.abs() < 1e-14,
                "IBM REAL8 round-trip failed for {val}: got {dec}"
            );
        }
    }

    // Build a multi-cell library with BOUNDARY, PATH, SREF, and AREF and round-trip through binary bytes.
    let mut lib = GdsLibrary::new_nm("QUANTUM_MEMS_CHIP");
    let mut unit = GdsCell::new("JJ_CELL");
    unit.add_rect(1, 0, -200, -100, 200, 100);
    unit.add_nm_path(
        2,
        0,
        Nm(10_000),
        GdsPathType::Flush,
        &[Point::new(Nm(0), Nm(0)), Point::new(Nm(50_000), Nm(0))],
    )
    .unwrap();

    let mut top = GdsCell::new("TOP");
    top.elements.push(GdsElement::CellRef {
        cell_name: "JJ_CELL".into(),
        origin: (100_000, 200_000),
        transform: GdsTransform {
            reflect_x: true,
            magnification: Dimensionless::from_base(1.0),
            angle: Angle::from_unit::<Degree>(90.0),
        },
    });
    top.elements.push(GdsElement::ArrayRef {
        cell_name: "JJ_CELL".into(),
        columns: 4,
        rows: 4,
        reference_points: [(0, 0), (400_000, 0), (0, 400_000)],
        transform: GdsTransform::default(),
    });
    lib.cells.push(unit);
    lib.cells.push(top);

    let bytes = lib.to_bytes().unwrap();
    // Must begin with HEADER record (0x0006, 0x0002, 0x0258 = version 600).
    assert_eq!(&bytes[0..6], &[0x00, 0x06, 0x00, 0x02, 0x02, 0x58]);
    let parsed = GdsLibrary::from_bytes(&bytes).unwrap();
    assert_eq!(parsed.name, "QUANTUM_MEMS_CHIP");
    assert!((parsed.dbu_in_user_units - 1e-3).abs() < 1e-15);
    assert!((parsed.dbu.into_base() - 1e-9).abs() < 1e-21);
    assert_eq!(parsed.cells.len(), 2);
    assert_eq!(parsed.cells[0], lib.cells[0]);
    assert_eq!(parsed.cells[1], lib.cells[1]);
}

#[test]
fn mask_drc_detects_mems_and_quantum_violations_and_passes_clean_layout() {
    let rules = MaskDesignRules {
        min_widths: vec![(1, Nm(500)), (2, Nm(2_000))],
        min_spaces: vec![(1, Nm(1_000))],
        enclosures: vec![EnclosureRule {
            outer_layer: 10, // cavity membrane
            inner_layer: 11, // top electrode
            min_enclosure: Nm(2_000),
        }],
        etch_release: Some(EtchReleaseRule {
            membrane_layer: 10,
            etch_hole_layer: 12,
            max_undercut: Nm(15_000),
        }),
        min_angle_deg: 45.0,
        airbridge_rules: vec![(20, 2, Nm(1_500))],
    };

    // Faulty cell triggering all 6 violation kinds!
    let mut bad = GdsCell::new("BAD");
    bad.add_rect(1, 0, 0, 0, 300, 5_000); // MinWidth on layer 1 (300 < 500)
    bad.add_rect(1, 0, 800, 0, 2_000, 5_000); // MinSpace on layer 1 (gap = 500 < 1000)
    bad.add_rect(10, 0, 0, 0, 40_000, 40_000); // Membrane 40x40 um with NO etch holes -> EtchUndercutExceeded
    bad.add_rect(11, 0, 500, 500, 39_500, 39_500); // MinEnclosure (500 < 2000)
    // Sharp triangle with 26.6 deg vertex -> AcuteAngle (< 45 deg)
    bad.elements.push(GdsElement::Boundary {
        layer: 3,
        datatype: 0,
        points: vec![(0, 0), (10_000, 0), (10_000, 5_000), (0, 0)],
    });
    // Airbridge pier too close to layer-2 trace (500 nm < 1500 nm)
    bad.add_rect(2, 0, 0, 100_000, 20_000, 104_000);
    bad.add_rect(20, 0, 5_000, 104_500, 10_000, 108_000);

    let v = check_mask_drc(&bad, &rules);
    for expected in [
        MaskViolationKind::MinWidth,
        MaskViolationKind::MinSpace,
        MaskViolationKind::MinEnclosure,
        MaskViolationKind::EtchUndercutExceeded,
        MaskViolationKind::AcuteAngle,
        MaskViolationKind::AirbridgeClearance,
    ] {
        assert!(
            v.iter().any(|x| x.kind == expected),
            "expected violation {expected:?}, got {v:?}"
        );
    }

    // Clean cell with proper margins and etch holes passes with 0 violations!
    let mut good = GdsCell::new("GOOD");
    good.add_rect(1, 0, 0, 0, 1_000, 5_000);
    good.add_rect(1, 0, 3_000, 0, 4_000, 5_000);
    good.add_rect(10, 0, 0, 0, 20_000, 20_000);
    good.add_rect(11, 0, 3_000, 3_000, 17_000, 17_000);
    // Etch holes on a 10 um pitch covering the 20x20 um membrane (max dist ~7.07 um < 15 um)
    for &hx in &[5_000, 15_000] {
        for &hy in &[5_000, 15_000] {
            good.add_rect(12, 0, hx - 500, hy - 500, hx + 500, hy + 500);
        }
    }
    let clean_v = check_mask_drc(&good, &rules);
    assert!(
        clean_v.is_empty(),
        "expected clean mask DRC, got {clean_v:?}"
    );
}

#[test]
fn parametric_array_floorplanner_topologies_grating_lobe_and_gds_export() {
    let hex = floorplan_array(ArrayFloorplanSpec {
        topology: ArrayTopology::Hexagonal {
            columns: 4,
            rows: 4,
        },
        pitch: Length::from_base(150e-6),
        element_diameter: Length::from_base(100e-6),
        bond_pad_margin: Length::from_base(300e-6),
        wavelength: Some(Length::from_base(250e-6)), // lambda/2 = 125 um < 150 um -> warning!
    })
    .unwrap();
    assert_eq!(hex.elements.len(), 16);
    assert!((hex.min_center_spacing.into_base() - 150e-6).abs() < 1e-6);
    assert!((hex.min_kerf.into_base() - 50e-6).abs() < 1e-6);
    assert!(hex.grating_lobe_warning);

    let spiral = floorplan_array(ArrayFloorplanSpec {
        topology: ArrayTopology::FermatSpiral { count: 32 },
        pitch: Length::from_base(120e-6),
        element_diameter: Length::from_base(60e-6),
        bond_pad_margin: Length::from_base(200e-6),
        wavelength: Some(Length::from_base(500e-6)),
    })
    .unwrap();
    assert_eq!(spiral.elements.len(), 32);
    assert!(!spiral.grating_lobe_warning);

    let gds = hex.to_gdsii("CMUT_4X4", 1, 2, Nm(5_000)).unwrap();
    let bytes = gds.to_bytes().unwrap();
    let rt = GdsLibrary::from_bytes(&bytes).unwrap();
    assert_eq!(rt.cells.len(), 2);
    // 16 SREF + 16 fanout PATHs in ARRAY_TOP!
    assert_eq!(rt.cells[1].elements.len(), 32);
    let _ = PI;

    // Issue #303 regression: FermatSpiral with tight kerf (diam = 0.95 * pitch) must not overlap.
    let tight_spiral = floorplan_array(ArrayFloorplanSpec {
        topology: ArrayTopology::FermatSpiral { count: 64 },
        pitch: Length::from_base(100e-6),
        element_diameter: Length::from_base(95e-6),
        bond_pad_margin: Length::from_base(200e-6),
        wavelength: None,
    })
    .unwrap();
    assert!(
        tight_spiral.min_center_spacing.into_base() >= 99.9e-6,
        "spiral min_center_spacing={} m < pitch",
        tight_spiral.min_center_spacing.into_base()
    );
    assert!(
        tight_spiral.min_kerf.into_base() >= 4.9e-6,
        "spiral min_kerf={} m",
        tight_spiral.min_kerf.into_base()
    );
}

#[test]
fn diff_pair_bumps_protrude_outward_without_crossing_and_handle_small_skew() {
    use electra_board::geom::dist_seg_seg;
    // Right turn (inner rail is NEG) AND small skew (< (2*pi - 4)*R) AND large multi-lobe skew:
    for (centerline, bump_r, max_amp) in [
        // Right turn where NEG is shorter by 400 um
        (
            vec![
                Point::new(Nm(0), Nm(0)),
                Point::new(Nm(4_000_000), Nm(0)),
                Point::new(Nm(4_000_000), Nm(-4_000_000)),
            ],
            Nm(80_000),
            Nm(400_000),
        ),
        // Small skew: pair pitch 120 um -> 90-deg skew = 120 um < (2*pi - 4)*100 um = 228 um!
        (
            vec![
                Point::new(Nm(0), Nm(0)),
                Point::new(Nm(4_000_000), Nm(0)),
                Point::new(Nm(4_000_000), Nm(4_000_000)),
            ],
            Nm(100_000),
            Nm(400_000),
        ),
    ] {
        let pair = route_diff_pair(&DiffPairRouteSpec {
            centerline,
            trace_width: Nm(60_000),
            pair_gap: Nm(60_000),
            max_skew: Nm(2_000),
            bump_radius: bump_r,
            max_bump_amplitude: max_amp,
            bend_style: BendStyle::Circular,
            chord_error: Nm(100),
        })
        .expect("diff pair routing must succeed");
        assert!(pair.final_skew.into_base() <= 2.1e-6);
        // Check minimum center-to-center distance between P and N rails >= (width + gap) * 0.95!
        let mut min_dist_m = f64::INFINITY;
        for wp in pair.positive.windows(2) {
            for wn in pair.negative.windows(2) {
                let d = dist_seg_seg(wp[0], wp[1], wn[0], wn[1]).into_base();
                if d < min_dist_m {
                    min_dist_m = d;
                }
            }
        }
        assert!(
            min_dist_m >= 110e-6,
            "diff pair rails crossed or violated clearance: min center-to-center={min_dist_m} m"
        );
    }
}

#[test]
fn mask_drc_handles_circular_membranes_non_bbox_enclosure_and_nested_space() {
    let mut cell = GdsCell::new("CIRCULAR_MEMS");
    // 50 um diameter circular cavity (32-gon) on layer 10 -> true width is 50 um!
    let r = 25_000.0_f64;
    let mut circle = Vec::with_capacity(33);
    for k in 0..=32 {
        let ang = 2.0 * PI * (k as f64 / 32.0);
        circle.push((
            (r * ang.cos()).round() as i32,
            (r * ang.sin()).round() as i32,
        ));
    }
    cell.elements.push(GdsElement::Boundary {
        layer: 10,
        datatype: 0,
        points: circle,
    });
    // Square electrode 40x40 um (half-side 20 um, corner at 28.28 um > 25 um cavity radius!)
    // Same bounding box [-20, 20] is strictly inside [-25, 25] by 5 um, YET corners protrude OUTSIDE!
    cell.add_rect(11, 0, -20_000, -20_000, 20_000, 20_000);

    // Nested overlapping rectangles on layer 1 (inner completely inside outer, 5 um away from edges)
    cell.add_rect(1, 0, 100_000, 0, 140_000, 40_000);
    cell.add_rect(1, 0, 110_000, 10_000, 130_000, 30_000);

    let rules = MaskDesignRules {
        min_widths: vec![(10, Nm(10_000))], // 10 um min width; 50 um circular membrane MUST PASS!
        min_spaces: vec![(1, Nm(2_000))],   // nested overlapping rects MUST FAIL MinSpace!
        enclosures: vec![EnclosureRule {
            outer_layer: 10,
            inner_layer: 11,
            min_enclosure: Nm(2_000), // protruding square corners MUST FAIL MinEnclosure!
        }],
        ..Default::default()
    };
    let v = check_mask_drc(&cell, &rules);
    assert!(
        !v.iter().any(|x| x.kind == MaskViolationKind::MinWidth),
        "50 um circular membrane falsely flagged for MinWidth: {v:?}"
    );
    assert!(
        v.iter().any(|x| x.kind == MaskViolationKind::MinEnclosure),
        "square protruding outside circular cavity missed by MinEnclosure: {v:?}"
    );
    assert!(
        v.iter().any(|x| x.kind == MaskViolationKind::MinSpace),
        "nested overlapping polygons missed by MinSpace: {v:?}"
    );

    // IBM REAL8 underflow edge case: 1e-80 must encode as 0.0, not ~1e-77.
    assert_eq!(decode_ibm_real8(encode_ibm_real8(1e-80)), 0.0);

    // GDSII stream validation: reject unclosed BGNSTR before ENDLIB and degenerate 2-vertex BOUNDARY.
    let mut bad_lib = GdsLibrary::new_nm("BAD_POLY");
    let mut bad_cell = GdsCell::new("C");
    bad_cell.elements.push(GdsElement::Boundary {
        layer: 1,
        datatype: 0,
        points: vec![(0, 0), (10, 0), (0, 0)],
    });
    bad_lib.cells.push(bad_cell);
    assert!(bad_lib.to_bytes().is_err());

    // Manually construct stream with HEADER, BGNSTR, ENDLIB (missing ENDSTR) -> must fail.
    let mut unclosed = Vec::new();
    unclosed.extend_from_slice(&[0x00, 0x06, 0x00, 0x02, 0x02, 0x58]); // HEADER 600
    unclosed.extend_from_slice(&[0x00, 0x04, 0x05, 0x02]); // BGNSTR (empty body)
    unclosed.extend_from_slice(&[0x00, 0x04, 0x04, 0x00]); // ENDLIB without ENDSTR
    assert!(GdsLibrary::from_bytes(&unclosed).is_err());

    // Issue #301 regression: airbridge pier strictly nested inside an underpass polygon (or vice versa)
    // must report AirbridgeClearance with measured == 0.0 even when edges are > min_clr apart.
    let mut ab_nested = GdsCell::new("AB_NESTED");
    ab_nested.add_rect(20, 0, 0, 0, 50_000, 50_000); // large underpass polygon
    ab_nested.add_rect(21, 0, 15_000, 15_000, 35_000, 35_000); // nested airbridge pier (15 um from edges)
    let ab_rules = MaskDesignRules {
        airbridge_rules: vec![(21, 20, Nm(2_000))],
        ..Default::default()
    };
    let ab_v = check_mask_drc(&ab_nested, &ab_rules);
    assert!(
        ab_v.iter()
            .any(|x| x.kind == MaskViolationKind::AirbridgeClearance && x.measured == 0.0),
        "nested airbridge pier missed by AirbridgeClearance: {ab_v:?}"
    );
    let mut ab_rev = GdsCell::new("AB_REV");
    ab_rev.add_rect(21, 0, 0, 0, 50_000, 50_000); // large pier polygon
    ab_rev.add_rect(20, 0, 15_000, 15_000, 35_000, 35_000); // nested underpass
    let ab_v_rev = check_mask_drc(&ab_rev, &ab_rules);
    assert!(
        ab_v_rev
            .iter()
            .any(|x| x.kind == MaskViolationKind::AirbridgeClearance && x.measured == 0.0),
        "nested underpass missed by AirbridgeClearance: {ab_v_rev:?}"
    );
    let mut ab_ok = GdsCell::new("AB_OK");
    ab_ok.add_rect(20, 0, 0, 0, 10_000, 10_000);
    ab_ok.add_rect(21, 0, 15_000, 0, 25_000, 10_000); // 5 um clearance >= 2 um
    assert!(check_mask_drc(&ab_ok, &ab_rules).is_empty());
}

#[test]
fn cpw_resonator_stays_strictly_inside_box_across_coupling_and_tail_regimes() {
    let origin = Point::new(Nm(100_000), Nm(200_000));
    let box_w = Nm(1_000_000);
    // Test Circular & Euler, short coupling_length < run_max, and target lengths hitting every
    // tail phase (including avail_edge < rem < avail_turn + len180).
    for style in [BendStyle::Circular, BendStyle::Euler] {
        for &target_mm in &[3.5, 4.9, 5.0, 5.15, 5.2, 5.3, 6.0] {
            let cpw = synthesize_cpw_resonator(
                origin,
                Length::from_base(target_mm * 1e-3),
                Length::from_base(300e-6), // strictly smaller than run_max!
                box_w,
                Nm(50_000),
                style,
                Nm(100),
            )
            .unwrap();
            assert!(
                cpw.length_error.into_base().abs() < 2e-6,
                "CPW length error {} m for style={style:?} target={target_mm} mm",
                cpw.length_error.into_base()
            );
            for p in &cpw.points {
                assert!(
                    p.x.0 >= origin.x.0 - 5 && p.x.0 <= origin.x.0 + box_w.0 + 5,
                    "CPW vertex {p:?} outside [{}, {}] for style={style:?} target={target_mm} mm",
                    origin.x.0,
                    origin.x.0 + box_w.0
                );
            }
        }
    }
}

#[test]
fn diff_pair_distributes_skew_across_multiple_segments_when_single_segment_insufficient() {
    use electra_board::geom::dist_seg_seg;
    // True 4-turn clockwise spiral with generous loop clearance: all 4 turns are 90-deg right turns,
    // accumulating ~1.6 mm of skew on the inner (NEG) rail across 5 segments of 1.6..2.8 mm each.
    // With bump_radius = 80 um and max_bump_amplitude = 175 um (leg_max = 15 um), even the longest
    // segment holds at most ~1.4 mm extra length (< 1.6 mm), so NO single segment suffices alone!
    let centerline = vec![
        Point::new(Nm(0), Nm(0)),
        Point::new(Nm(1_800_000), Nm(0)),
        Point::new(Nm(1_800_000), Nm(-1_800_000)),
        Point::new(Nm(-1_000_000), Nm(-1_800_000)),
        Point::new(Nm(-1_000_000), Nm(1_000_000)),
        Point::new(Nm(1_000_000), Nm(1_000_000)),
    ];
    let pair = route_diff_pair(&DiffPairRouteSpec {
        centerline,
        trace_width: Nm(100_000),
        pair_gap: Nm(100_000),
        max_skew: Nm(3_000),
        bump_radius: Nm(80_000),
        max_bump_amplitude: Nm(175_000),
        bend_style: BendStyle::Circular,
        chord_error: Nm(100),
    })
    .expect("multi-segment skew distribution must succeed");
    assert!(
        pair.initial_skew.into_base() > 1.4e-3,
        "initial skew={}",
        pair.initial_skew.into_base()
    );
    assert!(pair.phase_matched);
    assert!(
        pair.final_skew.into_base() <= 3.1e-6,
        "final skew {} m exceeds budget",
        pair.final_skew.into_base()
    );
    // Ensure rails do not cross each other.
    let mut min_dist = f64::INFINITY;
    for wp in pair.positive.windows(2) {
        for wn in pair.negative.windows(2) {
            min_dist = min_dist.min(dist_seg_seg(wp[0], wp[1], wn[0], wn[1]).into_base());
        }
    }
    assert!(
        min_dist >= 180e-6,
        "multi-segment diff pair crossed or violated pitch: min_dist={min_dist} m"
    );
}

#[test]
fn mask_drc_catches_concave_outer_enclosure_and_high_aspect_ratio_mems_etch_undercut() {
    // 1. Concave U-shaped outer polygon on layer 10 with a re-entrant notch dipping down to y = 6 um:
    //    Outer occupies [0, 40] x [0, 20] minus notch [15, 25] x [6, 20].
    //    Inner rect on layer 11 is [2, 38] x [2, 10]: all 4 corners (2,2), (38,2), (38,10), (2,10)
    //    lie strictly INSIDE the U-shape by >= 2 um, YET its top edge crosses RIGHT THROUGH the notch!
    let mut concave_cell = GdsCell::new("CONCAVE_ENCL");
    concave_cell.elements.push(GdsElement::Boundary {
        layer: 10,
        datatype: 0,
        points: vec![
            (0, 0),
            (40_000, 0),
            (40_000, 20_000),
            (25_000, 20_000),
            (25_000, 6_000),
            (15_000, 6_000),
            (15_000, 20_000),
            (0, 20_000),
            (0, 0),
        ],
    });
    concave_cell.add_rect(11, 0, 2_000, 2_000, 38_000, 10_000);
    let encl_rules = MaskDesignRules {
        enclosures: vec![EnclosureRule {
            outer_layer: 10,
            inner_layer: 11,
            min_enclosure: Nm(1_500),
        }],
        ..Default::default()
    };
    let v_encl = check_mask_drc(&concave_cell, &encl_rules);
    assert!(
        v_encl
            .iter()
            .any(|x| x.kind == MaskViolationKind::MinEnclosure),
        "concave outer notch crossing inner edge was missed: {v_encl:?}"
    );

    // 2. High-aspect-ratio (30:1) MEMS beam: 300 um long x 10 um wide on layer 10,
    //    max_undercut = 6 um. Etch holes every 10 um along the beam EXCEPT a missing gap
    //    between x = 140 um and x = 160 um (center at x = 150 um is 9.5 um > 6 um from holes!).
    //    A fixed 17x17 grid has x-spacing 300/16 = 18.75 um and could step right over the gap;
    //    adaptive sampling (nx = 128, spacing 2.34 um) MUST catch it!
    let mut beam_cell = GdsCell::new("BEAM_30_1");
    beam_cell.add_rect(10, 0, 0, 0, 300_000, 10_000);
    for k in 0..=30 {
        let hx = k * 10_000;
        if hx == 150_000 {
            continue; // missing etch hole in the middle of the 30:1 beam!
        }
        beam_cell.add_rect(12, 0, hx - 500, 4_500, hx + 500, 5_500);
    }
    let etch_rules = MaskDesignRules {
        etch_release: Some(EtchReleaseRule {
            membrane_layer: 10,
            etch_hole_layer: 12,
            max_undercut: Nm(6_000),
        }),
        ..Default::default()
    };
    let v_beam = check_mask_drc(&beam_cell, &etch_rules);
    assert!(
        v_beam
            .iter()
            .any(|x| x.kind == MaskViolationKind::EtchUndercutExceeded),
        "30:1 high-aspect-ratio MEMS beam under-etched zone was missed: {v_beam:?}"
    );
}

#[test]
fn independent_strict_calma_gdsii_v6_binary_grammar_verifier_and_validation() {
    // 1. Exact official IBM System/360 Excess-64 bit patterns!
    assert_eq!(
        u64::from_be_bytes(encode_ibm_real8(1.0)),
        0x4110_0000_0000_0000
    );
    assert_eq!(
        u64::from_be_bytes(encode_ibm_real8(-1.0)),
        0xC110_0000_0000_0000
    );
    assert_eq!(
        u64::from_be_bytes(encode_ibm_real8(0.5)),
        0x4080_0000_0000_0000
    );
    assert_eq!(u64::from_be_bytes(encode_ibm_real8(0.0)), 0);

    // 2. Build a full-featured library with odd-length ASCII names, BOUNDARY, PATH, SREF
    //    (with STRANS+MAG+ANGLE), and AREF (with COLROW).
    let mut lib = GdsLibrary::new_nm("ODD_LIB"); // 7 bytes -> must null-pad to 8!
    let mut unit = GdsCell::new("CELL1"); // 5 bytes -> must null-pad to 6!
    unit.add_rect(1, 0, -500, -250, 500, 250);
    unit.add_nm_path(
        2,
        1,
        Nm(1_000),
        GdsPathType::Round,
        &[Point::new(Nm(0), Nm(0)), Point::new(Nm(10_000), Nm(5_000))],
    )
    .unwrap();
    let mut top = GdsCell::new("TOP");
    top.elements.push(GdsElement::CellRef {
        cell_name: "CELL1".into(),
        origin: (1_000, 2_000),
        transform: GdsTransform {
            reflect_x: true,
            magnification: Dimensionless::from_base(2.0),
            angle: Angle::from_unit::<Degree>(45.0),
        },
    });
    top.elements.push(GdsElement::ArrayRef {
        cell_name: "CELL1".into(),
        columns: 3,
        rows: 2,
        reference_points: [(0, 0), (30_000, 0), (0, 20_000)],
        transform: GdsTransform {
            reflect_x: false,
            magnification: Dimensionless::from_base(1.0),
            angle: Angle::from_unit::<Degree>(90.0),
        },
    });
    lib.cells.push(unit);
    lib.cells.push(top);

    let bytes = lib.to_bytes().unwrap();

    // Independent strict Calma GDSII v6.0 BNF grammar verifier (does NOT call GdsLibrary::from_bytes):
    let mut pos = 0usize;
    fn next_rec<'a>(buf: &'a [u8], cur: &mut usize) -> (u16, &'a [u8]) {
        assert!(*cur + 4 <= buf.len(), "truncated record header at {}", *cur);
        let len = u16::from_be_bytes([buf[*cur], buf[*cur + 1]]) as usize;
        assert!(
            len >= 4 && len.is_multiple_of(2),
            "record length {len} must be >= 4 and even"
        );
        assert!(
            *cur + len <= buf.len(),
            "record overflows buffer at {}",
            *cur
        );
        let code = u16::from_be_bytes([buf[*cur + 2], buf[*cur + 3]]);
        let payload = &buf[*cur + 4..*cur + len];
        *cur += len;
        (code, payload)
    }
    let expect = |buf: &[u8], cur: &mut usize, want: u16| -> Vec<u8> {
        let (code, payload) = next_rec(buf, cur);
        assert_eq!(
            code, want,
            "Calma v6.0 BNF mismatch: expected 0x{want:04X}, got 0x{code:04X}"
        );
        payload.to_vec()
    };

    // Library header BNF: HEADER -> BGNLIB -> LIBNAME -> UNITS
    let hdr = expect(&bytes, &mut pos, 0x0002);
    assert_eq!(hdr, 600_i16.to_be_bytes());
    let bgnlib = expect(&bytes, &mut pos, 0x0102);
    assert_eq!(bgnlib.len(), 24);
    let libname = expect(&bytes, &mut pos, 0x0206);
    assert_eq!(libname, b"ODD_LIB\0"); // exact even-byte null padding!
    let units = expect(&bytes, &mut pos, 0x0305);
    assert_eq!(units.len(), 16);

    // Structures: { BGNSTR -> STRNAME -> { element }* -> ENDSTR }* -> ENDLIB
    let mut struct_count = 0usize;
    let mut elem_count = 0usize;
    loop {
        let (code, payload) = next_rec(&bytes, &mut pos);
        if code == 0x0400 {
            // ENDLIB
            assert!(payload.is_empty());
            break;
        }
        assert_eq!(code, 0x0502, "expected BGNSTR (0x0502), got 0x{code:04X}");
        assert_eq!(payload.len(), 24);
        let strname = expect(&bytes, &mut pos, 0x0606);
        assert!(!strname.is_empty() && strname.len() % 2 == 0);
        struct_count += 1;

        loop {
            let (ecode, epay) = next_rec(&bytes, &mut pos);
            if ecode == 0x0700 {
                // ENDSTR
                assert!(epay.is_empty());
                break;
            }
            assert!(
                epay.is_empty(),
                "element opener 0x{ecode:04X} must have empty payload"
            );
            elem_count += 1;
            match ecode {
                0x0800 => {
                    // BOUNDARY: LAYER -> DATATYPE -> XY (>= 4 closed pts) -> ENDEL
                    assert_eq!(expect(&bytes, &mut pos, 0x0D02).len(), 2);
                    assert_eq!(expect(&bytes, &mut pos, 0x0E02).len(), 2);
                    let xy = expect(&bytes, &mut pos, 0x1003);
                    assert!(xy.len() >= 32 && xy.len() % 8 == 0);
                    assert_eq!(
                        &xy[0..8],
                        &xy[xy.len() - 8..],
                        "BOUNDARY ring must be closed"
                    );
                    assert!(expect(&bytes, &mut pos, 0x1100).is_empty());
                }
                0x0900 => {
                    // PATH: LAYER -> DATATYPE -> [PATHTYPE] -> [WIDTH] -> XY (>= 2 pts) -> ENDEL
                    assert_eq!(expect(&bytes, &mut pos, 0x0D02).len(), 2);
                    assert_eq!(expect(&bytes, &mut pos, 0x0E02).len(), 2);
                    let (mut c, mut p) = next_rec(&bytes, &mut pos);
                    if c == 0x2102 {
                        assert_eq!(p.len(), 2);
                        (c, p) = next_rec(&bytes, &mut pos);
                    }
                    if c == 0x0F03 {
                        assert_eq!(p.len(), 4);
                        (c, p) = next_rec(&bytes, &mut pos);
                    }
                    assert_eq!(c, 0x1003, "PATH expected XY");
                    assert!(p.len() >= 16 && p.len() % 8 == 0);
                    assert!(expect(&bytes, &mut pos, 0x1100).is_empty());
                }
                0x0A00 => {
                    // SREF: SNAME -> [STRANS [MAG] [ANGLE]] -> XY (1 pt) -> ENDEL
                    let sname = expect(&bytes, &mut pos, 0x1206);
                    assert_eq!(sname, b"CELL1\0");
                    let (mut c, mut p) = next_rec(&bytes, &mut pos);
                    if c == 0x1A01 {
                        assert_eq!(p.len(), 2);
                        (c, p) = next_rec(&bytes, &mut pos);
                        if c == 0x1B05 {
                            assert_eq!(p.len(), 8);
                            (c, p) = next_rec(&bytes, &mut pos);
                        }
                        if c == 0x1C05 {
                            assert_eq!(p.len(), 8);
                            (c, p) = next_rec(&bytes, &mut pos);
                        }
                    }
                    assert_eq!(c, 0x1003, "SREF expected XY");
                    assert_eq!(p.len(), 8, "SREF XY must be 1 point");
                    assert!(expect(&bytes, &mut pos, 0x1100).is_empty());
                }
                0x0B00 => {
                    // AREF: SNAME -> [STRANS [MAG] [ANGLE]] -> COLROW -> XY (3 pts) -> ENDEL
                    let sname = expect(&bytes, &mut pos, 0x1206);
                    assert_eq!(sname, b"CELL1\0");
                    let (mut c, mut p) = next_rec(&bytes, &mut pos);
                    if c == 0x1A01 {
                        assert_eq!(p.len(), 2);
                        (c, p) = next_rec(&bytes, &mut pos);
                        if c == 0x1B05 {
                            assert_eq!(p.len(), 8);
                            (c, p) = next_rec(&bytes, &mut pos);
                        }
                        if c == 0x1C05 {
                            assert_eq!(p.len(), 8);
                            (c, p) = next_rec(&bytes, &mut pos);
                        }
                    }
                    assert_eq!(c, 0x1302, "AREF expected COLROW");
                    assert_eq!(p.len(), 4);
                    let xy = expect(&bytes, &mut pos, 0x1003);
                    assert_eq!(xy.len(), 24, "AREF XY must be 3 points");
                    assert!(expect(&bytes, &mut pos, 0x1100).is_empty());
                }
                other => panic!("unexpected element opener 0x{other:04X}"),
            }
        }
    }
    assert_eq!(pos, bytes.len(), "trailing bytes after ENDLIB");
    assert_eq!(struct_count, 2);
    assert_eq!(elem_count, 4);

    // 3. Negative validation checks: invalid GdsTransform, missing ENDEL, short BOUNDARY/PATH, invalid AREF.
    let mut bad_tr = GdsLibrary::new_nm("BAD_TR");
    let mut c_tr = GdsCell::new("T");
    c_tr.elements.push(GdsElement::CellRef {
        cell_name: "X".into(),
        origin: (0, 0),
        transform: GdsTransform {
            reflect_x: false,
            magnification: Dimensionless::from_base(0.0),
            angle: Angle::default(),
        },
    });
    bad_tr.cells.push(c_tr);
    assert!(bad_tr.to_bytes().is_err());

    // Stream with BOUNDARY missing ENDEL (directly followed by ENDSTR) -> must fail!
    let mut missing_endel = Vec::new();
    missing_endel.extend_from_slice(&[0x00, 0x06, 0x00, 0x02, 0x02, 0x58]); // HEADER 600
    missing_endel.extend_from_slice(&[0x00, 0x04, 0x05, 0x02]); // BGNSTR
    missing_endel.extend_from_slice(&[0x00, 0x04, 0x08, 0x00]); // BOUNDARY
    missing_endel.extend_from_slice(&[0x00, 0x04, 0x07, 0x00]); // ENDSTR (no ENDEL!)
    missing_endel.extend_from_slice(&[0x00, 0x04, 0x04, 0x00]); // ENDLIB
    assert!(GdsLibrary::from_bytes(&missing_endel).is_err());

    // Stream with BOUNDARY having only 2 points -> must fail!
    let mut short_bnd = Vec::new();
    short_bnd.extend_from_slice(&[0x00, 0x06, 0x00, 0x02, 0x02, 0x58]); // HEADER 600
    short_bnd.extend_from_slice(&[0x00, 0x04, 0x05, 0x02]); // BGNSTR
    short_bnd.extend_from_slice(&[0x00, 0x04, 0x08, 0x00]); // BOUNDARY
    short_bnd.extend_from_slice(&[0x00, 0x14, 0x10, 0x03]); // XY (2 pts = 16 bytes)
    short_bnd.extend_from_slice(&[0u8; 16]);
    short_bnd.extend_from_slice(&[0x00, 0x04, 0x11, 0x00]); // ENDEL
    short_bnd.extend_from_slice(&[0x00, 0x04, 0x07, 0x00]); // ENDSTR
    short_bnd.extend_from_slice(&[0x00, 0x04, 0x04, 0x00]); // ENDLIB
    assert!(GdsLibrary::from_bytes(&short_bnd).is_err());
}

#[test]
fn cpw_partial_tail_shallow_bump_bounds_high_aspect_etch_concave_zero_enclosure_and_gds_strict() {
    use electra_board::route::meander::{MeanderError, MeanderSide, synthesize_meander_sided};

    // 1. CPW resonator partial-turn tail (avail_edge < rem < len90) hits target length to < 100 nm
    //    and stays strictly inside [origin.x, origin.x + box_width] for both Circular and Euler!
    let origin = Point::new(Nm(0), Nm(0));
    let box_w = Nm(1_000_000);
    let r = Nm(100_000);
    for (style, target_um, coup_um) in [
        (BendStyle::Circular, 534.159, 100.0),
        (BendStyle::Euler, 1168.318, 260.0),
    ] {
        let cpw = synthesize_cpw_resonator(
            origin,
            Length::from_base(target_um * 1e-6),
            Length::from_base(coup_um * 1e-6),
            box_w,
            r,
            style,
            Nm(100),
        )
        .unwrap();
        assert!(
            cpw.length_error.into_base().abs() < 1e-6,
            "CPW {style:?} partial-turn overshoot: {} m",
            cpw.length_error.into_base()
        );
        for p in &cpw.points {
            assert!(
                p.x.0 >= 0 && p.x.0 <= box_w.0,
                "CPW {style:?} vertex {p:?} outside [0, {}]",
                box_w.0
            );
        }
    }

    // 2. Excessively long CPW exceeding 256 folds must return Err(CannotFitLength), not truncate!
    let too_long = synthesize_cpw_resonator(
        origin,
        Length::from_base(500e-3), // 500 mm in a 1 mm box -> > 400 folds
        Length::from_base(200e-6),
        box_w,
        r,
        BendStyle::Circular,
        Nm(100),
    );
    assert_eq!(too_long.unwrap_err(), MeanderError::CannotFitLength);

    // 3. Shallow bump exceeding usable_span must return Err(CannotFitLength), never overflow!
    let short_meander = synthesize_meander_sided(
        MeanderSpec {
            start: Point::new(Nm(0), Nm(0)),
            end: Point::new(Nm(200_000), Nm(0)),
            target_length: Length::from_base(350e-6),
            bend_radius: Nm(100_000),
            max_amplitude: Nm(300_000),
            lead_margin: Nm(0),
            bend_style: BendStyle::Circular,
            chord_error: Nm(100),
        },
        MeanderSide::Left,
    );
    assert_eq!(short_meander.unwrap_err(), MeanderError::CannotFitLength);

    // 4. Ultra-high-aspect-ratio (500:1) MEMS beam (1000 um x 2 um) with max_undercut = 5 um
    //    and a single 12 um gap between etch holes -> adaptive aspect-aware grid MUST catch it!
    let mut ultra_beam = GdsCell::new("BEAM_500_1");
    ultra_beam.add_rect(10, 0, 0, 0, 1_000_000, 2_000);
    let mut hx = 0_i32;
    while hx <= 1_000_000 {
        ultra_beam.add_rect(12, 0, hx - 500, 500, hx + 500, 1_500);
        hx += if hx == 496_000 { 12_000 } else { 8_000 };
    }
    let v_ultra = check_mask_drc(
        &ultra_beam,
        &MaskDesignRules {
            etch_release: Some(EtchReleaseRule {
                membrane_layer: 10,
                etch_hole_layer: 12,
                max_undercut: Nm(5_000),
            }),
            ..Default::default()
        },
    );
    assert!(
        v_ultra
            .iter()
            .any(|v| v.kind == MaskViolationKind::EtchUndercutExceeded),
        "500:1 beam tight gap missed: {v_ultra:?}"
    );

    // 5. Concave outer spike penetrating inner polygon with min_enclosure = 0 MUST report negative margin!
    let mut spike_cell = GdsCell::new("SPIKE");
    spike_cell.elements.push(GdsElement::Boundary {
        layer: 10,
        datatype: 0,
        points: vec![
            (0, 0),
            (40_000, 0),
            (40_000, 20_000),
            (12_000, 20_000),
            (11_000, 8_000),
            (10_000, 20_000),
            (0, 20_000),
            (0, 0),
        ],
    });
    spike_cell.add_rect(11, 0, 2_000, 2_000, 38_000, 12_000);
    let v_spike = check_mask_drc(
        &spike_cell,
        &MaskDesignRules {
            enclosures: vec![EnclosureRule {
                outer_layer: 10,
                inner_layer: 11,
                min_enclosure: Nm(0),
            }],
            ..Default::default()
        },
    );
    assert!(
        v_spike
            .iter()
            .any(|v| v.kind == MaskViolationKind::MinEnclosure && v.measured < -3.5e-6),
        "concave spike with min_enclosure=0 missed: {v_spike:?}"
    );

    // 6. Strict GDSII decoder rejects SREF with 2 XY points, truncated MAG (4 bytes), and 0 UNITS!
    let mut bad_sref = Vec::new();
    bad_sref.extend_from_slice(&[0x00, 0x06, 0x00, 0x02, 0x02, 0x58]); // HEADER 600
    bad_sref.extend_from_slice(&[0x00, 0x04, 0x05, 0x02]); // BGNSTR
    bad_sref.extend_from_slice(&[0x00, 0x04, 0x0A, 0x00]); // SREF
    bad_sref.extend_from_slice(&[0x00, 0x06, 0x12, 0x06, b'A', 0]); // SNAME
    bad_sref.extend_from_slice(&[0x00, 0x14, 0x10, 0x03]); // XY (2 pts -> invalid for SREF!)
    bad_sref.extend_from_slice(&[0u8; 16]);
    bad_sref.extend_from_slice(&[0x00, 0x04, 0x11, 0x00]); // ENDEL
    bad_sref.extend_from_slice(&[0x00, 0x04, 0x07, 0x00]); // ENDSTR
    bad_sref.extend_from_slice(&[0x00, 0x04, 0x04, 0x00]); // ENDLIB
    assert!(GdsLibrary::from_bytes(&bad_sref).is_err());

    let mut bad_mag = Vec::new();
    bad_mag.extend_from_slice(&[0x00, 0x06, 0x00, 0x02, 0x02, 0x58]);
    bad_mag.extend_from_slice(&[0x00, 0x04, 0x05, 0x02]);
    bad_mag.extend_from_slice(&[0x00, 0x04, 0x0A, 0x00]); // SREF
    bad_mag.extend_from_slice(&[0x00, 0x08, 0x1B, 0x05, 0, 0, 0, 0]); // MAG with 4 bytes (must be 8!)
    bad_mag.extend_from_slice(&[0x00, 0x0C, 0x10, 0x03, 0, 0, 0, 0, 0, 0, 0, 0]);
    bad_mag.extend_from_slice(&[0x00, 0x04, 0x11, 0x00]);
    bad_mag.extend_from_slice(&[0x00, 0x04, 0x07, 0x00]);
    bad_mag.extend_from_slice(&[0x00, 0x04, 0x04, 0x00]);
    assert!(GdsLibrary::from_bytes(&bad_mag).is_err());

    let mut bad_units = Vec::new();
    bad_units.extend_from_slice(&[0x00, 0x06, 0x00, 0x02, 0x02, 0x58]);
    bad_units.extend_from_slice(&[0x00, 0x14, 0x03, 0x05]); // UNITS = (0.0, 0.0)
    bad_units.extend_from_slice(&[0u8; 16]);
    bad_units.extend_from_slice(&[0x00, 0x04, 0x04, 0x00]);
    assert!(GdsLibrary::from_bytes(&bad_units).is_err());
}
