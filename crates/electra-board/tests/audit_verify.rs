//! Comprehensive integration tests for `electra_board::audit` and `electra_board::verify`.

use std::collections::{BTreeSet, HashMap};

use aequitas::systems::si::{
    quantities::{ElectricalImpedance, Length},
    units::{Millimeter, Ohm},
};
use electra_board::audit::{
    AuditPolicy, FaultReport, FieldAudit, audit, audit_with_field, audit_with_policy,
    copper_imbalance, emi_hotspots, rasterize_hotspots_radius, weakness_field,
};
use electra_board::board::{
    Board, LayerId, NetClassKind, NetId, Pad, Track, Via, ViaKind, Zone, ZoneFill,
};
use electra_board::geom::{GridSpec, Nm, Point};
use electra_board::place::{
    Component, DielectricGrade, FootprintDef, IsolationDomain, PackageFormFactor, PadDef,
    Placement, Role, Rot,
};
use electra_board::rules::DesignRules;
use electra_board::verify::assembly::model_dims_mm;
use electra_board::verify::{
    AcCouplingPolicy, IsolationPolicy, PinList, assembly, bom, decoupling_proximity, erc, keepin,
    lvs, parasitic_ac_coupling_check, parasitic_ac_coupling_check_with, schematic_isolation_bfs,
    schematic_isolation_bfs_with, verify_board, verify_board_with_policy,
};

fn board() -> Board<GridSpec> {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 2).unwrap();
    Board::new(spec)
}

fn two_pad_fp() -> FootprintDef {
    FootprintDef::new(
        "R",
        (Nm::from_mm(2.0), Nm::from_mm(1.0)),
        Role::Passive,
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
    .with_model("m.step", (0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
}

fn comp(fp: usize, refdes: &str, nets: Vec<Option<NetId>>) -> Component {
    Component {
        fp,
        nets,
        refdes: refdes.into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(10.0), Nm::from_mm(10.0)),
            rot: Rot::R0,
        },
        assoc_ic: None,
        locked: false,
        ..Default::default()
    }
}

fn comp_at(fp: usize, refdes: &str, x: f64, y: f64, assoc: Option<usize>) -> Component {
    Component {
        fp,
        nets: Vec::new(),
        refdes: refdes.into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(x), Nm::from_mm(y)),
            rot: Rot::R0,
        },
        assoc_ic: assoc,
        locked: false,
        ..Default::default()
    }
}

fn kwavers_like_audit_policy() -> AuditPolicy {
    AuditPolicy {
        high_speed_prefixes: &["TRIG", "OUT", "TX"],
        clock_tokens: &["CLK", "_CLK", "CLOCK"],
        ac_coupling: AcCouplingPolicy {
            switching_prefixes: &["TRIG", "OUT", "TX"],
            ..AcCouplingPolicy::default()
        },
        isolation: IsolationPolicy {
            hv_refdes_prefixes: &["U1", "U2", "U3"],
            hv_footprint_tokens: &["HV7355"],
            control_refdes_prefixes: &["J_STACK", "U4"],
            control_refdes_exact: &["J2"],
            control_footprint_tokens: &["CPLD", "FPGA"],
            barrier_refdes_prefixes: &["ISO", "J"],
            barrier_footprint_tokens: &[],
            infer_lv_domain_control: false,
        },
    }
}

#[test]
fn clean_board_has_no_faults() {
    let mut b = board();
    let n = b.add_net("N", NetClassKind::Signal);
    let p0 = Point::new(Nm::from_mm(2.0), Nm::from_mm(2.0));
    let p1 = Point::new(Nm::from_mm(8.0), Nm::from_mm(2.0));
    b.add_pad(Pad {
        pos: p0,
        layers: vec![LayerId(0)],
        net: Some(n),
    });
    b.add_pad(Pad {
        pos: p1,
        layers: vec![LayerId(0)],
        net: Some(n),
    });
    b.tracks.push(Track {
        start: p0,
        end: p1,
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: n,
    });
    let r = audit(&b, &[], &[], &DesignRules::default_four_layer());
    assert_eq!(
        (r.crossings, r.near_shorts, r.dangling),
        (0, 0, 0),
        "single connected net is clean"
    );
    assert!(r.hard_drc_clean());
}

#[test]
fn hard_drc_clean_covers_optimizer_rejection_fields() {
    let clean = FaultReport::default();
    assert!(clean.hard_drc_clean());

    type FaultMarker = fn(&mut FaultReport);
    let dirty_fields: [(&str, FaultMarker); 66] = [
        ("clearance violations", |r: &mut FaultReport| {
            r.clearance_violations = 1;
        }),
        ("via adjacency", |r: &mut FaultReport| {
            r.via_adjacency = 1;
        }),
        ("acid traps", |r: &mut FaultReport| {
            r.acid_traps = 1;
        }),
        ("dangling", |r: &mut FaultReport| r.dangling = 1),
        ("sharp bend", |r: &mut FaultReport| r.sharp_bends = 1),
        ("track crossing", |r: &mut FaultReport| {
            r.track_crossing_violations = 1;
        }),
        ("hole clearance", |r: &mut FaultReport| {
            r.hole_clearance_violations = 1;
        }),
        ("serpentine spacing", |r: &mut FaultReport| {
            r.serpentine_spacing_violations = 1;
        }),
        ("serpentine length", |r: &mut FaultReport| {
            r.serpentine_length_violations = 1;
        }),
        ("serpentine compensation distance", |r: &mut FaultReport| {
            r.serpentine_compensation_distance_violations = 1;
        }),
        ("different-net via spacing", |r: &mut FaultReport| {
            r.via_spacing_violations = 1;
        }),
        ("plane hotspot via spacing", |r: &mut FaultReport| {
            r.plane_hotspot_via_spacing_violations = 1;
        }),
        ("diff-pair violation", |r: &mut FaultReport| {
            r.diff_pair_violations = 1;
        }),
        ("diff-pair layer mismatch", |r: &mut FaultReport| {
            r.diff_pair_layer_mismatch_violations = 1;
        }),
        (
            "diff-pair interface layer mismatch",
            |r: &mut FaultReport| {
                r.diff_pair_interface_layer_mismatch_violations = 1;
            },
        ),
        (
            "diff-pair interface via count mismatch",
            |r: &mut FaultReport| {
                r.diff_pair_interface_via_count_mismatch_violations = 1;
            },
        ),
        ("diff-pair via count", |r: &mut FaultReport| {
            r.diff_pair_via_count_violations = 1;
        }),
        ("diff-pair length mismatch", |r: &mut FaultReport| {
            r.diff_pair_length_mismatch_violations = 1;
        }),
        (
            "diff-pair segment length mismatch",
            |r: &mut FaultReport| {
                r.diff_pair_segment_length_mismatch_violations = 1;
            },
        ),
        ("parallel bus length mismatch", |r: &mut FaultReport| {
            r.parallel_bus_length_mismatch_violations = 1;
        }),
        ("diff-pair spacing variation", |r: &mut FaultReport| {
            r.diff_pair_spacing_variation_violations = 1;
        }),
        ("diff-pair via symmetry", |r: &mut FaultReport| {
            r.diff_pair_via_symmetry_violations = 1;
        }),
        ("diff-pair coupling cap symmetry", |r: &mut FaultReport| {
            r.diff_pair_coupling_cap_symmetry_violations = 1;
        }),
        ("diff-pair coupling cap package", |r: &mut FaultReport| {
            r.diff_pair_coupling_cap_package_violations = 1;
        }),
        ("diff-pair stitching cap symmetry", |r: &mut FaultReport| {
            r.diff_pair_stitching_cap_symmetry_violations = 1;
        }),
        ("diff-pair pad entry mismatch", |r: &mut FaultReport| {
            r.diff_pair_pad_entry_mismatch_violations = 1;
        }),
        ("diff-pair pad entry length", |r: &mut FaultReport| {
            r.diff_pair_pad_entry_length_violations = 1;
        }),
        ("diff-pair keepout", |r: &mut FaultReport| {
            r.diff_pair_keepout_violations = 1;
        }),
        ("high-speed edge", |r: &mut FaultReport| {
            r.high_speed_edge_violations = 1;
        }),
        ("high-speed component edge", |r: &mut FaultReport| {
            r.high_speed_component_edge_violations = 1;
        }),
        ("high-speed termination placement", |r: &mut FaultReport| {
            r.high_speed_termination_placement_violations = 1;
        }),
        ("high-speed parallel spacing", |r: &mut FaultReport| {
            r.high_speed_parallel_spacing_violations = 1;
        }),
        (
            "high-speed adjacent-layer parallel",
            |r: &mut FaultReport| {
                r.high_speed_adjacent_layer_parallel_violations = 1;
            },
        ),
        ("reference plane margin", |r: &mut FaultReport| {
            r.reference_plane_margin_violations = 1;
        }),
        ("reference plane absence", |r: &mut FaultReport| {
            r.reference_plane_absence_violations = 1;
        }),
        (
            "inner layer dual ground reference",
            |r: &mut FaultReport| {
                r.inner_layer_dual_ground_reference_violations = 1;
            },
        ),
        ("power reference stitching cap", |r: &mut FaultReport| {
            r.power_reference_stitching_cap_violations = 1;
        }),
        ("reference plane intrusion", |r: &mut FaultReport| {
            r.reference_plane_intrusion_violations = 1;
        }),
        ("ground plane fragmentation", |r: &mut FaultReport| {
            r.ground_plane_fragmentation_violations = 1;
        }),
        ("split-domain reference", |r: &mut FaultReport| {
            r.split_domain_reference_violations = 1;
        }),
        ("mixed-domain shared reference", |r: &mut FaultReport| {
            r.mixed_domain_shared_reference_violations = 1;
        }),
        ("virtual split crossing", |r: &mut FaultReport| {
            r.virtual_split_crossing_violations = 1;
        }),
        ("high-speed stub", |r: &mut FaultReport| {
            r.high_speed_stub_violations = 1;
        }),
        ("high-speed transition return", |r: &mut FaultReport| {
            r.high_speed_transition_ground_via_violations = 1;
        }),
        (
            "diff-pair transition return symmetry",
            |r: &mut FaultReport| {
                r.diff_pair_transition_ground_via_symmetry_violations = 1;
            },
        ),
        ("high-speed terminal ground via", |r: &mut FaultReport| {
            r.high_speed_terminal_ground_via_violations = 1;
        }),
        ("high-speed via pad proximity", |r: &mut FaultReport| {
            r.high_speed_via_pad_proximity_violations = 1;
        }),
        ("high-speed via diameter", |r: &mut FaultReport| {
            r.high_speed_via_diameter_violations = 1;
        }),
        ("blind/buried via drill", |r: &mut FaultReport| {
            r.blind_buried_via_drill_violations = 1;
        }),
        ("microvia aspect", |r: &mut FaultReport| {
            r.microvia_aspect_violations = 1;
        }),
        ("decoupling ground via", |r: &mut FaultReport| {
            r.decoupling_ground_via_violations = 1;
        }),
        ("decoupling power layer", |r: &mut FaultReport| {
            r.decoupling_power_layer_violations = 1;
        }),
        ("decoupling loop area", |r: &mut FaultReport| {
            r.decoupling_loop_area_violations = 1;
        }),
        ("active IC power plane", |r: &mut FaultReport| {
            r.active_ic_power_plane_violations = 1;
        }),
        ("charge reservoir", |r: &mut FaultReport| {
            r.charge_reservoir_violations = 1;
        }),
        ("high-speed via stub", |r: &mut FaultReport| {
            r.high_speed_via_stub_violations = 1;
        }),
        ("unfilled via in pad", |r: &mut FaultReport| {
            r.unfilled_via_in_pad_violations = 1;
        }),
        ("surge suppressor via", |r: &mut FaultReport| {
            r.surge_suppressor_via_violations = 1;
        }),
        ("split-plane crossing", |r: &mut FaultReport| {
            r.split_plane_crossings = 1;
        }),
        ("transmission line length", |r: &mut FaultReport| {
            r.transmission_line_length_violations = 1;
        }),
        ("decoupling cap distance", |r: &mut FaultReport| {
            r.decoupling_cap_distance_violations = 1;
        }),
        ("antenna impedance", |r: &mut FaultReport| {
            r.antenna_impedance_violations = 1;
        }),
        ("ground via stitching", |r: &mut FaultReport| {
            r.ground_via_stitching_violations = 1;
        }),
        ("via return count", |r: &mut FaultReport| {
            r.high_speed_via_return_count_violations = 1;
        }),
        ("cap dielectric grade", |r: &mut FaultReport| {
            r.cap_dielectric_grade_violations = 1;
        }),
        ("through-hole high-speed", |r: &mut FaultReport| {
            r.through_hole_high_speed_violations = 1;
        }),
    ];

    for (name, mark_dirty) in dirty_fields {
        let mut report = FaultReport::default();
        mark_dirty(&mut report);
        assert!(
            !report.hard_drc_clean(),
            "{name} must reject optimizer clean-board selection"
        );
    }

    // Verify 1:1 parity against `fault_report.rs`.
    let src = include_str!("../src/audit/fault_report.rs");
    let mut hard_fields = BTreeSet::new();
    let mut in_fn = false;
    let mut depth = 0i32;
    for line in src.lines() {
        let t = line.trim();
        if !in_fn {
            if t.starts_with("pub fn hard_drc_clean(") {
                in_fn = true;
                depth += t.matches('{').count() as i32 - t.matches('}').count() as i32;
            }
            continue;
        }
        depth += t.matches('{').count() as i32 - t.matches('}').count() as i32;
        if depth <= 0 {
            break;
        }
        if let Some(rest) = t
            .strip_prefix("&& self.")
            .or_else(|| t.strip_prefix("self."))
            && t.contains(" == 0")
        {
            let end = rest
                .find(|c: char| !c.is_alphanumeric() && c != '_')
                .unwrap_or(rest.len());
            hard_fields.insert(rest[..end].to_string());
        }
    }
    assert_eq!(hard_fields.len(), dirty_fields.len());
}

#[test]
fn audit_policy_default_excludes_domain_prefixes_and_custom_policy_enables_them() {
    let mut b = board();
    let tx = b.add_net("TX_STUB", NetClassKind::Signal);
    let node = Point::new(Nm::from_mm(8.0), Nm::from_mm(8.0));
    for (start, end) in [
        (Point::new(Nm::from_mm(4.0), Nm::from_mm(8.0)), node),
        (node, Point::new(Nm::from_mm(12.0), Nm::from_mm(8.0))),
        (node, Point::new(Nm::from_mm(8.0), Nm::from_mm(12.0))),
    ] {
        b.tracks.push(Track {
            start,
            end,
            width: Nm::from_mm(0.15),
            layer: LayerId(0),
            net: tx,
        });
    }

    let default_report = audit(&b, &[], &[], &DesignRules::default_four_layer());
    assert_eq!(
        default_report.high_speed_stub_violations, 0,
        "default AuditPolicy has empty high_speed_prefixes and must not hardcode TX"
    );

    let custom_policy = kwavers_like_audit_policy();
    let custom_report = audit_with_policy(
        &b,
        &[],
        &[],
        &DesignRules::default_four_layer(),
        &custom_policy,
    );
    assert_eq!(custom_report.high_speed_stub_violations, 1);

    // NetClassKind::Hv is always high-speed under default AuditPolicy.
    let mut hv_board = board();
    let hv = hv_board.add_net("HV_BUS", NetClassKind::Hv);
    for (start, end) in [
        (Point::new(Nm::from_mm(4.0), Nm::from_mm(8.0)), node),
        (node, Point::new(Nm::from_mm(12.0), Nm::from_mm(8.0))),
        (node, Point::new(Nm::from_mm(8.0), Nm::from_mm(12.0))),
    ] {
        hv_board.tracks.push(Track {
            start,
            end,
            width: Nm::from_mm(0.25),
            layer: LayerId(0),
            net: hv,
        });
    }
    let hv_report = audit(&hv_board, &[], &[], &DesignRules::default_four_layer());
    assert_eq!(hv_report.high_speed_stub_violations, 1);
}

#[test]
fn field_audit_hook_invokes_all_three_field_detectors_and_weights_risk_score() {
    struct MockFieldAudit;
    impl FieldAudit for MockFieldAudit {
        fn antenna_impedance_mismatch(
            &self,
            _board: &Board<GridSpec>,
            _rules: &DesignRules,
            _policy: &AuditPolicy,
        ) -> (usize, Vec<Point>) {
            (1, vec![Point::new(Nm::from_mm(2.0), Nm::from_mm(2.0))])
        }

        fn decoupling_loop_area(
            &self,
            _comps: &[Component],
            _lib: &[FootprintDef],
            _rules: &DesignRules,
        ) -> (usize, Vec<Point>) {
            (2, vec![Point::new(Nm::from_mm(4.0), Nm::from_mm(4.0))])
        }

        fn charge_reservoir(
            &self,
            _comps: &[Component],
            _lib: &[FootprintDef],
            _rules: &DesignRules,
        ) -> (usize, Vec<Point>) {
            (3, vec![Point::new(Nm::from_mm(6.0), Nm::from_mm(6.0))])
        }
    }

    let b = board();
    let rules = DesignRules::default_four_layer();
    let policy = AuditPolicy::default();
    let no_field = audit_with_policy(&b, &[], &[], &rules, &policy);
    assert_eq!(no_field.antenna_impedance_violations, 0);
    assert_eq!(no_field.decoupling_loop_area_violations, 0);
    assert_eq!(no_field.charge_reservoir_violations, 0);
    assert_eq!(no_field.risk_score, 0.0);

    let with_field = audit_with_field(&b, &[], &[], &rules, &policy, &MockFieldAudit);
    assert_eq!(with_field.antenna_impedance_violations, 1);
    assert_eq!(with_field.decoupling_loop_area_violations, 2);
    assert_eq!(with_field.charge_reservoir_violations, 3);
    // Expected weights: 1 * 15.0 + 2 * 12.0 + 3 * 20.0 = 99.0
    assert!((with_field.risk_score - 99.0).abs() < 1e-12);
    assert!(!with_field.hard_drc_clean());
    assert_eq!(with_field.hotspots.len(), 3);

    let wf = weakness_field(&with_field, b.spec, 2.5);
    assert_eq!(wf.weight, 2.5);
    assert!(wf.at(Point::new(Nm::from_mm(2.0), Nm::from_mm(2.0))) >= 1.0);

    let rad = rasterize_hotspots_radius(&with_field.hotspots, b.spec, Nm::from_mm(1.0), 1.0);
    assert!(rad.at(Point::new(Nm::from_mm(2.5), Nm::from_mm(2.0))) >= 1.0);
}

#[test]
fn emi_hotspots_and_near_shorts_and_copper_imbalance() {
    let mut b = board();
    let hv = b.add_net("VPP", NetClassKind::Hv);
    let lv = b.add_net("CTRL", NetClassKind::Signal);
    let lv2 = b.add_net("CLK", NetClassKind::Signal);
    for (x, y, n) in [
        (5.0, 5.0, hv),
        (7.0, 5.0, lv),
        (8.0, 5.0, lv2),
        (19.0, 19.0, lv),
    ] {
        b.add_pad(Pad {
            pos: Point::new(Nm::from_mm(x), Nm::from_mm(y)),
            layers: vec![LayerId(0)],
            net: Some(n),
        });
    }
    assert_eq!(emi_hotspots(&b, Nm::from_mm(6.0)).len(), 2);

    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(1.0), Nm::from_mm(1.0)),
        end: Point::new(Nm::from_mm(9.0), Nm::from_mm(1.0)),
        width: Nm::from_mm(0.3),
        layer: LayerId(0),
        net: lv,
    });
    assert!(copper_imbalance(&b) > 0.9);
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(1.0), Nm::from_mm(1.0)),
        end: Point::new(Nm::from_mm(9.0), Nm::from_mm(1.0)),
        width: Nm::from_mm(0.3),
        layer: LayerId(1),
        net: lv,
    });
    assert!(copper_imbalance(&b) < 0.01);
}

#[test]
fn audit_routing_via_diff_pair_and_reference_plane_checks() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 4).unwrap();
    let mut b = Board::new(spec);
    let rules = DesignRules::default_four_layer();
    let policy = kwavers_like_audit_policy();

    let p = b.add_net("TX_0_P", NetClassKind::Signal);
    let n = b.add_net("TX_0_N", NetClassKind::Signal);
    let other = b.add_net("OTHER", NetClassKind::Signal);
    let gnd = b.add_net("GND", NetClassKind::Ground);

    // 90° sharp bend on p
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(2.0), Nm::from_mm(2.0)),
        end: Point::new(Nm::from_mm(5.0), Nm::from_mm(2.0)),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: p,
    });
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(5.0), Nm::from_mm(2.0)),
        end: Point::new(Nm::from_mm(5.0), Nm::from_mm(5.0)),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: p,
    });

    // Opposed diagonal crossing on layer 0
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(14.0), Nm::from_mm(14.0)),
        end: Point::new(Nm::from_mm(15.0), Nm::from_mm(15.0)),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: p,
    });
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(14.0), Nm::from_mm(15.0)),
        end: Point::new(Nm::from_mm(15.0), Nm::from_mm(14.0)),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: other,
    });

    // Diff pair corridor intrusion
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(12.0), Nm::from_mm(12.0)),
        end: Point::new(Nm::from_mm(15.0), Nm::from_mm(12.0)),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: p,
    });
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(12.0), Nm::from_mm(13.0)),
        end: Point::new(Nm::from_mm(15.0), Nm::from_mm(13.0)),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: n,
    });
    b.add_pad(Pad {
        pos: Point::new(Nm::from_mm(13.5), Nm::from_mm(12.5)),
        layers: vec![LayerId(0)],
        net: Some(other),
    });

    // GND zone + split-plane crossing
    b.zones.push(Zone {
        net: gnd,
        layer: LayerId(0),
        polygon: vec![
            Point::new(Nm(0), Nm(0)),
            Point::new(Nm::from_mm(10.0), Nm(0)),
            Point::new(Nm::from_mm(10.0), Nm::from_mm(20.0)),
            Point::new(Nm(0), Nm::from_mm(20.0)),
        ],
        fill: ZoneFill::Solid,
    });
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(9.0), Nm::from_mm(15.0)),
        end: Point::new(Nm::from_mm(11.0), Nm::from_mm(15.0)),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: p,
    });

    // High-speed layer transition via without ground transition via
    b.vias.push(Via {
        pos: Point::new(Nm::from_mm(10.0), Nm::from_mm(10.0)),
        drill: Nm::from_mm(0.2),
        diameter: Nm::from_mm(0.46),
        net: p,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Micro,
        filled: false,
    });

    let r = audit_with_policy(&b, &[], &[], &rules, &policy);
    assert_eq!(r.sharp_bends, 1);
    assert_eq!(r.track_crossing_violations, 1);
    assert_eq!(r.diff_pair_violations, 1);
    assert_eq!(r.diff_pair_length_mismatch_violations, 1);
    assert_eq!(r.split_plane_crossings, 1);
    assert_eq!(r.high_speed_transition_ground_via_violations, 1);
}

#[test]
fn lvs_detects_connected_open_short_and_thru_hole_inner_short() {
    let s = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 4).unwrap();
    let mut b = Board::new(s);
    let a = b.add_net("A", NetClassKind::Signal);
    let p0 = Point::new(Nm::from_mm(4.0), Nm::from_mm(10.0));
    let p1 = Point::new(Nm::from_mm(8.0), Nm::from_mm(10.0));
    b.add_pad(Pad {
        pos: p0,
        layers: vec![LayerId(0)],
        net: Some(a),
    });
    b.add_pad(Pad {
        pos: p1,
        layers: vec![LayerId(0)],
        net: Some(a),
    });
    assert_eq!(lvs(&b).opens, vec![("A".to_string(), 2)]);

    b.tracks.push(Track {
        start: p0,
        end: p1,
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: a,
    });
    assert!(lvs(&b).pass);

    // Thru-hole barrel short on inner layer 2.
    let g = b.add_net("GND", NetClassKind::Ground);
    let sig = b.add_net("SDI", NetClassKind::Signal);
    let pad = Point::new(Nm::from_mm(10.0), Nm::from_mm(10.0));
    b.add_pad(Pad {
        pos: pad,
        layers: vec![LayerId(0), LayerId(1)],
        net: Some(g),
    });
    let s0 = Point::new(Nm::from_mm(6.0), Nm::from_mm(10.0));
    let s1 = Point::new(Nm::from_mm(14.0), Nm::from_mm(10.0));
    b.add_pad(Pad {
        pos: s0,
        layers: vec![LayerId(2)],
        net: Some(sig),
    });
    b.add_pad(Pad {
        pos: s1,
        layers: vec![LayerId(2)],
        net: Some(sig),
    });
    b.tracks.push(Track {
        start: s0,
        end: s1,
        width: Nm::from_mm(0.2),
        layer: LayerId(2),
        net: sig,
    });
    let r = lvs(&b);
    assert_eq!(r.shorts, vec![("GND".to_string(), "SDI".to_string())]);
    assert!(!r.pass);
}

#[test]
fn decoupling_proximity_erc_bom_keepin_and_assembly_use_si_types() {
    let ic = FootprintDef::new(
        "U",
        (Nm::from_mm(4.0), Nm::from_mm(4.0)),
        Role::ActiveIc,
        vec![PadDef {
            offset: Point::new(Nm::from_mm(-2.0), Nm(0)),
            size: (Nm::from_mm(0.4), Nm::from_mm(0.4)),
            layers: vec![LayerId(0)],
            power_pin: true,
        }],
    )
    .with_pad_names(vec!["1".into()]);
    let cap = FootprintDef::new(
        "C",
        (Nm::from_mm(1.0), Nm::from_mm(0.5)),
        Role::Decoupling,
        vec![],
    );
    let lib = vec![ic, cap];
    let comps = vec![
        comp_at(0, "U1", 10.0, 10.0, None),
        comp_at(1, "C_NEAR", 10.0, 10.0, Some(0)),
        comp_at(1, "C_FAR", 13.0, 10.0, Some(0)),
    ];
    let budget = Length::from_unit::<Millimeter>(3.0);
    let dec = decoupling_proximity(&comps, &lib, budget);
    assert_eq!(dec.far_caps.len(), 1);
    assert_eq!(dec.far_caps[0].0, "C_FAR");
    assert!((dec.far_caps[0].1.in_unit::<Millimeter>() - 5.0).abs() < 1e-6);
    assert!((dec.far_caps[0].2.in_unit::<Millimeter>() - 3.0).abs() < 1e-6);
    assert!(!dec.pass);

    // ERC with PinList NC handling & power-pin check
    let mut b = board();
    let sig = b.add_net("CTRL", NetClassKind::Signal);
    let mut r_fp = two_pad_fp().with_pad_names(vec!["1".into(), "2".into()]);
    r_fp.pads[0].power_pin = true;
    let lib_erc = vec![r_fp];
    let mut pin_maps = HashMap::new();
    pin_maps.insert(
        "R1".to_string(),
        PinList::new(vec![("IN".into(), "1".into()), ("NC".into(), "2".into())]),
    );
    let comps_erc = vec![comp(0, "R1", vec![Some(sig), None])];
    let erc_rep = erc(&b, &comps_erc, &lib_erc, &pin_maps);
    assert!(
        erc_rep.unconnected_pads.is_empty(),
        "pad 2 is marked NC in PinList"
    );
    assert_eq!(erc_rep.floating_nets, vec!["CTRL".to_string()]);
    assert_eq!(
        erc_rep.power_pin_on_signal,
        vec![("R1".into(), 0, "CTRL".into())]
    );
    assert!(!erc_rep.pass);

    // BOM duplicate refdes
    let bom_rep = bom(
        &[
            comp(0, "R1", vec![None, None]),
            comp(0, "R1", vec![None, None]),
        ],
        &lib_erc,
    );
    assert_eq!(bom_rep.duplicate_refdes, vec!["R1".to_string()]);
    assert!(!bom_rep.pass);

    // Keepin SI Lengths
    let mut b_keepin = board();
    let vpp = b_keepin.add_net("VPP", NetClassKind::Hv);
    b_keepin.tracks.push(Track {
        start: Point::new(Nm::from_mm(4.0), Nm::from_mm(0.5)),
        end: Point::new(Nm::from_mm(10.0), Nm::from_mm(0.5)),
        width: Nm::from_mm(0.386),
        layer: LayerId(0),
        net: vpp,
    });
    let kp = keepin(
        &b_keepin,
        &[comp_at(0, "U_EDGE", 1.0, 10.0, None)],
        &lib,
        Nm::from_mm(0.5),
    );
    assert_eq!(kp.edge_violations.len(), 1);
    assert!((kp.edge_violations[0].1.in_unit::<Millimeter>() - 1.5).abs() < 1e-6);
    assert_eq!(kp.copper_edge_violations.len(), 1);
    assert!((kp.copper_edge_violations[0].1.in_unit::<Millimeter>() - 0.193).abs() < 1e-6);
    assert!(!kp.pass);

    // Assembly OversizedModel SI Lengths & filename parser
    assert_eq!(
        model_dims_mm("Package_QFP.3dshapes/LQFP-100_14x14mm_P0.5mm.step"),
        Some((14.0, 14.0))
    );
    let small = FootprintDef::new(
        "OSC",
        (Nm::from_mm(3.2), Nm::from_mm(2.5)),
        Role::ActiveIc,
        vec![],
    )
    .with_model(
        "Oscillator_5.0x3.2mm.step",
        (0.0, 0.0, 0.0),
        (0.0, 0.0, 0.0),
    );
    let asm = assembly(&[], &[small], Nm::from_mm(0.5));
    assert_eq!(asm.oversized_models.len(), 1);
    let (_, (mw, mh), (cw, ch)) = &asm.oversized_models[0];
    assert!((mw.in_unit::<Millimeter>() - 5.0).abs() < 1e-6);
    assert!((mh.in_unit::<Millimeter>() - 3.2).abs() < 1e-6);
    assert!((cw.in_unit::<Millimeter>() - 3.2).abs() < 1e-6);
    assert!((ch.in_unit::<Millimeter>() - 2.5).abs() < 1e-6);
    assert!(!asm.pass);
}

#[test]
fn isolation_and_ac_coupling_policies_work_with_general_defaults_and_custom_rules() {
    let mut b = board();
    let sclk = b.add_net("BUS_SCLK", NetClassKind::Signal);
    let sclk_p = b.add_net("SCLK_P", NetClassKind::Signal);
    let hv_net = b.add_net("HV_DRIVE", NetClassKind::Hv);
    let gnd = b.add_net("GND", NetClassKind::Ground);

    let lib = vec![
        FootprintDef::new(
            "CONN",
            (Nm::from_mm(2.0), Nm::from_mm(2.0)),
            Role::Connector,
            vec![],
        ),
        FootprintDef::new(
            "R_0603",
            (Nm::from_mm(1.6), Nm::from_mm(0.8)),
            Role::Passive,
            vec![],
        ),
        FootprintDef::new(
            "HV_DRV",
            (Nm::from_mm(4.0), Nm::from_mm(4.0)),
            Role::ActiveIc,
            vec![],
        ),
    ];

    // General default policy using IsolationDomain::Hv on the HV IC and NetClassKind::Hv
    let comps_isolated = vec![
        comp(0, "J1", vec![Some(sclk)]),
        comp(2, "ISO1", vec![Some(sclk), Some(sclk_p)]),
        comp(2, "U_HV", vec![Some(sclk_p), Some(hv_net)])
            .with_isolation_domain(IsolationDomain::Hv),
    ];
    assert!(schematic_isolation_bfs(&b, &comps_isolated, &lib).pass);

    let mut comps_leaking = comps_isolated;
    comps_leaking.push(comp(1, "R_ERR", vec![Some(sclk), Some(sclk_p)]));
    let iso_dirty = schematic_isolation_bfs(&b, &comps_leaking, &lib);
    assert!(!iso_dirty.pass);
    assert_eq!(iso_dirty.violations.len(), 1);
    assert_eq!(iso_dirty.violations[0].control_net, "BUS_SCLK");
    assert_eq!(iso_dirty.violations[0].hv_net, "SCLK_P");

    // Custom policy matching kwavers-driver prefixes without IsolationDomain::Hv
    let comps_legacy = vec![
        comp(1, "J_STACK", vec![Some(sclk)]),
        comp(1, "R_ERR", vec![Some(sclk), Some(sclk_p)]),
        comp(1, "U1", vec![Some(sclk_p)]),
    ];
    assert!(schematic_isolation_bfs(&b, &comps_legacy, &lib).pass);
    assert!(
        !schematic_isolation_bfs_with(
            &b,
            &comps_legacy,
            &lib,
            &kwavers_like_audit_policy().isolation
        )
        .pass
    );

    // AC coupling: default policy flags NetClassKind::Hv, ignores TRIG_0 unless configured
    let trig = b.add_net("TRIG_0", NetClassKind::Signal);
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(1.0), Nm::from_mm(5.0)),
        end: Point::new(Nm::from_mm(3001.0), Nm::from_mm(5.0)),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: trig,
    });
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(1.0), Nm::from_mm(5.5)),
        end: Point::new(Nm::from_mm(3001.0), Nm::from_mm(5.5)),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: gnd,
    });
    assert!(parasitic_ac_coupling_check(&b).pass);

    let ac_custom = parasitic_ac_coupling_check_with(
        &b,
        &AcCouplingPolicy {
            switching_prefixes: &["TRIG"],
            min_impedance: ElectricalImpedance::from_unit::<Ohm>(1000.0),
            ..AcCouplingPolicy::default()
        },
    );
    assert!(!ac_custom.pass);
    assert_eq!(ac_custom.violations.len(), 1);
    assert_eq!(ac_custom.violations[0].switching_net, "TRIG_0");
    assert!(ac_custom.violations[0].capacitance.into_base() * 1.0e12 > 13.0);
    assert!(ac_custom.violations[0].impedance.in_unit::<Ohm>() < 1000.0);
}

#[test]
fn verify_board_aggregates_all_axes_into_board_verification() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 2).unwrap();
    let mut b = Board::new(spec);
    let sig = b.add_net("SIG", NetClassKind::Signal);
    let p0 = Point::new(Nm::from_mm(5.0), Nm::from_mm(10.0));
    let p1 = Point::new(Nm::from_mm(15.0), Nm::from_mm(10.0));
    b.add_pad(Pad {
        pos: p0,
        layers: vec![LayerId(0)],
        net: Some(sig),
    });
    b.add_pad(Pad {
        pos: p1,
        layers: vec![LayerId(0)],
        net: Some(sig),
    });
    b.tracks.push(Track {
        start: p0,
        end: p1,
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: sig,
    });

    let lib = vec![
        two_pad_fp()
            .with_pad_names(vec!["1".into(), "2".into()])
            .with_package_form_factor(PackageFormFactor::Smt)
            .with_dielectric_grade(DielectricGrade::X7r),
    ];
    let comps = vec![
        Component {
            fp: 0,
            nets: vec![Some(sig), Some(sig)],
            refdes: "R1".into(),
            placement: Placement {
                pos: Point::new(Nm::from_mm(6.0), Nm::from_mm(10.0)),
                rot: Rot::R0,
            },
            ..Default::default()
        },
        Component {
            fp: 0,
            nets: vec![Some(sig), Some(sig)],
            refdes: "R2".into(),
            placement: Placement {
                pos: Point::new(Nm::from_mm(14.0), Nm::from_mm(10.0)),
                rot: Rot::R0,
            },
            ..Default::default()
        },
    ];
    let rules = DesignRules::default_four_layer();
    let pin_maps = HashMap::new();
    let v = verify_board(&b, &comps, &lib, &rules, &pin_maps);
    assert!(v.erc.pass);
    assert!(v.lvs.pass);
    assert!(v.drc_clean());
    assert!(v.assembly.pass);
    assert!(v.keepin.pass);
    assert!(v.bom.pass);
    assert!(v.isolation.pass);
    assert!(v.ac_coupling.pass);
    assert!(v.all_pass);

    let v2 = verify_board_with_policy(
        &b,
        &comps,
        &lib,
        &rules,
        &pin_maps,
        &AuditPolicy::default(),
        &electra_board::audit::NoFieldAudit,
    );
    assert!(v2.all_pass);
}

#[test]
fn lvs_detects_cross_net_x_crossing_copper_overlap_and_non_45_intermediate_cells() {
    let s = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(1.0), 2).unwrap();

    // 1. Cross-net 45° X-crossing with no shared grid cell: (2,2)-(3,3) vs (3,2)-(2,3).
    {
        let mut b = Board::new(s);
        let a = b.add_net("A", NetClassKind::Signal);
        let c = b.add_net("B", NetClassKind::Signal);
        let p = |x: f64, y: f64| Point::new(Nm::from_mm(x), Nm::from_mm(y));
        for (pos, net) in [
            (p(2.0, 2.0), a),
            (p(3.0, 3.0), a),
            (p(3.0, 2.0), c),
            (p(2.0, 3.0), c),
        ] {
            b.add_pad(Pad {
                pos,
                layers: vec![LayerId(0)],
                net: Some(net),
            });
        }
        b.tracks.push(Track {
            start: p(2.0, 2.0),
            end: p(3.0, 3.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: a,
        });
        b.tracks.push(Track {
            start: p(3.0, 2.0),
            end: p(2.0, 3.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: c,
        });
        let r = lvs(&b);
        assert_eq!(r.shorts, vec![("A".to_string(), "B".to_string())]);
        assert!(!r.pass);
    }

    // 2. Cross-net parallel tracks whose copper widths overlap vs non-overlapping.
    {
        let mut b = Board::new(s);
        let a = b.add_net("A", NetClassKind::Signal);
        let c = b.add_net("B", NetClassKind::Signal);
        let p = |x: f64, y: f64| Point::new(Nm::from_mm(x), Nm::from_mm(y));
        for (pos, net) in [
            (p(2.0, 2.0), a),
            (p(6.0, 2.0), a),
            (p(2.0, 3.0), c),
            (p(6.0, 3.0), c),
        ] {
            b.add_pad(Pad {
                pos,
                layers: vec![LayerId(0)],
                net: Some(net),
            });
        }
        // Centerlines 1.0 mm apart: width 0.4 mm each (touch = 0.4 mm < 1.0 mm) => clean.
        b.tracks.push(Track {
            start: p(2.0, 2.0),
            end: p(6.0, 2.0),
            width: Nm::from_mm(0.4),
            layer: LayerId(0),
            net: a,
        });
        b.tracks.push(Track {
            start: p(2.0, 3.0),
            end: p(6.0, 3.0),
            width: Nm::from_mm(0.4),
            layer: LayerId(0),
            net: c,
        });
        assert!(lvs(&b).pass);

        // Widen both to 1.2 mm (touch = 1.2 mm >= 1.0 mm) => copper overlap short.
        b.tracks[0].width = Nm::from_mm(1.2);
        b.tracks[1].width = Nm::from_mm(1.2);
        let r = lvs(&b);
        assert_eq!(r.shorts, vec![("A".to_string(), "B".to_string())]);
        assert!(!r.pass);
    }

    // 3. Non-45° track (2,2)->(6,4) connects intermediate pad at (4,3) (no false open)
    //    and detects a foreign pad at (4,3) as a short.
    {
        let mut b = Board::new(s);
        let a = b.add_net("A", NetClassKind::Signal);
        let p = |x: f64, y: f64| Point::new(Nm::from_mm(x), Nm::from_mm(y));
        for pos in [p(2.0, 2.0), p(4.0, 3.0), p(6.0, 4.0)] {
            b.add_pad(Pad {
                pos,
                layers: vec![LayerId(0)],
                net: Some(a),
            });
        }
        b.tracks.push(Track {
            start: p(2.0, 2.0),
            end: p(6.0, 4.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: a,
        });
        assert!(lvs(&b).pass);

        let c = b.add_net("B", NetClassKind::Signal);
        b.pads[1].net = Some(c);
        let r = lvs(&b);
        assert_eq!(r.shorts, vec![("A".to_string(), "B".to_string())]);
        assert!(!r.pass);
    }

    // 4. Track overlapping a foreign via's annular ring (dist <= half_w + via_r, dist > half_w)
    //    and two overlapping vias on a shared layer must both be flagged as shorts.
    {
        let mut b = Board::new(s);
        let a = b.add_net("A", NetClassKind::Signal);
        let c = b.add_net("B", NetClassKind::Signal);
        let p = |x: f64, y: f64| Point::new(Nm::from_mm(x), Nm::from_mm(y));
        b.add_pad(Pad {
            pos: p(2.0, 2.0),
            layers: vec![LayerId(0)],
            net: Some(a),
        });
        b.add_pad(Pad {
            pos: p(6.0, 2.0),
            layers: vec![LayerId(0)],
            net: Some(a),
        });
        b.add_pad(Pad {
            pos: p(4.0, 3.0),
            layers: vec![LayerId(0)],
            net: Some(c),
        });
        // Track A runs along y=2.0 mm (half_w = 0.2 mm). Via B sits at (4.0, 3.0) mm with
        // diameter 1.8 mm (radius 0.9 mm): dist = 1.0 mm <= 0.2 + 0.9 = 1.1 mm => copper short!
        b.tracks.push(Track {
            start: p(2.0, 2.0),
            end: p(6.0, 2.0),
            width: Nm::from_mm(0.4),
            layer: LayerId(0),
            net: a,
        });
        b.vias.push(Via {
            pos: p(4.0, 3.0),
            drill: Nm::from_mm(0.3),
            diameter: Nm::from_mm(1.8),
            net: c,
            from: LayerId(0),
            to: LayerId(1),
            kind: ViaKind::Through,
            filled: false,
        });
        let r = lvs(&b);
        assert_eq!(r.shorts, vec![("A".to_string(), "B".to_string())]);
        assert!(!r.pass);

        // Shrink via diameter to 0.6 mm (radius 0.3 mm): dist = 1.0 mm > 0.2 + 0.3 = 0.5 mm => clean.
        b.vias[0].diameter = Nm::from_mm(0.6);
        assert!(lvs(&b).pass);
    }
}

#[test]
fn near_shorts_uses_real_pad_geometry_and_exact_layer_membership() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 4).unwrap();
    let rules = DesignRules::default_four_layer();

    // (a) HV pad with 1.5 mm x 1.5 mm copper (half-width 0.75 mm) at (5, 5), LV track of width
    // 0.2 mm passing at y = 5.95 mm. True edge-to-edge gap is 0.95 - 0.75 - 0.10 = 0.10 mm,
    // which violates min_clearance (0.15 mm) and near-short margin (0.45 mm). A zero-radius pad
    // model would compute 0.95 - 0.10 = 0.85 mm and miss it completely.
    let mut b = Board::new(spec);
    let hv = b.add_net("HV_TX", NetClassKind::Hv);
    let lv = b.add_net("LV_SIG", NetClassKind::Signal);
    let fp = FootprintDef::new(
        "HV_PAD",
        (Nm::from_mm(2.0), Nm::from_mm(2.0)),
        Role::Passive,
        vec![PadDef {
            offset: Point::new(Nm(0), Nm(0)),
            size: (Nm::from_mm(1.5), Nm::from_mm(1.5)),
            layers: vec![LayerId(0)],
            power_pin: false,
        }],
    );
    let lib = vec![fp];
    let comps = vec![Component {
        fp: 0,
        nets: vec![Some(hv)],
        refdes: "J1".into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(5.0), Nm::from_mm(5.0)),
            rot: Rot::R0,
        },
        ..Default::default()
    }];
    b.add_pad(Pad {
        pos: Point::new(Nm::from_mm(5.0), Nm::from_mm(5.0)),
        layers: vec![LayerId(0)],
        net: Some(hv),
    });
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(2.0), Nm::from_mm(5.95)),
        end: Point::new(Nm::from_mm(8.0), Nm::from_mm(5.95)),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: lv,
    });
    let report = audit(&b, &comps, &lib, &rules);
    assert!(
        report.clearance_violations >= 1 && report.near_shorts >= 1,
        "expected HV pad-edge clearance/near-short violation, got clearance={}, near_shorts={}",
        report.clearance_violations,
        report.near_shorts
    );

    // (b) Non-contiguous pad layers [F.Cu (0), B.Cu (3)] must NOT collide with an inner LayerId(1)
    // track, and an empty pad layer list must NOT silently default to LayerId(0).
    let mut b_layers = Board::new(spec);
    let n1 = b_layers.add_net("N1", NetClassKind::Signal);
    let n2 = b_layers.add_net("N2", NetClassKind::Signal);
    let n3 = b_layers.add_net("N3", NetClassKind::Signal);
    b_layers.add_pad(Pad {
        pos: Point::new(Nm::from_mm(5.0), Nm::from_mm(5.0)),
        layers: vec![LayerId(0), LayerId(3)],
        net: Some(n1),
    });
    b_layers.add_pad(Pad {
        pos: Point::new(Nm::from_mm(10.0), Nm::from_mm(10.0)),
        layers: Vec::new(),
        net: Some(n3),
    });
    // Track on inner layer 1 passing directly under the [0, 3] pad.
    b_layers.tracks.push(Track {
        start: Point::new(Nm::from_mm(2.0), Nm::from_mm(5.0)),
        end: Point::new(Nm::from_mm(8.0), Nm::from_mm(5.0)),
        width: Nm::from_mm(0.2),
        layer: LayerId(1),
        net: n2,
    });
    // Track on layer 0 passing directly over the empty-layers pad.
    b_layers.tracks.push(Track {
        start: Point::new(Nm::from_mm(8.0), Nm::from_mm(10.0)),
        end: Point::new(Nm::from_mm(12.0), Nm::from_mm(10.0)),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n2,
    });
    let r_layers = audit(&b_layers, &[], &[], &rules);
    assert_eq!(r_layers.clearance_violations, 0);
    assert_eq!(r_layers.near_shorts, 0);
}

#[test]
fn reference_plane_margin_checks_full_segment_and_excludes_same_layer_pours() {
    let spec = GridSpec::cover(Nm::from_mm(40.0), Nm::from_mm(40.0), Nm::from_mm(0.5), 4).unwrap();
    let rules = DesignRules::default_four_layer();
    let policy = AuditPolicy {
        high_speed_prefixes: &["CLK_"],
        ..Default::default()
    };
    let rect = |x0: f64, y0: f64, x1: f64, y1: f64| {
        vec![
            Point::new(Nm::from_mm(x0), Nm::from_mm(y0)),
            Point::new(Nm::from_mm(x1), Nm::from_mm(y0)),
            Point::new(Nm::from_mm(x1), Nm::from_mm(y1)),
            Point::new(Nm::from_mm(x0), Nm::from_mm(y1)),
        ]
    };

    // (a) Midpoint (15, 20) sits well inside the In1.Cu GND plane [0..22, 0..40],
    // but the endpoint (28, 20) crosses the plane split at x = 22.
    let mut b_split = Board::new(spec);
    let gnd = b_split.add_net("GND", NetClassKind::Ground);
    let clk = b_split.add_net("CLK_ADC", NetClassKind::Signal);
    b_split.zones.push(Zone {
        net: gnd,
        layer: LayerId(1),
        polygon: rect(0.0, 0.0, 22.0, 40.0),
        fill: ZoneFill::Solid,
    });
    b_split.tracks.push(Track {
        start: Point::new(Nm::from_mm(2.0), Nm::from_mm(20.0)),
        end: Point::new(Nm::from_mm(28.0), Nm::from_mm(20.0)),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: clk,
    });
    let r_split = audit_with_policy(&b_split, &[], &[], &rules, &policy);
    assert_eq!(
        r_split.reference_plane_margin_violations, 1,
        "track crossing plane split past its midpoint must be flagged"
    );

    // (b) Track on F.Cu (0) over a solid adjacent In1.Cu (1) GND plane (15 mm margin) with a
    // coplanar same-layer F.Cu (0) guard pour (0.2 mm margin) must NOT be falsely flagged.
    let mut b_same_layer = Board::new(spec);
    let gnd2 = b_same_layer.add_net("GND", NetClassKind::Ground);
    let clk2 = b_same_layer.add_net("CLK_ADC", NetClassKind::Signal);
    b_same_layer.zones.push(Zone {
        net: gnd2,
        layer: LayerId(1),
        polygon: rect(0.0, 0.0, 40.0, 40.0),
        fill: ZoneFill::Solid,
    });
    b_same_layer.zones.push(Zone {
        net: gnd2,
        layer: LayerId(0),
        polygon: rect(5.0, 19.8, 35.0, 25.0),
        fill: ZoneFill::Solid,
    });
    b_same_layer.tracks.push(Track {
        start: Point::new(Nm::from_mm(10.0), Nm::from_mm(20.0)),
        end: Point::new(Nm::from_mm(30.0), Nm::from_mm(20.0)),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: clk2,
    });
    let r_same = audit_with_policy(&b_same_layer, &[], &[], &rules, &policy);
    assert_eq!(
        r_same.reference_plane_margin_violations, 0,
        "same-layer pour must not trigger reference-plane margin violation over solid adjacent GND"
    );
}
