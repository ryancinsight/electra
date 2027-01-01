//! Regression tests for Round 19 `electra-board` fixes (R19-3, R19-5).

use electra_board::audit::{AuditPolicy, audit_with_policy};
use electra_board::board::{
    Board, LayerId, Net, NetClassKind, NetId, Track, Via, ViaKind, Zone, ZoneFill,
};
use electra_board::geom::{GridSpec, Nm, Point};
use electra_board::kicad::write_kicad_pcb;
use electra_board::place::{Component, FootprintDef, PadDef, Placement, Role, Rot};
use electra_board::rules::DesignRules;

fn pt(x_mm: f64, y_mm: f64) -> Point {
    Point::new(Nm::from_mm(x_mm), Nm::from_mm(y_mm))
}

fn rect_poly(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Point> {
    vec![pt(x0, y0), pt(x1, y0), pt(x1, y1), pt(x0, y1)]
}

#[test]
fn r19_3_kicad_pcb_export_gates_dangling_nets_and_avoids_u32_max_overflow() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 2).unwrap();
    let mut board = Board::new(spec);
    let max_id = NetId(u32::MAX);
    let dangling_id = NetId(99);
    board.nets.push(Net {
        id: max_id,
        name: "MAX_NET".into(),
        class: NetClassKind::Signal,
    });

    // Track, via, and zone on NetId(u32::MAX) must emit net 4294967296 without debug overflow.
    board.tracks.push(Track {
        start: pt(2.0, 2.0),
        end: pt(6.0, 2.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: max_id,
    });
    board.vias.push(Via {
        pos: pt(6.0, 2.0),
        drill: Nm::from_mm(0.2),
        diameter: Nm::from_mm(0.4),
        net: max_id,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Through,
        filled: false,
    });
    board.zones.push(Zone {
        net: max_id,
        layer: LayerId(1),
        polygon: rect_poly(1.0, 1.0, 8.0, 8.0),
        fill: ZoneFill::Solid,
    });

    // Track and via on an unregistered net must fall back to (net 0), never (net 100).
    board.tracks.push(Track {
        start: pt(2.0, 8.0),
        end: pt(6.0, 8.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: dangling_id,
    });
    board.vias.push(Via {
        pos: pt(6.0, 8.0),
        drill: Nm::from_mm(0.2),
        diameter: Nm::from_mm(0.4),
        net: dangling_id,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Through,
        filled: false,
    });

    let fp = FootprintDef::new(
        "R0603",
        (Nm::from_mm(2.0), Nm::from_mm(1.0)),
        Role::Passive,
        vec![PadDef {
            offset: Point::default(),
            size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
            layers: vec![LayerId(0)],
            power_pin: false,
        }],
    );
    let comp = Component {
        refdes: "R1".into(),
        fp: 0,
        placement: Placement {
            pos: pt(2.0, 2.0),
            rot: Rot::R0,
        },
        nets: vec![Some(max_id)],
        ..Default::default()
    };

    let pcb = write_kicad_pcb(&board, &[comp], &[fp], &DesignRules::default());

    let max_num = u64::from(u32::MAX) + 1;
    assert!(
        pcb.contains(&format!("(net {max_num} \"MAX_NET\")")),
        "missing net header for u32::MAX:\n{pcb}"
    );
    let seg_lines: Vec<&str> = pcb
        .lines()
        .filter(|l| l.trim_start().starts_with("(segment "))
        .collect();
    assert_eq!(seg_lines.len(), 2);
    assert!(
        seg_lines[0].contains(&format!("(net {max_num})")),
        "segment on u32::MAX net did not emit u64 net id: {}",
        seg_lines[0]
    );
    assert!(
        seg_lines[1].contains("(net 0)"),
        "dangling segment net must fall back to (net 0): {}",
        seg_lines[1]
    );

    let via_lines: Vec<&str> = pcb
        .lines()
        .filter(|l| l.trim_start().starts_with("(via "))
        .collect();
    assert_eq!(via_lines.len(), 2);
    assert!(
        via_lines[0].contains(&format!("(net {max_num})")),
        "via on u32::MAX net did not emit u64 net id: {}",
        via_lines[0]
    );
    assert!(
        via_lines[1].contains("(net 0)"),
        "dangling via net must fall back to (net 0): {}",
        via_lines[1]
    );
    assert!(
        pcb.contains(&format!("(zone (net {max_num}) (net_name \"MAX_NET\")")),
        "zone on u32::MAX net did not emit u64 net id"
    );
    assert!(
        !pcb.contains("(net 100)"),
        "unregistered NetId(99) must never emit dangling (net 100)"
    );
}

#[test]
fn r19_5_dangling_ends_skips_isolated_zero_length_tracks() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 2).unwrap();
    let mut board = Board::new(spec);
    let a = board.add_net("A", NetClassKind::Signal);

    // An isolated zero-length track at an unanchored coordinate must NOT be reported as dangling.
    board.tracks.push(Track {
        start: pt(5.0, 5.0),
        end: pt(5.0, 5.0),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: a,
    });

    let report = audit_with_policy(
        &board,
        &[],
        &[],
        &DesignRules::default(),
        &AuditPolicy::default(),
    );
    assert_eq!(
        report.dangling, 0,
        "isolated zero-length track must not be counted as a dangling end"
    );
}
