//! Round-9 bug-hunt regression tests for `electra-board-field` (#391):
//! - R9-8: `min_hv_spacing` subtracts `Via::diameter / 2` for via-to-via, pad-to-via, and
//!   track-to-via clearances and detects physical via shorts.
//! - Layer-aware `worst_ampacity_margin` applies external IPC-2221 on outer layers and internal
//!   IPC-2221 on inner layers.

use aequitas::systems::si::quantities::{ElectricCurrent, TemperatureDifference};
use aequitas::systems::si::units::Millimeter;
use electra_board::board::{Board, LayerId, NetClassKind, Pad, Track, Via, ViaKind};
use electra_board::geom::{GridSpec, Nm, Point};
use electra_board_field::ampacity::{CopperWeight, ipc2221_min_width};
use electra_board_field::validate::{min_hv_spacing, worst_ampacity_margin};

fn pt(x_mm: f64, y_mm: f64) -> Point {
    Point::new(Nm::from_mm(x_mm), Nm::from_mm(y_mm))
}

#[test]
fn r9_8_min_hv_spacing_subtracts_via_radius_and_detects_via_shorts() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 2).unwrap();

    // (a) Overlapping HV and GND vias: center distance 0.5 mm, diameters 0.6 mm + 0.6 mm
    //     -> physical copper short (0.0 mm clearance, not 0.5 mm!).
    let mut b_short = Board::new(spec);
    let hv = b_short.add_net("HV", NetClassKind::Hv);
    let gnd = b_short.add_net("GND", NetClassKind::Ground);
    b_short.vias.push(Via {
        pos: pt(5.0, 5.0),
        drill: Nm::from_mm(0.3),
        diameter: Nm::from_mm(0.6),
        net: hv,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Through,
        filled: false,
    });
    b_short.vias.push(Via {
        pos: pt(5.5, 5.0),
        drill: Nm::from_mm(0.3),
        diameter: Nm::from_mm(0.6),
        net: gnd,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Through,
        filled: false,
    });
    assert_eq!(
        min_hv_spacing(&b_short).into_base(),
        0.0,
        "overlapping HV/GND via annular rings must report 0.0 m clearance"
    );

    // (b) Track-to-via clearance: track width 0.2 mm (r = 0.1 mm), via diameter 0.8 mm (r = 0.4 mm),
    //     center-to-segment distance 1.0 mm -> 0.5 mm copper edge-to-edge gap.
    let mut b_tv = Board::new(spec);
    let hv = b_tv.add_net("HV", NetClassKind::Hv);
    let sig = b_tv.add_net("SIG", NetClassKind::Signal);
    b_tv.tracks.push(Track {
        start: pt(1.0, 2.0),
        end: pt(10.0, 2.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: sig,
    });
    b_tv.vias.push(Via {
        pos: pt(5.0, 3.0),
        drill: Nm::from_mm(0.4),
        diameter: Nm::from_mm(0.8),
        net: hv,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Through,
        filled: false,
    });
    assert!(
        (min_hv_spacing(&b_tv).in_unit::<Millimeter>() - 0.5).abs() < 1e-6,
        "track-to-via clearance should be 0.5 mm, got {} mm",
        min_hv_spacing(&b_tv).in_unit::<Millimeter>()
    );

    // (c) Pad-to-via clearance: pad center at (5.0, 5.0), HV via diameter 0.6 mm (r = 0.3 mm)
    //     at (5.8, 5.0) -> 0.5 mm clearance.
    let mut b_pv = Board::new(spec);
    let hv = b_pv.add_net("HV", NetClassKind::Hv);
    let sig = b_pv.add_net("SIG", NetClassKind::Signal);
    b_pv.add_pad(Pad {
        pos: pt(5.0, 5.0),
        layers: vec![LayerId(0)],
        net: Some(sig),
    });
    b_pv.vias.push(Via {
        pos: pt(5.8, 5.0),
        drill: Nm::from_mm(0.3),
        diameter: Nm::from_mm(0.6),
        net: hv,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Through,
        filled: false,
    });
    assert!(
        (min_hv_spacing(&b_pv).in_unit::<Millimeter>() - 0.5).abs() < 1e-6,
        "pad-to-via clearance should be 0.5 mm, got {} mm",
        min_hv_spacing(&b_pv).in_unit::<Millimeter>()
    );
}

#[test]
fn worst_ampacity_margin_uses_external_vs_internal_layer_ipc2221() {
    let current = ElectricCurrent::from_base(2.0);
    let dt = TemperatureDifference::from_base(10.0);
    let cu = CopperWeight::from_oz_per_ft2(1.0);
    let w_ext = ipc2221_min_width(current, dt, cu, false).in_unit::<Millimeter>();
    let w_int = ipc2221_min_width(current, dt, cu, true).in_unit::<Millimeter>();
    assert!(w_int > w_ext * 1.5);
    let mid_mm = 0.5 * (w_ext + w_int);

    // 4-layer board: Layer 0 and Layer 3 are external; Layer 1 and Layer 2 are internal.
    let spec4 = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 4).unwrap();
    let mut b_ext = Board::new(spec4);
    let pwr = b_ext.add_net("PWR", NetClassKind::Power);
    b_ext.tracks.push(Track {
        start: pt(1.0, 2.0),
        end: pt(10.0, 2.0),
        width: Nm::from_mm(mid_mm),
        layer: LayerId(0),
        net: pwr,
    });
    b_ext.tracks.push(Track {
        start: pt(1.0, 4.0),
        end: pt(10.0, 4.0),
        width: Nm::from_mm(mid_mm),
        layer: LayerId(3),
        net: pwr,
    });
    let margin_ext = worst_ampacity_margin(&b_ext, |_| current, dt, cu).in_unit::<Millimeter>();
    assert!(
        margin_ext > 0.0 && (margin_ext - (mid_mm - w_ext)).abs() < 1e-3,
        "external layers should use external IPC-2221 width: got margin {margin_ext} mm"
    );

    // Adding an internal track of the same width on Layer 1 must produce a negative margin.
    b_ext.tracks.push(Track {
        start: pt(1.0, 6.0),
        end: pt(10.0, 6.0),
        width: Nm::from_mm(mid_mm),
        layer: LayerId(1),
        net: pwr,
    });
    let margin_int = worst_ampacity_margin(&b_ext, |_| current, dt, cu).in_unit::<Millimeter>();
    assert!(
        margin_int < 0.0 && (margin_int - (mid_mm - w_int)).abs() < 1e-3,
        "internal layer should use internal IPC-2221 width: got margin {margin_int} mm"
    );
}
