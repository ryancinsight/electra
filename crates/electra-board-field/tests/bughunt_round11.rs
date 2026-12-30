//! Round-11 bug-hunt regression tests for `electra-board-field` (#408):
//! - R11-13: `min_hv_spacing` respects the workspace-wide `pad.layers.len() > 1` through-hole
//!   convention (`0..nlayers`) on 4/6/8-layer boards.
//! - R11-11: `worst_ampacity_margin` evaluates negative return-path currents by magnitude and
//!   propagates `NaN` / `±Inf` currents instead of swallowing them.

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
fn r11_13_min_hv_spacing_through_hole_pad_spans_all_board_layers() {
    for (nlayers, target_layer) in [(4, 2_u16), (4, 3_u16), (6, 4_u16), (8, 7_u16)] {
        let spec = GridSpec::cover(
            Nm::from_mm(20.0),
            Nm::from_mm(20.0),
            Nm::from_mm(0.5),
            nlayers,
        )
        .unwrap();

        // Through-hole HV pad declared with the workspace-wide 2-element convention `[L0, L1]`.
        let mut board = Board::new(spec);
        let hv = board.add_net("HV", NetClassKind::Hv);
        let gnd = board.add_net("GND", NetClassKind::Ground);
        board.add_pad(Pad {
            pos: pt(5.0, 5.0),
            layers: vec![LayerId(0), LayerId(1)],
            net: Some(hv),
        });
        // GND track on `target_layer >= 2` passing 0.4 mm away (center-to-center 0.5 mm, width 0.2 mm).
        board.tracks.push(Track {
            start: pt(1.0, 5.5),
            end: pt(10.0, 5.5),
            width: Nm::from_mm(0.2),
            layer: LayerId(target_layer),
            net: gnd,
        });
        let spacing_mm = min_hv_spacing(&board).in_unit::<Millimeter>();
        assert!(
            (spacing_mm - 0.4).abs() < 1e-6,
            "{nlayers}-layer board: through-hole HV pad vs layer {target_layer} track expected 0.4 mm, got {spacing_mm} mm"
        );

        // Also check through-hole HV pad vs SMD GND pad on `target_layer` and buried GND via on `target_layer`.
        let mut b_pad = Board::new(spec);
        let hv = b_pad.add_net("HV", NetClassKind::Hv);
        let gnd = b_pad.add_net("GND", NetClassKind::Ground);
        b_pad.add_pad(Pad {
            pos: pt(5.0, 5.0),
            layers: vec![LayerId(0), LayerId(1)],
            net: Some(hv),
        });
        b_pad.add_pad(Pad {
            pos: pt(5.6, 5.0),
            layers: vec![LayerId(target_layer)],
            net: Some(gnd),
        });
        assert!(
            (min_hv_spacing(&b_pad).in_unit::<Millimeter>() - 0.6).abs() < 1e-6,
            "{nlayers}-layer board: through-hole HV pad vs layer {target_layer} SMD pad missed"
        );

        // Single-layer SMD HV pad on Layer 0 must NOT falsely collide with a feature on `target_layer >= 2`.
        let mut b_smd = Board::new(spec);
        let hv = b_smd.add_net("HV", NetClassKind::Hv);
        let gnd = b_smd.add_net("GND", NetClassKind::Ground);
        b_smd.add_pad(Pad {
            pos: pt(5.0, 5.0),
            layers: vec![LayerId(0)],
            net: Some(hv),
        });
        b_smd.vias.push(Via {
            pos: pt(5.5, 5.0),
            drill: Nm::from_mm(0.2),
            diameter: Nm::from_mm(0.4),
            net: gnd,
            from: LayerId(target_layer),
            to: LayerId(target_layer),
            kind: ViaKind::Buried,
            filled: false,
        });
        assert!(
            min_hv_spacing(&b_smd).into_base().is_infinite(),
            "single-layer SMD pad on L0 must not collide with buried via on L{target_layer}"
        );
    }
}

#[test]
fn r11_11_worst_ampacity_margin_negative_return_currents_and_nan() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 2).unwrap();
    let dt = TemperatureDifference::from_base(10.0);
    let cu = CopperWeight::from_oz_per_ft2(1.0);

    let mut board = Board::new(spec);
    let ret = board.add_net("RET", NetClassKind::Power);
    let sig = board.add_net("SIG", NetClassKind::Signal);
    let w_mm = 0.2;
    board.tracks.push(Track {
        start: pt(1.0, 2.0),
        end: pt(10.0, 2.0),
        width: Nm::from_mm(w_mm),
        layer: LayerId(0),
        net: ret,
    });
    board.tracks.push(Track {
        start: pt(1.0, 4.0),
        end: pt(10.0, 4.0),
        width: Nm::from_mm(1.0),
        layer: LayerId(0),
        net: sig,
    });

    // (a) Negative return-path current `-3.0 A` must match `+3.0 A` margin exactly (and be negative
    //     for a 0.2 mm track, NOT skipped as `+∞`!).
    let m_pos = worst_ampacity_margin(
        &board,
        |id| ElectricCurrent::from_base(if id == ret { 3.0 } else { 0.0 }),
        dt,
        cu,
    )
    .in_unit::<Millimeter>();
    let m_neg = worst_ampacity_margin(
        &board,
        |id| ElectricCurrent::from_base(if id == ret { -3.0 } else { 0.0 }),
        dt,
        cu,
    )
    .in_unit::<Millimeter>();
    let req_3a =
        ipc2221_min_width(ElectricCurrent::from_base(3.0), dt, cu, false).in_unit::<Millimeter>();
    assert!(m_pos < 0.0 && (m_pos - (w_mm - req_3a)).abs() < 1e-6);
    assert!(
        (m_neg - m_pos).abs() < 1e-12,
        "negative return current margin ({m_neg}) must equal positive ({m_pos})"
    );

    // (b) `NaN` current on a routed non-plane net must return `NaN`, not be swallowed by `min`.
    let m_nan = worst_ampacity_margin(
        &board,
        |id| ElectricCurrent::from_base(if id == ret { f64::NAN } else { 0.5 }),
        dt,
        cu,
    )
    .into_base();
    assert!(
        m_nan.is_nan(),
        "NaN current must propagate as NaN margin, got {m_nan}"
    );

    // (c) `±Inf` current on a routed non-plane net must return `-Inf`, not a positive margin.
    for inf in [f64::INFINITY, f64::NEG_INFINITY] {
        let m_inf = worst_ampacity_margin(
            &board,
            |id| ElectricCurrent::from_base(if id == ret { inf } else { 0.1 }),
            dt,
            cu,
        )
        .into_base();
        assert_eq!(m_inf, f64::NEG_INFINITY);
    }

    // (d) `±Inf` on an earlier net must NOT mask `NaN` on a later net.
    for inf in [f64::INFINITY, f64::NEG_INFINITY] {
        let m_inf_then_nan = worst_ampacity_margin(
            &board,
            |id| ElectricCurrent::from_base(if id == ret { inf } else { f64::NAN }),
            dt,
            cu,
        )
        .into_base();
        assert!(
            m_inf_then_nan.is_nan(),
            "earlier {inf} net must not hide later NaN net, got {m_inf_then_nan}"
        );
    }

    // (e) Zero (`+0.0` / `-0.0`) currents continue returning `+Inf`.
    let m_zero =
        worst_ampacity_margin(&board, |_| ElectricCurrent::from_base(-0.0), dt, cu).into_base();
    assert!(m_zero.is_infinite() && m_zero.is_sign_positive());
}
