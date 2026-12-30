//! Round-7 bug hunt regression tests for `electra-board-field` (`R7-9`, `R7-10`, `R7-11`).

use aequitas::systems::si::{
    quantities::{ElectricCurrent, Length},
    units::Millimeter,
};
use electra_ac::conductor::ANNEALED_COPPER_RESISTIVITY;
use electra_board::board::{Board, LayerId, NetClassKind, Pad, Track, Via, ViaKind};
use electra_board::geom::{GridSpec, Nm, Point};
use electra_board_field::ampacity::CopperWeight;
use electra_board_field::thermal::{ir_drop, joule_source};
use electra_board_field::validate::min_hv_spacing;

fn pt(x_mm: f64, y_mm: f64) -> Point {
    Point::new(Nm::from_mm(x_mm), Nm::from_mm(y_mm))
}

/// R7-9 (#368): `ir_drop` must keep copper layers distinct, couple across layers via `board.vias`,
/// compute non-zero drop on closed rings/meshes, and stay bounded on disconnected copper islands.
#[test]
fn r7_9_ir_drop_layers_vias_closed_ring_and_disconnected_islands() {
    let spec = GridSpec::cover(Nm::from_mm(30.0), Nm::from_mm(30.0), Nm::from_mm(0.5), 2).unwrap();
    let cu = CopperWeight::from_oz_per_ft2(1.0);
    let rho = ANNEALED_COPPER_RESISTIVITY;

    // (a) Overlapping tracks on Layer 0 and Layer 1 with NO via must NOT merge across layers.
    let mut b_no_via = Board::new(spec);
    let pwr = b_no_via.add_net("PWR", NetClassKind::Power);
    b_no_via.tracks.push(Track {
        start: pt(0.0, 0.0),
        end: pt(10.0, 0.0),
        width: Nm::from_mm(0.25),
        layer: LayerId(0),
        net: pwr,
    });
    b_no_via.tracks.push(Track {
        start: pt(10.0, 0.0),
        end: pt(20.0, 0.0),
        width: Nm::from_mm(0.25),
        layer: LayerId(1),
        net: pwr,
    });
    let drop_l0_only = ir_drop(
        &b_no_via,
        pwr,
        pt(0.0, 0.0),
        ElectricCurrent::from_base(1.0),
        cu,
        rho,
        5_000,
    )
    .unwrap();
    // (b) Adding a via at (10, 0) connects Layer 0 to Layer 1, doubling path length -> >1.8x drop!
    let mut b_with_via = b_no_via.clone();
    b_with_via.vias.push(Via {
        pos: pt(10.0, 0.0),
        drill: Nm::from_mm(0.3),
        diameter: Nm::from_mm(0.6),
        net: pwr,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Through,
        filled: false,
    });
    let drop_with_via = ir_drop(
        &b_with_via,
        pwr,
        pt(0.0, 0.0),
        ElectricCurrent::from_base(1.0),
        cu,
        rho,
        5_000,
    )
    .unwrap();
    assert!(
        drop_with_via.max_drop.into_base() > 1.8 * drop_l0_only.max_drop.into_base(),
        "via must couple L0 and L1 tracks: no_via={} with_via={}",
        drop_l0_only.max_drop.into_base(),
        drop_with_via.max_drop.into_base()
    );

    // (c) Closed square ring (all nodes degree 2, zero leaves) must report positive IR drop.
    let mut b_ring = Board::new(spec);
    let ring = b_ring.add_net("RING", NetClassKind::Power);
    for (a, b) in [
        (pt(0.0, 0.0), pt(10.0, 0.0)),
        (pt(10.0, 0.0), pt(10.0, 10.0)),
        (pt(10.0, 10.0), pt(0.0, 10.0)),
        (pt(0.0, 10.0), pt(0.0, 0.0)),
    ] {
        b_ring.tracks.push(Track {
            start: a,
            end: b,
            width: Nm::from_mm(0.25),
            layer: LayerId(0),
            net: ring,
        });
    }
    let drop_ring = ir_drop(
        &b_ring,
        ring,
        pt(0.0, 0.0),
        ElectricCurrent::from_base(1.0),
        cu,
        rho,
        5_000,
    )
    .unwrap();
    assert!(
        drop_ring.max_drop.into_base() > 1e-3,
        "closed power ring must have positive IR drop, got {}",
        drop_ring.max_drop.into_base()
    );

    // (d) Disconnected copper island must NOT diverge linearly with `iters`.
    let mut b_island = Board::new(spec);
    let net = b_island.add_net("ISLAND", NetClassKind::Power);
    b_island.tracks.push(Track {
        start: pt(0.0, 0.0),
        end: pt(10.0, 0.0),
        width: Nm::from_mm(0.25),
        layer: LayerId(0),
        net,
    });
    b_island.tracks.push(Track {
        start: pt(20.0, 20.0),
        end: pt(25.0, 20.0),
        width: Nm::from_mm(0.25),
        layer: LayerId(0),
        net,
    });
    let d1 = ir_drop(
        &b_island,
        net,
        pt(0.0, 0.0),
        ElectricCurrent::from_base(1.0),
        cu,
        rho,
        500,
    )
    .unwrap()
    .max_drop
    .into_base();
    let d2 = ir_drop(
        &b_island,
        net,
        pt(0.0, 0.0),
        ElectricCurrent::from_base(1.0),
        cu,
        rho,
        5_000,
    )
    .unwrap()
    .max_drop
    .into_base();
    assert!(
        (d2 - d1).abs() < 1e-4,
        "disconnected island must not diverge with iteration count: d(500)={d1} d(5000)={d2}"
    );
}

/// R7-10 (#368): `min_hv_spacing` must catch sub-1 mm cross-net HV-to-LV pad shorts, inspect
/// routed `board.tracks`, and respect copper layers.
#[test]
fn r7_10_min_hv_spacing_sub_mm_pads_tracks_and_layers() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 2).unwrap();

    // (a) Cross-net HV-to-LV pads 0.3 mm apart on the same layer must report 0.3 mm (not +inf!).
    let mut b_short = Board::new(spec);
    let hv = b_short.add_net("VPP", NetClassKind::Hv);
    let gnd = b_short.add_net("GND", NetClassKind::Ground);
    b_short.add_pad(Pad {
        pos: pt(5.0, 5.0),
        layers: vec![LayerId(0)],
        net: Some(hv),
    });
    b_short.add_pad(Pad {
        pos: pt(5.3, 5.0),
        layers: vec![LayerId(0)],
        net: Some(gnd),
    });
    assert!(
        (min_hv_spacing(&b_short).in_unit::<Millimeter>() - 0.3).abs() < 1e-6,
        "0.3 mm HV-to-LV pad pair must be detected, got {} mm",
        min_hv_spacing(&b_short).in_unit::<Millimeter>()
    );

    // (b) HV pad on Layer 0 and LV pad on Layer 1 do not share a copper layer -> +inf.
    let mut b_layers = Board::new(spec);
    let hv = b_layers.add_net("VPP", NetClassKind::Hv);
    let gnd = b_layers.add_net("GND", NetClassKind::Ground);
    b_layers.add_pad(Pad {
        pos: pt(5.0, 5.0),
        layers: vec![LayerId(0)],
        net: Some(hv),
    });
    b_layers.add_pad(Pad {
        pos: pt(5.0, 5.0),
        layers: vec![LayerId(1)],
        net: Some(gnd),
    });
    assert!(min_hv_spacing(&b_layers).into_base().is_infinite());

    // (c) Routed HV track and LV track on Layer 0 with 0.2 mm width, 0.5 mm center pitch
    //     -> 0.3 mm edge-to-edge gap!
    let mut b_tracks = Board::new(spec);
    let hv = b_tracks.add_net("VPP", NetClassKind::Hv);
    let sig = b_tracks.add_net("SIG", NetClassKind::Signal);
    b_tracks.tracks.push(Track {
        start: pt(1.0, 2.0),
        end: pt(10.0, 2.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: hv,
    });
    b_tracks.tracks.push(Track {
        start: pt(1.0, 2.5),
        end: pt(10.0, 2.5),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: sig,
    });
    assert!(
        (min_hv_spacing(&b_tracks).in_unit::<Millimeter>() - 0.3).abs() < 1e-6,
        "HV-to-LV track edge spacing should be 0.3 mm, got {} mm",
        min_hv_spacing(&b_tracks).in_unit::<Millimeter>()
    );
}

/// R7-11 (#368): `joule_source` must not panic on empty/zero-pitch grids and must dissipate `I^2 R`
/// identically for negative return-path currents (`I < 0`).
#[test]
fn r7_11_joule_source_empty_grid_and_negative_return_current() {
    let cu = CopperWeight::from_oz_per_ft2(1.0);
    let rho = ANNEALED_COPPER_RESISTIVITY;
    let thick = Length::from_unit::<Millimeter>(1.6);

    let empty_spec = GridSpec {
        nx: 0,
        ny: 0,
        nlayers: 2,
        pitch: Nm::from_mm(0.5),
        origin: Point::default(),
    };
    let mut empty_b = Board::new(empty_spec);
    let pwr = empty_b.add_net("PWR", NetClassKind::Power);
    empty_b.tracks.push(Track {
        start: pt(0.0, 0.0),
        end: pt(5.0, 0.0),
        width: Nm::from_mm(0.5),
        layer: LayerId(0),
        net: pwr,
    });
    assert!(
        joule_source(
            empty_spec,
            &empty_b,
            |_| ElectricCurrent::from_base(1.0),
            cu,
            rho,
            thick,
        )
        .is_empty()
    );

    let spec = GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(10.0), Nm::from_mm(1.0), 2).unwrap();
    let mut b = Board::new(spec);
    let gnd = b.add_net("GND", NetClassKind::Ground);
    b.tracks.push(Track {
        start: pt(1.0, 1.0),
        end: pt(6.0, 1.0),
        width: Nm::from_mm(0.5),
        layer: LayerId(0),
        net: gnd,
    });
    let q_pos = joule_source(
        spec,
        &b,
        |_| ElectricCurrent::from_base(2.0),
        cu,
        rho,
        thick,
    );
    let q_neg = joule_source(
        spec,
        &b,
        |_| ElectricCurrent::from_base(-2.0),
        cu,
        rho,
        thick,
    );
    let sum_pos: f64 = q_pos.iter().map(|v| v.into_base()).sum();
    let sum_neg: f64 = q_neg.iter().map(|v| v.into_base()).sum();
    assert!(sum_pos > 0.0);
    assert!(
        (sum_pos - sum_neg).abs() < 1e-12 * sum_pos,
        "negative return current must dissipate identical I^2 R heat: pos={sum_pos} neg={sum_neg}"
    );
}
