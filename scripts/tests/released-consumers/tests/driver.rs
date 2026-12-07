use kwavers_driver::board::{Board, LayerId, NetClassKind, NetId, Track};
use kwavers_driver::geom::{GridSpec, Nm, Point};
use kwavers_driver::physics::thermal::ir_drop;

fn point(x_mm: f64, y_mm: f64) -> Point {
    Point::new(Nm::from_mm(x_mm), Nm::from_mm(y_mm))
}

fn track_chain(width_mm: f64) -> (Board, NetId, Point) {
    let grid = GridSpec::cover(Nm::from_mm(60.0), Nm::from_mm(10.0), Nm::from_mm(0.5), 2).unwrap();
    let mut board = Board::new(grid);
    let supply_net = board.add_net("VPP", NetClassKind::Hv);
    let supply = point(0.0, 5.0);
    for segment in 0..100 {
        let x_mm = f64::from(segment) / 2.0;
        board.tracks.push(Track {
            start: point(x_mm, 5.0),
            end: point(x_mm + 0.5, 5.0),
            width: Nm::from_mm(width_mm),
            layer: LayerId(0),
            net: supply_net,
        });
    }
    (board, supply_net, supply)
}

#[test]
fn ir_drop_preserves_the_series_chain_and_scales_with_copper_width() {
    let (board, net, supply) = track_chain(0.25);
    let (wide, wide_net, wide_supply) = track_chain(0.5);
    let nominal = ir_drop(&board, net, supply, 1.0, 1.0, 40000).unwrap();
    let wider = ir_drop(&wide, wide_net, wide_supply, 1.0, 1.0, 40000).unwrap();
    let unloaded = ir_drop(&board, net, supply, 0.0, 1.0, 100).unwrap();
    assert_eq!(nominal.max_drop_v.to_bits(), 4_591_621_414_013_336_774);
    assert!(wider.max_drop_v < nominal.max_drop_v * 0.6);
    assert_eq!(unloaded.max_drop_v, 0.0);
}

#[test]
fn driver_geometry_checks_the_whole_segment_against_a_concave_plane() {
    let plane = [
        point(0.0, 0.0),
        point(10.0, 0.0),
        point(10.0, 10.0),
        point(7.0, 10.0),
        point(7.0, 3.0),
        point(5.0, 3.0),
        point(5.0, 10.0),
        point(0.0, 10.0),
    ];
    use kwavers_driver::geom::segment_in_polygon;
    assert!(segment_in_polygon(point(1.0, 1.0), point(9.0, 1.0), &plane));
    assert!(!segment_in_polygon(
        point(1.0, 5.0),
        point(9.0, 5.0),
        &plane
    ));
}
