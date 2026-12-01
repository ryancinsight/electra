//! Strict polygon containment for PCB coordinates.
use electra_board::geom::{Nm, Point, point_in_polygon};

fn p(x: i64, y: i64) -> Point {
    Point::new(Nm(x), Nm(y))
}

#[test]
fn reference_plane_edges_exclude_mirrored_tracks() {
    let mut plane = [
        p(0, 0),
        p(10_000_000, 0),
        p(10_000_000, 10_000_000),
        p(0, 10_000_000),
    ];
    for _ in 0..2 {
        for y in [2_000_000, 5_000_000, 8_000_000] {
            for x in [0, 10_000_000, -1, 10_000_001] {
                assert!(!point_in_polygon(p(x, y), &plane), "x={x}, y={y}");
            }
            assert!(point_in_polygon(p(1, y), &plane));
            assert!(point_in_polygon(p(9_999_999, y), &plane));
        }
        for y in [0, 10_000_000] {
            assert!(!point_in_polygon(p(5_000_000, y), &plane));
        }
        for vertex in plane {
            assert!(!point_in_polygon(vertex, &plane));
        }
        plane.reverse();
    }
}

#[test]
fn sloping_edges_are_exact_at_large_translations() {
    let o = 1_i64 << 57;
    let tri = [p(o, o), p(o + 16, o), p(o, o + 16)];
    assert!(point_in_polygon(p(o + 7, o + 8), &tri));
    assert!(!point_in_polygon(p(o + 8, o + 8), &tri));
    assert!(!point_in_polygon(p(o + 9, o + 8), &tri));
}

#[test]
fn differences_and_products_cover_the_i64_coordinate_range() {
    let (lo, hi) = (i64::MIN, i64::MAX);
    let tri = [p(lo, lo), p(hi, lo), p(hi, hi)];
    assert!(point_in_polygon(p(hi - 1, hi - 2), &tri));
    assert!(!point_in_polygon(p(hi - 1, hi - 1), &tri));
    assert!(!point_in_polygon(p(hi - 2, hi - 1), &tri));
}
