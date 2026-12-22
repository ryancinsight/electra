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

#[test]
fn segment_requires_continuous_interior_in_both_directions() {
    use electra_board::geom::segment_in_polygon;
    let mut notch = [
        p(0, 0),
        p(4, 0),
        p(4, 6),
        p(6, 6),
        p(6, 0),
        p(20, 0),
        p(20, 10),
        p(0, 10),
    ];
    for _ in 0..2 {
        for (a, b, expected) in [
            (p(2, 4), p(18, 4), false), // cuts a notch
            (p(2, 6), p(18, 6), false), // overlaps the notch edge
            (p(2, 4), p(6, 8), false),  // touches only a notch vertex
            (p(2, 7), p(18, 7), true),
            (p(2, 7), p(2, 7), true),
            (p(2, 7), p(0, 7), false), // boundary endpoint
            (p(0, 7), p(0, 7), false),
        ] {
            assert_eq!(segment_in_polygon(a, b, &notch), expected, "{a:?} -> {b:?}");
            assert_eq!(segment_in_polygon(b, a, &notch), expected, "{b:?} -> {a:?}");
        }
        notch.reverse();
    }
}

#[test]
fn segment_handles_full_i64_coordinate_range() {
    use electra_board::geom::segment_in_polygon;
    let (lo, hi) = (i64::MIN, i64::MAX);
    let triangle = [p(lo, lo), p(hi, lo), p(hi, hi)];
    assert!(segment_in_polygon(
        p(hi - 1, hi - 2),
        p(lo + 2, lo + 1),
        &triangle
    ));
    assert!(!segment_in_polygon(
        p(hi - 1, hi - 2),
        p(lo + 1, lo + 2),
        &triangle
    ));
}

#[test]
fn closed_edge_traversal_handles_short_and_explicitly_closed_outlines() {
    use electra_board::geom::{distance_to_polygon_boundary, segment_in_polygon};

    let a = p(0, 0);
    let b = p(6, 0);
    let interior = p(2, 2);
    for outline in [&[][..], &[a], &[a, b]] {
        assert!(!point_in_polygon(interior, outline));
        assert!(!segment_in_polygon(interior, p(3, 3), outline));
    }
    assert_eq!(distance_to_polygon_boundary(interior, &[]), None);
    assert_eq!(distance_to_polygon_boundary(interior, &[a]), None);
    assert_eq!(
        distance_to_polygon_boundary(interior, &[a, b]).map(|distance| distance.nanometres()),
        Some(2.0)
    );

    let closed = [a, b, p(6, 6), p(0, 6), a];
    assert!(segment_in_polygon(interior, p(4, 4), &closed));
    assert!(!segment_in_polygon(interior, p(0, 3), &closed));
    assert_eq!(
        distance_to_polygon_boundary(p(1, 3), &closed).map(|distance| distance.nanometres()),
        Some(1.0)
    );
}
