//! Strict segment containment using integer nanometre coordinates.

use std::cmp::Ordering;

use super::{Point, compare_scaled_offsets, point_in_polygon};

/// Whether the entire closed segment lies in the strict even-odd interior of
/// one polygon. Touching a vertex, lying along an edge, and crossing the
/// boundary all return false. A zero-length segment is tested as a point.
#[must_use]
pub fn segment_in_polygon(start: Point, end: Point, polygon: &[Point]) -> bool {
    if !point_in_polygon(start, polygon) {
        return false;
    }
    if start == end {
        return true;
    }
    // From an interior start, the segment cannot leave without meeting an edge.
    let mut previous = polygon[polygon.len() - 1];
    for &current in polygon {
        if segments_meet(start, end, previous, current) {
            return false;
        }
        previous = current;
    }
    true
}

fn segments_meet(a: Point, b: Point, c: Point, d: Point) -> bool {
    let overlaps =
        |a: i64, b: i64, c: i64, d: i64| a.min(b).max(c.min(d)) <= a.max(b).min(c.max(d));
    if !overlaps(a.x.0, b.x.0, c.x.0, d.x.0) || !overlaps(a.y.0, b.y.0, c.y.0, d.y.0) {
        return false;
    }
    let straddles = |a, b, c, d| {
        let first = side(a, b, c);
        let second = side(a, b, d);
        first == Ordering::Equal || second == Ordering::Equal || first != second
    };
    straddles(a, b, c, d) && straddles(c, d, a, b)
}

fn side(a: Point, b: Point, c: Point) -> Ordering {
    let delta = |m, n| i128::from(m) - i128::from(n);
    compare_scaled_offsets(
        delta(b.x.0, a.x.0),
        delta(c.y.0, a.y.0),
        delta(b.y.0, a.y.0),
        delta(c.x.0, a.x.0),
    )
}
