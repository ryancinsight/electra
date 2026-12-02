//! One strict containment traversal specialized for point and segment queries.

use std::cmp::Ordering;

use super::super::Point;
use super::edges::closed_edges;
use super::intersection::{Bounds, meets, side};

/// Whether `point` is in the strict even-odd interior. A point on any edge or
/// vertex is outside.
#[must_use]
pub fn point_in_polygon(point: Point, polygon: &[Point]) -> bool {
    contains::<false>([point, point], polygon)
}

/// Whether the entire closed segment lies in the strict even-odd interior of
/// one polygon. Touching a vertex, lying along an edge, and crossing the
/// boundary all return false. A zero-length segment is tested as a point.
#[must_use]
pub fn segment_in_polygon(start: Point, end: Point, polygon: &[Point]) -> bool {
    if start == end {
        return point_in_polygon(start, polygon);
    }
    contains::<true>([start, end], polygon)
}

fn contains<const SEGMENT: bool>(query: [Point; 2], polygon: &[Point]) -> bool {
    if polygon.len() < 3 {
        return false;
    }

    let bounds = Bounds::new(query);
    let point = query[0];
    let mut inside = false;
    for [a, b] in closed_edges(polygon) {
        // An interior start is sufficient when the query misses every closed edge.
        if SEGMENT && bounds.overlaps([a, b]) && meets(query, [a, b]) {
            return false;
        }
        let (low, high) = if a.y <= b.y { (a, b) } else { (b, a) };
        if point.y < low.y || point.y > high.y {
            continue;
        }
        if low.y == high.y {
            if (low.x.min(high.x)..=low.x.max(high.x)).contains(&point.x) {
                return false;
            }
            continue;
        }
        // Compare against the horizontal ray at the point without division.
        // The upper endpoint does not count toward parity.
        match side([low, high], point) {
            Ordering::Equal => return false,
            Ordering::Greater if point.y < high.y => inside = !inside,
            _ => {}
        }
    }
    inside
}
