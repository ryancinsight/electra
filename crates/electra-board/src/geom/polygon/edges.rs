//! Closed edge traversal over the original vertex slice.

use super::super::{Point, dist_point_seg_nm, length_from_nm};
use aequitas::systems::si::quantities::Length;

pub(super) fn closed_edges(vertices: &[Point]) -> impl Iterator<Item = [Point; 2]> + '_ {
    let mut previous = vertices.last().copied().unwrap_or_default();
    vertices.iter().copied().map(move |current| {
        let edge = [previous, current];
        previous = current;
        edge
    })
}

/// Minimum distance from `p` to the closed polygon boundary. Returns `None` for fewer
/// than two vertices.
#[must_use]
pub fn distance_to_polygon_boundary(p: Point, vertices: &[Point]) -> Option<Length> {
    if vertices.len() < 2 {
        return None;
    }
    let nearest = closed_edges(vertices)
        .map(|[a, b]| dist_point_seg_nm(p, a, b))
        .fold(f64::INFINITY, f64::min);
    Some(length_from_nm(nearest))
}
