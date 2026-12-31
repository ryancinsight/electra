//! Integer nanometre geometry and planar distance queries.
//!
//! Orientation, crossing and distance queries need coordinates below 2^62 nm in magnitude, where
//! their 128-bit products cannot overflow. KiCad's coordinates have 32 bits.
pub mod curve;
mod distance;
mod grid;
mod length;
mod mech;
pub(crate) mod polygon;
use aequitas::systems::si::quantities::Length;
pub use curve::{CircularArc, EulerBend};
pub use distance::{dist_point_seg_nm, dist_seg_seg_nm};
pub use grid::{GridError, GridSpec};
pub use length::Nm;
pub(crate) use length::{MeasuredNm, length_from_nm, square_mm};
pub use mech::{MechFeature, MechKind, mechanical_features};
pub use polygon::{distance_to_polygon_boundary, point_in_polygon, segment_in_polygon};
/// A point on the board in exact nanometre coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Point {
    /// X coordinate.
    pub x: Nm,
    /// Y coordinate.
    pub y: Nm,
}

impl Point {
    /// Construct a point from two nanometre coordinates.
    #[inline]
    #[must_use]
    pub fn new(x: Nm, y: Nm) -> Self {
        Point { x, y }
    }

    /// Manhattan (L1) distance to another point, in nanometres.
    #[inline]
    #[must_use]
    pub fn manhattan(self, other: Point) -> Nm {
        (self.x - other.x).abs() + (self.y - other.y).abs()
    }

    /// Euclidean distance to another point.
    #[inline]
    #[must_use]
    pub fn euclid(self, other: Point) -> Length {
        length_from_nm(self.euclid_nm(other))
    }

    #[inline]
    pub(crate) fn distance(self, other: Point) -> MeasuredNm {
        MeasuredNm::from_nm(self.euclid_nm(other))
    }

    #[inline]
    pub(crate) fn euclid_nm(self, other: Point) -> f64 {
        let dx = (i128::from(self.x.0) - i128::from(other.x.0)) as f64;
        let dy = (i128::from(self.y.0) - i128::from(other.y.0)) as f64;
        (dx * dx + dy * dy).sqrt()
    }
}

/// Signed orientation of the triplet `(a, b, c)` (twice the signed triangle area): `>0` left turn,
/// `<0` right turn, `0` collinear. Exact for coordinates below 2^62 nm in magnitude.
#[inline]
#[must_use]
pub fn orient(a: Point, b: Point, c: Point) -> i128 {
    let (ax, ay) = (a.x.0 as i128, a.y.0 as i128);
    let (bx, by) = (b.x.0 as i128, b.y.0 as i128);
    let (cx, cy) = (c.x.0 as i128, c.y.0 as i128);
    (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
}

/// Whether segments `p1p2` and `p3p4` *properly* cross (intersect at an interior point of both).
/// Shared endpoints and collinear overlap are not counted — this measures genuine lane crossings.
#[inline]
#[must_use]
pub fn segments_cross(p1: Point, p2: Point, p3: Point, p4: Point) -> bool {
    let d1 = orient(p3, p4, p1);
    let d2 = orient(p3, p4, p2);
    let d3 = orient(p1, p2, p3);
    let d4 = orient(p1, p2, p4);
    ((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0))
}

/// Euclidean distance from point `p` to segment `ab`: the closest approach, with the foot
/// clamped to the segment endpoints. A zero-length `ab` reduces to point distance.
#[inline]
#[must_use]
pub fn dist_point_seg(p: Point, a: Point, b: Point) -> Length {
    length_from_nm(dist_point_seg_nm(p, a, b))
}

/// Minimum Euclidean distance between segments `ab` and `cd`. Zero if they cross or
/// touch; otherwise the smallest of the four endpoint-to-opposite-segment distances (exact for the
/// non-crossing case, since the closest pair then involves at least one endpoint).
#[inline]
#[must_use]
pub fn dist_seg_seg(a: Point, b: Point, c: Point, d: Point) -> Length {
    length_from_nm(dist_seg_seg_nm(a, b, c, d))
}

/// Convex hull of a point set (Andrew's monotone chain), returned counter-clockwise without the
/// duplicated closing point. Fewer than 3 unique points returns the input sorted (degenerate hull).
/// Exact integer orientation, so collinear points on an edge are dropped.
#[must_use]
pub fn convex_hull(points: &[Point]) -> Vec<Point> {
    let mut pts: Vec<Point> = points.to_vec();
    pts.sort_unstable_by_key(|p| (p.x.0, p.y.0));
    pts.dedup_by(|a, b| a.x.0 == b.x.0 && a.y.0 == b.y.0);
    let n = pts.len();
    if n < 3 {
        return pts;
    }
    let mut hull: Vec<Point> = Vec::with_capacity(2 * n);
    // Lower hull, then upper hull; a right turn (orient <= 0) pops the middle point.
    for &p in pts.iter() {
        while hull.len() >= 2 && orient(hull[hull.len() - 2], hull[hull.len() - 1], p) <= 0 {
            hull.pop();
        }
        hull.push(p);
    }
    let lower = hull.len() + 1;
    for &p in pts.iter().rev() {
        while hull.len() >= lower && orient(hull[hull.len() - 2], hull[hull.len() - 1], p) <= 0 {
            hull.pop();
        }
        hull.push(p);
    }
    hull.pop(); // last point == first
    hull
}
