//! Point and segment distances in nanometres from exact integer products.
//!
//! The foot of a perpendicular has no integer coordinates, but the cross product does, so
//! only its quotient is rounded.
use super::Point;
use std::{
    cmp::Ordering,
    ops::{Add, Mul, Sub},
};

/// An integer wide enough for the products of the coordinate differences.
trait Wide:
    Copy + Default + Ord + Add<Output = Self> + Mul<Output = Self> + Sub<Output = Self>
{
    fn to_f64(self) -> f64;
}
impl Wide for i64 {
    fn to_f64(self) -> f64 {
        self as f64
    }
}
impl Wide for i128 {
    fn to_f64(self) -> f64 {
        self as f64
    }
}

type Vector<T> = [T; 2];

/// The difference `to - from` if its products and their sums fit in `i64`, which holds for
/// points less than a metre apart.
#[inline]
fn near(from: Point, to: Point) -> Option<Vector<i64>> {
    const LIMIT: u64 = 1 << 30;
    let vector = [to.x.0.checked_sub(from.x.0)?, to.y.0.checked_sub(from.y.0)?];
    let fits = vector.iter().all(|v| v.unsigned_abs() <= LIMIT);
    fits.then_some(vector)
}

fn far(from: Point, to: Point) -> Vector<i128> {
    [
        i128::from(to.x.0) - i128::from(from.x.0),
        i128::from(to.y.0) - i128::from(from.y.0),
    ]
}

#[inline]
fn dot<T: Wide>(a: Vector<T>, b: Vector<T>) -> T {
    a[0] * b[0] + a[1] * b[1]
}

/// Distance of a point from a segment, and the side of its line on which the point lies.
/// Both vectors begin at the start of the segment.
#[inline]
fn foot<T: Wide>(segment: Vector<T>, point: Vector<T>) -> (f64, Ordering) {
    let cross = segment[0] * point[1] - segment[1] * point[0];
    let (along, length2) = (dot(segment, point), dot(segment, segment));
    let distance = if along <= T::default() {
        dot(point, point).to_f64().sqrt()
    } else if along >= length2 {
        let beyond = [point[0] - segment[0], point[1] - segment[1]];
        dot(beyond, beyond).to_f64().sqrt()
    } else {
        settle(cross.to_f64().abs() / length2.to_f64().sqrt())
    };
    (distance, cross.cmp(&T::default()))
}

/// Undo the rounding of a distance that is a multiple of half a nanometre, as rules and
/// copper edges are. Any other distance moves by no more than its own rounding error.
#[inline]
fn settle(distance: f64) -> f64 {
    let half = (2.0 * distance).round() * 0.5;
    if (distance - half).abs() <= 2.0 * f64::EPSILON * distance {
        half
    } else {
        distance
    }
}

/// Closest approach of a point to a segment.
#[inline]
pub(crate) fn dist_point_seg_nm(p: Point, a: Point, b: Point) -> f64 {
    match (near(a, b), near(a, p)) {
        (Some(segment), Some(point)) => foot(segment, point).0,
        _ => foot(far(a, b), far(a, p)).0,
    }
}

/// Closest approach of two segments, zero if they cross.
#[inline]
pub(crate) fn dist_seg_seg_nm(a: Point, b: Point, c: Point, d: Point) -> f64 {
    match (near(a, b), near(c, d), near(c, a), near(c, b), near(a, d)) {
        (Some(ab), Some(cd), Some(ca), Some(cb), Some(ad)) => apart(ab, cd, ca, cb, ad),
        _ => apart(far(a, b), far(c, d), far(c, a), far(c, b), far(a, d)),
    }
}

#[inline]
fn apart<T: Wide>(
    ab: Vector<T>,
    cd: Vector<T>,
    ca: Vector<T>,
    cb: Vector<T>,
    ad: Vector<T>,
) -> f64 {
    let ac = ca.map(|v| T::default() - v);
    let opposite = |s: Ordering, t: Ordering| s != Ordering::Equal && s == t.reverse();
    let ((a, a_side), (b, b_side)) = (foot(cd, ca), foot(cd, cb));
    let ((c, c_side), (d, d_side)) = (foot(ab, ac), foot(ab, ad));
    if opposite(a_side, b_side) && opposite(c_side, d_side) {
        return 0.0;
    }
    a.min(b).min(c).min(d)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Nm;

    fn p(x: i64, y: i64) -> Point {
        Point::new(Nm(x), Nm(y))
    }

    /// Lines along a Pythagorean slope lie a whole number of nanometres apart.
    #[test]
    fn whole_distances_are_exact_on_any_slope_and_scale() {
        for [u, v, h] in [[3, 4, 5], [5, 12, 13], [8, 15, 17], [7, 24, 25]] {
            for i in 1..2_000 {
                // The longer half leaves the 64-bit range.
                let (run, gap) = (i * i * 131, 2_000 + 29 * i);
                let (x, y, slide) = (i * 48_611, i * 7_919 - 40_000_000, run / 3);
                let (a, b) = (p(x, y), p(x + u * run, y + v * run));
                let c = p(x - v * gap + u * slide, y + u * gap + v * slide);
                let d = p(c.x.0 + u * run, c.y.0 + v * run);
                let expected = (h * gap) as f64;
                for [a, b, c, d] in [[a, b, c, d], [b, a, c, d], [c, d, a, b]] {
                    assert_eq!(dist_seg_seg_nm(a, b, c, d), expected, "{u} {v} {i}");
                }
                assert_eq!(dist_point_seg_nm(c, a, b), expected);
            }
        }
    }

    #[test]
    fn crossings_contacts_and_ends_agree_in_both_integer_widths() {
        for scale in [1, 1_000_000, 1 << 40] {
            let q = |x: i64, y: i64| p(x * scale, y * scale);
            let unit = scale as f64;
            for (points, expected) in [
                ([q(0, 0), q(4, 4), q(0, 4), q(4, 0)], 0.0),
                ([q(0, 0), q(4, 0), q(2, 0), q(2, 5)], 0.0),
                ([q(0, 0), q(4, 0), q(2, 0), q(9, 0)], 0.0),
                ([q(0, 0), q(4, 0), q(7, 4), q(7, 9)], 5.0 * unit),
                ([q(0, 0), q(0, 0), q(-3, 4), q(-3, 4)], 5.0 * unit),
                ([q(0, 0), q(0, 0), q(-3, -7), q(-3, 9)], 3.0 * unit),
            ] {
                let [a, b, c, d] = points;
                assert_eq!(dist_seg_seg_nm(a, b, c, d), expected, "{points:?}");
                assert_eq!(dist_seg_seg_nm(d, c, a, b), expected, "{points:?}");
            }
        }
    }

    #[test]
    fn the_largest_supported_coordinates_do_not_overflow() {
        let end = (1 << 62) - 1;
        let (a, b, c) = (p(-end, -end), p(end, end), p(end, -end));
        assert_eq!(dist_seg_seg_nm(a, b, c, p(-end, end)), 0.0);
        // Half the diagonal of a square whose side is nearly 2^63 nm.
        let expected = 0.5_f64.sqrt() * 2_f64.powi(63);
        assert!((dist_point_seg_nm(c, a, b) / expected - 1.0).abs() < 1e-15);
    }
}
