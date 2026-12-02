//! Exact segment predicates for the full signed nanometre coordinate range.

use std::cmp::Ordering;

use super::super::{Nm, Point};

pub(super) struct Bounds {
    min: Point,
    max: Point,
}

impl Bounds {
    pub(super) fn new([a, b]: [Point; 2]) -> Self {
        Self {
            min: Point::new(a.x.min(b.x), a.y.min(b.y)),
            max: Point::new(a.x.max(b.x), a.y.max(b.y)),
        }
    }

    pub(super) fn overlaps(&self, [a, b]: [Point; 2]) -> bool {
        fn overlaps_axis(min: Nm, max: Nm, a: Nm, b: Nm) -> bool {
            a.min(b) <= max && a.max(b) >= min
        }
        overlaps_axis(self.min.x, self.max.x, a.x, b.x)
            && overlaps_axis(self.min.y, self.max.y, a.y, b.y)
    }
}

/// Closed intersection after the caller checks that the bounding boxes overlap.
pub(super) fn meets(a: [Point; 2], b: [Point; 2]) -> bool {
    fn straddles(segment: [Point; 2], [c, d]: [Point; 2]) -> bool {
        let first = side(segment, c);
        let second = side(segment, d);
        first == Ordering::Equal || second == Ordering::Equal || first != second
    }
    straddles(a, b) && straddles(b, a)
}

/// Compare the two signed cross products instead of subtracting. The magnitude
/// of each difference fits in u64, so each product fits in u128 even when the
/// determinant would overflow i128.
pub(super) fn side([a, b]: [Point; 2], c: Point) -> Ordering {
    let product = |a: Nm, b: Nm, c: Nm, d: Nm| {
        let magnitude = u128::from(a.0.abs_diff(b.0)) * u128::from(c.0.abs_diff(d.0));
        let negative = magnitude != 0 && ((a < b) ^ (c < d));
        (negative, magnitude)
    };
    let (left_negative, left) = product(b.x, a.x, c.y, a.y);
    let (right_negative, right) = product(b.y, a.y, c.x, a.x);
    match (left_negative, right_negative) {
        (true, false) => Ordering::Less,
        (false, true) => Ordering::Greater,
        (true, true) => right.cmp(&left),
        (false, false) => left.cmp(&right),
    }
}
