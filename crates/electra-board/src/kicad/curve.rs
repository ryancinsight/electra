//! Arcs, circles and Bezier curves as straight pieces.
use crate::geom::{Nm, Point};
use std::f64::consts::{FRAC_PI_2, TAU};

/// Largest distance between a curve and its pieces, in nm.
const TOLERANCE: f64 = 1_000.;

/// Maximum chord segments generated for a single circular arc or full circle.
const MAX_SEGMENTS: f64 = 10_000.;

fn xy(p: Point) -> [f64; 2] {
    [p.x.0 as f64, p.y.0 as f64]
}

fn delta_xy(a: Point, b: Point) -> [f64; 2] {
    [b.x.0 as f64 - a.x.0 as f64, b.y.0 as f64 - a.y.0 as f64]
}

fn point([x, y]: [f64; 2]) -> Point {
    Point::new(Nm(x.round() as i64), Nm(y.round() as i64))
}

/// Centre of the circle through three points. `None` if they are on a line.
fn centre(a: Point, b: Point, c: Point) -> Option<[f64; 2]> {
    // Differences from the first point keep all digits without overflowing i64.
    let [bx, by] = delta_xy(a, b);
    let [cx, cy] = delta_xy(a, c);
    let twice = 2. * (bx * cy - by * cx);
    let (b2, c2) = (bx * bx + by * by, cx * cx + cy * cy);
    let [ax, ay] = xy(a);
    let centre = [
        ax + (cy * b2 - by * c2) / twice,
        ay + (bx * c2 - cx * b2) / twice,
    ];
    // A radius beyond a kilometre bends less than the resolution.
    let near = |v: f64| v.is_finite() && v.abs() < 1e12;
    centre.iter().all(|v| near(*v)).then_some(centre)
}

/// Points of the arc from `start` over `middle` to `end`, with its outermost points.
pub(super) fn arc(start: Point, middle: Point, end: Point) -> Vec<Point> {
    let Some(centre) = centre(start, middle, end) else {
        return vec![start, middle, end];
    };
    let polar = |p: Point| {
        let [x, y] = xy(p);
        (y - centre[1]).atan2(x - centre[0])
    };
    let radius = {
        let [x, y] = xy(start);
        (x - centre[0]).hypot(y - centre[1])
    };
    let first = polar(start);
    let turn = |p: Point| (polar(p) - first).rem_euclid(TAU);
    // Counted upwards, the arc meets its middle before its end, or it runs the other way.
    let sweep = if turn(middle) <= turn(end) {
        turn(end)
    } else {
        turn(end) - TAU
    };
    let mut points = vec![start];
    points.extend(between(centre, radius, first, sweep));
    points.push(end);
    points
}

/// Points of a full circle, of which the first is also the last.
pub(super) fn circle(centre: Point, rim: Point) -> Vec<Point> {
    let [x, y] = delta_xy(centre, rim);
    let radius = x.hypot(y);
    if !(radius.is_finite() && radius > 0.) {
        return vec![rim];
    }
    let mut points = vec![rim];
    points.extend(between(xy(centre), radius, y.atan2(x), TAU));
    points.push(rim);
    points
}

/// Points inside a sweep, with those where the curve is level or upright.
fn between(centre: [f64; 2], radius: f64, first: f64, sweep: f64) -> Vec<Point> {
    if !(radius.is_finite() && radius > 0. && sweep.is_finite() && sweep != 0.) {
        return Vec::new();
    }
    let step = if radius > TOLERANCE {
        2. * (1. - TOLERANCE / radius).clamp(-1., 1.).acos()
    } else {
        FRAC_PI_2
    };
    let count = if step > 0. && step.is_finite() {
        (sweep.abs() / step.min(FRAC_PI_2))
            .ceil()
            .clamp(1., MAX_SEGMENTS)
    } else {
        MAX_SEGMENTS
    };
    let mut turns: Vec<f64> = (1..count as usize)
        .map(|at| sweep * at as f64 / count)
        .collect();
    for quarter in 0..4 {
        let turn = (FRAC_PI_2 * f64::from(quarter) - first).rem_euclid(TAU);
        let turn = if sweep < 0. { turn - TAU } else { turn };
        if turn != 0. && turn.abs() < sweep.abs() {
            turns.push(turn);
        }
    }
    turns.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
    let place = |turn: f64| {
        let (sin, cos) = (first + turn).sin_cos();
        point([centre[0] + radius * cos, centre[1] + radius * sin])
    };
    let mut points: Vec<Point> = turns.into_iter().map(place).collect();
    points.dedup();
    points
}

/// Points of a cubic Bezier curve.
pub(super) fn bezier(control: [Point; 4]) -> Vec<Point> {
    let [a, b, c, d] = control.map(xy);
    let bend = |k: usize| {
        let one = (a[k] - 2. * b[k] + c[k]).abs();
        one.max((b[k] - 2. * c[k] + d[k]).abs())
    };
    // The distance to a chord is at most an eighth of the second derivative.
    let count = (0.75 * bend(0).hypot(bend(1)) / TOLERANCE).sqrt().ceil();
    let count = count.clamp(1., 10_000.);
    let place = |at: usize| {
        let t = at as f64 / count;
        let s = 1. - t;
        point([0, 1].map(|k| {
            s * s * s * a[k] + 3. * s * s * t * b[k] + 3. * s * t * t * c[k] + t * t * t * d[k]
        }))
    };
    let mut points = vec![control[0]];
    points.extend((1..count as usize).map(place));
    points.push(control[3]);
    points
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(x: f64, y: f64) -> Point {
        Point::new(Nm::from_mm(x), Nm::from_mm(y))
    }

    fn length(points: &[Point]) -> f64 {
        points
            .windows(2)
            .map(|p| p[0].euclid(p[1]).into_base())
            .sum()
    }

    #[test]
    fn arcs_take_the_side_of_their_middle_point() {
        let (start, end) = (at(1., 0.), at(0., 1.));
        let half = 0.5_f64.sqrt();
        let short = arc(start, at(half, half), end);
        assert!((length(&short) - 1e-3 * FRAC_PI_2).abs() < 1e-6);
        let long = arc(start, at(-half, -half), end);
        assert!((length(&long) - 1e-3 * 1.5 * std::f64::consts::PI).abs() < 1e-5);
        // The outermost points belong to the arc.
        assert!(long.contains(&at(-1., 0.)) && long.contains(&at(0., -1.)));
        assert!(!short.contains(&at(-1., 0.)));
        assert_eq!(arc(at(0., 0.), at(1., 1.), at(2., 2.)).len(), 3);
    }

    #[test]
    fn pieces_stay_within_the_tolerance() {
        for radius in [0.01, 1., 300.] {
            let rim = circle(at(5., 5.), at(5. + radius, 5.));
            for pair in rim.windows(2) {
                let middle = [
                    0.5 * (pair[0].x.0 + pair[1].x.0) as f64,
                    0.5 * (pair[0].y.0 + pair[1].y.0) as f64,
                ];
                let distance = (middle[0] - 5e6).hypot(middle[1] - 5e6);
                assert!(
                    (radius * 1e6 - distance) < TOLERANCE + 3.,
                    "{radius} {distance}"
                );
            }
        }
        let curve = bezier([at(0., 0.), at(0., 1.), at(1., 1.), at(1., 0.)]);
        assert!((length(&curve) - 2e-3).abs() < 2e-6, "{}", length(&curve));
    }

    #[test]
    fn r6_13_extreme_coordinates_and_huge_radii_do_not_panic_or_oom() {
        // Huge radius circle must cap segment count rather than OOMing.
        let huge = circle(
            Point::new(Nm(0), Nm(0)),
            Point::new(Nm(100_000_000_000), Nm(0)),
        );
        assert!(huge.len() <= MAX_SEGMENTS as usize + 10);
        assert!(huge.len() >= 4);

        // Extreme i64 coordinates must not overflow Nm subtraction in circle() or centre()/arc().
        let c_pts = circle(
            Point::new(Nm(i64::MIN / 2), Nm(0)),
            Point::new(Nm(i64::MAX / 2), Nm(0)),
        );
        assert!(c_pts.len() <= MAX_SEGMENTS as usize + 10);

        let a_pts = arc(
            Point::new(Nm(i64::MIN / 2), Nm(0)),
            Point::new(Nm(0), Nm(i64::MAX / 2)),
            Point::new(Nm(i64::MAX / 2), Nm(0)),
        );
        assert!(a_pts.len() <= MAX_SEGMENTS as usize + 10);

        // Degenerate zero-radius circle returns a single point.
        assert_eq!(circle(at(1., 1.), at(1., 1.)), vec![at(1., 1.)]);
    }
}
