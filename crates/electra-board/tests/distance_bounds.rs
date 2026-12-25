//! Black-box precision and boundary tests for `electra_board::geom` nanometre
//! lengths (`Nm` / Aequitas `Length`) and planar distance queries (`dist_point_seg`,
//! `dist_seg_seg`).

use aequitas::systems::si::{
    quantities::Length,
    units::{Millimeter, Nanometer},
};
use electra_board::geom::{Nm, Point, dist_point_seg, dist_seg_seg};

fn p(x: i64, y: i64) -> Point {
    Point::new(Nm(x), Nm(y))
}

fn dist_ps_nm(pt: Point, a: Point, b: Point) -> f64 {
    dist_point_seg(pt, a, b).in_unit::<Nanometer>()
}

fn dist_ss_nm(a: Point, b: Point, c: Point, d: Point) -> f64 {
    dist_seg_seg(a, b, c, d).in_unit::<Nanometer>()
}

#[test]
fn nm_length_round_trips_and_range_bounds() {
    for raw in [
        0_i64,
        1,
        -1,
        500,
        -500,
        1_000_000,
        -1_000_000,
        1_i64 << 30,
        -(1_i64 << 30),
        1_i64 << 50,
        -(1_i64 << 50),
    ] {
        let len = Nm(raw).length();
        assert_eq!(Nm::from_length(len), Some(Nm(raw)), "raw={raw}");
        assert_eq!(len, Length::from_unit::<Nanometer>(raw as f64));
        assert!(
            (len.in_unit::<Nanometer>() - raw as f64).abs()
                <= 2.0 * f64::EPSILON * (raw.unsigned_abs() as f64),
            "raw={raw}"
        );
    }
    // At the top of the 53-bit f64 integer range, the metre<->nanometre SI conversion can
    // differ by at most 1 ULP (1-2 nm).
    for raw in [(1_i64 << 53) - 1, -((1_i64 << 53) - 1)] {
        let rt = Nm::from_length(Nm(raw).length()).unwrap();
        assert!((rt.0 - raw).abs() <= 2, "raw={raw}, rt={rt:?}");
    }

    assert_eq!(Nm::from_mm(1.25), Nm(1_250_000));
    assert_eq!(Nm::from_um(-2.5), Nm(-2_500));
    assert_eq!(Nm(1_250_000).to_mm(), 1.25);
    assert_eq!(Nm(-2_500).to_um(), -2.5);
    assert_eq!(
        Nm::from_length(Length::from_unit::<Millimeter>(0.5)),
        Some(Nm(500_000))
    );

    // Rounding at sub-nanometre fractions.
    assert_eq!(
        Nm::from_length(Length::from_unit::<Nanometer>(-0.0)),
        Some(Nm(0))
    );
    assert_eq!(
        Nm::from_length(Length::from_unit::<Nanometer>(0.49)),
        Some(Nm(0))
    );
    assert_eq!(
        Nm::from_length(Length::from_unit::<Nanometer>(0.5)),
        Some(Nm(1))
    );
    assert_eq!(
        Nm::from_length(Length::from_unit::<Nanometer>(-0.5)),
        Some(Nm(-1))
    );

    // Non-finite lengths are rejected.
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(Nm::from_length(Length::from_unit::<Nanometer>(bad)), None);
    }

    // Exact i64::MIN..2^63 acceptance boundary in `Nm::from_length`.
    let min_f64 = i64::MIN as f64; // -2^63 (exact in f64)
    let limit_pos = -min_f64; // +2^63 (exact in f64, one past i64::MAX)
    assert_eq!(
        Nm::from_length(Length::from_unit::<Nanometer>(min_f64)),
        Some(Nm(i64::MIN))
    );
    assert_eq!(
        Nm::from_length(Length::from_unit::<Nanometer>(limit_pos)),
        None
    );
    assert_eq!(
        Nm::from_length(Length::from_unit::<Nanometer>(f64::from_bits(
            min_f64.to_bits() + 1
        ))),
        None
    );
    let max_representable_below_limit = f64::from_bits(limit_pos.to_bits() - 1);
    assert!(matches!(
        Nm::from_length(Length::from_unit::<Nanometer>(
            max_representable_below_limit
        )),
        Some(Nm(v)) if (v - max_representable_below_limit as i64).abs() <= 2048
    ));
}

#[test]
fn zero_distances_cover_degenerate_endpoints_crossings_and_collinear_overlaps() {
    // Degenerate zero-length point/segment cases.
    for pt in [p(0, 0), p(-123_456, 789_012), p(-(1 << 40), 1 << 40)] {
        assert_eq!(dist_ps_nm(pt, pt, pt), 0.0);
        assert_eq!(dist_ss_nm(pt, pt, pt, pt), 0.0);
    }
    assert_eq!(dist_point_seg(p(3, 4), p(0, 0), p(0, 0)), Nm(5).length());

    // Point on segment endpoints and interior (horizontal, vertical, sloped, negative).
    for (pt, a, b) in [
        (p(0, 0), p(0, 0), p(10, 0)),
        (p(10, 0), p(0, 0), p(10, 0)),
        (p(5, 0), p(0, 0), p(10, 0)),
        (p(-3, -4), p(-6, -8), p(0, 0)),
        (p(0, -5), p(0, -10), p(0, 10)),
        (p(9, 12), p(-3, -4), p(15, 20)),
    ] {
        assert_eq!(dist_ps_nm(pt, a, b), 0.0, "{pt:?} on {a:?}..{b:?}");
        assert_eq!(dist_ps_nm(pt, b, a), 0.0, "{pt:?} on {b:?}..{a:?}");
    }

    // Crossing, T-junction, shared endpoint, and collinear overlapping segments -> 0 nm.
    let zero_pairs = [
        // Proper diagonal crossing across negative/positive quadrants
        (p(-10, -10), p(10, 10), p(-10, 10), p(10, -10)),
        // T-junction at interior point
        (p(-20, 0), p(20, 0), p(5, 0), p(5, 25)),
        // Shared endpoint
        (p(0, 0), p(10, 0), p(10, 0), p(10, 10)),
        // Identical segments (same and reversed direction)
        (p(-5, 3), p(15, 19), p(-5, 3), p(15, 19)),
        (p(-5, 3), p(15, 19), p(15, 19), p(-5, 3)),
        // Partial collinear overlap (axis-aligned & sloped)
        (p(-10, 0), p(10, 0), p(0, 0), p(20, 0)),
        (p(-6, -8), p(6, 8), p(0, 0), p(12, 16)),
        // Full containment (one inside the other)
        (p(-100, -200), p(100, 200), p(-20, -40), p(40, 80)),
        // Touching collinearly at a single endpoint
        (p(-10, 0), p(0, 0), p(0, 0), p(15, 0)),
    ];
    for (a, b, c, d) in zero_pairs {
        for [u, v, w, z] in [[a, b, c, d], [b, a, c, d], [a, b, d, c], [c, d, a, b]] {
            assert_eq!(dist_ss_nm(u, v, w, z), 0.0, "{u:?}-{v:?} vs {w:?}-{z:?}");
        }
    }
}

#[test]
fn collinear_non_overlapping_segments_and_negative_coordinates_are_exact() {
    let cases = [
        // Horizontal with 3 nm gap in negative coordinates
        (p(-20, -7), p(-10, -7), p(-7, -7), p(5, -7), 3.0),
        // Vertical straddling origin with 11 nm gap
        (p(-4, -25), p(-4, -6), p(-4, 5), p(-4, 30), 11.0),
        // Sloped (3,4,5) collinear gap: 2 * (3,4) => 10 nm
        (p(-15, -20), p(-3, -4), p(3, 4), p(9, 12), 10.0),
        // Sloped (5,12,13) collinear gap: 3 * (5,12) => 39 nm
        (p(0, 0), p(10, 24), p(25, 60), p(40, 96), 39.0),
        // Sloped (8,15,17) in negative quadrant: 4 * (8,15) => 68 nm
        (p(-160, -300), p(-80, -150), p(-48, -90), p(-16, -30), 68.0),
    ];
    for (a, b, c, d, expected_nm) in cases {
        for [u, v, w, z] in [[a, b, c, d], [b, a, c, d], [a, b, d, c], [c, d, a, b]] {
            assert_eq!(
                dist_ss_nm(u, v, w, z),
                expected_nm,
                "{u:?}-{v:?} vs {w:?}-{z:?}"
            );
            assert_eq!(
                dist_seg_seg(u, v, w, z),
                Length::from_unit::<Nanometer>(expected_nm)
            );
        }
    }

    // Point-to-segment symmetry under sign reflection across all quadrants.
    let base = dist_ps_nm(p(7, 11), p(1, 2), p(13, 7));
    assert_eq!(base, dist_ps_nm(p(-7, 11), p(-1, 2), p(-13, 7)));
    assert_eq!(base, dist_ps_nm(p(7, -11), p(1, -2), p(13, -7)));
    assert_eq!(base, dist_ps_nm(p(-7, -11), p(-1, -2), p(-13, -7)));
}

#[test]
fn i64_near_to_i128_far_transition_and_large_board_extents_agree() {
    // `distance.rs` switches from `i64` (`near`) to `i128` (`far`) when any delta
    // exceeds `LIMIT = 1 << 30` (1_073_741_824 nm). Test right across that boundary
    // for both segment length and inter-segment separation.
    const LIMIT: i64 = 1 << 30;
    for span in [LIMIT - 1, LIMIT, LIMIT + 1, 1_i64 << 35, 1_i64 << 45] {
        // Horizontal segment of length `span`, parallel segment offset by exact 250 nm.
        let (a, b) = (p(-span / 2, -125), p(span - span / 2, -125));
        let (c, d) = (p(-span / 4, 125), p(span / 2, 125));
        assert_eq!(dist_seg_seg(a, b, c, d), Nm(250).length(), "span={span}");
        assert_eq!(dist_point_seg(c, a, b), Nm(250).length(), "span={span}");
        assert_eq!(Nm::from_length(dist_seg_seg(a, b, c, d)), Some(Nm(250)));

        // Two short 100 nm segments separated across the `LIMIT` threshold (forces `far`
        // via `ca`/`cb`/`ad` even though `ab` and `cd` fit in `near`).
        let (e, f) = (p(0, 0), p(100, 0));
        let (g, h) = (p(span, 0), p(span, 100));
        assert_eq!(
            dist_seg_seg(e, f, g, h),
            Nm(span - 100).length(),
            "span={span}"
        );
        assert_eq!(
            dist_point_seg(g, e, f),
            Nm(span - 100).length(),
            "span={span}"
        );
        assert_eq!(
            Nm::from_length(dist_seg_seg(e, f, g, h)),
            Some(Nm(span - 100))
        );
    }

    // Large board extent near the documented `< 2^62 nm` magnitude bound:
    // Pythagorean (3, 4, 5) parallel segments scaled by `1 << 56` keep exact `Length` precision
    // within `f64` rounding without intermediate `i128` overflow.
    let scale = 1_i64 << 56;
    let a = p(-3 * scale, -4 * scale);
    let b = p(3 * scale, 4 * scale);
    let c = p(-4 * scale, 3 * scale);
    let expected = 5.0 * (scale as f64);
    let actual = dist_ps_nm(c, a, b);
    assert!(
        (actual / expected - 1.0).abs() <= 2.0 * f64::EPSILON,
        "actual={actual:e}, expected={expected:e}"
    );
    assert_eq!(
        dist_ss_nm(a, b, c, p(4 * scale, -3 * scale)),
        0.0,
        "origin crossing at 2^58 nm scale must be zero"
    );

    // Extreme coordinate limit `(1 << 62) - 1` nm on non-crossing axis-aligned segments.
    let end = (1_i64 << 62) - 1;
    let sep = dist_ss_nm(p(-end, -end), p(-end, end), p(end, -end), p(end, end));
    let expected_sep = 2.0 * (end as f64);
    assert!(
        (sep / expected_sep - 1.0).abs() <= 2.0 * f64::EPSILON,
        "sep={sep:e}, expected={expected_sep:e}"
    );
}
