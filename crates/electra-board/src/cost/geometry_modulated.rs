//! Geometry-derived penalty kernels — the building blocks behind `PhysicsCost`'s
//! precomputed fields.
//!
//! These functions are pure geometry: each takes a `Board<GridSpec>` (read-only),
//! a point, a layer, and the relevant `DesignRules`, and returns a
//! scalar penalty in `[0, 1]` (or `Option<f64>` in nanometres for "no margin found").

use aequitas::systems::si::units::Nanometer;

use crate::board::{Board, LayerId, NetClassKind};
use crate::geom::{
    GridSpec, Point, dist_point_seg_nm, distance_to_polygon_boundary, point_in_polygon,
};
use crate::rules::DesignRules;

/// Minimum distance (nm) from a board point to the boundary of an adjacent-layer reference zone
/// (ground or power). Returns `None` if the point is not inside any adjacent-layer reference
/// zone.
pub(super) fn adjacent_reference_margin(
    board: &Board<GridSpec>,
    p: Point,
    layer: usize,
) -> Option<f64> {
    board
        .zones
        .iter()
        .filter(|zone| {
            zone.layer.0.abs_diff(layer as u16) == 1
                && matches!(
                    board.class_of(zone.net),
                    NetClassKind::Ground | NetClassKind::Power
                )
                && point_in_polygon(p, &zone.polygon)
        })
        .filter_map(|zone| {
            distance_to_polygon_boundary(p, &zone.polygon).map(|len| len.in_unit::<Nanometer>())
        })
        .min_by(f64::total_cmp)
}

/// Same-layer high-speed copper proximity penalty in `[0, 1]`. Returns the worst (max) penalty
/// across all same-layer high-speed tracks within range.
pub(super) fn high_speed_track_proximity(
    p: Point,
    layer: LayerId,
    board: &Board<GridSpec>,
    rules: &DesignRules,
) -> f32 {
    let mut worst: f64 = 0.0;
    for track in &board.tracks {
        if track.layer != layer
            || !matches!(
                board.class_of(track.net),
                NetClassKind::Hv | NetClassKind::Signal
            )
        {
            continue;
        }
        let preferred_gap =
            rules.high_speed_preferred_parallel_spacing_widths * track.width.0 as f64;
        if preferred_gap <= 0.0 {
            continue;
        }
        let candidate_half_width = rules.signal_track.0.max(0) as f64 / 2.0;
        let preferred_centerline =
            preferred_gap + track.width.0 as f64 / 2.0 + candidate_half_width;
        let centerline_distance = dist_point_seg_nm(p, track.start, track.end);
        worst = worst.max(
            ((preferred_centerline - centerline_distance) / preferred_centerline).clamp(0.0, 1.0),
        );
    }
    worst as f32
}

/// Adjacent-layer high-speed copper proximity penalty in `[0, 1]`. Iterates tracks on the
/// `layer ± 1` planes (broadside separation).
pub(super) fn high_speed_adjacent_layer_track_proximity(
    p: Point,
    layer: LayerId,
    board: &Board<GridSpec>,
    rules: &DesignRules,
) -> f32 {
    let mut worst: f64 = 0.0;
    for track in &board.tracks {
        if track.layer.0.abs_diff(layer.0) != 1
            || !matches!(
                board.class_of(track.net),
                NetClassKind::Hv | NetClassKind::Signal
            )
        {
            continue;
        }
        let preferred_gap =
            rules.high_speed_preferred_parallel_spacing_widths * track.width.0 as f64;
        if preferred_gap <= 0.0 {
            continue;
        }
        let candidate_half_width = rules.signal_track.0.max(0) as f64 / 2.0;
        let preferred_centerline =
            preferred_gap + track.width.0 as f64 / 2.0 + candidate_half_width;
        let centerline_distance = dist_point_seg_nm(p, track.start, track.end);
        worst = worst.max(
            ((preferred_centerline - centerline_distance) / preferred_centerline).clamp(0.0, 1.0),
        );
    }
    worst as f32
}

/// Sum-weighted proximity hazard: each pad contributes a linear ramp that decays from `1.0`
/// at the pad centre to `0.0` at `creep` nanometres. The total is clamped to `[0, 1]`.
pub(super) fn proximity(p: Point, pads: &[Point], creep: f64) -> f32 {
    if pads.is_empty() || creep <= 0.0 {
        return 0.0;
    }
    let mut sum = 0.0f64;
    for &q in pads {
        let d = p.euclid_nm(q);
        sum += ((creep - d) / creep).max(0.0);
    }
    sum.min(1.0) as f32
}
