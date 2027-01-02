//! Reference-plane margin, absence, dual-ground, power stitching-cap,
//! intrusion, and ground-plane fragmentation violation detectors.

use std::collections::BTreeMap;

use crate::audit::antenna::polygon_vertex_mean;
use crate::audit::net_util::{high_speed_net_set, track_midpoint};
use crate::audit::policy::AuditPolicy;
use crate::audit::reference::{
    adjacent_reference_covers, power_reference_zone_for_track, reference_zones,
};
use crate::board::{Board, LayerId, NetClassKind, NetId, Zone, ZoneFill};
use crate::geom::{GridSpec, Point, dist_seg_seg_nm, point_in_polygon, segment_in_polygon};
use crate::place::Component;
use crate::rules::DesignRules;

/// Minimum Euclidean distance in nanometres from segment `[start, end]` to any edge of `polygon`.
fn segment_to_polygon_boundary_nm(start: Point, end: Point, polygon: &[Point]) -> Option<f64> {
    if polygon.len() < 2 {
        return None;
    }
    let mut prev = *polygon.last()?;
    let mut nearest = f64::INFINITY;
    for &curr in polygon {
        nearest = nearest.min(dist_seg_seg_nm(start, end, prev, curr));
        prev = curr;
    }
    Some(nearest)
}

pub(crate) fn detect_reference_plane_margin_violations<S>(
    board: &Board<S>,
    rules: &DesignRules,
    policy: &AuditPolicy,
) -> (usize, Vec<Point>) {
    let hs_nets = high_speed_net_set(board, policy);
    let zones = reference_zones(board);
    let mut count = 0;
    let mut pts = Vec::new();

    for t in &board.tracks {
        if !hs_nets.contains(&t.net) {
            continue;
        }
        let mid = track_midpoint(t);
        let required = rules.high_speed_reference_plane_margin_widths * t.width.0 as f64;
        // Consider only strictly adjacent reference planes (excluding same-layer pours where
        // abs_diff == 0), checking the full track segment rather than only its midpoint.
        let mut margin: Option<f64> = None;
        for zone in zones.iter().filter(|z| z.layer.0.abs_diff(t.layer.0) == 1) {
            if segment_in_polygon(t.start, t.end, &zone.polygon) {
                if let Some(dist) = segment_to_polygon_boundary_nm(t.start, t.end, &zone.polygon) {
                    margin = Some(margin.map_or(dist, |cur| cur.min(dist)));
                }
            } else {
                let overlaps = point_in_polygon(t.start, &zone.polygon)
                    || point_in_polygon(t.end, &zone.polygon)
                    || point_in_polygon(mid, &zone.polygon)
                    || segment_to_polygon_boundary_nm(t.start, t.end, &zone.polygon)
                        .is_some_and(|d| d == 0.0);
                if overlaps {
                    margin = Some(0.0);
                }
            }
        }
        if margin.is_some_and(|m| m < required) {
            count += 1;
            pts.push(mid);
        }
    }
    (count, pts)
}

pub(crate) fn detect_reference_plane_absence_violations<S>(
    board: &Board<S>,
    policy: &AuditPolicy,
) -> (usize, Vec<Point>) {
    let hs_nets = high_speed_net_set(board, policy);
    let zones = reference_zones(board);
    let mut count = 0;
    let mut pts = Vec::new();

    for track in &board.tracks {
        if !hs_nets.contains(&track.net) {
            continue;
        }
        let has_adjacent_reference = zones
            .iter()
            .any(|zone| adjacent_reference_covers(zone, track));
        if !has_adjacent_reference {
            count += 1;
            pts.push(track_midpoint(track));
        }
    }

    (count, pts)
}

pub(crate) fn detect_inner_layer_dual_ground_reference_violations(
    board: &Board<GridSpec>,
    policy: &AuditPolicy,
) -> (usize, Vec<Point>) {
    let hs_nets = high_speed_net_set(board, policy);
    let zones = reference_zones(board);
    let mut count = 0;
    let mut pts = Vec::new();

    for track in &board.tracks {
        if !hs_nets.contains(&track.net) {
            continue;
        }
        let layer = track.layer.0 as usize;
        if layer == 0 || layer + 1 >= board.spec.nlayers {
            continue;
        }
        let has_ground_on = |adjacent: LayerId| {
            zones.iter().any(|zone| {
                zone.layer == adjacent
                    && board.class_of(zone.net) == NetClassKind::Ground
                    && adjacent_reference_covers(zone, track)
            })
        };
        let lower = LayerId(track.layer.0 - 1);
        let upper = LayerId(track.layer.0 + 1);
        if !has_ground_on(lower) || !has_ground_on(upper) {
            count += 1;
            pts.push(track_midpoint(track));
        }
    }

    (count, pts)
}

pub(crate) fn detect_power_reference_stitching_cap_violations<S>(
    board: &Board<S>,
    comps: &[Component],
    rules: &DesignRules,
    policy: &AuditPolicy,
) -> (usize, Vec<Point>) {
    let hs_nets = high_speed_net_set(board, policy);
    let zones = reference_zones(board);
    let max_dist = rules.power_reference_stitching_cap_distance.measured();
    let mut count = 0;
    let mut pts = Vec::new();

    for track in &board.tracks {
        if !hs_nets.contains(&track.net) {
            continue;
        }
        let Some(power_zone) = power_reference_zone_for_track(board, &zones, track) else {
            continue;
        };
        let has_stitching_at = |point: Point| {
            comps.iter().any(|c| {
                c.refdes.starts_with('C')
                    && c.placement.pos.distance(point) <= max_dist
                    && c.nets.contains(&Some(power_zone.net))
                    && c.nets
                        .iter()
                        .flatten()
                        .any(|&net| board.class_of(net) == NetClassKind::Ground)
            })
        };
        if !has_stitching_at(track.start) || !has_stitching_at(track.end) {
            count += 1;
            pts.push(track_midpoint(track));
        }
    }

    (count, pts)
}

pub(crate) fn detect_reference_plane_intrusion_violations<S>(
    board: &Board<S>,
) -> (usize, Vec<Point>) {
    let zones = reference_zones(board);
    let mut count = 0;
    let mut pts = Vec::new();

    for track in &board.tracks {
        if matches!(
            board.class_of(track.net),
            NetClassKind::Ground | NetClassKind::Power
        ) {
            continue;
        }
        let mid = track_midpoint(track);
        if zones
            .iter()
            .filter(|zone| zone.layer == track.layer)
            .any(|zone| point_in_polygon(mid, &zone.polygon))
        {
            count += 1;
            pts.push(mid);
        }
    }

    (count, pts)
}

pub(crate) fn detect_ground_plane_fragmentation_violations<S>(
    board: &Board<S>,
) -> (usize, Vec<Point>) {
    let mut by_layer_net: BTreeMap<(LayerId, NetId), Vec<&Zone>> = BTreeMap::new();
    for zone in &board.zones {
        if zone.fill == ZoneFill::ThermalRelief && board.class_of(zone.net) == NetClassKind::Ground
        {
            by_layer_net
                .entry((zone.layer, zone.net))
                .or_default()
                .push(zone);
        }
    }

    let mut count = 0;
    let mut pts = Vec::new();
    for ((_layer, _net), zones) in by_layer_net {
        if zones.len() <= 1 {
            continue;
        }
        count += 1;
        pts.extend(
            zones
                .iter()
                .skip(1)
                .filter_map(|zone| polygon_vertex_mean(&zone.polygon)),
        );
    }

    (count, pts)
}
