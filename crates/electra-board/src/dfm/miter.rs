//! Right-angle corner mitering (90° → 135°–45°–135° bends) with pad clearance guard.

use std::collections::{BTreeMap, BTreeSet};

use super::PadObstacle;
use crate::board::{Board, LayerId, NetId, Track};
use crate::geom::{Nm, Point, dist_point_seg_nm, dist_seg_seg_nm};

/// Minimum practical chamfer length (0.05 mm); smaller chamfers are plot noise.
const MIN_CHAMFER_NM: i64 = 50_000;

/// Replace 90° junctions between axis-aligned same-net, same-layer track pairs
/// with 135°–45°–135° mitered bends.
///
/// For each degree-2 apex meeting one horizontal arm and one vertical arm, the
/// chamfer shrinks adaptively to at most 40% of the shorter arm (skipping
/// chamfers below 0.05 mm). Any miter whose diagonal would come within
/// `min_clearance + half_track_width + obstacle.radius` of a foreign or
/// unconnected pad in `obstacles` is skipped. A segment with corners at both
/// ends is shortened independently at each end. Returns the number of corners
/// mitered.
pub fn miter_right_angle_corners<S>(
    board: &mut Board<S>,
    chamfer: Nm,
    obstacles: &[PadObstacle],
    min_clearance: Nm,
) -> usize {
    if chamfer.0 <= 0 {
        return 0;
    }
    let cd = chamfer.0;

    type EpKey = (i64, i64, u16, u32);
    let mut ep_map: BTreeMap<EpKey, Vec<(usize, bool)>> = BTreeMap::new();
    for (i, t) in board.tracks.iter().enumerate() {
        let ks = (t.start.x.0, t.start.y.0, t.layer.0, t.net.0);
        let ke = (t.end.x.0, t.end.y.0, t.layer.0, t.net.0);
        ep_map.entry(ks).or_default().push((i, true));
        ep_map.entry(ke).or_default().push((i, false));
    }

    struct MiterPlan {
        h_idx: usize,
        h_is_start: bool,
        v_idx: usize,
        v_is_start: bool,
        p1: Point,
        p2: Point,
        width: Nm,
        layer: LayerId,
        net: NetId,
    }
    let mut miters: Vec<MiterPlan> = Vec::new();
    let mut processed: BTreeSet<EpKey> = BTreeSet::new();

    for (&key, endpoints) in &ep_map {
        if endpoints.len() != 2 || processed.contains(&key) {
            continue;
        }
        let (ai, a_is_start) = endpoints[0];
        let (bi, b_is_start) = endpoints[1];
        let ta = &board.tracks[ai];
        let tb = &board.tracks[bi];

        let apex = if a_is_start { ta.start } else { ta.end };
        let a_far = if a_is_start { ta.end } else { ta.start };
        let b_far = if b_is_start { tb.end } else { tb.start };

        let adx = (a_far.x.0 - apex.x.0).abs();
        let ady = (a_far.y.0 - apex.y.0).abs();
        let bdx = (b_far.x.0 - apex.x.0).abs();
        let bdy = (b_far.y.0 - apex.y.0).abs();

        let (h_idx, h_is_start, h_far, v_idx, v_is_start, v_far) =
            if adx != 0 && ady == 0 && bdx == 0 && bdy != 0 {
                (ai, a_is_start, a_far, bi, b_is_start, b_far)
            } else if adx == 0 && ady != 0 && bdx != 0 && bdy == 0 {
                (bi, b_is_start, b_far, ai, a_is_start, a_far)
            } else {
                continue;
            };

        let h_len = (h_far.x.0 - apex.x.0).abs();
        let v_len = (v_far.y.0 - apex.y.0).abs();
        let eff_cd = cd.min(h_len.min(v_len) * 2 / 5);
        if eff_cd < MIN_CHAMFER_NM {
            continue;
        }

        let h_sign: i64 = if h_far.x.0 > apex.x.0 { 1 } else { -1 };
        let v_sign: i64 = if v_far.y.0 > apex.y.0 { 1 } else { -1 };
        let p1 = Point::new(Nm(apex.x.0 + h_sign * eff_cd), apex.y);
        let p2 = Point::new(apex.x, Nm(apex.y.0 + v_sign * eff_cd));

        let track_net = board.tracks[h_idx].net;
        let track_layer = board.tracks[h_idx].layer;
        let half_w = board.tracks[h_idx].width.0.max(board.tracks[v_idx].width.0) as f64 * 0.5;
        let guard = min_clearance.0.max(0) as f64 + half_w;

        // Guard 1: never cut off a same-net pad or via anchored at the corner apex or along the
        // removed corner arms `(apex, p1)` / `(apex, p2)`.
        let pad_on_layer = |layers: &[LayerId]| layers.len() > 1 || layers.contains(&track_layer);
        let via_on_layer = |from: LayerId, to: LayerId| {
            let lo = from.0.min(to.0);
            let hi = from.0.max(to.0);
            track_layer.0 >= lo && track_layer.0 <= hi
        };
        let cuts_same_net_anchor = |pos: Point, radius: f64| -> bool {
            let reach = radius + half_w;
            if pos == apex {
                return true;
            }
            let on_removed = dist_point_seg_nm(pos, apex, p1) <= reach
                || dist_point_seg_nm(pos, apex, p2) <= reach;
            if !on_removed {
                return false;
            }
            // Allow if the anchor is actually centered at a surviving endpoint or remains cleanly
            // connected to one of the shortened straight arms.
            pos != p1
                && pos != p2
                && dist_point_seg_nm(pos, p1, h_far) > reach
                && dist_point_seg_nm(pos, p2, v_far) > reach
        };

        if board.pads.iter().any(|pad| {
            pad.net == Some(track_net)
                && pad_on_layer(&pad.layers)
                && cuts_same_net_anchor(pad.pos, 0.0)
        }) {
            continue;
        }
        if obstacles.iter().any(|obs| {
            obs.net == Some(track_net) && cuts_same_net_anchor(obs.pos, obs.radius.0 as f64)
        }) {
            continue;
        }
        if board.vias.iter().any(|via| {
            via.net == track_net
                && via_on_layer(via.from, via.to)
                && cuts_same_net_anchor(via.pos, via.diameter.0 as f64 * 0.5)
        }) {
            continue;
        }

        // Guard 2: ensure the chamfer diagonal `(p1, p2)` clears foreign/unconnected obstacles,
        // board pads, vias, tracks, and previously accepted foreign miters on the same layer.
        if obstacles.iter().any(|obs| {
            obs.net != Some(track_net)
                && dist_point_seg_nm(obs.pos, p1, p2) < obs.radius.0 as f64 + guard
        }) {
            continue;
        }
        if board.pads.iter().any(|pad| {
            pad.net != Some(track_net)
                && pad_on_layer(&pad.layers)
                && dist_point_seg_nm(pad.pos, p1, p2) < guard
        }) {
            continue;
        }
        if board.vias.iter().any(|via| {
            via.net != track_net
                && via_on_layer(via.from, via.to)
                && dist_point_seg_nm(via.pos, p1, p2) < via.diameter.0 as f64 * 0.5 + guard
        }) {
            continue;
        }
        if board.tracks.iter().any(|other| {
            other.net != track_net
                && other.layer == track_layer
                && dist_seg_seg_nm(p1, p2, other.start, other.end)
                    < other.width.0 as f64 * 0.5 + guard
        }) {
            continue;
        }
        if miters.iter().any(|m| {
            m.net != track_net
                && m.layer == track_layer
                && dist_seg_seg_nm(p1, p2, m.p1, m.p2) < m.width.0 as f64 * 0.5 + guard
        }) {
            continue;
        }

        processed.insert(key);
        let width = board.tracks[h_idx].width;
        miters.push(MiterPlan {
            h_idx,
            h_is_start,
            v_idx,
            v_is_start,
            p1,
            p2,
            width,
            layer: track_layer,
            net: track_net,
        });
    }

    if miters.is_empty() {
        return 0;
    }

    let count = miters.len();
    #[derive(Debug, Default)]
    struct TrackPatch {
        start: Option<Point>,
        end: Option<Point>,
    }
    let mut mods: BTreeMap<usize, TrackPatch> = BTreeMap::new();
    let mut additions: Vec<Track> = Vec::with_capacity(count);

    for MiterPlan {
        h_idx,
        h_is_start,
        v_idx,
        v_is_start,
        p1,
        p2,
        width,
        ..
    } in miters
    {
        let h_track = board.tracks[h_idx];
        let h_patch = mods.entry(h_idx).or_default();
        if h_is_start {
            h_patch.start = Some(p1);
        } else {
            h_patch.end = Some(p1);
        }
        let v_patch = mods.entry(v_idx).or_default();
        if v_is_start {
            v_patch.start = Some(p2);
        } else {
            v_patch.end = Some(p2);
        }
        additions.push(Track {
            start: p1,
            end: p2,
            width,
            layer: h_track.layer,
            net: h_track.net,
        });
    }

    board.tracks = board
        .tracks
        .drain(..)
        .enumerate()
        .filter_map(|(i, t)| {
            let t2 = if let Some(patch) = mods.remove(&i) {
                Track {
                    start: patch.start.unwrap_or(t.start),
                    end: patch.end.unwrap_or(t.end),
                    ..t
                }
            } else {
                t
            };
            (t2.start != t2.end).then_some(t2)
        })
        .collect();
    board.tracks.extend(additions);
    count
}
