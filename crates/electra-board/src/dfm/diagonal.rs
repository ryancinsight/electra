//! Diagonal / corner geometry DFM passes: acid-trap chamfering and diagonal via-clearance resolution.

use std::collections::{HashMap, HashSet};

use super::{PadObstacle, pad_touches_layer};
use crate::board::{Board, Track};
use crate::geom::{Nm, Point, dist_point_seg_nm, dist_seg_seg_nm};

/// Replace each acid-trap diagonal segment with a two-leg orthogonal L-shape selected from the
/// offending junction.
///
/// A 45° diagonal meeting an axial segment at a `< 90°` interior angle traps etchant in the
/// narrow pocket (acid trap). Replacing the diagonal with a horizontal + vertical L-shape whose
/// leg at the acute apex is perpendicular to the other branch preserves connectivity while
/// guaranteeing every junction is `>= 90°`. Call [`crate::dfm::merge_collinear`] afterwards to
/// fold any duplicate axial segments created by the replacement.
///
/// Returns the number of diagonal segments replaced (`0` if no acid traps are present).
pub fn chamfer_diagonal_traps<S>(board: &mut Board<S>) -> usize {
    let key = |p: Point| (p.x.0, p.y.0);

    fn chamfer_corner(track: &Track, apex: Point, other: Point) -> Point {
        let vx = other.x.0 - apex.x.0;
        let vy = other.y.0 - apex.y.0;
        if apex == track.start {
            if vy == 0 {
                Point::new(track.start.x, track.end.y)
            } else {
                Point::new(track.end.x, track.start.y)
            }
        } else if vx == 0 {
            Point::new(track.start.x, track.end.y)
        } else {
            Point::new(track.end.x, track.start.y)
        }
    }

    let mut marked: HashMap<usize, Point> = HashMap::new();
    let tr = &board.tracks;

    for i in 0..tr.len() {
        let dxi = (tr[i].end.x.0 - tr[i].start.x.0).abs();
        let dyi = (tr[i].end.y.0 - tr[i].start.y.0).abs();
        if dxi == 0 || dxi != dyi {
            continue;
        }
        for j in 0..tr.len() {
            if i == j || tr[i].net != tr[j].net || tr[i].layer != tr[j].layer {
                continue;
            }
            let (a, b) = (tr[i].start, tr[i].end);
            let (c, d) = (tr[j].start, tr[j].end);
            let (apex, u, v) = if key(a) == key(c) {
                (a, b, d)
            } else if key(a) == key(d) {
                (a, b, c)
            } else if key(b) == key(c) {
                (b, a, d)
            } else if key(b) == key(d) {
                (b, a, c)
            } else {
                continue;
            };
            let ux = (u.x.0 - apex.x.0) as f64;
            let uy = (u.y.0 - apex.y.0) as f64;
            let vx = (v.x.0 - apex.x.0) as f64;
            let vy = (v.y.0 - apex.y.0) as f64;
            if ux * vx + uy * vy > 0.0 {
                marked
                    .entry(i)
                    .or_insert_with(|| chamfer_corner(&tr[i], apex, v));
                let dxj = (tr[j].end.x.0 - tr[j].start.x.0).abs();
                let dyj = (tr[j].end.y.0 - tr[j].start.y.0).abs();
                if dxj != 0 && dxj == dyj {
                    marked
                        .entry(j)
                        .or_insert_with(|| chamfer_corner(&tr[j], apex, u));
                }
            }
        }
    }

    if marked.is_empty() {
        return 0;
    }
    let count = marked.len();

    let mut replacements: Vec<Track> = Vec::with_capacity(count * 2);
    let mut kept: Vec<Track> = Vec::with_capacity(board.tracks.len() - count);

    for (i, t) in board.tracks.drain(..).enumerate() {
        let Some(corner) = marked.get(&i).copied() else {
            kept.push(t);
            continue;
        };
        if corner != t.start {
            replacements.push(Track {
                start: t.start,
                end: corner,
                width: t.width,
                layer: t.layer,
                net: t.net,
            });
        }
        if corner != t.end {
            replacements.push(Track {
                start: corner,
                end: t.end,
                width: t.width,
                layer: t.layer,
                net: t.net,
            });
        }
    }

    board.tracks = kept;
    board.tracks.extend(replacements);
    count
}

/// Detect and repair diagonal track segments that violate geometric copper clearance to
/// foreign-net vias, guarding candidate L-bend corners against foreign vias, tracks, and pads.
///
/// For pad-copper-radius guarding (matching [`crate::dfm::miter_right_angle_corners`]), prefer
/// [`resolve_diagonal_via_clearance_with_obstacles`].
///
/// Returns the number of diagonal segments converted.
pub fn resolve_diagonal_via_clearance<S>(board: &mut Board<S>, min_clearance: Nm) -> usize {
    resolve_diagonal_via_clearance_with_obstacles(board, &[], min_clearance)
}

/// Detect and repair diagonal track segments that violate geometric copper clearance to
/// foreign-net vias, guarding candidate L-bend corners against foreign vias, tracks, board pads,
/// and circular [`PadObstacle`] copper halos.
///
/// Measures the perpendicular distance from each foreign-net via centre to each diagonal's
/// centreline; if the edge-to-edge gap is below `min_clearance`, it converts the diagonal to an
/// orthogonal L-shape by selecting a horizontal-first or vertical-first corner that satisfies
/// clearance to all foreign vias, foreign tracks, board pads, and `obstacles`. If neither corner
/// achieves the required clearance, the diagonal is left unchanged.
///
/// Returns the number of diagonal segments converted.
pub fn resolve_diagonal_via_clearance_with_obstacles<S>(
    board: &mut Board<S>,
    obstacles: &[PadObstacle],
    min_clearance: Nm,
) -> usize {
    let mc = min_clearance.0 as f64;

    struct ViaRec {
        pos: Point,
        outer_radius: f64,
        net: u32,
    }
    let mut vias_by_layer: HashMap<u16, Vec<ViaRec>> = HashMap::new();
    for v in &board.vias {
        let lo = v.from.0.min(v.to.0);
        let hi = v.from.0.max(v.to.0);
        let r = v.diameter.0 as f64 / 2.0;
        for l in lo..=hi {
            vias_by_layer.entry(l).or_default().push(ViaRec {
                pos: v.pos,
                outer_radius: r,
                net: v.net.0,
            });
        }
    }

    if vias_by_layer.is_empty() {
        return 0;
    }

    let mut violating: HashSet<usize> = HashSet::new();
    for (i, t) in board.tracks.iter().enumerate() {
        let dx = (t.end.x.0 - t.start.x.0).abs();
        let dy = (t.end.y.0 - t.start.y.0).abs();
        if dx == 0 || dx != dy {
            continue;
        }
        let layer = t.layer.0;
        let Some(vias) = vias_by_layer.get(&layer) else {
            continue;
        };
        let half = t.width.0 as f64 / 2.0;
        if vias.iter().any(|via| {
            if via.net == t.net.0 {
                return false;
            }
            let d = dist_point_seg_nm(via.pos, t.start, t.end) - half - via.outer_radius;
            d < mc
        }) {
            violating.insert(i);
        }
    }

    if violating.is_empty() {
        return 0;
    }

    let orig_tracks = std::mem::take(&mut board.tracks);
    let mut kept: Vec<Track> = Vec::with_capacity(orig_tracks.len());
    let mut replacements: Vec<Track> = Vec::new();
    let mut count = 0usize;

    for (i, &t) in orig_tracks.iter().enumerate() {
        if !violating.contains(&i) {
            kept.push(t);
            continue;
        }

        let half = t.width.0 as f64 / 2.0;
        let layer = t.layer.0;
        let t_net_0 = t.net.0;
        let t_start = t.start;
        let t_end = t.end;

        let c1 = Point::new(t_end.x, t_start.y);
        let c2 = Point::new(t_start.x, t_end.y);

        let ok = |c: Point| -> bool {
            let via_ok = vias_by_layer.get(&layer).is_none_or(|vias| {
                vias.iter().all(|via| {
                    if via.net == t_net_0 {
                        return true;
                    }
                    let d1 = dist_point_seg_nm(via.pos, t_start, c) - half - via.outer_radius;
                    let d2 = dist_point_seg_nm(via.pos, c, t_end) - half - via.outer_radius;
                    d1 >= mc && d2 >= mc
                })
            });
            if !via_ok {
                return false;
            }
            let obs_ok = obstacles.iter().all(|obs| {
                if obs.net == Some(t.net) {
                    return true;
                }
                let r = obs.radius.0.max(0) as f64;
                let d1 = dist_point_seg_nm(obs.pos, t_start, c) - half - r;
                let d2 = dist_point_seg_nm(obs.pos, c, t_end) - half - r;
                d1 >= mc && d2 >= mc
            });
            if !obs_ok {
                return false;
            }
            let pad_ok = board.pads.iter().all(|pad| {
                if pad.net == Some(t.net) || !pad_touches_layer(pad, t.layer) {
                    return true;
                }
                let d1 = dist_point_seg_nm(pad.pos, t_start, c) - half;
                let d2 = dist_point_seg_nm(pad.pos, c, t_end) - half;
                d1 >= mc && d2 >= mc
            });
            if !pad_ok {
                return false;
            }
            let clear_of_track = |other: &Track| -> bool {
                if other.net == t.net || other.layer != t.layer {
                    return true;
                }
                let other_half = other.width.0 as f64 / 2.0;
                let d1 = dist_seg_seg_nm(t_start, c, other.start, other.end) - half - other_half;
                let d2 = dist_seg_seg_nm(c, t_end, other.start, other.end) - half - other_half;
                d1 >= mc && d2 >= mc
            };
            kept.iter().all(clear_of_track)
                && replacements.iter().all(clear_of_track)
                && orig_tracks[i + 1..].iter().all(clear_of_track)
        };

        let corner = if ok(c1) {
            c1
        } else if ok(c2) {
            c2
        } else {
            kept.push(t);
            continue;
        };

        if corner != t.start {
            replacements.push(Track {
                start: t.start,
                end: corner,
                width: t.width,
                layer: t.layer,
                net: t.net,
            });
        }
        if corner != t.end {
            replacements.push(Track {
                start: corner,
                end: t.end,
                width: t.width,
                layer: t.layer,
                net: t.net,
            });
        }
        count += 1;
    }

    board.tracks = kept;
    board.tracks.extend(replacements);
    count
}
