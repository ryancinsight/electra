//! Via DFM passes: coincident-via dedup, teardrops, and plane-net distribution.

use std::collections::BTreeMap;

use super::ResolvedVia;
use crate::board::{Board, LayerId, NetId, Via, Zone, ZoneFill};
use crate::geom::{Nm, Point};

/// Build a [`ResolvedVia`] spanning `[lo, hi]` with uniform `drill` and
/// `diameter`, classifying its [`crate::board::ViaKind`] on an `nlayers` stack.
#[must_use]
pub fn default_resolve_via(
    lo: LayerId,
    hi: LayerId,
    nlayers: usize,
    drill: Nm,
    diameter: Nm,
) -> ResolvedVia {
    let from = LayerId(lo.0.min(hi.0));
    let to = LayerId(lo.0.max(hi.0));
    ResolvedVia {
        from,
        to,
        kind: Via::classify(from, to, nlayers),
        drill,
        diameter,
    }
}

/// Merge vias that share a `(x, y, net)` location into one via spanning the
/// union of their layer ranges.
///
/// The merged via stays `filled` (VIPPO) if any constituent via was filled.
/// `resolve(lo, hi)` determines the resulting construction class, drill, and
/// outer diameter for the unioned layer span. Output order is deterministic
/// (sorted by `(x, y, net)`). Returns the number of vias removed.
pub fn dedup_vias<S>(
    board: &mut Board<S>,
    mut resolve: impl FnMut(LayerId, LayerId) -> ResolvedVia,
) -> usize {
    type ViaKey = (i64, i64, u32);
    type ViaMerge = (u16, u16, bool, Via);
    let before = board.vias.len();
    let mut by_key: BTreeMap<ViaKey, ViaMerge> = BTreeMap::new();
    for v in board.vias.drain(..) {
        let key = (v.pos.x.0, v.pos.y.0, v.net.0);
        let lo = v.from.0.min(v.to.0);
        let hi = v.from.0.max(v.to.0);
        by_key
            .entry(key)
            .and_modify(|(cur_lo, cur_hi, filled, _)| {
                *cur_lo = (*cur_lo).min(lo);
                *cur_hi = (*cur_hi).max(hi);
                *filled = *filled || v.filled;
            })
            .or_insert((lo, hi, v.filled, v));
    }

    board.vias = by_key
        .into_values()
        .map(|(lo, hi, filled, mut v)| {
            let resolved = resolve(LayerId(lo), LayerId(hi));
            v.from = resolved.from;
            v.to = resolved.to;
            v.kind = resolved.kind;
            v.drill = resolved.drill;
            v.diameter = resolved.diameter;
            v.filled = filled;
            v
        })
        .collect();
    before.saturating_sub(board.vias.len())
}

/// Emit solid trapezoidal teardrop copper [`Zone`]s where tracks enter drilled
/// features (vias and multi-layer through-hole pads).
///
/// Only tracks on the same net and within the feature's inclusive layer span
/// receive a teardrop. SMD pads (single-layer pads) are skipped because they
/// have no drilled barrel. `anchor_tolerance` sets both the endpoint-matching
/// distance and the minimum track length eligible for reinforcement.
/// `default_pad_radius` supplies the base radius for through-hole pads, whose
/// size is not stored on [`crate::board::Pad`]. Returns the count of zones added.
pub fn teardrops<S>(board: &mut Board<S>, anchor_tolerance: Nm, default_pad_radius: Nm) -> usize {
    let tol = anchor_tolerance.0.max(0) as f64;
    let pad_radius = default_pad_radius.0.max(0) as f64;
    let mut added = 0usize;

    let mut features: Vec<(Point, f64, NetId, u16, u16)> = Vec::new();
    for v in &board.vias {
        let lo = v.from.0.min(v.to.0);
        let hi = v.from.0.max(v.to.0);
        features.push((v.pos, v.diameter.0 as f64 / 2.0, v.net, lo, hi));
    }
    for p in &board.pads {
        if p.layers.len() > 1
            && let Some(net) = p.net
        {
            let lo = p.layers.iter().map(|l| l.0).min().unwrap_or(0);
            let hi = p.layers.iter().map(|l| l.0).max().unwrap_or(0);
            features.push((p.pos, pad_radius, net, lo, hi));
        }
    }

    for (centre, radius, net, lo, hi) in features {
        if radius <= 0.0 {
            continue;
        }
        for t in &board.tracks {
            if t.net != net || t.layer.0 < lo || t.layer.0 > hi {
                continue;
            }
            let at_start = t.start.euclid_nm(centre) <= tol;
            let at_end = t.end.euclid_nm(centre) <= tol;
            if !at_start && !at_end {
                continue;
            }
            let (near, far) = if at_start {
                (t.start, t.end)
            } else {
                (t.end, t.start)
            };
            let seg_len = near.euclid_nm(far);
            if seg_len <= 0.0 || seg_len < tol {
                continue;
            }
            let ux = (i128::from(far.x.0) - i128::from(near.x.0)) as f64 / seg_len;
            let uy = (i128::from(far.y.0) - i128::from(near.y.0)) as f64 / seg_len;
            let (nx, ny) = (-uy, ux);
            let len = (2.0 * radius).min(seg_len);
            let hw = t.width.0 as f64 / 2.0;
            let cx = centre.x.0 as f64;
            let cy = centre.y.0 as f64;
            let pt = |dx: f64, dy: f64| {
                Point::new(Nm((cx + dx).round() as i64), Nm((cy + dy).round() as i64))
            };
            let polygon = vec![
                pt(nx * radius, ny * radius),
                pt(ux * len + nx * hw, uy * len + ny * hw),
                pt(ux * len - nx * hw, uy * len - ny * hw),
                pt(-nx * radius, -ny * radius),
            ];
            board.zones.push(Zone {
                net,
                layer: t.layer,
                polygon,
                fill: ZoneFill::Solid,
            });
            added += 1;
        }
    }
    added
}

/// Replace routed tracks and vias of `net` with stitching vias to the nearest
/// poured layer in `plane_layers`.
///
/// Any pad of `net` that already touches one of `plane_layers` needs no via.
/// Returns `(tracks_removed, stitch_vias_added)`.
pub fn plane_distribute_net<S>(
    board: &mut Board<S>,
    net: NetId,
    plane_layers: &[LayerId],
    mut resolve: impl FnMut(LayerId, LayerId) -> ResolvedVia,
) -> (usize, usize) {
    if plane_layers.is_empty() {
        return (0, 0);
    }
    let before_tracks = board.tracks.len();
    board.tracks.retain(|t| t.net != net);
    let tracks_removed = before_tracks - board.tracks.len();
    board.vias.retain(|v| v.net != net);

    let pads: Vec<(Point, Vec<LayerId>)> = board
        .pads
        .iter()
        .filter(|p| p.net == Some(net))
        .map(|p| (p.pos, p.layers.clone()))
        .collect();
    let mut added = 0usize;
    for (pos, layers) in pads {
        if layers.iter().any(|l| plane_layers.contains(l)) {
            continue;
        }
        let from = layers.iter().map(|l| l.0).min().unwrap_or(0);
        let Some(target) = plane_layers
            .iter()
            .map(|l| l.0)
            .min_by_key(|&pl| (i32::from(pl) - i32::from(from)).unsigned_abs())
        else {
            continue;
        };
        let lo = LayerId(from.min(target));
        let hi = LayerId(from.max(target));
        let resolved = resolve(lo, hi);
        board.vias.push(Via {
            pos,
            drill: resolved.drill,
            diameter: resolved.diameter,
            net,
            from: resolved.from,
            to: resolved.to,
            kind: resolved.kind,
            filled: false,
        });
        added += 1;
    }
    (tracks_removed, added)
}
