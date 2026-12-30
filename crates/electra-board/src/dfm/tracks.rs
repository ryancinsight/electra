//! Track-geometry DFM passes: collinear merge, body-junction splits, dangling-stub trimming,
//! pad-entry stubs, and orphan-copper removal.

use std::collections::{BTreeMap, HashMap, HashSet};

use super::{pad_touches_layer, via_touches_layer};
use crate::board::{Board, LayerId, NetId, Track};
use crate::geom::{GridSpec, Nm, Point, dist_point_seg_nm, dist_seg_seg_nm, orient};
use crate::rules::DesignRules;

/// Anchor describing a component pad for [`pad_entry_stubs`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PadEntryAnchor {
    /// Pad centre on the board.
    pub pos: Point,
    /// Pad dimensions `(width, height)` in nanometres (after component rotation).
    pub size: (Nm, Nm),
    /// Copper layers on which this pad is accessible.
    pub layers: Vec<LayerId>,
    /// Net assigned to the pad, or `None` for unconnected/mechanical pads.
    pub net: Option<NetId>,
}

/// Merge runs of collinear, same-`(net, layer, width)` axis-aligned track
/// segments into one segment each.
///
/// Copper is the set union of the original intervals — identical area with
/// fewer vertices. Diagonal and zero-length segments are passed through
/// untouched. Output order is deterministic (sorted by group key, then interval
/// start). Returns the number of segments removed.
pub fn merge_collinear<S>(board: &mut Board<S>) -> usize {
    // Group key: (net, layer, width, orientation [0 = horizontal, 1 = vertical], fixed coordinate).
    type Key = (u32, u16, i64, u8, i64);
    let mut groups: BTreeMap<Key, Vec<(i64, i64)>> = BTreeMap::new();
    let mut out: Vec<Track> = Vec::new();
    let before = board.tracks.len();

    for t in board.tracks.drain(..) {
        let horiz = t.start.y.0 == t.end.y.0 && t.start.x.0 != t.end.x.0;
        let vert = t.start.x.0 == t.end.x.0 && t.start.y.0 != t.end.y.0;
        if horiz {
            let (lo, hi) = (t.start.x.0.min(t.end.x.0), t.start.x.0.max(t.end.x.0));
            groups
                .entry((t.net.0, t.layer.0, t.width.0, 0, t.start.y.0))
                .or_default()
                .push((lo, hi));
        } else if vert {
            let (lo, hi) = (t.start.y.0.min(t.end.y.0), t.start.y.0.max(t.end.y.0));
            groups
                .entry((t.net.0, t.layer.0, t.width.0, 1, t.start.x.0))
                .or_default()
                .push((lo, hi));
        } else {
            out.push(t);
        }
    }

    for ((net, layer, width, orientation, fixed), mut intervals) in groups {
        intervals.sort_unstable();
        let mut cur = intervals[0];
        let mut merged: Vec<(i64, i64)> = Vec::new();
        for &(lo, hi) in &intervals[1..] {
            if lo <= cur.1 {
                cur.1 = cur.1.max(hi);
            } else {
                merged.push(cur);
                cur = (lo, hi);
            }
        }
        merged.push(cur);

        for (lo, hi) in merged {
            let (start, end) = if orientation == 0 {
                (Point::new(Nm(lo), Nm(fixed)), Point::new(Nm(hi), Nm(fixed)))
            } else {
                (Point::new(Nm(fixed), Nm(lo)), Point::new(Nm(fixed), Nm(hi)))
            };
            out.push(Track {
                start,
                end,
                width: Nm(width),
                layer: LayerId(layer),
                net: NetId(net),
            });
        }
    }

    board.tracks = out;
    before.saturating_sub(board.tracks.len())
}

/// Split a same-net, same-layer segment whenever another track endpoint lands
/// strictly on its interior.
///
/// This preserves copper area exactly while turning implicit T-junctions into
/// explicit shared endpoints for downstream DRC and DFM checks. Returns the
/// total number of interior splits inserted.
pub fn split_track_body_junctions<S>(board: &mut Board<S>) -> usize {
    let mut split_points: Vec<Vec<Point>> = vec![Vec::new(); board.tracks.len()];
    for (endpoint_idx, endpoint_track) in board.tracks.iter().enumerate() {
        for endpoint in [endpoint_track.start, endpoint_track.end] {
            for (body_idx, body_track) in board.tracks.iter().enumerate() {
                if endpoint_idx == body_idx
                    || endpoint_track.net != body_track.net
                    || endpoint_track.layer != body_track.layer
                    || !point_on_segment_interior(endpoint, body_track.start, body_track.end)
                {
                    continue;
                }
                split_points[body_idx].push(endpoint);
            }
        }
    }

    let mut split_count = 0usize;
    let mut out = Vec::with_capacity(board.tracks.len());
    for (track, mut points) in board.tracks.drain(..).zip(split_points) {
        if points.is_empty() {
            out.push(track);
            continue;
        }
        points.sort_by_key(|p| track_order_key(track.start, track.end, *p));
        points.dedup();

        let mut chain = Vec::with_capacity(points.len() + 2);
        chain.push(track.start);
        chain.extend(points);
        chain.push(track.end);

        for pair in chain.windows(2) {
            let start = pair[0];
            let end = pair[1];
            if start != end {
                out.push(Track {
                    start,
                    end,
                    width: track.width,
                    layer: track.layer,
                    net: track.net,
                });
            }
        }
        split_count += chain.len().saturating_sub(2);
    }

    board.tracks = out;
    split_count
}

fn point_on_segment_interior(p: Point, a: Point, b: Point) -> bool {
    p != a
        && p != b
        && orient(a, b, p) == 0
        && p.x.0 >= a.x.0.min(b.x.0)
        && p.x.0 <= a.x.0.max(b.x.0)
        && p.y.0 >= a.y.0.min(b.y.0)
        && p.y.0 <= a.y.0.max(b.y.0)
}

fn track_order_key(a: Point, b: Point, p: Point) -> i128 {
    let dx = (i128::from(b.x.0) - i128::from(a.x.0)).abs();
    let dy = (i128::from(b.y.0) - i128::from(a.y.0)).abs();
    if dx >= dy {
        if b.x.0 >= a.x.0 {
            i128::from(p.x.0)
        } else {
            -i128::from(p.x.0)
        }
    } else if b.y.0 >= a.y.0 {
        i128::from(p.y.0)
    } else {
        -i128::from(p.y.0)
    }
}

/// Remove dangling track stubs (floating degree-1 ends).
///
/// A track endpoint `(x, y, layer, net)` with degree 1 that lies farther than
/// `anchor_tolerance` from every same-net pad accessible on `layer` and every
/// same-net via spanning `layer` is peeled back iteratively until stable.
/// Returns the total number of track segments removed.
pub fn trim_dangling_stubs<S>(board: &mut Board<S>, anchor_tolerance: Nm) -> usize {
    let tol = anchor_tolerance.0.max(0) as f64;
    let is_anchor = |p: Point, layer: LayerId, net: NetId| {
        board.pads.iter().any(|pad| {
            pad.net == Some(net) && pad_touches_layer(pad, layer) && pad.pos.euclid_nm(p) <= tol
        }) || board
            .vias
            .iter()
            .any(|v| v.net == net && via_touches_layer(v, layer) && v.pos.euclid_nm(p) <= tol)
    };

    let key = |p: Point, layer: LayerId, net: NetId| (p.x.0, p.y.0, layer.0, net.0);
    let mut removed_total = 0usize;
    loop {
        let mut deg: HashMap<(i64, i64, u16, u32), u32> = HashMap::new();
        for t in &board.tracks {
            *deg.entry(key(t.start, t.layer, t.net)).or_default() += 1;
            *deg.entry(key(t.end, t.layer, t.net)).or_default() += 1;
        }
        let before = board.tracks.len();
        board.tracks.retain(|t| {
            let dangling =
                |p: Point| deg[&key(p, t.layer, t.net)] == 1 && !is_anchor(p, t.layer, t.net);
            !(dangling(t.start) || dangling(t.end))
        });
        let removed = before - board.tracks.len();
        removed_total += removed;
        if removed == 0 {
            break;
        }
    }
    removed_total
}

/// Add short same-net entry stubs from each pad's exact centre to the grid node the router targets.
///
/// The router works on grid-cell centres. This pass makes the connection between an off-grid pad
/// centre and its snapped grid cell explicit as copper in the board model, skipping any stub that
/// would violate `rules.min_clearance` against another net's pad (or an unconnected pad). For a
/// multi-layer (drilled) pad, a stub is emitted on every copper layer in `board.spec`; for SMD
/// pads, only their declared copper layers are used. Returns the number of stubs added.
pub fn pad_entry_stubs(
    board: &mut Board<GridSpec>,
    anchors: &[PadEntryAnchor],
    rules: &DesignRules,
) -> usize {
    let spec = board.spec;

    let all_pads: Vec<(Point, f64, Option<NetId>)> = anchors
        .iter()
        .map(|a| {
            let half_diag = (a.size.0.0 as f64).hypot(a.size.1.0 as f64) / 2.0;
            (a.pos, half_diag, a.net)
        })
        .collect();

    let mut added = 0usize;
    for anchor in anchors {
        let Some(net) = anchor.net else { continue };
        let exact = anchor.pos;
        let (ix, iy) = spec.cell_of(exact);
        let snapped = spec.point_of(ix, iy);
        if snapped == exact {
            continue;
        }
        let class = board.class_of(net);
        let track_width = rules.track_for(class);
        let guard_margin = rules.min_clearance.0 as f64 + (track_width.0 / 2) as f64;
        let would_violate = all_pads.iter().any(|&(opos, half_diag, onet)| {
            if onet == Some(net) || opos == exact {
                return false;
            }
            let min_center_dist = half_diag + guard_margin;
            dist_point_seg_nm(opos, snapped, exact) < min_center_dist
        });
        if would_violate {
            continue;
        }
        if anchor.layers.len() > 1 {
            for l in 0..spec.nlayers {
                board.tracks.push(Track {
                    start: snapped,
                    end: exact,
                    width: track_width,
                    layer: LayerId(l as u16),
                    net,
                });
                added += 1;
            }
        } else {
            for &layer in &anchor.layers {
                board.tracks.push(Track {
                    start: snapped,
                    end: exact,
                    width: track_width,
                    layer,
                    net,
                });
                added += 1;
            }
        }
    }
    added
}

/// Remove **orphan copper** — tracks and vias that belong to a copper island containing no netted pad.
///
/// A negotiated re-route or placement change can leave disconnected fragments (a via plus a stub)
/// that connect to no netted pad. Connectivity unions grid cells along each track and via barrel
/// and across each pad's layers, plus a geometric touch-union of overlapping same-net tracks.
/// No-net pads (fiducials, mechanical holes) do not count as anchors. Returns the total number of
/// track and via items removed.
pub fn remove_orphan_copper(board: &mut Board<GridSpec>) -> usize {
    let spec = board.spec;
    if spec.is_empty() || (board.tracks.is_empty() && board.vias.is_empty()) {
        return 0;
    }
    let stride = spec.nx * spec.ny;
    let node = |ix: usize, iy: usize, l: usize| ix + iy * spec.nx + l * stride;

    let mut tracks_by_net: HashMap<u32, Vec<usize>> = HashMap::new();
    for (i, t) in board.tracks.iter().enumerate() {
        if (t.layer.0 as usize) < spec.nlayers {
            tracks_by_net.entry(t.net.0).or_default().push(i);
        }
    }
    let mut vias_by_net: HashMap<u32, Vec<usize>> = HashMap::new();
    for (i, v) in board.vias.iter().enumerate() {
        vias_by_net.entry(v.net.0).or_default().push(i);
    }
    let mut pads_by_net: HashMap<u32, Vec<usize>> = HashMap::new();
    for (i, p) in board.pads.iter().enumerate() {
        if let Some(net) = p.net {
            pads_by_net.entry(net.0).or_default().push(i);
        }
    }

    let mut nets: HashSet<u32> = HashSet::new();
    nets.extend(tracks_by_net.keys().copied());
    nets.extend(vias_by_net.keys().copied());

    let mut keep_track = vec![false; board.tracks.len()];
    let mut keep_via = vec![false; board.vias.len()];

    struct NetUf {
        cell_to_id: HashMap<usize, u32>,
        parent: Vec<u32>,
    }
    impl NetUf {
        fn new() -> Self {
            Self {
                cell_to_id: HashMap::new(),
                parent: Vec::new(),
            }
        }
        fn intern(&mut self, key: usize) -> u32 {
            if let Some(&id) = self.cell_to_id.get(&key) {
                id
            } else {
                let id = self.parent.len() as u32;
                self.parent.push(id);
                self.cell_to_id.insert(key, id);
                id
            }
        }
        fn find(&mut self, mut x: u32) -> u32 {
            while self.parent[x as usize] != x {
                let p = self.parent[x as usize];
                self.parent[x as usize] = self.parent[p as usize];
                x = self.parent[x as usize];
            }
            x
        }
        fn union_ids(&mut self, a: u32, b: u32) {
            let (ra, rb) = (self.find(a), self.find(b));
            if ra != rb {
                self.parent[ra as usize] = rb;
            }
        }
        fn union_cells(&mut self, a: usize, b: usize) {
            let ia = self.intern(a);
            let ib = self.intern(b);
            self.union_ids(ia, ib);
        }
    }

    for net_id in nets {
        let Some(net_pads) = pads_by_net.get(&net_id) else {
            continue;
        };
        let mut uf = NetUf::new();

        let net_tracks = tracks_by_net.get(&net_id).map_or(&[][..], Vec::as_slice);
        let mut by_layer: HashMap<u16, Vec<usize>> = HashMap::new();
        for &ti in net_tracks {
            let t = &board.tracks[ti];
            let (sx, sy) = spec.cell_of(t.start);
            let (ex, ey) = spec.cell_of(t.end);
            let l = t.layer.0 as usize;
            by_layer.entry(t.layer.0).or_default().push(ti);
            if sx == ex {
                for y in sy.min(ey)..sy.max(ey) {
                    uf.union_cells(node(sx, y, l), node(sx, y + 1, l));
                }
            } else if sy == ey {
                for x in sx.min(ex)..sx.max(ex) {
                    uf.union_cells(node(x, sy, l), node(x + 1, sy, l));
                }
            } else if (ex as i64 - sx as i64).unsigned_abs()
                == (ey as i64 - sy as i64).unsigned_abs()
            {
                let dx: i64 = if ex >= sx { 1 } else { -1 };
                let dy: i64 = if ey >= sy { 1 } else { -1 };
                let (mut cx, mut cy) = (sx as i64, sy as i64);
                for _ in 0..(ex as i64 - sx as i64).unsigned_abs() {
                    uf.union_cells(
                        node(cx as usize, cy as usize, l),
                        node((cx + dx) as usize, (cy + dy) as usize, l),
                    );
                    cx += dx;
                    cy += dy;
                }
            } else {
                uf.union_cells(node(sx, sy, l), node(ex, ey, l));
            }
            let _ = uf.intern(node(sx, sy, l));
        }

        let net_vias = vias_by_net.get(&net_id).map_or(&[][..], Vec::as_slice);
        for &vi in net_vias {
            let v = &board.vias[vi];
            let (vx, vy) = spec.cell_of(v.pos);
            let lo = (v.from.0.min(v.to.0) as usize).min(spec.nlayers - 1);
            let hi = (v.from.0.max(v.to.0) as usize).min(spec.nlayers - 1);
            let _ = uf.intern(node(vx, vy, lo));
            for l in lo..hi {
                uf.union_cells(node(vx, vy, l), node(vx, vy, l + 1));
            }
        }

        // Preserve the workspace-wide `p.layers.len() > 1` through-hole pad convention while
        // keeping Union-Find strictly per-net and never bridging across no-net mechanical pads.
        let mut pad_nodes: Vec<u32> = Vec::new();
        for &pi in net_pads {
            let p = &board.pads[pi];
            let (px, py) = spec.cell_of(p.pos);
            let layers: Vec<usize> = if p.layers.len() > 1 {
                (0..spec.nlayers).collect()
            } else {
                p.layers
                    .iter()
                    .map(|l| l.0 as usize)
                    .filter(|&l| l < spec.nlayers)
                    .collect()
            };
            if let Some((&first, rest)) = layers.split_first() {
                let first_id = uf.intern(node(px, py, first));
                pad_nodes.push(first_id);
                for &l in rest {
                    let next_id = uf.intern(node(px, py, l));
                    uf.union_ids(first_id, next_id);
                }
            }
        }

        for idxs in by_layer.values() {
            for a in 0..idxs.len() {
                let ta = &board.tracks[idxs[a]];
                let (ax, ay) = spec.cell_of(ta.start);
                let l = ta.layer.0 as usize;
                let ha = ta.width.0 as f64 / 2.0;
                for &j in &idxs[a + 1..] {
                    let tb = &board.tracks[j];
                    if dist_seg_seg_nm(ta.start, ta.end, tb.start, tb.end)
                        <= ha + tb.width.0 as f64 / 2.0
                    {
                        let (bx, by) = spec.cell_of(tb.start);
                        uf.union_cells(node(ax, ay, l), node(bx, by, l));
                    }
                }
            }
        }

        let pad_roots: HashSet<u32> = pad_nodes.into_iter().map(|id| uf.find(id)).collect();

        for &ti in net_tracks {
            let t = &board.tracks[ti];
            let (sx, sy) = spec.cell_of(t.start);
            let l = t.layer.0 as usize;
            if let Some(&id) = uf.cell_to_id.get(&node(sx, sy, l))
                && pad_roots.contains(&uf.find(id))
            {
                keep_track[ti] = true;
            }
        }
        for &vi in net_vias {
            let v = &board.vias[vi];
            let (vx, vy) = spec.cell_of(v.pos);
            let l = (v.from.0.min(v.to.0) as usize).min(spec.nlayers - 1);
            if let Some(&id) = uf.cell_to_id.get(&node(vx, vy, l))
                && pad_roots.contains(&uf.find(id))
            {
                keep_via[vi] = true;
            }
        }
    }

    let before = board.tracks.len() + board.vias.len();
    let mut track_idx = 0usize;
    board.tracks.retain(|_| {
        let keep = keep_track[track_idx];
        track_idx += 1;
        keep
    });
    let mut via_idx = 0usize;
    board.vias.retain(|_| {
        let keep = keep_via[via_idx];
        via_idx += 1;
        keep
    });
    before - (board.tracks.len() + board.vias.len())
}
