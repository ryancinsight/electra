//! LVS — layout versus schematic.

use std::collections::{HashMap, HashSet};

use crate::board::Board;
use crate::geom::{GridSpec, dist_seg_seg_nm};

/// Disjoint-set forest over grid nodes, for as-built connectivity extraction.
struct UnionFind {
    parent: Vec<u32>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        UnionFind {
            parent: (0..n as u32).collect(),
        }
    }

    fn find(&mut self, x: u32) -> u32 {
        let mut r = x;
        while self.parent[r as usize] != r {
            r = self.parent[r as usize];
        }
        let mut c = x;
        while self.parent[c as usize] != r {
            let next = self.parent[c as usize];
            self.parent[c as usize] = r;
            c = next;
        }
        r
    }

    fn union(&mut self, a: u32, b: u32) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb {
            self.parent[ra as usize] = rb;
        }
    }
}

/// Layout-versus-schematic findings: as-built copper connectivity compared to the intended netlist.
#[derive(Debug, Clone, Default)]
pub struct LvsReport {
    /// `(net name, island count)` for every intended net whose pads are **not** all on one copper
    /// island — an open (an incomplete route or missing connection).
    pub opens: Vec<(String, usize)>,
    /// `(net A, net B)` pairs fused onto a single copper island — a short between distinct nets.
    pub shorts: Vec<(String, String)>,
    /// Whether the layout connectivity matches the netlist exactly.
    pub pass: bool,
}

/// Extract as-built electrical connectivity from the routed copper and compare it to the intended
/// netlist.
///
/// Tracks union the grid cells they cover, vias union layers at a cell, multi-layer pads union
/// their layers, and copper pours ([`crate::board::Zone`]) tie together all pads of their net.
/// A net whose pads land on more than one island is reported as an **open**; an island holding
/// pads of more than one net is reported as a **short**.
#[must_use]
pub fn lvs(board: &Board<GridSpec>) -> LvsReport {
    let spec = board.spec;
    if spec.is_empty() {
        return LvsReport {
            pass: true,
            ..Default::default()
        };
    }
    let layer_stride = spec.nx * spec.ny;
    let n_nodes = layer_stride * spec.nlayers;
    let mut uf = UnionFind::new(n_nodes);
    let node =
        |ix: usize, iy: usize, layer: usize| (ix + iy * spec.nx + layer * layer_stride) as u32;

    for t in &board.tracks {
        let layer = t.layer.0 as usize;
        if layer >= spec.nlayers {
            continue;
        }
        let (sx, sy) = spec.cell_of(t.start);
        let (ex, ey) = spec.cell_of(t.end);
        if sx == ex {
            let (lo, hi) = (sy.min(ey), sy.max(ey));
            for y in lo..hi {
                uf.union(node(sx, y, layer), node(sx, y + 1, layer));
            }
        } else if sy == ey {
            let (lo, hi) = (sx.min(ex), sx.max(ex));
            for x in lo..hi {
                uf.union(node(x, sy, layer), node(x + 1, sy, layer));
            }
        } else {
            let dx: i64 = if ex >= sx { 1 } else { -1 };
            let dy: i64 = if ey >= sy { 1 } else { -1 };
            let nx = (ex as i64 - sx as i64).unsigned_abs();
            let ny = (ey as i64 - sy as i64).unsigned_abs();
            if nx == ny {
                let (mut cx, mut cy) = (sx as i64, sy as i64);
                for _ in 0..nx {
                    uf.union(
                        node(cx as usize, cy as usize, layer),
                        node((cx + dx) as usize, (cy + dy) as usize, layer),
                    );
                    cx += dx;
                    cy += dy;
                }
            } else {
                // Step through every exact grid lattice cell along the segment,
                // rather than jumping straight from start to end.
                let g = gcd_u64(nx, ny);
                let step_x = (ex as i64 - sx as i64) / g as i64;
                let step_y = (ey as i64 - sy as i64) / g as i64;
                let (mut cx, mut cy) = (sx as i64, sy as i64);
                for _ in 0..g {
                    uf.union(
                        node(cx as usize, cy as usize, layer),
                        node((cx + step_x) as usize, (cy + step_y) as usize, layer),
                    );
                    cx += step_x;
                    cy += step_y;
                }
            }
        }
    }

    let via_span = |v: &crate::board::Via| -> Option<(usize, usize)> {
        let lo = v.from.0.min(v.to.0) as usize;
        let hi = v.from.0.max(v.to.0) as usize;
        if lo >= spec.nlayers || hi >= spec.nlayers {
            return None;
        }
        Some((lo, hi))
    };
    let pad_layers = |p: &crate::board::Pad| -> Vec<usize> {
        if p.layers.len() > 1 {
            // Preserve the workspace-wide `p.layers.len() > 1` through-hole convention.
            (0..spec.nlayers).collect()
        } else {
            p.layers
                .iter()
                .map(|l| l.0 as usize)
                .filter(|&l| l < spec.nlayers)
                .collect()
        }
    };

    for v in &board.vias {
        let Some((lo, hi)) = via_span(v) else {
            continue;
        };
        let (vx, vy) = spec.cell_of(v.pos);
        for l in lo..hi {
            uf.union(node(vx, vy, l), node(vx, vy, l + 1));
        }
    }

    for p in &board.pads {
        let (px, py) = spec.cell_of(p.pos);
        let layers = pad_layers(p);
        if let Some((&first, rest)) = layers.split_first() {
            for &l in rest {
                uf.union(node(px, py, first), node(px, py, l));
            }
        }
    }

    if !board.zones.is_empty() {
        let zone_nets: HashSet<u32> = board.zones.iter().map(|z| z.net.0).collect();
        let mut rep: HashMap<u32, u32> = HashMap::new();
        for p in &board.pads {
            if let Some(n) = p.net
                && zone_nets.contains(&n.0)
                && let Some(&layer) = pad_layers(p).first()
            {
                let (px, py) = spec.cell_of(p.pos);
                let pad_node = node(px, py, layer);
                match rep.get(&n.0) {
                    Some(&first) => uf.union(first, pad_node),
                    None => {
                        rep.insert(n.0, pad_node);
                    }
                }
            }
        }
    }

    struct TrackBox {
        idx: usize,
        node: u32,
        min_x: i128,
        max_x: i128,
        min_y: i128,
        max_y: i128,
        half_w_ceil: i128,
        half_w: f64,
    }
    let mut by_layer: Vec<Vec<TrackBox>> = (0..spec.nlayers).map(|_| Vec::new()).collect();
    for (i, t) in board.tracks.iter().enumerate() {
        let layer = t.layer.0 as usize;
        if layer < spec.nlayers {
            let (ax, ay) = spec.cell_of(t.start);
            let w = t.width.0.max(0);
            by_layer[layer].push(TrackBox {
                idx: i,
                node: node(ax, ay, layer),
                min_x: (t.start.x.0.min(t.end.x.0)) as i128,
                max_x: (t.start.x.0.max(t.end.x.0)) as i128,
                min_y: (t.start.y.0.min(t.end.y.0)) as i128,
                max_y: (t.start.y.0.max(t.end.y.0)) as i128,
                half_w_ceil: (w as i128 + 1) / 2,
                half_w: w as f64 / 2.0,
            });
        }
    }
    for tracks in &by_layer {
        for a in 0..tracks.len() {
            let ba = &tracks[a];
            let ta = &board.tracks[ba.idx];
            for bb in &tracks[a + 1..] {
                let margin = ba.half_w_ceil + bb.half_w_ceil;
                if ba.max_x + margin < bb.min_x
                    || bb.max_x + margin < ba.min_x
                    || ba.max_y + margin < bb.min_y
                    || bb.max_y + margin < ba.min_y
                {
                    continue;
                }
                let tb = &board.tracks[bb.idx];
                let touch = ba.half_w + bb.half_w;
                if dist_seg_seg_nm(ta.start, ta.end, tb.start, tb.end) <= touch {
                    uf.union(ba.node, bb.node);
                }
            }
        }
    }
    // Check geometric contact between tracks and pads/vias on the same layer
    // (catches off-lattice and non-45° track-to-pad/via contacts and shorts).
    for p in &board.pads {
        let (px, py) = spec.cell_of(p.pos);
        let px_nm = p.pos.x.0 as i128;
        let py_nm = p.pos.y.0 as i128;
        let layers = pad_layers(p);
        for l in layers {
            let pnode = node(px, py, l);
            for tb in &by_layer[l] {
                if px_nm < tb.min_x - tb.half_w_ceil
                    || px_nm > tb.max_x + tb.half_w_ceil
                    || py_nm < tb.min_y - tb.half_w_ceil
                    || py_nm > tb.max_y + tb.half_w_ceil
                {
                    continue;
                }
                let t = &board.tracks[tb.idx];
                if dist_seg_seg_nm(t.start, t.end, p.pos, p.pos) <= tb.half_w {
                    uf.union(tb.node, pnode);
                }
            }
        }
    }
    for (vi, v) in board.vias.iter().enumerate() {
        let Some((lo, hi)) = via_span(v) else {
            continue;
        };
        let (vx, vy) = spec.cell_of(v.pos);
        let vx_nm = v.pos.x.0 as i128;
        let vy_nm = v.pos.y.0 as i128;
        let via_d = v.diameter.0.max(0);
        let via_r_ceil = (via_d as i128 + 1) / 2;
        let via_r = via_d as f64 / 2.0;
        for (l, tracks) in by_layer.iter().enumerate().take(hi + 1).skip(lo) {
            let vnode = node(vx, vy, l);
            for tb in tracks {
                let margin = tb.half_w_ceil + via_r_ceil;
                if vx_nm < tb.min_x - margin
                    || vx_nm > tb.max_x + margin
                    || vy_nm < tb.min_y - margin
                    || vy_nm > tb.max_y + margin
                {
                    continue;
                }
                let t = &board.tracks[tb.idx];
                if dist_seg_seg_nm(t.start, t.end, v.pos, v.pos) <= tb.half_w + via_r {
                    uf.union(tb.node, vnode);
                }
            }
        }
        // Check via-to-pad annular-ring copper overlap on any shared layer.
        for p in &board.pads {
            let px_nm = p.pos.x.0 as i128;
            let py_nm = p.pos.y.0 as i128;
            if (vx_nm - px_nm).abs() > via_r_ceil || (vy_nm - py_nm).abs() > via_r_ceil {
                continue;
            }
            let Some(shared_l) = pad_layers(p).into_iter().find(|&l| (lo..=hi).contains(&l)) else {
                continue;
            };
            if dist_seg_seg_nm(v.pos, v.pos, p.pos, p.pos) <= via_r {
                let (px, py) = spec.cell_of(p.pos);
                uf.union(node(vx, vy, shared_l), node(px, py, shared_l));
            }
        }
        // Check via-to-via annular-ring copper overlap on any shared layer.
        for vb in &board.vias[vi + 1..] {
            let Some((blo, bhi)) = via_span(vb) else {
                continue;
            };
            let shared_lo = lo.max(blo);
            let shared_hi = hi.min(bhi);
            if shared_lo > shared_hi {
                continue;
            }
            let b_d = vb.diameter.0.max(0);
            let margin = via_r_ceil + (b_d as i128 + 1) / 2;
            let bx_nm = vb.pos.x.0 as i128;
            let by_nm = vb.pos.y.0 as i128;
            if (vx_nm - bx_nm).abs() > margin || (vy_nm - by_nm).abs() > margin {
                continue;
            }
            let touch = via_r + b_d as f64 / 2.0;
            if dist_seg_seg_nm(v.pos, v.pos, vb.pos, vb.pos) <= touch {
                let (bx, by) = spec.cell_of(vb.pos);
                uf.union(node(vx, vy, shared_lo), node(bx, by, shared_lo));
            }
        }
    }

    let mut net_islands: HashMap<u32, HashSet<u32>> = HashMap::new();
    let mut island_nets: HashMap<u32, HashSet<u32>> = HashMap::new();
    for p in &board.pads {
        if let Some(n) = p.net
            && let Some(&layer) = pad_layers(p).first()
        {
            let (px, py) = spec.cell_of(p.pos);
            let root = uf.find(node(px, py, layer));
            net_islands.entry(n.0).or_default().insert(root);
            island_nets.entry(root).or_default().insert(n.0);
        }
    }
    let mut r = LvsReport::default();
    for (net, islands) in &net_islands {
        if islands.len() > 1 {
            r.opens
                .push((board.nets[*net as usize].name.clone(), islands.len()));
        }
    }
    let mut seen_short: HashSet<(u32, u32)> = HashSet::new();
    for nets in island_nets.values() {
        if nets.len() > 1 {
            let mut v: Vec<u32> = nets.iter().copied().collect();
            v.sort_unstable();
            for i in 0..v.len() {
                for &b in &v[i + 1..] {
                    if seen_short.insert((v[i], b)) {
                        r.shorts.push((
                            board.nets[v[i] as usize].name.clone(),
                            board.nets[b as usize].name.clone(),
                        ));
                    }
                }
            }
        }
    }
    r.opens.sort();
    r.shorts.sort();
    r.pass = r.opens.is_empty() && r.shorts.is_empty();
    r
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a.max(1)
}
