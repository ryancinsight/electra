//! Copper-geometry audits: dangling ends, layer copper balance, via adjacency, and crosstalk.

use std::collections::{HashMap, HashSet};

use crate::board::{Board, LayerId, NetId};
use crate::dfm::{pad_touches_layer, via_touches_layer};
use crate::geom::{GridSpec, Nm, Point};

/// Track endpoints not anchored to a pad, via, or another track endpoint.
pub(crate) fn dangling_ends(board: &Board<GridSpec>) -> (usize, Vec<Point>) {
    let tol = board.spec.pitch.measured();
    let key = |net: NetId, layer: LayerId, p: Point| (net, layer, p.x.0, p.y.0);
    let mut ends: HashMap<(NetId, LayerId, i64, i64), u32> = HashMap::new();
    for t in &board.tracks {
        if t.start == t.end {
            continue;
        }
        *ends.entry(key(t.net, t.layer, t.start)).or_default() += 1;
        *ends.entry(key(t.net, t.layer, t.end)).or_default() += 1;
    }

    let mut count = 0;
    let mut pts = Vec::new();
    let mut seen: HashSet<(NetId, LayerId, i64, i64)> = HashSet::new();
    for t in &board.tracks {
        if t.start == t.end {
            continue;
        }
        for end in [t.start, t.end] {
            let k = key(t.net, t.layer, end);
            if ends.get(&k).copied().unwrap_or(0) >= 2 || !seen.insert(k) {
                continue;
            }
            let anchored = board.pads.iter().any(|p| {
                p.net == Some(t.net) && pad_touches_layer(p, t.layer) && p.pos.distance(end) <= tol
            }) || board.vias.iter().any(|v| {
                v.net == t.net && via_touches_layer(v, t.layer) && v.pos.distance(end) <= tol
            });
            if !anchored {
                count += 1;
                pts.push(end);
            }
        }
    }
    (count, pts)
}

/// Copper area (mm²) per layer — routed tracks plus the planar area of any fill
/// [`crate::board::Zone`] on that layer.
#[must_use]
pub fn copper_area_per_layer(board: &Board<GridSpec>) -> Vec<f64> {
    let mut a = vec![0.0f64; board.spec.nlayers];
    for t in &board.tracks {
        let len_mm = t.start.distance(t.end).to_mm();
        let l = t.layer.0 as usize;
        if l < a.len() {
            a[l] += len_mm * t.width.to_mm();
        }
    }
    for z in &board.zones {
        let l = z.layer.0 as usize;
        if l < a.len() {
            a[l] += polygon_area_mm2(&z.polygon);
        }
    }
    a
}

/// Absolute shoelace area (mm²) of a closed polygon given in nanometre coordinates.
pub(crate) fn polygon_area_mm2(poly: &[Point]) -> f64 {
    if poly.len() < 3 {
        return 0.0;
    }
    let mut s2 = 0.0f64;
    for i in 0..poly.len() {
        let a = poly[i];
        let b = poly[(i + 1) % poly.len()];
        s2 += a.x.0 as f64 * b.y.0 as f64 - b.x.0 as f64 * a.y.0 as f64;
    }
    crate::geom::square_mm(s2.abs() / 2.0)
}

pub(crate) fn polygon_vertex_mean(poly: &[Point]) -> Option<Point> {
    if poly.is_empty() {
        return None;
    }
    let mut x = 0_i128;
    let mut y = 0_i128;
    for p in poly {
        x += i128::from(p.x.0);
        y += i128::from(p.y.0);
    }
    Some(Point::new(
        Nm((x / poly.len() as i128) as i64),
        Nm((y / poly.len() as i128) as i64),
    ))
}

/// Copper imbalance relevant to reflow warpage: the worst relative copper-area difference between
/// symmetric layer pairs (`i` ↔ `n - 1 - i`), in `[0, 1]`.
#[must_use]
pub fn copper_imbalance(board: &Board<GridSpec>) -> f64 {
    let a = copper_area_per_layer(board);
    let n = a.len();
    let mut worst = 0.0f64;
    for i in 0..n / 2 {
        let (hi, lo) = (a[i].max(a[n - 1 - i]), a[i].min(a[n - 1 - i]));
        if hi > 0.0 {
            worst = worst.max((hi - lo) / hi);
        }
    }
    worst
}

/// Different-net via pairs closer than `min_gap` (centre distance).
pub(crate) fn via_adjacency<S>(board: &Board<S>, min_gap: Nm) -> (usize, Vec<Point>) {
    let g = min_gap.measured();
    let v = &board.vias;
    let mut count = 0;
    let mut pts = Vec::new();
    for i in 0..v.len() {
        for vj in v.iter().skip(i + 1) {
            if v[i].net == vj.net {
                continue;
            }
            if v[i].pos.distance(vj.pos) < g {
                count += 1;
                pts.push(v[i].pos);
            }
        }
    }
    (count, pts)
}

/// Parallel-adjacent different-net track pairs on the same layer (crosstalk-prone).
pub(crate) fn crosstalk<S>(board: &Board<S>, coupling: Nm) -> usize {
    let c = coupling.0;
    let mut count = 0;
    let t = &board.tracks;
    for i in 0..t.len() {
        let (a, b) = (t[i].start, t[i].end);
        let horiz_i = a.y.0 == b.y.0;
        let vert_i = a.x.0 == b.x.0;
        if !horiz_i && !vert_i {
            continue;
        }
        for tj in t.iter().skip(i + 1) {
            if tj.net == t[i].net || tj.layer != t[i].layer {
                continue;
            }
            let (c1, c2) = (tj.start, tj.end);
            if horiz_i && c1.y.0 == c2.y.0 {
                if (a.y.0 - c1.y.0).abs() <= c
                    && a.x.0.min(b.x.0) < c1.x.0.max(c2.x.0)
                    && c1.x.0.min(c2.x.0) < a.x.0.max(b.x.0)
                {
                    count += 1;
                }
            } else if vert_i
                && c1.x.0 == c2.x.0
                && (a.x.0 - c1.x.0).abs() <= c
                && a.y.0.min(b.y.0) < c1.y.0.max(c2.y.0)
                && c1.y.0.min(c2.y.0) < a.y.0.max(b.y.0)
            {
                count += 1;
            }
        }
    }
    count
}
