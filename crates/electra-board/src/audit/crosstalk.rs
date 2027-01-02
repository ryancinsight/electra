//! Pre-routing coupling signals: HV-to-LV pad proximity, flight-line crossings, and the
//! shared point-copper model.

use std::collections::BTreeSet;

use crate::audit::fault_report::is_hv;
use crate::board::{Board, LayerId, NetId};
use crate::geom::{MeasuredNm, Nm, Point, segments_cross};
use crate::place::{Component, FootprintDef};

/// HV↔LV pad pairs closer than `coupling` — EMI aggressor↔victim zones the next placement should
/// pull apart.
#[must_use]
pub fn emi_hotspots<S>(board: &Board<S>, coupling: Nm) -> Vec<Point> {
    let m = coupling.measured();
    let pads: Vec<(Point, bool)> = board
        .pads
        .iter()
        .filter_map(|p| p.net.map(|n| (p.pos, is_hv(board, n))))
        .collect();
    let mut pts = Vec::new();
    for i in 0..pads.len() {
        let (pi, hi) = pads[i];
        for &(pj, hj) in pads.iter().skip(i + 1) {
            if hi == hj {
                continue;
            }
            if pi.distance(pj) < m {
                pts.push(Point::new(
                    Nm((pi.x.0 + pj.x.0) / 2),
                    Nm((pi.y.0 + pj.y.0) / 2),
                ));
            }
        }
    }
    pts
}

/// Minimum spanning tree (Prim) over a net's pads, returned as flight-line segments.
pub(crate) fn net_flight_lines(points: &[Point]) -> Vec<(Point, Point)> {
    if points.len() < 2 {
        return Vec::new();
    }
    let n = points.len();
    let mut in_tree = vec![false; n];
    in_tree[0] = true;
    let mut edges = Vec::with_capacity(n - 1);
    for _ in 1..n {
        let mut best: Option<(MeasuredNm, usize, usize)> = None;
        for (i, &pi) in points.iter().enumerate() {
            if !in_tree[i] {
                continue;
            }
            for (j, &pj) in points.iter().enumerate() {
                if in_tree[j] {
                    continue;
                }
                let d = pi.distance(pj);
                if best.is_none_or(|(bd, _, _)| d < bd) {
                    best = Some((d, i, j));
                }
            }
        }
        let (_, i, j) = best.expect("invariant: a non-tree node exists while edges remain");
        in_tree[j] = true;
        edges.push((points[i], points[j]));
    }
    edges
}

/// Count proper crossings between flight lines of *different* nets, returning crossing midpoints.
pub(crate) fn flight_crossings<S>(board: &Board<S>) -> (usize, Vec<Point>) {
    let mut segs: Vec<(Point, Point, NetId, bool)> = Vec::new();
    for net in &board.nets {
        let pts: Vec<Point> = board.pads_of(net.id).map(|p| p.pos).collect();
        let hv = is_hv(board, net.id);
        for (a, b) in net_flight_lines(&pts) {
            segs.push((a, b, net.id, hv));
        }
    }
    let mut count = 0;
    let mut pts = Vec::new();
    for i in 0..segs.len() {
        for j in (i + 1)..segs.len() {
            if segs[i].2 == segs[j].2 {
                continue;
            }
            if segments_cross(segs[i].0, segs[i].1, segs[j].0, segs[j].1) {
                count += 1;
                let m = Point::new(
                    Nm((segs[i].0.x.0 + segs[i].1.x.0 + segs[j].0.x.0 + segs[j].1.x.0) / 4),
                    Nm((segs[i].0.y.0 + segs[i].1.y.0 + segs[j].0.y.0 + segs[j].1.y.0) / 4),
                );
                pts.push(m);
            }
        }
    }
    (count, pts)
}

/// Compact, copyable layer-membership bitmask for copper features (layers `0..64`).
///
/// Preserves non-contiguous pad layer sets without collapsing to `[min, max]` and represents
/// an empty layer list as zero bits rather than defaulting to layer `0`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(crate) struct LayerMask(u64);

impl LayerMask {
    /// Build a mask for the inclusive layer span `[min(from, to), max(from, to)]`.
    #[inline]
    #[must_use]
    pub(crate) fn from_span(from: u16, to: u16) -> Self {
        let (lo, hi) = (from.min(to), from.max(to));
        let mut bits = 0u64;
        let mut layer = lo;
        while layer <= hi && layer < 64 {
            bits |= 1u64 << layer;
            layer += 1;
        }
        Self(bits)
    }

    /// Build a mask from an explicit slice of copper layers.
    #[inline]
    #[must_use]
    pub(crate) fn from_layers(layers: &[LayerId]) -> Self {
        let mut bits = 0u64;
        for layer in layers {
            if layer.0 < 64 {
                bits |= 1u64 << layer.0;
            }
        }
        Self(bits)
    }

    /// Whether `layer` is present in this mask.
    #[inline]
    #[must_use]
    pub(crate) const fn on_layer(self, layer: u16) -> bool {
        layer < 64 && (self.0 & (1u64 << layer)) != 0
    }

    /// Whether this mask shares at least one copper layer with `other`.
    #[inline]
    #[must_use]
    pub(crate) const fn overlaps(self, other: Self) -> bool {
        (self.0 & other.0) != 0
    }
}

/// Copper geometry of a via or pad feature centred at [`PointFeature::pos`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum CopperShape {
    /// Circular copper disc (vias, or pads without footprint dimensions).
    Circle { radius_nm: i64 },
    /// Axis-aligned rectangular pad with half-extents `(half_w_nm, half_h_nm)` in nanometres.
    Rect { half_w_nm: i64, half_h_nm: i64 },
}

impl CopperShape {
    /// Half-extents `(hx, hy)` of the axis-aligned bounding box in nanometres.
    #[inline]
    #[must_use]
    pub(crate) const fn half_extents_nm(self) -> (i64, i64) {
        match self {
            CopperShape::Circle { radius_nm } => (radius_nm, radius_nm),
            CopperShape::Rect {
                half_w_nm,
                half_h_nm,
            } => (half_w_nm, half_h_nm),
        }
    }
}

/// Copper features for vias and pads, resolving real pad dimensions from `comps`/`lib` when
/// available and preserving exact per-layer membership via [`LayerMask`].
pub(crate) fn point_features<S>(
    board: &Board<S>,
    comps: &[Component],
    lib: &[FootprintDef],
) -> Vec<PointFeature> {
    let mut f = Vec::new();
    for v in &board.vias {
        f.push(PointFeature {
            pos: v.pos,
            net: v.net,
            hv: is_hv(board, v.net),
            shape: CopperShape::Circle {
                radius_nm: (v.diameter.0 / 2).max(0),
            },
            layers: LayerMask::from_span(v.from.0, v.to.0),
        });
    }

    let mut covered_pads: BTreeSet<(i64, i64, u32)> = BTreeSet::new();
    for comp in comps {
        let Some(fp) = lib.get(comp.fp) else {
            continue;
        };
        for (k, pad) in fp.pads.iter().enumerate() {
            let Some(net) = comp.nets.get(k).copied().flatten() else {
                continue;
            };
            let pos = comp.pad_pos(lib, k);
            let (w, h) = comp.placement.rot.apply_size(pad.size);
            let shape = if w.0 > 0 || h.0 > 0 {
                CopperShape::Rect {
                    half_w_nm: (w.0 / 2).max(0),
                    half_h_nm: (h.0 / 2).max(0),
                }
            } else {
                CopperShape::Circle { radius_nm: 0 }
            };
            covered_pads.insert((pos.x.0, pos.y.0, net.0));
            f.push(PointFeature {
                pos,
                net,
                hv: is_hv(board, net),
                shape,
                layers: LayerMask::from_layers(&pad.layers),
            });
        }
    }

    for p in &board.pads {
        if let Some(n) = p.net {
            if covered_pads.contains(&(p.pos.x.0, p.pos.y.0, n.0)) {
                continue;
            }
            f.push(PointFeature {
                pos: p.pos,
                net: n,
                hv: is_hv(board, n),
                shape: CopperShape::Circle { radius_nm: 0 },
                layers: LayerMask::from_layers(&p.layers),
            });
        }
    }
    f
}

/// A via/pad copper feature for clearance checks.
pub(crate) struct PointFeature {
    /// Centre of the feature.
    pub pos: Point,
    /// Owning net.
    pub net: NetId,
    /// Whether the net is high-voltage.
    pub hv: bool,
    /// Copper shape centred at `pos`.
    pub shape: CopperShape,
    /// Exact set of copper layers the feature occupies.
    pub layers: LayerMask,
}

impl PointFeature {
    /// Whether this feature's copper occupies `layer`.
    #[inline]
    #[must_use]
    pub fn on_layer(&self, layer: u16) -> bool {
        self.layers.on_layer(layer)
    }

    /// Whether this feature shares at least one copper layer with `other`.
    #[inline]
    #[must_use]
    pub fn spans_overlap(&self, other: &PointFeature) -> bool {
        self.layers.overlaps(other.layers)
    }
}
