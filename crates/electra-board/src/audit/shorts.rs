//! Clearance and etch-quality audits over routed copper.

use crate::audit::crosstalk::{CopperShape, PointFeature, point_features};
use crate::audit::fault_report::is_hv;
use crate::board::Board;
use crate::geom::MeasuredNm;
use crate::geom::{Nm, Point, dist_point_seg_nm, dist_seg_seg_nm};
use crate::place::{Component, FootprintDef};
use crate::rules::DesignRules;

/// Exact Euclidean distance in nanometres from a copper feature's outer edge to segment `[a, b]`.
/// Returns `<= 0.0` when the segment overlaps the copper feature.
#[inline]
fn dist_feature_to_seg_nm(ft: &PointFeature, a: Point, b: Point) -> f64 {
    match ft.shape {
        CopperShape::Circle { radius_nm } => dist_point_seg_nm(ft.pos, a, b) - radius_nm as f64,
        CopperShape::Rect {
            half_w_nm,
            half_h_nm,
        } => {
            let min_x = ft.pos.x.0 - half_w_nm;
            let max_x = ft.pos.x.0 + half_w_nm;
            let min_y = ft.pos.y.0 - half_h_nm;
            let max_y = ft.pos.y.0 + half_h_nm;
            let inside =
                |p: Point| p.x.0 >= min_x && p.x.0 <= max_x && p.y.0 >= min_y && p.y.0 <= max_y;
            if inside(a) || inside(b) {
                return 0.0;
            }
            let c0 = Point::new(Nm(min_x), Nm(min_y));
            let c1 = Point::new(Nm(max_x), Nm(min_y));
            let c2 = Point::new(Nm(max_x), Nm(max_y));
            let c3 = Point::new(Nm(min_x), Nm(max_y));
            dist_seg_seg_nm(a, b, c0, c1)
                .min(dist_seg_seg_nm(a, b, c1, c2))
                .min(dist_seg_seg_nm(a, b, c2, c3))
                .min(dist_seg_seg_nm(a, b, c3, c0))
        }
    }
}

/// Exact edge-to-edge Euclidean distance in nanometres between two copper features.
#[inline]
fn dist_feature_to_feature_nm(fi: &PointFeature, fj: &PointFeature) -> f64 {
    match (fi.shape, fj.shape) {
        (CopperShape::Circle { radius_nm: ri }, CopperShape::Circle { radius_nm: rj }) => {
            let dx = (fi.pos.x.0 - fj.pos.x.0) as f64;
            let dy = (fi.pos.y.0 - fj.pos.y.0) as f64;
            dx.hypot(dy) - ri as f64 - rj as f64
        }
        (
            CopperShape::Rect {
                half_w_nm: wi,
                half_h_nm: hi,
            },
            CopperShape::Rect {
                half_w_nm: wj,
                half_h_nm: hj,
            },
        ) => {
            let dx = ((fi.pos.x.0 - fj.pos.x.0).abs() - wi - wj).max(0) as f64;
            let dy = ((fi.pos.y.0 - fj.pos.y.0).abs() - hi - hj).max(0) as f64;
            dx.hypot(dy)
        }
        (
            CopperShape::Rect {
                half_w_nm,
                half_h_nm,
            },
            CopperShape::Circle { radius_nm },
        ) => {
            let dx = ((fj.pos.x.0 - fi.pos.x.0).abs() - half_w_nm).max(0) as f64;
            let dy = ((fj.pos.y.0 - fi.pos.y.0).abs() - half_h_nm).max(0) as f64;
            dx.hypot(dy) - radius_nm as f64
        }
        (
            CopperShape::Circle { radius_nm },
            CopperShape::Rect {
                half_w_nm,
                half_h_nm,
            },
        ) => {
            let dx = ((fi.pos.x.0 - fj.pos.x.0).abs() - half_w_nm).max(0) as f64;
            let dy = ((fi.pos.y.0 - fj.pos.y.0).abs() - half_h_nm).max(0) as f64;
            dx.hypot(dy) - radius_nm as f64
        }
    }
}

/// Different-net copper whose **edge-to-edge** gap is below `risk_margin` (a graded warning band
/// beyond binary DRC); HV-involved pairs weighted 2×, `score` ramps linearly as the gap closes.
pub(crate) fn near_shorts<S>(
    board: &Board<S>,
    comps: &[Component],
    lib: &[FootprintDef],
    risk_margin: Nm,
) -> (usize, f64, Vec<Point>) {
    let m = risk_margin.measured();
    let mut count = 0usize;
    let mut score = 0.0f64;
    let mut pts = Vec::new();
    let mut hit = |gap: MeasuredNm, hv: bool, at: Point, count: &mut usize, score: &mut f64| {
        if gap < m {
            *count += 1;
            let w = if hv { 2.0 } else { 1.0 };
            if m > MeasuredNm::ZERO {
                *score += ((m - gap.max(MeasuredNm::ZERO)) * w).ratio(m);
            } else {
                *score += w;
            }
            pts.push(at);
        }
    };

    let tr = &board.tracks;
    for i in 0..tr.len() {
        let ti = &tr[i];
        let half_i = ti.width.measured() * 0.5;
        for tj in tr.iter().skip(i + 1) {
            if ti.net == tj.net || ti.layer != tj.layer {
                continue;
            }
            let pad = m + half_i + tj.width.measured() * 0.5;
            let (ix0, ix1) = (ti.start.x.0.min(ti.end.x.0), ti.start.x.0.max(ti.end.x.0));
            let (jx0, jx1) = (tj.start.x.0.min(tj.end.x.0), tj.start.x.0.max(tj.end.x.0));
            if MeasuredNm::from_nm((ix0 - jx1) as f64) > pad
                || MeasuredNm::from_nm((jx0 - ix1) as f64) > pad
            {
                continue;
            }
            let (iy0, iy1) = (ti.start.y.0.min(ti.end.y.0), ti.start.y.0.max(ti.end.y.0));
            let (jy0, jy1) = (tj.start.y.0.min(tj.end.y.0), tj.start.y.0.max(tj.end.y.0));
            if MeasuredNm::from_nm((iy0 - jy1) as f64) > pad
                || MeasuredNm::from_nm((jy0 - iy1) as f64) > pad
            {
                continue;
            }
            let center = MeasuredNm::from_nm(dist_seg_seg_nm(ti.start, ti.end, tj.start, tj.end));
            let gap = center - half_i - tj.width.measured() * 0.5;
            let hv = is_hv(board, ti.net) || is_hv(board, tj.net);
            let at = Point::new(
                Nm((ti.start.x.0 + tj.start.x.0) / 2),
                Nm((ti.start.y.0 + tj.start.y.0) / 2),
            );
            hit(gap, hv, at, &mut count, &mut score);
        }
    }

    let feats = point_features(board, comps, lib);
    for ft in &feats {
        for t in tr {
            if t.net == ft.net || !ft.on_layer(t.layer.0) {
                continue;
            }
            let gap = MeasuredNm::from_nm(dist_feature_to_seg_nm(ft, t.start, t.end))
                - t.width.measured() * 0.5;
            let hv = ft.hv || is_hv(board, t.net);
            hit(gap, hv, ft.pos, &mut count, &mut score);
        }
    }

    for i in 0..feats.len() {
        let fi = &feats[i];
        let (hxi, hyi) = fi.shape.half_extents_nm();
        for fj in feats.iter().skip(i + 1) {
            if fi.net == fj.net || !fi.spans_overlap(fj) {
                continue;
            }
            let (hxj, hyj) = fj.shape.half_extents_nm();
            let reach_x = m + MeasuredNm::from_nm((hxi + hxj) as f64);
            let reach_y = m + MeasuredNm::from_nm((hyi + hyj) as f64);
            if MeasuredNm::from_nm((fi.pos.x.0 - fj.pos.x.0).abs() as f64) > reach_x
                || MeasuredNm::from_nm((fi.pos.y.0 - fj.pos.y.0).abs() as f64) > reach_y
            {
                continue;
            }
            let at = Point::new(
                Nm((fi.pos.x.0 + fj.pos.x.0) / 2),
                Nm((fi.pos.y.0 + fj.pos.y.0) / 2),
            );
            let gap = MeasuredNm::from_nm(dist_feature_to_feature_nm(fi, fj));
            hit(gap, fi.hv || fj.hv, at, &mut count, &mut score);
        }
    }

    (count, score, pts)
}

/// Drilled-hole-to-copper clearance: a via barrel's hole edge must hold
/// [`DesignRules::hole_clearance`] from every foreign-net track on a layer the barrel passes
/// through.
pub(crate) fn detect_hole_clearance_violations<S>(
    board: &Board<S>,
    rules: &DesignRules,
) -> (usize, Vec<Point>) {
    let hc = rules.hole_clearance().measured();
    let mut count = 0usize;
    let mut pts = Vec::new();
    for v in &board.vias {
        let r = v.drill.measured() * 0.5;
        let (lo, hi) = (v.from.0.min(v.to.0), v.from.0.max(v.to.0));
        for t in &board.tracks {
            if t.net == v.net || t.layer.0 < lo || t.layer.0 > hi {
                continue;
            }
            let gap = MeasuredNm::from_nm(dist_point_seg_nm(v.pos, t.start, t.end))
                - t.width.measured() * 0.5
                - r;
            if gap < hc {
                count += 1;
                pts.push(v.pos);
            }
        }
    }
    (count, pts)
}

/// Acute-angle junctions: two connected same-net, same-layer segments meeting at a shared endpoint
/// with an interior angle `< 90°` trap etchant (an "acid trap").
pub(crate) fn acid_traps<S>(board: &Board<S>) -> usize {
    let tr = &board.tracks;
    let key = |p: Point| (p.x.0, p.y.0);
    let mut count = 0;
    for i in 0..tr.len() {
        for tj in tr.iter().skip(i + 1) {
            if tr[i].net != tj.net || tr[i].layer != tj.layer {
                continue;
            }
            let (a, b) = (tr[i].start, tr[i].end);
            let (c, d) = (tj.start, tj.end);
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
            let (ux, uy) = ((u.x.0 - apex.x.0) as f64, (u.y.0 - apex.y.0) as f64);
            let (vx, vy) = ((v.x.0 - apex.x.0) as f64, (v.y.0 - apex.y.0) as f64);
            if ux * vx + uy * vy > 0.0 {
                count += 1;
            }
        }
    }
    count
}
