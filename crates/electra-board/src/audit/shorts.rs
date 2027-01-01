//! Clearance and etch-quality audits over routed copper.

use crate::audit::crosstalk::point_features;
use crate::audit::fault_report::is_hv;
use crate::board::Board;
use crate::geom::MeasuredNm;
use crate::geom::{Nm, Point, dist_point_seg_nm, dist_seg_seg_nm};
use crate::rules::DesignRules;

/// Different-net copper whose **edge-to-edge** gap is below `risk_margin` (a graded warning band
/// beyond binary DRC); HV-involved pairs weighted 2×, `score` ramps linearly as the gap closes.
pub(crate) fn near_shorts<S>(board: &Board<S>, risk_margin: Nm) -> (usize, f64, Vec<Point>) {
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

    let feats = point_features(board);
    for ft in &feats {
        for t in tr {
            if t.net == ft.net || !ft.on_layer(t.layer.0) {
                continue;
            }
            let gap = MeasuredNm::from_nm(dist_point_seg_nm(ft.pos, t.start, t.end))
                - t.width.measured() * 0.5
                - ft.radius;
            let hv = ft.hv || is_hv(board, t.net);
            hit(gap, hv, ft.pos, &mut count, &mut score);
        }
    }

    for i in 0..feats.len() {
        let fi = &feats[i];
        for fj in feats.iter().skip(i + 1) {
            if fi.net == fj.net || !fi.spans_overlap(fj) {
                continue;
            }
            let reach = m + fi.radius + fj.radius;
            if MeasuredNm::from_nm((fi.pos.x.0 - fj.pos.x.0).abs() as f64) > reach
                || MeasuredNm::from_nm((fi.pos.y.0 - fj.pos.y.0).abs() as f64) > reach
            {
                continue;
            }
            let at = Point::new(
                Nm((fi.pos.x.0 + fj.pos.x.0) / 2),
                Nm((fi.pos.y.0 + fj.pos.y.0) / 2),
            );
            let gap = fi.pos.distance(fj.pos) - fi.radius - fj.radius;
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
