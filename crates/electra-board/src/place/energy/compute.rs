//! Placement energy computation — the single [`energy`] entry point.

use super::config::{CongestionField, EnergyTerms, PlaceConfig};
use super::{
    connectivity::accumulate_connectivity, floorplan::accumulate_floorplan,
    proximity::accumulate_proximity, thermal::accumulate_thermal,
};
use crate::geom::{Nm, Point};
use crate::place::Role;
use crate::place::component::{Component, Rect};
use crate::place::footprint::FootprintDef;

/// Evaluate the placement energy of `comps`. `congestion`, when supplied, biases placement away
/// from regions a prior routing pass found congested (place↔route co-optimization).
#[must_use]
pub fn energy(
    comps: &[Component],
    lib: &[FootprintDef],
    cfg: &PlaceConfig,
    congestion: Option<&CongestionField>,
) -> EnergyTerms {
    let w = cfg.board.0.to_mm();
    let h = cfg.board.1.to_mm();
    let m = cfg.margin.to_mm();

    let mut t = EnergyTerms::default();
    let half_clear = Nm(cfg.courtyard_clearance.0 / 2);

    let mech_keepouts: Vec<Rect> = crate::geom::mechanical_features(cfg.board.0, cfg.board.1)
        .iter()
        .map(|f| {
            let r = Nm::from_length(f.keepout()).unwrap_or_default();
            Rect {
                min: Point::new(f.pos.x - r, f.pos.y - r),
                max: Point::new(f.pos.x + r, f.pos.y + r),
            }
        })
        .collect();

    let mut active: Vec<Point> = Vec::new();
    for (i, c) in comps.iter().enumerate() {
        let Some(fp) = lib.get(c.fp) else {
            continue;
        };
        let rect = c.courtyard(lib);
        let rect_clear = rect.inflate(half_clear);
        let (x1, y1) = (rect.min.x.to_mm(), rect.min.y.to_mm());
        let (x2, y2) = (rect.max.x.to_mm(), rect.max.y.to_mm());

        t.edge += (m - x1).max(0.0)
            + (x2 - (w - m)).max(0.0)
            + (m - y1).max(0.0)
            + (y2 - (h - m)).max(0.0);

        match fp.role {
            Role::Connector => {
                let to_edge = x1.min(w - x2).min(y1).min(h - y2).max(0.0);
                t.periphery += to_edge;
            }
            Role::ActiveIc => {
                let cx = c.placement.pos.x.to_mm();
                let cy = c.placement.pos.y.to_mm();
                let d = ((cx - w / 2.0).powi(2) + (cy - h / 2.0).powi(2)).sqrt();
                t.periphery += d;
                active.push(c.placement.pos);
            }
            _ => {}
        }

        for k in &mech_keepouts {
            let area = rect.overlap_area(*k);
            if area > 0.0 {
                t.mech_keepout += crate::geom::square_mm(area);
            }
        }

        for d in comps.iter().skip(i + 1) {
            if d.fp >= lib.len() {
                continue;
            }
            let area = rect_clear.overlap_area(d.courtyard(lib).inflate(half_clear));
            if area > 0.0 {
                t.overlap += crate::geom::square_mm(area);
            }
        }
    }

    let board_diag = (w * w + h * h).sqrt();

    accumulate_thermal(&mut t, &active, comps, lib, cfg, w, h, half_clear);
    accumulate_proximity(&mut t, comps, lib, cfg, half_clear);
    accumulate_connectivity(&mut t, comps, lib, cfg, half_clear, w, h, board_diag);
    let cong_weight = accumulate_floorplan(&mut t, comps, lib, cfg, congestion, half_clear, w, h);

    let wt = &cfg.weights;
    t.total = wt.overlap * t.overlap
        + wt.edge * t.edge
        + wt.periphery * t.periphery
        + wt.decoupling * t.decoupling
        + wt.termination * t.termination
        + wt.hpwl * t.hpwl
        + wt.thermal * t.thermal
        + wt.airflow_blockage * t.airflow_blockage
        + wt.utilization * t.utilization
        + wt.alignment * t.alignment
        + wt.regional * t.regional
        + wt.flow_crossing * t.flow_crossing
        + wt.channel_blockage * t.channel_blockage
        + wt.ic_spread * t.ic_spread
        + wt.isolation_drift * t.isolation_drift
        + wt.mech_keepout * t.mech_keepout
        + cong_weight * t.congestion;
    t
}
