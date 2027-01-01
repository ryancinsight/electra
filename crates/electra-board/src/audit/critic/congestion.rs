//! Congestion-field utilities for placement feedback.

use crate::audit::fault_report::FaultReport;
use crate::geom::{GridSpec, Nm, Point};
use crate::place::CongestionField;

/// Rasterise a set of board points into a per-column penalty field for congestion-style
/// feedback to the next placement.
#[must_use]
pub fn rasterize_hotspots(points: &[Point], spec: GridSpec, weight: f64) -> CongestionField {
    let mut per_column = vec![0.0f32; spec.nx * spec.ny];
    if spec.nx == 0 || spec.ny == 0 || spec.pitch.0 <= 0 {
        return CongestionField {
            spec,
            per_column,
            weight,
        };
    }
    for &p in points {
        let (ix, iy) = spec.cell_of(p);
        per_column[iy * spec.nx + ix] += 1.0;
    }
    CongestionField {
        spec,
        per_column,
        weight,
    }
}

/// Rasterise each hotspot into a circular penalty footprint with the supplied board-space radius.
#[must_use]
pub fn rasterize_hotspots_radius(
    points: &[Point],
    spec: GridSpec,
    radius: Nm,
    weight: f64,
) -> CongestionField {
    let mut per_column = vec![0.0f32; spec.nx * spec.ny];
    if spec.nx == 0 || spec.ny == 0 || spec.pitch.0 <= 0 || radius.0 < 0 {
        return CongestionField {
            spec,
            per_column,
            weight,
        };
    }
    let r2 = i128::from(radius.0) * i128::from(radius.0);
    for &p in points {
        let (cx, cy) = spec.cell_of(p);
        let cells = (radius.0 / spec.pitch.0).max(0) as usize + 1;
        let y0 = cy.saturating_sub(cells);
        let y1 = cy.saturating_add(cells).min(spec.ny - 1);
        let x0 = cx.saturating_sub(cells);
        let x1 = cx.saturating_add(cells).min(spec.nx - 1);
        for iy in y0..=y1 {
            for ix in x0..=x1 {
                let q = spec.point_of(ix, iy);
                let dx = i128::from(q.x.0) - i128::from(p.x.0);
                let dy = i128::from(q.y.0) - i128::from(p.y.0);
                if dx * dx + dy * dy <= r2 {
                    per_column[iy * spec.nx + ix] += 1.0;
                }
            }
        }
    }
    CongestionField {
        spec,
        per_column,
        weight,
    }
}

/// Rasterise a report's hotspots into a per-column weakness field for congestion-style
/// feedback to the next placement.
#[must_use]
pub fn weakness_field(report: &FaultReport, spec: GridSpec, weight: f64) -> CongestionField {
    rasterize_hotspots(&report.hotspots, spec, weight)
}
