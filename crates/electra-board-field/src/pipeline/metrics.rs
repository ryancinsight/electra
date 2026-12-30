//! Placement/routing quality metrics and ePlace/RePlAce density equalization.

use std::collections::{BTreeSet, HashMap};

use aequitas::systems::si::{
    quantities::{Dimensionless, Length},
    units::Millimeter,
};
use electra_board::{
    board::{Board, NetId},
    geom::{GridSpec, Nm, Point},
    place::{Component, FootprintDef, component_clearance_violations, energy},
};

use super::density_potential;

use super::config::CoOpt;
use super::result::CoOptResult;

/// Distinct copper layers carrying tracks or vias on a board.
#[must_use]
pub fn layers_used(board: &Board<GridSpec>) -> usize {
    let mut seen = BTreeSet::new();
    for t in &board.tracks {
        seen.insert(t.layer.0);
    }
    for v in &board.vias {
        seen.insert(v.from.0);
        seen.insert(v.to.0);
    }
    seen.len()
}

/// Count different-net copper occupying the same routing grid cell/layer across full track
/// spans and via layer spans (allowing stacked non-overlapping blind/buried vias at the same
/// `(x, y)` column).
#[must_use]
pub fn grid_occupancy_shorts(board: &Board<GridSpec>) -> usize {
    let spec = board.spec;
    if spec.is_empty() {
        return 0;
    }
    let mut occupied: HashMap<(usize, usize, u16), NetId> = HashMap::new();
    let mut diag_squares: HashMap<(usize, usize, u16), NetId> = HashMap::new();
    let mut shorts = 0usize;
    let record = |map: &mut HashMap<(usize, usize, u16), NetId>,
                  key: (usize, usize, u16),
                  net: NetId|
     -> usize {
        match map.entry(key) {
            std::collections::hash_map::Entry::Vacant(e) => {
                e.insert(net);
                0
            }
            std::collections::hash_map::Entry::Occupied(e) => usize::from(*e.get() != net),
        }
    };
    for track in &board.tracks {
        let (sx, sy) = spec.cell_of(track.start);
        let (ex, ey) = spec.cell_of(track.end);
        let layer = track.layer.0;
        let mut x0 = sx as isize;
        let mut y0 = sy as isize;
        let x1 = ex as isize;
        let y1 = ey as isize;
        let dx = (x1 - x0).abs();
        let dy = -(y1 - y0).abs();
        let step_x: isize = if x0 < x1 { 1 } else { -1 };
        let step_y: isize = if y0 < y1 { 1 } else { -1 };
        let mut err = dx + dy;
        loop {
            shorts += record(&mut occupied, (x0 as usize, y0 as usize, layer), track.net);
            if x0 == x1 && y0 == y1 {
                break;
            }
            let prev_x = x0;
            let prev_y = y0;
            let e2 = 2 * err;
            let moved_x = e2 >= dy;
            let moved_y = e2 <= dx;
            if moved_x {
                err += dy;
                x0 += step_x;
            }
            if moved_y {
                err += dx;
                y0 += step_y;
            }
            if moved_x && moved_y {
                let sq = (prev_x.min(x0) as usize, prev_y.min(y0) as usize, layer);
                shorts += record(&mut diag_squares, sq, track.net);
            }
        }
    }

    for via in &board.vias {
        let (ix, iy) = spec.cell_of(via.pos);
        let lo = via.from.0.min(via.to.0);
        let hi = via.from.0.max(via.to.0);
        for layer in lo..=hi {
            shorts += record(&mut occupied, (ix, iy, layer), via.net);
        }
    }

    shorts
}

pub(super) fn placement_clearance_clean(
    comps: &[Component],
    lib: &[FootprintDef],
    clearance: Nm,
) -> bool {
    component_clearance_violations(comps, lib, clearance).is_empty()
}

pub(super) fn component_clearance_clean(
    r: &CoOptResult,
    lib: &[FootprintDef],
    cfg: &CoOpt,
) -> bool {
    placement_clearance_clean(&r.comps, lib, cfg.place.courtyard_clearance)
}

/// Steepest-descent area-density equalisation along `-∇ψ` (ePlace / RePlAce), gated by
/// placement energy and courtyard clearance.
pub fn apply_density_equalization(
    spec: GridSpec,
    comps: &mut [Component],
    lib: &[FootprintDef],
    movable: &[usize],
    cfg: &CoOpt,
) {
    if spec.is_empty() {
        return;
    }
    // Normalize board coordinates by 1 mm through Nm's single-scale bridge.
    // An SI round trip here shifts some half-nm edge ties by one database unit.
    let coordinate = |x: Nm| Dimensionless::from_base(x.to_mm());
    let width = coordinate(cfg.place.board.0);
    let height = coordinate(cfg.place.board.1);
    let margin = coordinate(cfg.place.margin);
    let pitch = spec.pitch.length().max(Nm(1).length());

    let mut unchanged = None;
    for step in 0..24 {
        // A rejected sweep changes only the next step length. Reuse its
        // potential, but try the shorter step even when no move was accepted.
        let dfield = unchanged
            .take()
            .unwrap_or_else(|| density_potential(spec, comps, lib));
        let mut moved = false;
        let dpeak = dfield.iter().map(|x| x.into_base()).fold(0.0_f64, f64::max);
        if !dpeak.is_finite() || dpeak <= 0.0 {
            break;
        }
        let step_length = Length::from_unit::<Millimeter>(3.0 / (1.0 + 0.12 * step as f64));
        let obj = |cs: &[Component]| -> f64 {
            let e = energy(cs, lib, &cfg.place, None).total;
            let psi: f64 = cs
                .iter()
                .map(|c| {
                    let (ix, iy) = spec.cell_of(c.placement.pos);
                    dfield[iy * spec.nx + ix].into_base() / dpeak
                })
                .sum();
            e + cfg.density_weight * psi * 3.0
        };
        let mut cur_obj = obj(comps);
        for &idx in movable {
            let Some(comp) = comps.get(idx) else {
                continue;
            };
            let Some(fp) = lib.get(comp.fp) else {
                continue;
            };
            let prev = comp.placement;
            let (ix, iy) = spec.cell_of(prev.pos);
            let ix0 = ix.saturating_sub(1);
            let ix1 = (ix + 1).min(spec.nx - 1);
            let iy0 = iy.saturating_sub(1);
            let iy1 = (iy + 1).min(spec.ny - 1);
            let gx = (dfield[iy * spec.nx + ix1].into_base()
                - dfield[iy * spec.nx + ix0].into_base())
                / ((ix1.saturating_sub(ix0)).max(1) as f64 * pitch.in_unit::<Millimeter>());
            let gy = (dfield[iy1 * spec.nx + ix].into_base()
                - dfield[iy0 * spec.nx + ix].into_base())
                / ((iy1.saturating_sub(iy0)).max(1) as f64 * pitch.in_unit::<Millimeter>());
            let gmag = (gx * gx + gy * gy).sqrt();
            if gmag <= 1e-9 {
                continue;
            }
            let (cw, ch) = prev.rot.apply_size(fp.courtyard);
            let axis = |pos: Nm, size: Nm, edge: Dimensionless, gradient: f64| {
                let half = coordinate(size) * 0.5;
                let lo = margin + half;
                let hi = edge - margin - half;
                let displacement = step_length * (gradient / gmag);
                let candidate = coordinate(pos)
                    - Dimensionless::from_base(displacement.in_unit::<Millimeter>());
                Nm::from_mm(candidate.clamp(lo.min(hi), hi.max(lo)).into_base())
            };
            comps[idx].placement.pos = Point::new(
                axis(prev.pos.x, cw, width, gx),
                axis(prev.pos.y, ch, height, gy),
            );
            let cand_obj = obj(comps);
            if cand_obj < cur_obj
                && placement_clearance_clean(comps, lib, cfg.place.courtyard_clearance)
            {
                moved = true;
                cur_obj = cand_obj;
            } else {
                comps[idx].placement = prev;
            }
        }
        if !moved {
            unchanged = Some(dfield);
        }
    }
}
