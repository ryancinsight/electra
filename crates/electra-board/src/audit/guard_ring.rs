//! Detector TIA / charge-sensitive front-end guard-ring synthesis and surface-leakage audit.
//!
//! A driven guard ring around a high-impedance summing node intercepts surface leakage: leakage
//! current is `I = ΔV · L / (ρ_s · d)`, with `L` the length of the exposed gap, `d` its width and
//! `ρ_s` the surface sheet resistance. With the guard driven to the summing-node potential,
//! `ΔV ≈ 0` across the inner gap and the leakage into the node collapses.
use aequitas::systems::si::quantities::{ElectricCurrent, ElectricPotential, Length};

use crate::board::{Board, LayerId, NetId};
use crate::geom::{Nm, Point};

/// TODO(aequitas#325): replace with the aequitas `SheetResistance` (Ω/sq). Sheet resistance has
/// the dimension of resistance, so it is carried as an impedance until then.
pub type SheetResistance = aequitas::systems::si::quantities::ElectricalImpedance;

/// Surface leakage current `I = ΔV · L / (ρ_s · d)` across a surface gap of length `path_length`
/// and width `gap`.
///
/// Returns zero for non-positive sheet resistance or gap.
#[must_use]
pub fn surface_leakage_current(
    delta_v: ElectricPotential,
    path_length: Length,
    sheet_resistance: SheetResistance,
    gap: Length,
) -> ElectricCurrent {
    let rs = sheet_resistance.into_base();
    let d = gap.into_base();
    if !(rs.is_finite() && rs > 0.0 && d > 0.0) {
        return ElectricCurrent::default();
    }
    ElectricCurrent::from_base(delta_v.into_base() * path_length.into_base() / (rs * d))
}

/// Rectangular guard ring synthesized around a summing-node pad.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GuardRing {
    /// Inner boundary minimum corner.
    pub inner_min: Point,
    /// Inner boundary maximum corner.
    pub inner_max: Point,
    /// Outer boundary minimum corner.
    pub outer_min: Point,
    /// Outer boundary maximum corner.
    pub outer_max: Point,
    /// Layer.
    pub layer: LayerId,
}

/// Synthesize a rectangular guard ring around the pad at `center` with half-extents
/// `pad_half`, separated from the pad by `gap` and `ring_width` wide.
#[must_use]
pub fn synthesize_guard_ring(
    center: Point,
    pad_half: (Nm, Nm),
    gap: Nm,
    ring_width: Nm,
    layer: LayerId,
) -> GuardRing {
    let ix = pad_half.0.0 + gap.0;
    let iy = pad_half.1.0 + gap.0;
    let ox = ix + ring_width.0;
    let oy = iy + ring_width.0;
    GuardRing {
        inner_min: Point::new(Nm(center.x.0 - ix), Nm(center.y.0 - iy)),
        inner_max: Point::new(Nm(center.x.0 + ix), Nm(center.y.0 + iy)),
        outer_min: Point::new(Nm(center.x.0 - ox), Nm(center.y.0 - oy)),
        outer_max: Point::new(Nm(center.x.0 + ox), Nm(center.y.0 + oy)),
        layer,
    }
}

/// Guard-ring audit finding.
#[derive(Clone, Debug, PartialEq)]
pub enum GuardRingFinding {
    /// No guard copper of the guard net surrounds the summing node.
    Missing,
    /// The ring has a gap: copper of the guard net does not enclose the node continuously.
    Discontinuous {
        /// Fraction of sampled rays from the node that hit guard copper.
        coverage: f64,
    },
    /// Guard copper is not on the guard net (floating or wrong potential).
    WrongNet,
}

/// Audit whether tracks of `guard_net` on `layer` form a continuous ring around `node`.
///
/// Casts `rays` rays from `node`; each must intersect a guard-net track segment within
/// `max_radius`. Coverage is the hit fraction. Also reports guard-shaped copper on other nets
/// is not distinguished here: only `guard_net` copper counts.
#[must_use]
pub fn audit_guard_ring<S>(
    board: &Board<S>,
    node: Point,
    layer: LayerId,
    guard_net: NetId,
    max_radius: Nm,
    rays: usize,
) -> Option<GuardRingFinding> {
    let rays = rays.max(8);
    let segs: Vec<(Point, Point, f64)> = board
        .tracks
        .iter()
        .filter(|t| t.layer == layer && t.net == guard_net)
        .map(|t| (t.start, t.end, t.width.0 as f64 / 2.0))
        .collect();
    if segs.is_empty() {
        return Some(GuardRingFinding::Missing);
    }
    let mut hits = 0usize;
    for k in 0..rays {
        let a = std::f64::consts::TAU * k as f64 / rays as f64;
        let (dx, dy) = (a.cos(), a.sin());
        let hit = segs
            .iter()
            .any(|&(s, e, half)| ray_hits_capsule(node, dx, dy, s, e, half, max_radius.0 as f64));
        if hit {
            hits += 1;
        }
    }
    if hits == rays {
        None
    } else {
        Some(GuardRingFinding::Discontinuous {
            coverage: hits as f64 / rays as f64,
        })
    }
}

/// Whether the ray from `o` in direction `(dx, dy)` passes within `half` of segment `s`–`e`
/// at a distance ≤ `max_r`.
fn ray_hits_capsule(o: Point, dx: f64, dy: f64, s: Point, e: Point, half: f64, max_r: f64) -> bool {
    // Sample along the segment and test distance from segment points to the ray.
    let steps = 64;
    for i in 0..=steps {
        let t = i as f64 / steps as f64;
        let px = s.x.0 as f64 + t * (e.x.0 - s.x.0) as f64 - o.x.0 as f64;
        let py = s.y.0 as f64 + t * (e.y.0 - s.y.0) as f64 - o.y.0 as f64;
        let along = px * dx + py * dy;
        if along < 0.0 || along > max_r {
            continue;
        }
        let perp = (px * dy - py * dx).abs();
        if perp <= half {
            return true;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::board::{NetClassKind, Track};
    use aequitas::systems::si::units::{Millimeter, Volt};

    fn pt(x: f64, y: f64) -> Point {
        Point::new(Nm::from_mm(x), Nm::from_mm(y))
    }

    #[test]
    fn leakage_formula() {
        // ΔV = 1 V, L = 10 mm, ρ_s = 1e12 Ω/sq, d = 1 mm → 10 pA
        let i = surface_leakage_current(
            ElectricPotential::from_unit::<Volt>(1.0),
            Length::from_unit::<Millimeter>(10.0),
            SheetResistance::from_base(1e12),
            Length::from_unit::<Millimeter>(1.0),
        );
        assert!((i.into_base() - 1e-11).abs() < 1e-20, "{}", i.into_base());
    }

    #[test]
    fn synthesized_ring_is_continuous_and_gap_is_detected() {
        let ring = synthesize_guard_ring(
            pt(0.0, 0.0),
            (Nm::from_mm(0.5), Nm::from_mm(0.5)),
            Nm::from_mm(0.3),
            Nm::from_mm(0.3),
            LayerId(0),
        );
        assert_eq!(ring.inner_min, pt(-0.8, -0.8));
        assert_eq!(ring.outer_max, pt(1.1, 1.1));
        let mut b: Board<()> = Board::new(());
        let g = b.add_net("GUARD", NetClassKind::Signal);
        let c = pt(0.0, 0.0);
        let corners = [
            pt(-0.95, -0.95),
            pt(0.95, -0.95),
            pt(0.95, 0.95),
            pt(-0.95, 0.95),
        ];
        for k in 0..4 {
            b.tracks.push(Track {
                start: corners[k],
                end: corners[(k + 1) % 4],
                width: Nm::from_mm(0.3),
                layer: LayerId(0),
                net: g,
            });
        }
        let _ = c;
        assert_eq!(
            audit_guard_ring(&b, pt(0.0, 0.0), LayerId(0), g, Nm::from_mm(3.0), 72),
            None
        );
        b.tracks.pop();
        match audit_guard_ring(&b, pt(0.0, 0.0), LayerId(0), g, Nm::from_mm(3.0), 72) {
            Some(GuardRingFinding::Discontinuous { coverage }) => {
                assert!(coverage < 1.0 && coverage > 0.5)
            }
            other => panic!("{other:?}"),
        }
    }
}
