//! Stackup-aware IR drop coupling copper zones (planes) with routed tracks and exact-annulus vias.
//!
//! The legacy [`super::ir_drop()`] models tracks and vias only, assumes a fixed 0.2 mm dielectric
//! pitch per layer hop and approximates the via barrel area as `π d t_w`. This solver adds the
//! board's copper zones as finite-volume sheet meshes, uses the real dielectric thickness between
//! copper layers for via barrels, and uses the exact barrel annulus `π t_w (d + t_w)`.
use std::collections::HashMap;
use std::f64::consts::PI;

use aequitas::systems::si::quantities::{ElectricCurrent, ElectricPotential, Length};
use electra_ac::conductor::Resistivity;
use electra_board::board::{Board, LayerId, NetId};
use electra_board::geom::{GridSpec, Point, point_in_polygon};

use crate::ampacity::{CopperWeight, copper_thickness, track_resistance};

/// TODO(aequitas#325): replace with the aequitas `SheetResistance` (Ω/sq) quantity. Sheet
/// resistance has the dimension of resistance, so it is carried as an impedance for now.
pub type SheetResistance = aequitas::systems::si::quantities::ElectricalImpedance;

/// Copper stack of the board: finished copper thickness per layer and dielectric thickness
/// between consecutive copper layers.
#[derive(Clone, Debug, PartialEq)]
pub struct CopperStack {
    /// Finished copper thickness of each copper layer, top to bottom.
    pub copper: Vec<Length>,
    /// Dielectric thickness between copper layer `i` and `i + 1`.
    pub dielectric: Vec<Length>,
}

impl CopperStack {
    /// Uniform stack: `nlayers` copper layers of `copper` weight separated by `dielectric`.
    #[must_use]
    pub fn uniform(nlayers: usize, copper: CopperWeight, dielectric: Length) -> Self {
        Self {
            copper: vec![copper_thickness(copper); nlayers],
            dielectric: vec![dielectric; nlayers.saturating_sub(1)],
        }
    }

    /// Sheet resistance `ρ / t` of copper layer `layer`.
    #[must_use]
    pub fn sheet_resistance(&self, layer: usize, resistivity: Resistivity) -> SheetResistance {
        let t = self.copper.get(layer).map_or(0.0, |t| t.into_base());
        if t > 0.0 {
            SheetResistance::from_base(resistivity.into_base() / t)
        } else {
            SheetResistance::from_base(f64::INFINITY)
        }
    }

    /// Distance between the mid-planes of copper layers `a` and `b`.
    fn hop_length(&self, a: usize, b: usize) -> f64 {
        let (lo, hi) = (a.min(b), a.max(b));
        let mut len = 0.0;
        for i in lo..hi {
            len += self.dielectric.get(i).map_or(0.2e-3, |d| d.into_base());
            if i > lo {
                len += self.copper.get(i).map_or(0.0, |t| t.into_base());
            }
        }
        len + 0.5 * self.copper.get(lo).map_or(0.0, |t| t.into_base())
            + 0.5 * self.copper.get(hi).map_or(0.0, |t| t.into_base())
    }
}

/// A current port: injected (positive, supply) or drawn (negative, load) at a board position.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurrentPort {
    /// Position.
    pub at: Point,
    /// Layer, or `None` for any layer present at that position.
    pub layer: Option<LayerId>,
    /// Current injected into the net (negative for loads).
    pub current: ElectricCurrent,
}

/// Result of the plane-aware IR-drop solve.
#[derive(Clone, Debug, PartialEq)]
pub struct PlaneIrDrop {
    /// Largest voltage drop from the highest-potential supply port to any load port.
    pub max_drop: ElectricPotential,
    /// Number of nodes in the resistive network.
    pub nodes: usize,
    /// Node positions and voltages, for inspection.
    pub node_voltage: Vec<(Point, LayerId, ElectricPotential)>,
}

/// Inside or on the boundary of a closed polygon (the shared containment test is strict).
fn in_zone(p: Point, polygon: &[Point]) -> bool {
    if point_in_polygon(p, polygon) {
        return true;
    }
    let n = polygon.len();
    (0..n).any(|i| {
        let (a, b) = (polygon[i], polygon[(i + 1) % n]);
        electra_board::geom::orient(a, b, p) == 0
            && p.x >= a.x.min(b.x)
            && p.x <= a.x.max(b.x)
            && p.y >= a.y.min(b.y)
            && p.y <= a.y.max(b.y)
    })
}

/// Solve IR drop on `net` with copper zones meshed at `mesh_pitch`, tracks, and vias with plating
/// thickness `via_plating` (IPC-6012 class 2 average 20 µm, class 3 25 µm).
///
/// `ports` must balance (sum of currents ≈ 0) for a unique solution up to the reference; the
/// first port is used as the voltage reference.
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn ir_drop_with_planes(
    board: &Board<GridSpec>,
    net: NetId,
    stack: &CopperStack,
    ports: &[CurrentPort],
    resistivity: Resistivity,
    via_plating: Length,
    mesh_pitch: Length,
    iters: usize,
) -> Option<PlaneIrDrop> {
    let rho = resistivity.into_base();
    if ports.len() < 2 || rho <= 0.0 || mesh_pitch.into_base() <= 0.0 {
        return None;
    }
    let mut index: HashMap<(i64, i64, u16), usize> = HashMap::new();
    let mut pos: Vec<(Point, u16)> = Vec::new();
    let node = |p: Point,
                l: u16,
                index: &mut HashMap<(i64, i64, u16), usize>,
                pos: &mut Vec<(Point, u16)>| {
        let key = (p.x.0, p.y.0, l);
        *index.entry(key).or_insert_with(|| {
            pos.push((p, l));
            pos.len() - 1
        })
    };
    let mut edges: Vec<(usize, usize, f64)> = Vec::new();

    // Tracks.
    for t in board.tracks.iter().filter(|t| t.net == net) {
        let len = t.start.euclid(t.end);
        let cu = CopperWeight::from_oz_per_ft2(
            stack
                .copper
                .get(t.layer.0 as usize)
                .map_or(0.0, |c| c.into_base())
                / 34.8e-6,
        );
        let r = track_resistance(len, t.width.length(), cu, resistivity).into_base();
        if r > 0.0 && r.is_finite() {
            let a = node(t.start, t.layer.0, &mut index, &mut pos);
            let b = node(t.end, t.layer.0, &mut index, &mut pos);
            edges.push((a, b, 1.0 / r));
        }
    }

    // Zones as finite-volume meshes.
    let pitch_nm = (mesh_pitch.into_base() * 1e9).round() as i64;
    for z in board
        .zones
        .iter()
        .filter(|z| z.net == net && z.polygon.len() >= 3)
    {
        let l = z.layer.0;
        let rs = stack.sheet_resistance(l as usize, resistivity).into_base();
        if !(rs.is_finite() && rs > 0.0) {
            continue;
        }
        let min_x = z.polygon.iter().map(|p| p.x.0).min()?;
        let max_x = z.polygon.iter().map(|p| p.x.0).max()?;
        let min_y = z.polygon.iter().map(|p| p.y.0).min()?;
        let max_y = z.polygon.iter().map(|p| p.y.0).max()?;
        let nx = ((max_x - min_x) / pitch_nm + 1) as usize;
        let ny = ((max_y - min_y) / pitch_nm + 1) as usize;
        if nx * ny > 250_000 {
            return None;
        }
        let mut ids = vec![None; nx * ny];
        for j in 0..ny {
            for i in 0..nx {
                let p = Point::new(
                    electra_board::geom::Nm(min_x + i as i64 * pitch_nm),
                    electra_board::geom::Nm(min_y + j as i64 * pitch_nm),
                );
                if in_zone(p, &z.polygon) {
                    ids[j * nx + i] = Some(node(p, l, &mut index, &mut pos));
                }
            }
        }
        // Square cells: conductance between neighbours = 1 / sheet resistance.
        let g = 1.0 / rs;
        for j in 0..ny {
            for i in 0..nx {
                let Some(a) = ids[j * nx + i] else { continue };
                if i + 1 < nx
                    && let Some(b) = ids[j * nx + i + 1]
                {
                    edges.push((a, b, g));
                }
                if j + 1 < ny
                    && let Some(b) = ids[(j + 1) * nx + i]
                {
                    edges.push((a, b, g));
                }
            }
        }
        // Stitch track endpoints and existing nodes on this layer that lie inside the zone to the
        // nearest mesh node.
        let existing: Vec<usize> = (0..pos.len())
            .filter(|&k| pos[k].1 == l && in_zone(pos[k].0, &z.polygon))
            .collect();
        let mesh: Vec<usize> = ids.iter().flatten().copied().collect();
        for k in existing {
            if mesh.contains(&k) {
                continue;
            }
            if let Some(&m) = mesh.iter().min_by(|&&a, &&b| {
                pos[a]
                    .0
                    .euclid(pos[k].0)
                    .into_base()
                    .total_cmp(&pos[b].0.euclid(pos[k].0).into_base())
            }) {
                let d = pos[m]
                    .0
                    .euclid(pos[k].0)
                    .into_base()
                    .max(mesh_pitch.into_base() * 0.5);
                // Spreading resistance from the point to the mesh node ≈ Rs · d / pitch.
                let r = rs * d / mesh_pitch.into_base();
                edges.push((k, m, 1.0 / r));
            }
        }
    }

    // Vias: exact annulus.
    let tp = via_plating.into_base();
    for v in board.vias.iter().filter(|v| v.net == net) {
        let lo = v.from.0.min(v.to.0);
        let hi = v.from.0.max(v.to.0);
        let here: Vec<(u16, usize)> = (lo..=hi)
            .filter_map(|l| index.get(&(v.pos.x.0, v.pos.y.0, l)).map(|&k| (l, k)))
            .collect();
        let d = v.drill.length().into_base();
        let area = PI * tp * (d + tp);
        for w in here.windows(2) {
            let len = stack.hop_length(w[0].0 as usize, w[1].0 as usize);
            if area > 0.0 && len > 0.0 {
                edges.push((w[0].1, w[1].1, area / (rho * len)));
            }
        }
    }

    let n = pos.len();
    if n == 0 {
        return None;
    }
    // Ports: nearest node on the requested layer.
    let mut inj = vec![0.0f64; n];
    let mut port_nodes = Vec::new();
    for p in ports {
        let best = (0..n)
            .filter(|&k| p.layer.is_none_or(|l| pos[k].1 == l.0))
            .min_by(|&a, &b| {
                pos[a]
                    .0
                    .euclid(p.at)
                    .into_base()
                    .total_cmp(&pos[b].0.euclid(p.at).into_base())
            })?;
        inj[best] += p.current.into_base();
        port_nodes.push(best);
    }
    let reference = port_nodes[0];

    // Gauss–Seidel on the conductance Laplacian.
    let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for &(a, b, g) in &edges {
        if a != b {
            adj[a].push((b, g));
            adj[b].push((a, g));
        }
    }
    let mut volt = vec![0.0f64; n];
    for _ in 0..iters {
        for i in 0..n {
            if i == reference || adj[i].is_empty() {
                continue;
            }
            let mut s = inj[i];
            let mut d = 0.0;
            for &(j, g) in &adj[i] {
                s += g * volt[j];
                d += g;
            }
            volt[i] = s / d;
        }
    }
    let vmax = port_nodes
        .iter()
        .map(|&k| volt[k])
        .fold(f64::NEG_INFINITY, f64::max);
    let vmin = ports
        .iter()
        .zip(&port_nodes)
        .filter(|(p, _)| p.current.into_base() < 0.0)
        .map(|(_, &k)| volt[k])
        .fold(f64::INFINITY, f64::min);
    let drop = if vmin.is_finite() { vmax - vmin } else { 0.0 };
    Some(PlaneIrDrop {
        max_drop: ElectricPotential::from_base(drop.max(0.0)),
        nodes: n,
        node_voltage: pos
            .iter()
            .zip(&volt)
            .map(|(&(p, l), &v)| (p, LayerId(l), ElectricPotential::from_base(v)))
            .collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use aequitas::systems::si::units::{Ampere, Millimeter};
    use electra_board::board::{NetClassKind, Track, Zone, ZoneFill};
    use electra_board::geom::Nm;

    fn pt(x: f64, y: f64) -> Point {
        Point::new(Nm::from_mm(x), Nm::from_mm(y))
    }

    #[test]
    fn track_only_drop_matches_ohms_law_and_plane_lowers_drop() {
        let spec =
            GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(10.0), Nm::from_mm(1.0), 2).unwrap();
        let mut b = Board::new(spec);
        let net = b.add_net("VDD", NetClassKind::Power);
        b.tracks.push(Track {
            start: pt(0.0, 0.0),
            end: pt(10.0, 0.0),
            width: Nm::from_mm(1.0),
            layer: LayerId(0),
            net,
        });
        let rho = Resistivity::from_base(1.7241e-8);
        let stack = CopperStack::uniform(
            2,
            CopperWeight::from_oz_per_ft2(1.0),
            Length::from_unit::<Millimeter>(0.2),
        );
        let ports = [
            CurrentPort {
                at: pt(0.0, 0.0),
                layer: None,
                current: ElectricCurrent::from_unit::<Ampere>(1.0),
            },
            CurrentPort {
                at: pt(10.0, 0.0),
                layer: None,
                current: ElectricCurrent::from_unit::<Ampere>(-1.0),
            },
        ];
        let r = ir_drop_with_planes(
            &b,
            net,
            &stack,
            &ports,
            rho,
            Length::from_unit::<Millimeter>(0.025),
            Length::from_unit::<Millimeter>(0.5),
            2000,
        )
        .unwrap();
        // R = ρ l / (w t) = 1.7241e-8 * 0.01 / (0.001 * 34.8e-6)
        let expect = 1.7241e-8 * 0.01 / (0.001 * 34.8e-6);
        assert!(
            (r.max_drop.into_base() - expect).abs() / expect < 1e-6,
            "{} vs {expect}",
            r.max_drop.into_base()
        );

        // Add a plane on layer 0 spanning the track, plus the same ports: drop cannot increase.
        b.zones.push(Zone {
            net,
            layer: LayerId(0),
            polygon: vec![pt(0.0, -2.0), pt(10.0, -2.0), pt(10.0, 2.0), pt(0.0, 2.0)],
            fill: ZoneFill::Solid,
        });
        let r2 = ir_drop_with_planes(
            &b,
            net,
            &stack,
            &ports,
            rho,
            Length::from_unit::<Millimeter>(0.025),
            Length::from_unit::<Millimeter>(0.5),
            20000,
        )
        .unwrap();
        assert!(
            r2.max_drop.into_base() < r.max_drop.into_base(),
            "{} vs {}",
            r2.max_drop.into_base(),
            r.max_drop.into_base()
        );
        assert!(r2.nodes > r.nodes);
    }

    #[test]
    fn via_annulus_is_exact() {
        let d = 0.3e-3;
        let t = 25e-6;
        let exact = PI / 4.0 * ((d + 2.0 * t) * (d + 2.0 * t) - d * d);
        assert!((PI * t * (d + t) - exact).abs() < 1e-18);
    }
}
