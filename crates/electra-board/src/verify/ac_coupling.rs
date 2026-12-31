//! AC coupling — high-frequency coplanar edge coupling check.

use crate::geom::MeasuredNm;
use std::collections::HashMap;

use aequitas::systems::si::{
    quantities::{Capacitance, ElectricalImpedance},
    units::Ohm,
};

use crate::board::{Board, NetClassKind, NetId};
use crate::geom::{GridSpec, Nm, Point};

/// Policy governing parasitic coplanar AC coupling checks in
/// [`parasitic_ac_coupling_check_with`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AcCouplingPolicy {
    /// Edge-rate coupling factor in `Ω · pF` such that `Z = edge_coupling_factor / C_pF`
    /// (default `13_642.0`, corresponding to a 1 ns edge-rate step on a 3.3 V line).
    pub edge_coupling_factor: f64,
    /// Minimum acceptable coupling impedance before a violation is raised (default `1000 Ω`).
    pub min_impedance: ElectricalImpedance,
    /// Additional net-name prefixes treated as high-edge-rate switching lines alongside
    /// [`NetClassKind::Hv`] (default empty).
    pub switching_prefixes: &'static [&'static str],
}

impl Default for AcCouplingPolicy {
    fn default() -> Self {
        Self {
            edge_coupling_factor: 13_642.0,
            min_impedance: ElectricalImpedance::from_unit::<Ohm>(1000.0),
            switching_prefixes: &[],
        }
    }
}

/// Parasitic AC coupling violation: low impedance at switching edge rate between a switching line
/// and a coplanar ground return.
#[derive(Debug, Clone, PartialEq)]
pub struct AcCouplingViolation {
    /// High-speed/HV switching net name.
    pub switching_net: String,
    /// Reference ground net name.
    pub ground_net: String,
    /// Estimated parasitic capacitance.
    pub capacitance: Capacitance,
    /// Coupling impedance at the configured switching edge rate.
    pub impedance: ElectricalImpedance,
}

/// Results of a parasitic AC coupling check.
#[derive(Debug, Clone, Default)]
pub struct AcCouplingReport {
    /// List of violations.
    pub violations: Vec<AcCouplingViolation>,
    /// Hotspot midpoints of violating segments.
    pub hotspots: Vec<Point>,
    /// True if all switching nets meet or exceed the configured minimum coupling impedance.
    pub pass: bool,
}

/// Estimates parasitic capacitance and impedance from high `dV/dt` switching tracks to adjacent
/// coplanar ground tracks on the same layer using [`AcCouplingPolicy::default`].
#[must_use]
pub fn parasitic_ac_coupling_check(board: &Board<GridSpec>) -> AcCouplingReport {
    parasitic_ac_coupling_check_with(board, &AcCouplingPolicy::default())
}

/// Estimates parasitic capacitance and impedance from switching tracks to adjacent coplanar ground
/// tracks on the same layer under `policy`.
#[must_use]
pub fn parasitic_ac_coupling_check_with(
    board: &Board<GridSpec>,
    policy: &AcCouplingPolicy,
) -> AcCouplingReport {
    let is_switching = |net: NetId| {
        let Some(net_info) = board.nets.get(net.0 as usize) else {
            return false;
        };
        net_info.class == NetClassKind::Hv
            || policy
                .switching_prefixes
                .iter()
                .any(|prefix| net_info.name.starts_with(prefix))
    };

    let is_ground = |net: NetId| {
        board
            .nets
            .get(net.0 as usize)
            .is_some_and(|n| n.class == NetClassKind::Ground)
    };

    let mut net_caps_pf: HashMap<NetId, f64> = HashMap::new();
    let mut net_ground_name: HashMap<NetId, String> = HashMap::new();
    let mut net_hotspots: HashMap<NetId, Vec<Point>> = HashMap::new();
    let tr = &board.tracks;

    for i in 0..tr.len() {
        let ti = &tr[i];
        let is_i_sw = is_switching(ti.net);
        let is_i_gnd = is_ground(ti.net);

        if !is_i_sw && !is_i_gnd {
            continue;
        }

        for tj in tr.iter().skip(i + 1) {
            if ti.layer != tj.layer {
                continue;
            }
            let is_j_sw = is_switching(tj.net);
            let is_j_gnd = is_ground(tj.net);

            let (sw_net, gnd_net, w_sw) = if is_i_sw && is_j_gnd {
                (ti.net, tj.net, ti.width.to_mm())
            } else if is_j_sw && is_i_gnd {
                (tj.net, ti.net, tj.width.to_mm())
            } else {
                continue;
            };

            let (a, b) = (ti.start, ti.end);
            let (c_pt, d_pt) = (tj.start, tj.end);
            let d1x = (b.x.0 - a.x.0) as f64;
            let d1y = (b.y.0 - a.y.0) as f64;
            let d2x = (d_pt.x.0 - c_pt.x.0) as f64;
            let d2y = (d_pt.y.0 - c_pt.y.0) as f64;
            let len1 = d1x.hypot(d1y);
            let len2 = d2x.hypot(d2y);
            if len1 <= 0.0 || len2 <= 0.0 {
                continue;
            }
            let ux = d1x / len1;
            let uy = d1y / len1;
            let vx = d2x / len2;
            let vy = d2y / len2;
            // Require parallel (or anti-parallel) segments.
            if (ux * vy - uy * vx).abs() > 1.0e-6 {
                continue;
            }

            let acx = (c_pt.x.0 - a.x.0) as f64;
            let acy = (c_pt.y.0 - a.y.0) as f64;
            let adx = (d_pt.x.0 - a.x.0) as f64;
            let ady = (d_pt.y.0 - a.y.0) as f64;
            let proj_c = acx * ux + acy * uy;
            let proj_d = adx * ux + ady * uy;

            let overlap_min = 0.0_f64.max(proj_c.min(proj_d));
            let overlap_max = len1.min(proj_c.max(proj_d));
            let overlap_nm = overlap_max - overlap_min;
            if overlap_nm <= 0.0 {
                continue;
            }

            let perp_nm = (acx * uy - acy * ux).abs();
            let spacing_nm = perp_nm - (ti.width.0 as f64 + tj.width.0 as f64) / 2.0;

            let mid_s = 0.5 * (overlap_min + overlap_max);
            // Midpoint halfway between the two parallel centerlines at the overlap center.
            let m1x = a.x.0 as f64 + ux * mid_s;
            let m1y = a.y.0 as f64 + uy * mid_s;
            let m2x = c_pt.x.0 as f64 + ux * (mid_s - proj_c);
            let m2y = c_pt.y.0 as f64 + uy * (mid_s - proj_c);
            let midpoint = Point::new(
                Nm((0.5 * (m1x + m2x)).round() as i64),
                Nm((0.5 * (m1y + m2y)).round() as i64),
            );

            // Treat touching or overlapping copper (`spacing_nm <= 0`) as a 1 nm floor gap so
            // severe coupling is flagged rather than silently ignored.
            let eff_spacing_nm = spacing_nm.max(1.0);
            let spacing = MeasuredNm::from_nm(eff_spacing_nm).to_mm();
            if spacing <= 2.0 {
                let len = MeasuredNm::from_nm(overlap_nm).to_mm();
                let c_seg = len * 0.008 * (1.0 + 2.0 * w_sw / spacing).ln();
                *net_caps_pf.entry(sw_net).or_default() += c_seg;
                net_ground_name.entry(sw_net).or_insert_with(|| {
                    board
                        .nets
                        .get(gnd_net.0 as usize)
                        .map_or_else(|| "GND".to_string(), |n| n.name.clone())
                });
                net_hotspots.entry(sw_net).or_default().push(midpoint);
            }
        }
    }

    let min_z_ohm = policy.min_impedance.in_unit::<Ohm>();
    let mut violations = Vec::new();
    let mut hotspots = Vec::new();
    for (sw_net, c_total_pf) in net_caps_pf {
        if c_total_pf > 0.0 {
            let z_ohm = policy.edge_coupling_factor / c_total_pf;
            if z_ohm < min_z_ohm {
                let sw_name = board
                    .nets
                    .get(sw_net.0 as usize)
                    .map_or_else(|| format!("<net {}>", sw_net.0), |n| n.name.clone());
                let ground_net = net_ground_name
                    .remove(&sw_net)
                    .unwrap_or_else(|| "GND".to_string());
                violations.push(AcCouplingViolation {
                    switching_net: sw_name,
                    ground_net,
                    capacitance: Capacitance::from_base(c_total_pf * 1.0e-12),
                    impedance: ElectricalImpedance::from_unit::<Ohm>(z_ohm),
                });
                if let Some(pts) = net_hotspots.get(&sw_net) {
                    hotspots.extend(pts.iter().copied());
                }
            }
        }
    }

    violations.sort_by(|a, b| a.switching_net.cmp(&b.switching_net));
    hotspots.sort_by(|a, b| a.x.cmp(&b.x).then_with(|| a.y.cmp(&b.y)));
    hotspots.dedup();
    let pass = violations.is_empty();
    AcCouplingReport {
        violations,
        hotspots,
        pass,
    }
}
