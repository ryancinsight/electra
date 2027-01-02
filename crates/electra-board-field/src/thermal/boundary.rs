//! Edge boundary conditions for the planar steady-state thermal solve.
//!
//! `planar::relax` holds all four board edges at `ΔT = 0` (Dirichlet), which models the board
//! perimeter as an infinite ambient heat sink and underestimates the temperature of components
//! near an edge. This solver adds insulated (adiabatic Neumann) and convective (Robin,
//! `−k ∂T/∂n = h_edge ΔT`) edges.
use aequitas::systems::si::quantities::{Length, TemperatureDifference, ThermalConductivity};
use electra_board::geom::GridSpec;

use super::{HeatTransferCoefficient, ThermalField};

/// Boundary condition on one lateral board edge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum EdgeBoundary {
    /// Fixed `ΔT = 0` (legacy behaviour).
    Dirichlet,
    /// Insulated: zero heat flux through the edge.
    Adiabatic,
    /// Convective: `−k ∂T/∂n = h ΔT`.
    Convective(HeatTransferCoefficient),
}

/// Boundary conditions of the four lateral edges. Index order: west (`ix = 0`), east
/// (`ix = nx − 1`), south (`iy = 0`), north (`iy = ny − 1`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EdgeBoundaries {
    /// West edge.
    pub west: EdgeBoundary,
    /// East edge.
    pub east: EdgeBoundary,
    /// South edge.
    pub south: EdgeBoundary,
    /// North edge.
    pub north: EdgeBoundary,
}

impl EdgeBoundaries {
    /// All edges Dirichlet (the legacy `planar::relax` behaviour).
    #[must_use]
    pub const fn dirichlet() -> Self {
        Self {
            west: EdgeBoundary::Dirichlet,
            east: EdgeBoundary::Dirichlet,
            south: EdgeBoundary::Dirichlet,
            north: EdgeBoundary::Dirichlet,
        }
    }

    /// All edges with the same condition.
    #[must_use]
    pub const fn uniform(edge: EdgeBoundary) -> Self {
        Self {
            west: edge,
            east: edge,
            south: edge,
            north: edge,
        }
    }
}

/// Solve `−∇²T + βT = q / k_eff` on the grid with selectable lateral edge conditions, by
/// Gauss–Seidel relaxation. `β = 2 h_conv / (k_eff · thickness)` models top and bottom convection,
/// as in [`super::solve_poisson`].
///
/// Discretization: nodes sit on the grid lines and boundary nodes are half cells. With `h` the
/// pitch, a boundary node has in-plane conductance `k t` to each interior neighbour along the
/// edge and `k t` toward the interior (half-cell face `t·h/2` over half pitch `h/2`). Its edge
/// face area is `h·t` (half at corners). For a Robin edge the conductance to ambient is
/// `1 / (h/(2k) / A_edge + 1/(h_edge A_edge))`; adiabatic edges add nothing. Corner nodes see two
/// edges.
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn solve_poisson_with_edges(
    spec: GridSpec,
    volumetric_source: &[aequitas::systems::si::quantities::VolumetricPowerDensity],
    k_eff: ThermalConductivity,
    thickness: Length,
    h_conv: HeatTransferCoefficient,
    edges: EdgeBoundaries,
    iters: usize,
) -> ThermalField {
    let (nx, ny) = (spec.nx, spec.ny);
    let zero = ThermalField {
        spec,
        temp_rise: vec![TemperatureDifference::default(); nx * ny],
    };
    let h = spec.pitch.length().into_base();
    let k = k_eff.into_base();
    let th = thickness.into_base();
    let hc = h_conv.into_base();
    if nx < 2 || ny < 2 || !(k.is_finite() && k > 0.0 && h > 0.0 && th > 0.0) {
        return zero;
    }
    let beta = if hc.is_finite() && hc >= 0.0 {
        2.0 * hc / (k * th)
    } else {
        0.0
    };
    // Conductances in units of W/K.
    let g_link = k * th; // between adjacent nodes (face t·h / pitch h)
    let edge_area_full = h * th;
    let g_edge = |bc: EdgeBoundary, area: f64| -> Option<f64> {
        match bc {
            EdgeBoundary::Dirichlet => None,
            EdgeBoundary::Adiabatic => Some(0.0),
            EdgeBoundary::Convective(he) => {
                let he = he.into_base();
                if !(he.is_finite() && he > 0.0) {
                    return Some(0.0);
                }
                Some(1.0 / (0.5 * h / (k * area) + 1.0 / (he * area)))
            }
        }
    };
    let n = nx * ny;
    let mut t = vec![0.0f64; n];
    let mut fixed = vec![false; n];
    // Precompute per-node neighbour lists implicitly in the sweep.
    for iy in 0..ny {
        for ix in 0..nx {
            let on_edge = ix == 0 || ix + 1 == nx || iy == 0 || iy + 1 == ny;
            if on_edge {
                let mut dirichlet = false;
                if ix == 0 && edges.west == EdgeBoundary::Dirichlet {
                    dirichlet = true;
                }
                if ix + 1 == nx && edges.east == EdgeBoundary::Dirichlet {
                    dirichlet = true;
                }
                if iy == 0 && edges.south == EdgeBoundary::Dirichlet {
                    dirichlet = true;
                }
                if iy + 1 == ny && edges.north == EdgeBoundary::Dirichlet {
                    dirichlet = true;
                }
                fixed[iy * nx + ix] = dirichlet;
            }
        }
    }
    let surf = beta * k * th * h * h; // surface convection per interior node: β k t h² = 2 hc h²
    for _ in 0..iters {
        for iy in 0..ny {
            for ix in 0..nx {
                let i = iy * nx + ix;
                if fixed[i] {
                    continue;
                }
                let on_x = ix == 0 || ix + 1 == nx;
                let on_y = iy == 0 || iy + 1 == ny;
                let mut sum = 0.0;
                let mut diag = 0.0;
                // Neighbour links. A link between two nodes is g_link, halved when the link runs
                // along a boundary edge (half-width face).
                let link = |j: usize, g: f64, sum: &mut f64, diag: &mut f64| {
                    *sum += g * t[j];
                    *diag += g;
                };
                let along_boundary_x = on_y; // horizontal links along south/north edge
                let along_boundary_y = on_x;
                if ix > 0 {
                    link(
                        i - 1,
                        if along_boundary_x {
                            0.5 * g_link
                        } else {
                            g_link
                        },
                        &mut sum,
                        &mut diag,
                    );
                }
                if ix + 1 < nx {
                    link(
                        i + 1,
                        if along_boundary_x {
                            0.5 * g_link
                        } else {
                            g_link
                        },
                        &mut sum,
                        &mut diag,
                    );
                }
                if iy > 0 {
                    link(
                        i - nx,
                        if along_boundary_y {
                            0.5 * g_link
                        } else {
                            g_link
                        },
                        &mut sum,
                        &mut diag,
                    );
                }
                if iy + 1 < ny {
                    link(
                        i + nx,
                        if along_boundary_y {
                            0.5 * g_link
                        } else {
                            g_link
                        },
                        &mut sum,
                        &mut diag,
                    );
                }
                // Surface convection on top/bottom: interior full cell h², edge half, corner quarter.
                let frac = match (on_x, on_y) {
                    (false, false) => 1.0,
                    (true, true) => 0.25,
                    _ => 0.5,
                };
                diag += surf * frac;
                // Edge convection.
                let mut lost = false;
                for (is_edge, bc) in [
                    (ix == 0, edges.west),
                    (ix + 1 == nx, edges.east),
                    (iy == 0, edges.south),
                    (iy + 1 == ny, edges.north),
                ] {
                    if is_edge {
                        let area = if on_x && on_y {
                            0.5 * edge_area_full
                        } else {
                            edge_area_full
                        };
                        match g_edge(bc, area) {
                            Some(g) => diag += g,
                            None => lost = true,
                        }
                    }
                }
                if lost {
                    continue;
                }
                let q = volumetric_source.get(i).map_or(0.0, |q| q.into_base());
                let vol = h * h * th * frac;
                if diag > 0.0 {
                    t[i] = (sum + q * vol) / diag;
                }
            }
        }
    }
    ThermalField {
        spec,
        temp_rise: t
            .into_iter()
            .map(TemperatureDifference::from_base)
            .collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::thermal::solve_poisson;
    use aequitas::systems::si::quantities::VolumetricPowerDensity;
    use electra_board::geom::Nm;

    #[test]
    fn dirichlet_edges_match_legacy_relax_and_adiabatic_edges_run_hotter() {
        let spec =
            GridSpec::cover(Nm::from_mm(5.0), Nm::from_mm(5.0), Nm::from_mm(1.0), 1).unwrap();
        let n = spec.nx * spec.ny;
        let q = vec![VolumetricPowerDensity::from_base(2.0e6); n];
        let k = ThermalConductivity::from_base(20.0);
        let th = Length::from_base(1.6e-3);
        let hc = HeatTransferCoefficient::from_base(10.0);
        let legacy = solve_poisson(spec, &q, k, th, hc, 4000);
        let dir = solve_poisson_with_edges(spec, &q, k, th, hc, EdgeBoundaries::dirichlet(), 4000);
        let a = legacy.peak().into_base();
        let b = dir.peak().into_base();
        assert!((a - b).abs() / a < 0.02, "legacy {a} vs dirichlet {b}");
        let adia = solve_poisson_with_edges(
            spec,
            &q,
            k,
            th,
            hc,
            EdgeBoundaries::uniform(EdgeBoundary::Adiabatic),
            100000,
        );
        // Uniform source, adiabatic edges, uniform surface convection: ΔT = q t / (2 h).
        let expect = 2.0e6 * 1.6e-3 / 20.0;
        assert!(
            (adia.peak().into_base() - expect).abs() / expect < 1e-3,
            "{} vs {expect}",
            adia.peak().into_base()
        );
        // Edge node temperature equals the interior.
        let conv = solve_poisson_with_edges(
            spec,
            &q,
            k,
            th,
            hc,
            EdgeBoundaries::uniform(EdgeBoundary::Convective(hc)),
            100000,
        );
        assert!(conv.peak().into_base() > b);
        assert!(conv.peak().into_base() <= adia.peak().into_base() * (1.0 + 1e-9));
    }
}
