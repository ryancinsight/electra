//! Multi-layer anisotropic 3D steady-state thermal solver built on [`electra_network::sweep`]
//! and [`proteus::ConstitutiveLaw`] (`proteus::TemperatureLaw`).
//!
//! Models an `nx x ny x nz` 3D stackup (PCB, IC package, MEMS die, or cryogenic cold-finger
//! assembly) where each layer `l` has:
//! - Thickness `t_l` (`Length`),
//! - Distinct in-plane conductivity `k_{xy,l}` and through-plane conductivity `k_{z,l}`
//!   (`ThermalConductivity`), capturing orthotropic copper-pour / FR-4 / SiO2 / AlN laminates,
//! - Optional local thermal-via vertical conductance enhancement,
//! - Top and bottom convective boundary conditions (`HeatTransferCoefficient`) and/or fixed
//!   temperature-rise Dirichlet anchors (heat sinks / cold plates).
//!
//! All branch conductances, node temperatures, and heat sources use Aequitas SI quantities
//! (`ThermalConductance`, `TemperatureDifference`, `Power`) enforced statically by
//! [`electra_network::sweep`].
use super::{HeatTransferCoefficient, ThermalConductance};
use aequitas::systems::si::dimensions::Power as PowerDim;
use aequitas::systems::si::quantities::{
    Length, Power, TemperatureDifference, ThermalConductivity, ThermodynamicTemperature,
};
use electra_board::geom::GridSpec;
use electra_network::{Branch, RelaxationRow, SolveOptions, solve as solve_network_cg, sweep};
use proteus::{ConstitutiveLaw, TemperatureLaw, ThermophysicalResponseSet};

/// One layer in a 3D anisotropic thermal stackup (ordered bottom `z = 0` to top `z = nz - 1`).
#[derive(Clone, Copy, Debug)]
pub struct ThermalLayer {
    /// Layer thickness `t_l`.
    pub thickness: Length,
    /// In-plane (`x`, `y`) thermal conductivity `k_{xy,l}`.
    pub k_in_plane: ThermalConductivity,
    /// Through-plane (`z`) thermal conductivity `k_{z,l}`.
    pub k_through_plane: ThermalConductivity,
}

/// 3D steady-state thermal stackup specification.
#[derive(Clone, Debug)]
pub struct MultilayerThermalSpec {
    /// In-plane grid geometry `(nx, ny, pitch)`.
    pub grid: GridSpec,
    /// Stackup layers ordered bottom (`0`) to top (`layers.len() - 1`).
    pub layers: Vec<ThermalLayer>,
    /// Ambient reference temperature `T_amb`.
    pub ambient: ThermodynamicTemperature,
    /// Bottom-surface convective heat transfer coefficient `h_bot` (to ambient `delta_T = 0`).
    pub h_bottom: HeatTransferCoefficient,
    /// Top-surface convective heat transfer coefficient `h_top` (to ambient `delta_T = 0`).
    pub h_top: HeatTransferCoefficient,
    /// Whether the four lateral perimeter edges are held at `delta_T = 0` (Dirichlet) or adiabatic (`false`).
    pub edge_dirichlet: bool,
    /// Convective coefficient on the four lateral perimeter edges (Robin,
    /// `−k ∂T/∂n = h_edge ΔT`), applied only when `edge_dirichlet` is `false`. `None` keeps the
    /// edges adiabatic. Edge faces use the voxel's lateral area `pitch × layer thickness`.
    pub edge_convection: Option<HeatTransferCoefficient>,
}

/// Solved 3D temperature-rise field above ambient (`delta_T(iz, iy, ix)`).
#[derive(Clone, Debug, PartialEq)]
pub struct ThermalField3D {
    /// In-plane grid specification.
    pub grid: GridSpec,
    /// Number of vertical stackup layers `nz`.
    pub nz: usize,
    /// Flattened `(iz * ny + iy) * nx + ix` temperature rise above ambient.
    pub temp_rise: Vec<TemperatureDifference>,
    /// Ambient reference temperature `T_amb`.
    pub ambient: ThermodynamicTemperature,
}

impl ThermalField3D {
    /// Temperature rise at voxel `(ix, iy, iz)`.
    #[must_use]
    pub fn at(&self, ix: usize, iy: usize, iz: usize) -> Option<TemperatureDifference> {
        if ix >= self.grid.nx || iy >= self.grid.ny || iz >= self.nz {
            return None;
        }
        self.temp_rise
            .get((iz * self.grid.ny + iy) * self.grid.nx + ix)
            .copied()
    }

    /// Absolute thermodynamic temperature at voxel `(ix, iy, iz)`.
    #[must_use]
    pub fn absolute_at(&self, ix: usize, iy: usize, iz: usize) -> Option<ThermodynamicTemperature> {
        let dt = self.at(ix, iy, iz)?;
        Some(ThermodynamicTemperature::from_base(
            self.ambient.into_base() + dt.into_base(),
        ))
    }

    /// Peak temperature rise across the entire 3D stackup.
    #[must_use]
    pub fn peak(&self) -> TemperatureDifference {
        let max_k = self
            .temp_rise
            .iter()
            .map(|t| t.into_base())
            .fold(0.0_f64, f64::max);
        TemperatureDifference::from_base(max_k)
    }

    /// Peak temperature rise on a single layer `iz`.
    #[must_use]
    pub fn layer_peak(&self, iz: usize) -> TemperatureDifference {
        if iz >= self.nz {
            return TemperatureDifference::default();
        }
        let plane = self.grid.nx * self.grid.ny;
        let start = iz * plane;
        let max_k = self.temp_rise[start..start + plane]
            .iter()
            .map(|t| t.into_base())
            .fold(0.0_f64, f64::max);
        TemperatureDifference::from_base(max_k)
    }
}

/// Optional vertical thermal-via conductance enhancement connecting layer `iz` to `iz + 1`
/// at cell `(ix, iy)`.
#[derive(Clone, Copy, Debug)]
pub struct ThermalViaColumn {
    /// In-plane grid X index.
    pub ix: usize,
    /// In-plane grid Y index.
    pub iy: usize,
    /// Lower layer index `iz`.
    pub lower_layer: usize,
    /// Extra vertical thermal conductance `G_via` (`W/K`) placed in parallel with layer conduction.
    pub conductance: ThermalConductance,
}

/// Solve linear 3D anisotropic steady-state heat conduction over `spec` using
/// [`electra_network::sweep`].
///
/// - `heat_sources`: power injected into each voxel `(iz * ny + iy) * nx + ix` (`W`).
/// - `vias`: optional vertical thermal-via conductances between adjacent layers.
/// - `fixed_anchors`: optional `(voxel_index, prescribed_temp_rise)` Dirichlet heat sinks.
/// - `iters`: Gauss–Seidel relaxation sweeps.
#[must_use]
pub fn solve_multilayer_3d(
    spec: &MultilayerThermalSpec,
    heat_sources: &[Power],
    vias: &[ThermalViaColumn],
    fixed_anchors: &[(usize, TemperatureDifference)],
    iters: usize,
) -> ThermalField3D {
    let nx = spec.grid.nx;
    let ny = spec.grid.ny;
    let nz = spec.layers.len();
    let n_total = nx * ny * nz;
    if n_total == 0 {
        return ThermalField3D {
            grid: spec.grid,
            nz,
            temp_rise: Vec::new(),
            ambient: spec.ambient,
        };
    }

    let h = spec.grid.pitch.length().into_base();
    let cell_area = h * h;
    let idx = |ix: usize, iy: usize, iz: usize| (iz * ny + iy) * nx + ix;

    type NetworkTemp = <Power as std::ops::Div<ThermalConductance>>::Output;
    let mut is_fixed = vec![false; n_total];
    let mut temp = vec![NetworkTemp::default(); n_total];
    if spec.edge_dirichlet {
        for iz in 0..nz {
            for iy in 0..ny {
                for ix in 0..nx {
                    if ix == 0 || ix + 1 == nx || iy == 0 || iy + 1 == ny {
                        let node = idx(ix, iy, iz);
                        is_fixed[node] = true;
                        temp[node] = NetworkTemp::default();
                    }
                }
            }
        }
    }
    // Explicit caller anchors take precedence over default edge Dirichlet boundary conditions.
    for &(node, val) in fixed_anchors {
        if node < n_total {
            is_fixed[node] = true;
            temp[node] = NetworkTemp::from_base(val.into_base());
        }
    }

    // Build adjacency lists (up to 6 cardinal 3D neighbors per voxel) + ambient convection diagonal.
    let mut neigh_nodes: Vec<Vec<usize>> = vec![Vec::with_capacity(6); n_total];
    let mut neigh_conds: Vec<Vec<ThermalConductance>> = vec![Vec::with_capacity(6); n_total];
    let mut diag = vec![ThermalConductance::default(); n_total];

    let mut add_link = |a: usize, b: usize, g_wk: f64| {
        if !(g_wk.is_finite() && g_wk > 0.0) {
            return;
        }
        let g = ThermalConductance::from_base(g_wk);
        neigh_nodes[a].push(b);
        neigh_conds[a].push(g);
        diag[a] += g;
        neigh_nodes[b].push(a);
        neigh_conds[b].push(g);
        diag[b] += g;
    };

    // 1. In-plane anisotropic conductance: G_xy = k_xy * (h * t_l) / h = k_xy * t_l.
    for (iz, layer) in spec.layers.iter().enumerate() {
        let g_xy = layer.k_in_plane.into_base() * layer.thickness.into_base();
        for iy in 0..ny {
            for ix in 0..nx {
                let a = idx(ix, iy, iz);
                if ix + 1 < nx {
                    add_link(a, idx(ix + 1, iy, iz), g_xy);
                }
                if iy + 1 < ny {
                    add_link(a, idx(ix, iy + 1, iz), g_xy);
                }
            }
        }
    }

    // 2. Through-plane conductance between layer centers iz and iz + 1:
    //    R_z = (t_iz / 2) / (k_{z,iz} * A) + (t_{iz+1} / 2) / (k_{z,iz+1} * A), G_z = 1 / R_z.
    for iz in 0..nz.saturating_sub(1) {
        let l0 = spec.layers[iz];
        let l1 = spec.layers[iz + 1];
        let r0 = 0.5 * l0.thickness.into_base() / (l0.k_through_plane.into_base() * cell_area);
        let r1 = 0.5 * l1.thickness.into_base() / (l1.k_through_plane.into_base() * cell_area);
        let g_z = if (r0 + r1).is_finite() && (r0 + r1) > 0.0 {
            (r0 + r1).recip()
        } else {
            0.0
        };
        for iy in 0..ny {
            for ix in 0..nx {
                add_link(idx(ix, iy, iz), idx(ix, iy, iz + 1), g_z);
            }
        }
    }

    // 3. Optional thermal vias in parallel between adjacent layers.
    for via in vias {
        if via.ix < nx && via.iy < ny && via.lower_layer < nz.saturating_sub(1) {
            add_link(
                idx(via.ix, via.iy, via.lower_layer),
                idx(via.ix, via.iy, via.lower_layer + 1),
                via.conductance.into_base(),
            );
        }
    }

    // 4. Top and bottom convective boundary conductance to ambient (delta_T = 0):
    //    Series half-layer conduction + surface convection: R = t/(2 k_z A) + 1/(h_conv A).
    let hb = spec.h_bottom.into_base();
    if hb.is_finite() && hb > 0.0 {
        let l_bot = spec.layers[0];
        let r_half =
            0.5 * l_bot.thickness.into_base() / (l_bot.k_through_plane.into_base() * cell_area);
        let r_conv = 1.0 / (hb * cell_area);
        let g_bot = ThermalConductance::from_base((r_half + r_conv).recip());
        for iy in 0..ny {
            for ix in 0..nx {
                diag[idx(ix, iy, 0)] += g_bot;
            }
        }
    }
    let ht = spec.h_top.into_base();
    if ht.is_finite() && ht > 0.0 {
        let l_top = spec.layers[nz - 1];
        let r_half =
            0.5 * l_top.thickness.into_base() / (l_top.k_through_plane.into_base() * cell_area);
        let r_conv = 1.0 / (ht * cell_area);
        let g_top = ThermalConductance::from_base((r_half + r_conv).recip());
        for iy in 0..ny {
            for ix in 0..nx {
                diag[idx(ix, iy, nz - 1)] += g_top;
            }
        }
    }

    // 4b. Lateral edge convection to ambient when edges are not Dirichlet.
    if !spec.edge_dirichlet
        && let Some(he) = spec.edge_convection
    {
        let he = he.into_base();
        if he.is_finite() && he > 0.0 {
            for (iz, layer) in spec.layers.iter().enumerate() {
                let face = h * layer.thickness.into_base();
                for iy in 0..ny {
                    for ix in 0..nx {
                        let sides = usize::from(ix == 0) + usize::from(ix + 1 == nx);
                        let sides_y = usize::from(iy == 0) + usize::from(iy + 1 == ny);
                        let count = sides + sides_y;
                        if count > 0 {
                            diag[idx(ix, iy, iz)] +=
                                ThermalConductance::from_base(he * face * count as f64);
                        }
                    }
                }
            }
        }
    }

    // 5. Run typed conservative relaxation via `electra_network::sweep`.
    for _ in 0..iters {
        let rows = (0..n_total)
            .filter(|&i| !is_fixed[i] && diag[i].into_base() > 0.0)
            .map(|i| RelaxationRow {
                node: i,
                diagonal: diag[i],
                source: heat_sources.get(i).copied().unwrap_or_default(),
                neighbours: neigh_nodes[i]
                    .iter()
                    .copied()
                    .zip(neigh_conds[i].iter().copied()),
            });
        sweep(&mut temp, rows);
    }

    ThermalField3D {
        grid: spec.grid,
        nz,
        temp_rise: temp
            .into_iter()
            .map(|t| TemperatureDifference::from_base(t.into_base()))
            .collect(),
        ambient: spec.ambient,
    }
}

/// Solve linear 3D anisotropic steady-state heat conduction using preconditioned Conjugate
/// Gradient via [`electra_network::solve`], achieving rapid `O(sqrt(kappa))` convergence even
/// on extreme copper/FR-4 anisotropy (`k_xy / k_z >= 10^3`).
pub fn solve_multilayer_3d_cg(
    spec: &MultilayerThermalSpec,
    heat_sources: &[Power],
    vias: &[ThermalViaColumn],
    fixed_anchors: &[(usize, TemperatureDifference)],
    options: SolveOptions<PowerDim>,
) -> Result<ThermalField3D, electra_network::Error<PowerDim>> {
    let nx = spec.grid.nx;
    let ny = spec.grid.ny;
    let nz = spec.layers.len();
    let n_total = nx * ny * nz;
    if n_total == 0 {
        return Ok(ThermalField3D {
            grid: spec.grid,
            nz,
            temp_rise: Vec::new(),
            ambient: spec.ambient,
        });
    }

    type NetworkTemp = <Power as std::ops::Div<ThermalConductance>>::Output;
    let h = spec.grid.pitch.length().into_base();
    let cell_area = h * h;
    let idx = |ix: usize, iy: usize, iz: usize| (iz * ny + iy) * nx + ix;

    // Node `n_total` is the ambient reference sink (delta_T = 0) for top/bottom convection.
    let amb_node = n_total;
    let mut fixed: Vec<Option<NetworkTemp>> = vec![None; n_total + 1];
    fixed[amb_node] = Some(NetworkTemp::default());
    if spec.edge_dirichlet {
        for iz in 0..nz {
            for iy in 0..ny {
                for ix in 0..nx {
                    if ix == 0 || ix + 1 == nx || iy == 0 || iy + 1 == ny {
                        fixed[idx(ix, iy, iz)] = Some(NetworkTemp::default());
                    }
                }
            }
        }
    }
    for &(node, val) in fixed_anchors {
        if node < n_total {
            fixed[node] = Some(NetworkTemp::from_base(val.into_base()));
        }
    }

    let mut injections = vec![Power::default(); n_total + 1];
    for (i, &p) in heat_sources.iter().take(n_total).enumerate() {
        injections[i] = p;
    }

    let mut branches = Vec::with_capacity(4 * n_total);
    let mut push_branch = |from: usize, to: usize, g_wk: f64| {
        if g_wk.is_finite() && g_wk > 0.0 {
            branches.push(Branch {
                from,
                to,
                conductance: ThermalConductance::from_base(g_wk),
            });
        }
    };

    for (iz, layer) in spec.layers.iter().enumerate() {
        let g_xy = layer.k_in_plane.into_base() * layer.thickness.into_base();
        for iy in 0..ny {
            for ix in 0..nx {
                let a = idx(ix, iy, iz);
                if ix + 1 < nx {
                    push_branch(a, idx(ix + 1, iy, iz), g_xy);
                }
                if iy + 1 < ny {
                    push_branch(a, idx(ix, iy + 1, iz), g_xy);
                }
            }
        }
    }
    for iz in 0..nz.saturating_sub(1) {
        let l0 = spec.layers[iz];
        let l1 = spec.layers[iz + 1];
        let r0 = 0.5 * l0.thickness.into_base() / (l0.k_through_plane.into_base() * cell_area);
        let r1 = 0.5 * l1.thickness.into_base() / (l1.k_through_plane.into_base() * cell_area);
        if (r0 + r1).is_finite() && (r0 + r1) > 0.0 {
            let g_z = (r0 + r1).recip();
            for iy in 0..ny {
                for ix in 0..nx {
                    push_branch(idx(ix, iy, iz), idx(ix, iy, iz + 1), g_z);
                }
            }
        }
    }
    for via in vias {
        if via.ix < nx && via.iy < ny && via.lower_layer < nz.saturating_sub(1) {
            push_branch(
                idx(via.ix, via.iy, via.lower_layer),
                idx(via.ix, via.iy, via.lower_layer + 1),
                via.conductance.into_base(),
            );
        }
    }
    let hb = spec.h_bottom.into_base();
    if hb.is_finite() && hb > 0.0 {
        let l_bot = spec.layers[0];
        let r_half =
            0.5 * l_bot.thickness.into_base() / (l_bot.k_through_plane.into_base() * cell_area);
        let r_conv = 1.0 / (hb * cell_area);
        let g_bot = (r_half + r_conv).recip();
        for iy in 0..ny {
            for ix in 0..nx {
                push_branch(idx(ix, iy, 0), amb_node, g_bot);
            }
        }
    }
    let ht = spec.h_top.into_base();
    if ht.is_finite() && ht > 0.0 {
        let l_top = spec.layers[nz - 1];
        let r_half =
            0.5 * l_top.thickness.into_base() / (l_top.k_through_plane.into_base() * cell_area);
        let r_conv = 1.0 / (ht * cell_area);
        let g_top = (r_half + r_conv).recip();
        for iy in 0..ny {
            for ix in 0..nx {
                push_branch(idx(ix, iy, nz - 1), amb_node, g_top);
            }
        }
    }

    // Lateral edge convection to ambient when edges are not Dirichlet.
    if !spec.edge_dirichlet
        && let Some(he) = spec.edge_convection
    {
        let he = he.into_base();
        if he.is_finite() && he > 0.0 {
            for (iz, layer) in spec.layers.iter().enumerate() {
                let face = h * layer.thickness.into_base();
                for iy in 0..ny {
                    for ix in 0..nx {
                        let count = usize::from(ix == 0)
                            + usize::from(ix + 1 == nx)
                            + usize::from(iy == 0)
                            + usize::from(iy + 1 == ny);
                        if count > 0 {
                            push_branch(idx(ix, iy, iz), amb_node, he * face * count as f64);
                        }
                    }
                }
            }
        }
    }

    let op = solve_network_cg(&fixed, &injections, &branches, options)?;
    Ok(ThermalField3D {
        grid: spec.grid,
        nz,
        temp_rise: op
            .potentials
            .into_iter()
            .take(n_total)
            .map(|t| TemperatureDifference::from_base(t.into_base()))
            .collect(),
        ambient: spec.ambient,
    })
}

/// Nonlinear temperature-dependent 3D anisotropic thermal solver driven by a slice of
/// Proteus [`TemperatureLaw`] constitutive laws (one per layer), with each layer's anisotropy
/// ratio `k_z / k_xy` preserved while `k(T)` updates via Picard fixed-point iteration.
///
/// Monomorphized over `R: ThermophysicalResponseSet<f64>` (zero dynamic dispatch).
pub fn solve_multilayer_3d_with_law<R: ThermophysicalResponseSet<f64>>(
    spec: &MultilayerThermalSpec,
    layer_laws: &[TemperatureLaw<f64, R>],
    heat_sources: &[Power],
    vias: &[ThermalViaColumn],
    fixed_anchors: &[(usize, TemperatureDifference)],
    outer_iters: usize,
    inner_sweeps: usize,
) -> Result<ThermalField3D, proteus::TemperatureLawError<f64>> {
    let mut current_spec = spec.clone();
    let nz = spec.layers.len();
    let anisotropy: Vec<f64> = spec
        .layers
        .iter()
        .map(|l| l.k_through_plane.into_base() / l.k_in_plane.into_base().max(1e-12))
        .collect();

    let mut field = solve_multilayer_3d(
        &current_spec,
        heat_sources,
        vias,
        fixed_anchors,
        inner_sweeps,
    );
    let plane = spec.grid.nx * spec.grid.ny;
    if plane == 0 {
        return Ok(field);
    }

    for _ in 0..outer_iters {
        let mut max_rel_change = 0.0_f64;
        for iz in 0..nz.min(layer_laws.len()) {
            // Evaluate layer mean temperature T_mean = T_amb + mean(delta_T_layer).
            let start = iz * plane;
            let mean_dt: f64 = field.temp_rise[start..start + plane]
                .iter()
                .map(|t| t.into_base())
                .sum::<f64>()
                / (plane as f64);
            let t_eval = ThermodynamicTemperature::from_base(spec.ambient.into_base() + mean_dt);
            let props = layer_laws[iz].properties(&t_eval)?;
            let k_new = props.thermal_conductivity().into_quantity();
            let k_old = current_spec.layers[iz].k_in_plane.into_base();
            let rel = (k_new.into_base() - k_old).abs() / k_old.max(1e-12);
            max_rel_change = max_rel_change.max(rel);
            current_spec.layers[iz].k_in_plane = k_new;
            current_spec.layers[iz].k_through_plane =
                ThermalConductivity::from_base(k_new.into_base() * anisotropy[iz]);
        }
        field = solve_multilayer_3d(
            &current_spec,
            heat_sources,
            vias,
            fixed_anchors,
            inner_sweeps,
        );
        if max_rel_change < 1e-5 {
            break;
        }
    }
    Ok(field)
}
