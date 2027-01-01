//! Adjoint AC/DC/HB component sizing optimizer and multi-objective Pareto optimization
//! backed by [`tyche_core`].
//!
//! - **Exact adjoint sensitivities** (`adjoint_dc_sensitivities`,
//!   `adjoint_ac_sensitivities`): computes exact gradients `dV_out_dc / dR_k`,
//!   `dV_out(jw) / dR_k`, `dV_out(jw) / dC_k`, and `dV_out(jw) / dL_k` across
//!   arbitrarily many parameters `K` using **one** transposed sparse MNA solve per operating point
//!   or frequency (`(G + j w C)^T lambda = e_out`, `dV_out / dY_k = -(lambda_a - lambda_b) * (V_a - V_b)`).
//! - **Projected gradient component sizing optimizer** (`optimize_sizing`): box-constrained
//!   Barzilai–Borwein gradient descent with Armijo backtracking line search for DC, AC, and
//!   Harmonic Balance (THD / fundamental gain) component sizing objectives.
//! - **Multi-objective Pareto optimizer** (`pareto_optimize`): deterministic NSGA-II–style
//!   multi-objective optimizer initialized via [`tyche_core::LatinHypercube`] over a validated
//!   [`tyche_core::ParameterSpace`] and driven by [`tyche_core::SplitMix64`] for reproducible
//!   Pareto fronts (e.g., power vs bandwidth vs noise).
//! - **Single-component & component-group optimization** ([`component_group`]): IEC 60063
//!   E-series snapping, catalog technology ranking, constrained mixed-variable NSGA-II
//!   Pareto co-optimization (Deb's dominance), and canonical optimizers for power stages,
//!   analog front-ends, RF matching stages, and mixed-technology PDN capacitor banks.
pub mod compensator;
pub mod component_group;
pub use compensator::*;
pub use component_group::*;

use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::nonlinear::{AcExcitation, NonlinearError, SmallSignal};
use crate::{Element, Frequency};
use electra_ac::Complex64;
use std::error::Error;
use std::f64::consts::TAU;
use std::fmt;
use std::num::NonZeroU32;
use tyche_core::{
    Counter, Design, LatinHypercube, Parameter, ParameterSpace, Seed, SplitMix64, UserDomain,
};

const PARETO_EVO_DOMAIN: u64 = u64::from_le_bytes(*b"elpareto");
type ParetoStream = Counter<UserDomain<PARETO_EVO_DOMAIN>, SplitMix64>;

/// Failure during circuit sensitivity analysis or optimization.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum OptimizeError {
    /// Invalid bounds, empty design space, unknown node, or invalid options.
    InvalidSpec(String),
    /// Underlying circuit solve failed during evaluation.
    Circuit(String),
}

impl From<NonlinearError> for OptimizeError {
    fn from(e: NonlinearError) -> Self {
        Self::Circuit(e.to_string())
    }
}

impl fmt::Display for OptimizeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidSpec(s) => write!(f, "invalid optimization specification: {s}"),
            Self::Circuit(s) => write!(f, "circuit evaluation error: {s}"),
        }
    }
}

impl Error for OptimizeError {}

/// Exact adjoint sensitivity of a node voltage (DC or AC) with respect to one linear part.
#[derive(Clone, Debug)]
pub struct AdjointPartSensitivity {
    /// SPICE part name (e.g. `"R1"`, `"C1"`, `"L1"`).
    pub part_name: String,
    /// Complex derivative `dV_out / d(value)` where `value` is `R` (Ω), `C` (F), or `L` (H).
    pub dv_dvalue: Complex64,
    /// Real derivative `d|V_out| / d(value)` (for DC real signals, `sign(V_out) * dV_out / d(value)` when `V_out != 0`).
    pub dmag_dvalue: f64,
}

/// Compute exact adjoint DC operating-point sensitivities with respect to **every** linear
/// resistor `R_k` (`dV_out / dR_k`) and **every** active [`crate::semiconductor::EkvMosfet`]
/// or Level-1 [`crate::semiconductor::Mosfet`] transconductance gain `beta_k`
/// (`dV_out / d(beta_k) = -(lambda_D - lambda_S) * I_D / beta_k`) in a linear or nonlinear
/// [`SmallSignal`] circuit using **a single transposed sparse DC Jacobian solve**
/// `J_dc^T lambda = e_{out_p} - e_{out_n}`.
pub fn adjoint_dc_sensitivities(
    small_signal: &SmallSignal<'_, '_>,
    output_positive: &str,
    output_negative: Option<&str>,
) -> Result<Vec<AdjointPartSensitivity>, OptimizeError> {
    let circuit = small_signal.net.linear();
    let find_node = |name: &str| -> Result<usize, OptimizeError> {
        if name == "0" || name.eq_ignore_ascii_case("gnd") {
            return Ok(0);
        }
        circuit
            .names
            .iter()
            .position(|n| n.eq_ignore_ascii_case(name))
            .ok_or_else(|| OptimizeError::InvalidSpec(format!("unknown node `{name}`")))
    };
    let out_p = find_node(output_positive)?;
    let out_n = match output_negative {
        Some(n) => find_node(n)?,
        None => 0,
    };

    // Transposed DC Jacobian solve (omega = 0): J_dc^T lambda = e_{out_p} - e_{out_n}.
    let order = small_signal.units[0].len();
    let dim = order - 1;
    let mut pattern = Pattern::new(dim, |add| {
        for st in &small_signal.stamps {
            add(st.column as usize - 1, st.row as usize - 1);
        }
    })
    .map_err(|e| OptimizeError::Circuit(format!("{e:?}")))?;
    for st in &small_signal.stamps {
        pattern.add(st.steady);
    }
    let mut rhs = vec![0.0; dim];
    if out_p != 0 {
        rhs[out_p - 1] += 1.0 / small_signal.units[0][out_p];
    }
    if out_n != 0 {
        rhs[out_n - 1] -= 1.0 / small_signal.units[0][out_n];
    }
    let mut factor = Replay::new(&pattern).map_err(|e| OptimizeError::Circuit(format!("{e:?}")))?;
    let mut w = vec![0.0; dim];
    factor.solve(&rhs, &mut w);

    let mut lambda = vec![0.0; order];
    for r in 1..order {
        lambda[r] = w[r - 1] / small_signal.units[1][r];
    }

    let dc_pt = small_signal.dc();
    let v_dc = |node: usize| -> f64 {
        if node == 0 {
            0.0
        } else {
            dc_pt
                .voltage(circuit.names.get(node))
                .map_or(0.0, |v| v.into_base())
        }
    };

    let v_out = v_dc(out_p) - v_dc(out_n);
    let dmag = |dv: f64| -> f64 { if v_out < 0.0 { -dv } else { dv } };

    let mut out = Vec::new();
    for (idx, part) in circuit.parts.iter().enumerate() {
        let name = circuit.part_names.get(idx);
        if name.is_empty() || name.ends_with("#load") {
            continue;
        }
        if let Element::Resistor { branch } = part.element {
            let g = circuit.branches[branch].conductance.into_base();
            let v_ab = v_dc(part.positive) - v_dc(part.negative);
            let lam_ab = lambda[part.positive] - lambda[part.negative];
            let dv_dr = lam_ab * v_ab * (g * g);
            out.push(AdjointPartSensitivity {
                part_name: name.to_owned(),
                dv_dvalue: Complex64::new(dv_dr, 0.0),
                dmag_dvalue: dmag(dv_dr),
            });
        }
    }
    for (name, drain, source, id, beta) in small_signal.mosfet_dc_beta_terms() {
        let lam_ds = lambda[drain] - lambda[source];
        let dv_dbeta = -lam_ds * (id / beta);
        out.push(AdjointPartSensitivity {
            part_name: name,
            dv_dvalue: Complex64::new(dv_dbeta, 0.0),
            dmag_dvalue: dmag(dv_dbeta),
        });
    }
    Ok(out)
}

/// Compute exact adjoint sensitivities of `V(out_pos) - V(out_neg)` with respect to **every**
/// linear resistor (`R`), capacitor (`C`), and inductor (`L`) in a [`SmallSignal`] circuit at
/// `frequency` using **a single transposed sparse LU solve** `(G + j w C)^T lambda = e_out`.
///
/// Exact Tellegen / adjoint reciprocity formulas (for branch `(a, b)` carrying phasor voltage `V_ab`):
/// - Resistor `R` (`Y = 1/R`): `dV_out / dR = +(lambda_a - lambda_b) * V_ab / R^2`
/// - Capacitor `C` (`Y = j w C`): `dV_out / dC = -j w * (lambda_a - lambda_b) * V_ab`
/// - Inductor `L` (`Z = j w L`, branch current `I_L`): `dV_out / dL = +j w * lambda_branch * I_L`.
pub fn adjoint_ac_sensitivities(
    small_signal: &SmallSignal<'_, '_>,
    excitation_source: &str,
    excitation: AcExcitation,
    frequency: Frequency,
    output_positive: &str,
    output_negative: Option<&str>,
) -> Result<Vec<AdjointPartSensitivity>, OptimizeError> {
    let f_hz = frequency.into_base();
    if !(f_hz.is_finite() && f_hz >= 0.0) {
        return Err(OptimizeError::InvalidSpec(
            "frequency must be finite and >= 0".into(),
        ));
    }
    let omega = TAU * f_hz;

    // 1. Forward solve at `frequency` to obtain all node phasor voltages and branch currents.
    let sol = small_signal
        .solve_with_single_source(excitation_source, excitation, frequency)
        .map_err(OptimizeError::from)?;

    let circuit = small_signal.net.linear();
    let find_node = |name: &str| -> Result<usize, OptimizeError> {
        if name == "0" || name.eq_ignore_ascii_case("gnd") {
            return Ok(0);
        }
        circuit
            .names
            .iter()
            .position(|n| n.eq_ignore_ascii_case(name))
            .ok_or_else(|| OptimizeError::InvalidSpec(format!("unknown node `{name}`")))
    };
    let out_p = find_node(output_positive)?;
    let out_n = match output_negative {
        Some(n) => find_node(n)?,
        None => 0,
    };

    // 2. Single transposed sparse solve: (G + j w C)^T lambda = e_{out_p} - e_{out_n}.
    let order = small_signal.units[0].len();
    let dim = 2 * (order - 1);
    let mut pattern = Pattern::new(dim, |add| {
        for st in &small_signal.stamps {
            let r = 2 * (st.column as usize - 1);
            let c = 2 * (st.row as usize - 1);
            for (i, j) in [(0, 0), (1, 1), (0, 1), (1, 0)] {
                add(r + i, c + j);
            }
        }
    })
    .map_err(|e| OptimizeError::Circuit(format!("{e:?}")))?;

    for st in &small_signal.stamps {
        let moving = omega * st.moving;
        // Transposed real-block representation of (G + j w C)^T:
        // Forward block for entry (r, c) is [[G, -wC], [wC, G]];
        // Transposed system swaps (r, c) AND keeps [[G, -wC], [wC, G]] for complex transpose A^T!
        for val in [st.steady, st.steady, -moving, moving] {
            pattern.add(val);
        }
    }
    let mut rhs = vec![0.0; dim];
    if out_p != 0 {
        rhs[2 * out_p - 2] += 1.0 / small_signal.units[0][out_p];
    }
    if out_n != 0 {
        rhs[2 * out_n - 2] -= 1.0 / small_signal.units[0][out_n];
    }
    let mut factor = Replay::new(&pattern).map_err(|e| OptimizeError::Circuit(format!("{e:?}")))?;
    let mut w = vec![0.0; dim];
    factor.solve(&rhs, &mut w);

    // Unscale adjoint vector: lambda_phys[row] = w[row] / units[1][row].
    let mut lambda = vec![Complex64::new(0.0, 0.0); order];
    for r in 1..order {
        let inv = 1.0 / small_signal.units[1][r];
        lambda[r] = Complex64::new(w[2 * r - 2] * inv, w[2 * r - 1] * inv);
    }

    // Forward node voltages (indexed by node id) and output phasor directly from `sol`.
    let v_out = sol[out_p] - sol[out_n];
    let v_out_mag = v_out.norm();

    // 3. Evaluate exact inner-product sensitivity for every linear R, C, L part in O(1) each!
    let mut out = Vec::new();
    for (idx, part) in circuit.parts.iter().enumerate() {
        let name = circuit.part_names.get(idx);
        if name.is_empty() || name.ends_with("#load") {
            continue;
        }
        let v_ab = sol[part.positive] - sol[part.negative];
        let lam_ab = lambda[part.positive] - lambda[part.negative];
        let dv = match part.element {
            Element::Resistor { branch } => {
                let g = circuit.branches[branch].conductance.into_base();
                // dY/dR = -1/R^2 = -g^2 => dV_out/dR = -lam_ab * (-g^2) * v_ab = +g^2 * lam_ab * v_ab.
                lam_ab * v_ab * (g * g)
            }
            Element::Capacitor { .. } => {
                // dY/dC = j w => dV_out/dC = -j w * lam_ab * v_ab.
                -Complex64::new(0.0, omega) * lam_ab * v_ab
            }
            Element::Inductor { .. } => {
                // Branch equation: V_a - V_b - j w L * I_L = 0 => d(row_branch)/dL = -j w * I_L.
                // Adjoint: dV_out/dL = -lambda_branch * (-j w * I_L) = +j w * lambda_branch * I_L.
                if let Some(br) = small_signal.branches[idx] {
                    let i_l = sol[small_signal.nodes + br];
                    let lam_br = lambda[small_signal.nodes + br];
                    // Mutual inductances follow the square root of this inductance.
                    let shared =
                        circuit
                            .shared(idx)
                            .filter_map(|(other, numerator, denominator)| {
                                let at = small_signal.nodes + small_signal.branches[other]?;
                                let pair = lam_br * sol[at] + lambda[at] * i_l;
                                let term = (pair * numerator) / denominator;
                                if term.re.is_finite() && term.im.is_finite() {
                                    Some(term)
                                } else {
                                    Some(pair * (numerator / denominator))
                                }
                            });
                    Complex64::new(0.0, omega) * shared.fold(lam_br * i_l, |sum, x| sum + x)
                } else {
                    continue;
                }
            }
            _ => continue,
        };
        let dmag = if v_out_mag > 0.0 {
            (v_out.conj() * dv).re / v_out_mag
        } else {
            dv.re
        };
        out.push(AdjointPartSensitivity {
            part_name: name.to_owned(),
            dv_dvalue: dv,
            dmag_dvalue: dmag,
        });
    }

    Ok(out)
}

/// Box-constrained design parameter for gradient-based sizing or Pareto optimization.
#[derive(Clone, Debug)]
pub struct DesignVariable {
    /// Parameter name (e.g. `"R1"`, `"C_load"`, `"W_m1"`).
    pub name: String,
    /// Lower bound (finite, `< upper`).
    pub lower: f64,
    /// Upper bound (finite, `> lower`).
    pub upper: f64,
}

/// Configuration for [`optimize_sizing`].
#[derive(Clone, Copy, Debug)]
pub struct SizingOptions {
    /// Maximum projected gradient iterations.
    pub max_iterations: usize,
    /// Stopping tolerance on projected gradient norm.
    pub grad_tolerance: f64,
    /// Relative step size for finite-difference gradients when using [`optimize_sizing_fd`].
    pub fd_rel_step: f64,
}

impl Default for SizingOptions {
    fn default() -> Self {
        Self {
            max_iterations: 80,
            grad_tolerance: 1e-8,
            fd_rel_step: 1e-5,
        }
    }
}

/// Result of single-objective box-constrained component sizing optimization.
#[derive(Clone, Debug)]
pub struct SizingResult {
    /// Optimal parameter vector in original physical units.
    pub best_params: Vec<f64>,
    /// Final objective value.
    pub best_objective: f64,
    /// Number of optimization iterations performed.
    pub iterations: usize,
    /// Projected gradient L2 norm at termination.
    pub final_grad_norm: f64,
}

/// Minimize a smooth scalar circuit objective `f(x)` with analytic/adjoint gradient `grad(x)`
/// over box constraints `[lower, upper]` using projected Barzilai–Borwein gradient descent with
/// Armijo backtracking line search (normalized internally to `[0, 1]^d` for scale invariance
/// across ohms, picofarads, and nanohenries!).
pub fn optimize_sizing<F>(
    vars: &[DesignVariable],
    initial: &[f64],
    options: SizingOptions,
    mut eval_value_and_grad: F,
) -> Result<SizingResult, OptimizeError>
where
    F: FnMut(&[f64]) -> Result<(f64, Vec<f64>), OptimizeError>,
{
    let d = vars.len();
    if d == 0 || initial.len() != d {
        return Err(OptimizeError::InvalidSpec(
            "variables must be non-empty and match initial length".into(),
        ));
    }
    let mut span = Vec::with_capacity(d);
    for v in vars {
        if !(v.lower.is_finite() && v.upper.is_finite() && v.upper > v.lower) {
            return Err(OptimizeError::InvalidSpec(format!(
                "invalid bounds for `{}`",
                v.name
            )));
        }
        span.push(v.upper - v.lower);
    }

    let to_norm = |x: &[f64]| -> Vec<f64> {
        x.iter()
            .enumerate()
            .map(|(i, &v)| ((v - vars[i].lower) / span[i]).clamp(0.0, 1.0))
            .collect()
    };
    let from_norm = |u: &[f64]| -> Vec<f64> {
        u.iter()
            .enumerate()
            .map(|(i, &ui)| vars[i].lower + ui.clamp(0.0, 1.0) * span[i])
            .collect()
    };

    if initial.iter().any(|v| !v.is_finite()) {
        return Err(OptimizeError::InvalidSpec(
            "initial parameter values must be finite".into(),
        ));
    }

    let mut u = to_norm(initial);
    let mut x = from_norm(&u);
    let (mut f_val, g_raw) = eval_value_and_grad(&x)?;
    if g_raw.len() != d {
        return Err(OptimizeError::InvalidSpec(
            "gradient dimension mismatch".into(),
        ));
    }
    if !f_val.is_finite() || g_raw.iter().any(|gi| !gi.is_finite()) {
        return Err(OptimizeError::InvalidSpec(
            "initial objective and gradient must be finite".into(),
        ));
    }
    let mut g: Vec<f64> = g_raw
        .iter()
        .enumerate()
        .map(|(i, &gi)| gi * span[i])
        .collect();

    let mut step = 1.0 / g.iter().map(|v| v * v).sum::<f64>().sqrt().max(1.0);
    let mut iters = 0usize;

    for iter in 0..options.max_iterations {
        iters = iter + 1;
        // Projected gradient norm: ||u - proj(u - g)||_2
        let pg_norm = u
            .iter()
            .zip(&g)
            .map(|(&ui, &gi)| {
                let d_i = ui - (ui - gi).clamp(0.0, 1.0);
                d_i * d_i
            })
            .sum::<f64>()
            .sqrt();
        if pg_norm <= options.grad_tolerance {
            return Ok(SizingResult {
                best_params: x,
                best_objective: f_val,
                iterations: iter,
                final_grad_norm: pg_norm,
            });
        }

        // Armijo backtracking along projected steepest-descent direction.
        let mut alpha = step;
        let mut accepted = None;
        for _ in 0..25 {
            let u_cand: Vec<f64> = u
                .iter()
                .zip(&g)
                .map(|(&ui, &gi)| (ui - alpha * gi).clamp(0.0, 1.0))
                .collect();
            let dir_dot: f64 = u_cand
                .iter()
                .zip(&u)
                .zip(&g)
                .map(|((&uc, &ui), &gi)| gi * (uc - ui))
                .sum();
            let x_cand = from_norm(&u_cand);
            if let Ok((f_cand, g_cand_raw)) = eval_value_and_grad(&x_cand) {
                if g_cand_raw.len() != d {
                    return Err(OptimizeError::InvalidSpec(
                        "gradient dimension mismatch".into(),
                    ));
                }
                if f_cand.is_finite()
                    && g_cand_raw.iter().all(|gi| gi.is_finite())
                    && f_cand <= f_val + 1e-4 * dir_dot
                {
                    let g_cand: Vec<f64> = g_cand_raw
                        .iter()
                        .enumerate()
                        .map(|(i, &gi)| gi * span[i])
                        .collect();
                    accepted = Some((u_cand, x_cand, f_cand, g_cand));
                    break;
                }
            }
            alpha *= 0.5;
        }

        let Some((u_next, x_next, f_next, g_next)) = accepted else {
            break;
        };

        // Barzilai-Borwein step size update for next iteration.
        let mut s_dot_s = 0.0;
        let mut s_dot_y = 0.0;
        for i in 0..d {
            let si = u_next[i] - u[i];
            let yi = g_next[i] - g[i];
            s_dot_s += si * si;
            s_dot_y += si * yi;
        }
        step = if s_dot_y > 1e-18 {
            (s_dot_s / s_dot_y).clamp(1e-6, 1e3)
        } else {
            (2.0 * alpha).min(1.0)
        };

        u = u_next;
        x = x_next;
        f_val = f_next;
        g = g_next;
    }

    let final_pg = u
        .iter()
        .zip(&g)
        .map(|(&ui, &gi)| {
            let d_i = ui - (ui - gi).clamp(0.0, 1.0);
            d_i * d_i
        })
        .sum::<f64>()
        .sqrt();
    Ok(SizingResult {
        best_params: x,
        best_objective: f_val,
        iterations: iters,
        final_grad_norm: final_pg,
    })
}

/// Convenience wrapper for [`optimize_sizing`] using central finite differences (e.g. for
/// Harmonic Balance THD / IM3 sizing objectives).
pub fn optimize_sizing_fd<F>(
    vars: &[DesignVariable],
    initial: &[f64],
    options: SizingOptions,
    mut eval_objective: F,
) -> Result<SizingResult, OptimizeError>
where
    F: FnMut(&[f64]) -> Result<f64, OptimizeError>,
{
    let rel = options.fd_rel_step.max(1e-8);
    optimize_sizing(vars, initial, options, |x| {
        let f0 = eval_objective(x)?;
        let mut grad = vec![0.0; x.len()];
        let mut work = x.to_vec();
        for i in 0..x.len() {
            let span = vars[i].upper - vars[i].lower;
            let h = (rel * span).min(0.1 * span);
            let x_up = (x[i] + h).min(vars[i].upper);
            let x_dn = (x[i] - h).max(vars[i].lower);
            let dx = x_up - x_dn;
            if dx <= 0.0 {
                continue;
            }
            work[i] = x_up;
            let f_up = eval_objective(&work)?;
            work[i] = x_dn;
            let f_dn = eval_objective(&work)?;
            work[i] = x[i];
            grad[i] = (f_up - f_dn) / dx;
        }
        Ok((f0, grad))
    })
}

/// Configuration for deterministic multi-objective Pareto optimization via [`tyche_core`].
#[derive(Clone, Copy, Debug)]
pub struct ParetoOptions {
    /// Population size (`>= 8`).
    pub population: usize,
    /// Number of evolutionary NSGA-II generations (`>= 1`).
    pub generations: usize,
    /// Deterministic PRNG seed passed to [`tyche_core::Seed`] and [`tyche_core::SplitMix64`].
    pub seed: u64,
    /// Mutation probability per variable in `[0, 1]`.
    pub mutation_prob: f64,
}

impl Default for ParetoOptions {
    fn default() -> Self {
        Self {
            population: 32,
            generations: 25,
            seed: 0xE1EC_7AA0,
            mutation_prob: 0.25,
        }
    }
}

/// One non-dominated solution on the Pareto front.
#[derive(Clone, Debug)]
pub struct ParetoCandidate {
    /// Design parameter vector in physical units.
    pub params: Vec<f64>,
    /// Minimized objective vector.
    pub objectives: Vec<f64>,
}

/// Multi-objective Pareto optimization result.
#[derive(Clone, Debug)]
pub struct ParetoFront {
    /// Rank-0 non-dominated Pareto-optimal designs (sorted by objective 0).
    pub front: Vec<ParetoCandidate>,
    /// Total objective evaluations executed.
    pub evaluations: usize,
}

/// Deterministic multi-objective minimization over `D` compile-time design parameters
/// returning the non-dominated Pareto front.
///
/// Uses [`tyche_core::ParameterSpace`] and [`tyche_core::LatinHypercube`] for space-filling
/// initialization, followed by NSGA-II non-dominated sorting, crowding-distance preservation,
/// blend crossover, and bounded mutation driven by a domain-separated
/// [`tyche_core::Counter`] over [`tyche_core::SplitMix64`].
pub fn pareto_optimize<const D: usize, F>(
    vars: &[DesignVariable; D],
    options: ParetoOptions,
    mut eval_objectives: F,
) -> Result<ParetoFront, OptimizeError>
where
    F: FnMut(&[f64; D]) -> Result<Vec<f64>, OptimizeError>,
{
    if D == 0 || options.population < 4 || options.generations == 0 {
        return Err(OptimizeError::InvalidSpec(
            "Pareto optimization requires >= 1 variable, population >= 4, generations >= 1".into(),
        ));
    }

    // Build validated Tyche ParameterSpace and sample deterministic LatinHypercube initial population!
    let mut tyche_vec: Vec<Parameter<'_, f64>> = Vec::with_capacity(D);
    for v in vars {
        let p = Parameter::borrowed(v.name.as_str(), v.lower, v.upper)
            .map_err(|e| OptimizeError::InvalidSpec(format!("{e:?}")))?;
        tyche_vec.push(p);
    }
    let tyche_arr: [Parameter<'_, f64>; D] = tyche_vec
        .try_into()
        .map_err(|_| OptimizeError::InvalidSpec("parameter count mismatch".into()))?;
    let space =
        ParameterSpace::new(tyche_arr).map_err(|e| OptimizeError::InvalidSpec(format!("{e:?}")))?;
    let pop_u32 = u32::try_from(options.population)
        .ok()
        .and_then(NonZeroU32::new)
        .ok_or_else(|| OptimizeError::InvalidSpec("invalid population size".into()))?;
    let seed = Seed::new(options.seed);
    let lhs = LatinHypercube::<D, SplitMix64>::new(seed, pop_u32);

    let mut evals = 0usize;
    let mut pop: Vec<ParetoCandidate> = Vec::with_capacity(options.population);

    let mut unit_buf = [0.0_f64; D];
    let mut phys_buf = [0.0_f64; D];
    for idx in 0..options.population {
        lhs.sample_unit_into(idx, &mut unit_buf)
            .map_err(|e| OptimizeError::InvalidSpec(format!("{e:?}")))?;
        space.map_unit_into(&unit_buf, &mut phys_buf);
        if let Ok(objs) = eval_objectives(&phys_buf) {
            evals += 1;
            if objs.iter().all(|v| v.is_finite()) && !objs.is_empty() {
                pop.push(ParetoCandidate {
                    params: phys_buf.to_vec(),
                    objectives: objs,
                });
            }
        }
    }
    if pop.is_empty() {
        return Err(OptimizeError::Circuit(
            "no valid candidate points evaluated in initial Latin hypercube".into(),
        ));
    }

    let mut step_counter = 0u64;
    let mut next_u64 = || -> u64 {
        let w = ParetoStream::word(seed, 0, step_counter);
        step_counter += 1;
        w
    };
    let next_f64 = |gen_u64: &mut dyn FnMut() -> u64| -> f64 {
        ((gen_u64() >> 11) as f64) * (1.0 / (1u64 << 53) as f64)
    };

    // NSGA-II generational evolution.
    let obj_dim = pop[0].objectives.len();
    for _gen in 0..options.generations {
        let mut offspring = Vec::with_capacity(options.population);
        let max_attempts = options.population.saturating_mul(10).max(16);
        let mut attempts = 0usize;
        while offspring.len() < options.population && attempts < max_attempts {
            attempts += 1;
            let p1 = &pop[(next_u64() as usize) % pop.len()];
            let p2 = &pop[(next_u64() as usize) % pop.len()];
            let mut child = [0.0_f64; D];
            for i in 0..D {
                let u = next_f64(&mut next_u64);
                let lo_p = p1.params[i].min(p2.params[i]);
                let hi_p = p1.params[i].max(p2.params[i]);
                let ext = 0.25 * (hi_p - lo_p);
                let mut val = (lo_p - ext) + u * ((hi_p - lo_p) + 2.0 * ext);
                if next_f64(&mut next_u64) < options.mutation_prob {
                    let span = vars[i].upper - vars[i].lower;
                    let delta = (next_f64(&mut next_u64) - 0.5) * 0.2 * span;
                    val += delta;
                }
                child[i] = val.clamp(vars[i].lower, vars[i].upper);
            }
            if let Ok(objs) = eval_objectives(&child) {
                evals += 1;
                if objs.len() == obj_dim && objs.iter().all(|v| v.is_finite()) {
                    offspring.push(ParetoCandidate {
                        params: child.to_vec(),
                        objectives: objs,
                    });
                }
            }
        }

        let mut combined = pop;
        combined.extend(offspring);
        pop = nsga2_select(combined, options.population);
    }

    // Extract rank-0 non-dominated front and sort by objective 0.
    let mut front: Vec<ParetoCandidate> = Vec::new();
    for (i, cand) in pop.iter().enumerate() {
        let dominated = pop
            .iter()
            .enumerate()
            .any(|(j, other)| i != j && dominates(&other.objectives, &cand.objectives));
        if !dominated {
            front.push(cand.clone());
        }
    }
    front.sort_by(|a, b| a.objectives[0].total_cmp(&b.objectives[0]));

    Ok(ParetoFront {
        front,
        evaluations: evals,
    })
}

fn dominates(a: &[f64], b: &[f64]) -> bool {
    let mut strictly_better = false;
    for (&ai, &bi) in a.iter().zip(b) {
        if ai > bi {
            return false;
        }
        if ai < bi {
            strictly_better = true;
        }
    }
    strictly_better
}

fn nsga2_select(candidates: Vec<ParetoCandidate>, keep: usize) -> Vec<ParetoCandidate> {
    let n = candidates.len();
    let mut remaining: Vec<usize> = (0..n).collect();
    let mut selected = Vec::with_capacity(keep);

    while selected.len() < keep && !remaining.is_empty() {
        let mut front_idx = Vec::new();
        for &i in &remaining {
            let dom = remaining.iter().any(|&j| {
                i != j && dominates(&candidates[j].objectives, &candidates[i].objectives)
            });
            if !dom {
                front_idx.push(i);
            }
        }
        if front_idx.is_empty() {
            break;
        }

        if selected.len() + front_idx.len() <= keep {
            for &i in &front_idx {
                selected.push(candidates[i].clone());
            }
            remaining.retain(|x| !front_idx.contains(x));
        } else {
            // Crowding-distance tie-breaking on the split front.
            let m = candidates[front_idx[0]].objectives.len();
            let mut crowd = vec![0.0_f64; front_idx.len()];
            for obj in 0..m {
                let mut order: Vec<usize> = (0..front_idx.len()).collect();
                order.sort_by(|&a, &b| {
                    candidates[front_idx[a]].objectives[obj]
                        .total_cmp(&candidates[front_idx[b]].objectives[obj])
                });
                crowd[order[0]] = f64::INFINITY;
                crowd[*order.last().unwrap()] = f64::INFINITY;
                let lo = candidates[front_idx[order[0]]].objectives[obj];
                let hi = candidates[front_idx[*order.last().unwrap()]].objectives[obj];
                let span = (hi - lo).max(1e-30);
                for w in order.windows(3) {
                    let prev = candidates[front_idx[w[0]]].objectives[obj];
                    let next = candidates[front_idx[w[2]]].objectives[obj];
                    crowd[w[1]] += (next - prev) / span;
                }
            }
            let mut by_crowd: Vec<usize> = (0..front_idx.len()).collect();
            by_crowd.sort_by(|&a, &b| crowd[b].total_cmp(&crowd[a]));
            let need = keep - selected.len();
            for &k in by_crowd.iter().take(need) {
                selected.push(candidates[front_idx[k]].clone());
            }
            break;
        }
    }
    selected
}
