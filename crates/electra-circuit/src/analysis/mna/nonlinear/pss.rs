//! Shooting-Newton periodic steady-state (PSS) analysis with Floquet multiplier stability.
//!
//! Finds the fixed point `Φ_T(x) = x` of the one-period TR-BDF2 state-transition map over
//! minimal independent dynamic state variables (non-source capacitive/charge node voltages
//! and inductor currents), then computes the eigenvalues of the monodromy matrix `J_M = ∂Φ_T/∂x`
//! via [`electra_ac::vector_fit::real_eigenvalues`].
use super::circuit::{Network, Open};
use super::solve::Session;
use super::tran::{self, solve_clamped_open_state};
use super::{MnaError, NewtonOptions, NonlinearCircuit, NonlinearError, TransientAccuracy};
use crate::analysis::excitation::CurrentSum;
use crate::analysis::tran::Seconds;
use crate::netlist::waveform::Defaults;
use crate::{Circuit, Dimensionless, ElectricCurrent, ElectricPotential, Element, Time, Transient};
use electra_ac::Complex64;

/// Configuration for [`NonlinearCircuit::shooting_pss`].
#[derive(Clone, Copy, Debug)]
pub struct ShootingSpec {
    /// Fundamental period `T` of the periodic excitation.
    pub period: Time,
    /// Number of output samples per period (`>= 4`).
    pub samples_per_period: usize,
    /// Warm-up cycles executed before Newton iterations begin.
    pub pre_cycles: usize,
    /// Maximum Shooting-Newton iterations.
    pub max_iterations: usize,
    /// Relative periodicity convergence tolerance.
    pub tolerance: Dimensionless,
}

impl ShootingSpec {
    /// Construct a shooting specification with sensible defaults for period `T`.
    #[must_use]
    pub fn new(period: Time) -> Self {
        Self {
            period,
            samples_per_period: 64,
            pre_cycles: 1,
            max_iterations: 20,
            tolerance: Dimensionless::from_base(1e-7),
        }
    }
}

/// Result of a converged Shooting-Newton periodic steady-state solve.
#[derive(Debug)]
pub struct ShootingResult {
    /// Fundamental period `T`.
    pub period: Time,
    /// Number of Shooting-Newton iterations performed.
    pub iterations: usize,
    /// Largest voltage periodicity mismatch `max |v_i(T) - v_i(0)|`.
    pub periodicity_error_volts: ElectricPotential,
    /// Largest current periodicity mismatch `max |i_k(T) - i_k(0)|`.
    pub periodicity_error_amperes: ElectricCurrent,
    /// Periodic steady-state waveform over `[0, T]`.
    pub waveform: Transient,
    /// Eigenvalues of the monodromy matrix `∂Φ_T/∂x`.
    pub floquet_multipliers: Vec<Complex64>,
    /// True if every Floquet multiplier satisfies `|μ| < 1 + 1e-6`.
    pub is_stable: bool,
}

fn clone_open<'m>(open: &Open<'m>) -> Open<'m> {
    Network {
        circuit: Circuit {
            names: open.circuit.names.clone(),
            part_names: open.circuit.part_names.clone(),
            ..open.circuit.values()
        },
        names: open.names.clone(),
        ends: open.ends.clone(),
        diodes: open.diodes.clone(),
        bipolars: open.bipolars.clone(),
        mosfets: open.mosfets.clone(),
        power_mosfets: open.power_mosfets.clone(),
        behaviorals: open.behaviorals.clone(),
    }
}

fn uf_find(uf: &mut [usize], mut x: usize) -> usize {
    while uf[x] != x {
        uf[x] = uf[uf[x]];
        x = uf[x];
    }
    x
}

fn uf_union(uf: &mut [usize], a: usize, b: usize) {
    let ra = uf_find(uf, a);
    let rb = uf_find(uf, b);
    if ra != rb {
        if ra == 0 {
            uf[rb] = 0;
        } else {
            uf[ra] = rb;
        }
    }
}

/// Identify independent dynamic state variables: unique non-ground-tied voltage-source
/// component representatives touching capacitors/charge-storing devices, plus all inductors.
fn dynamic_state_indices(open: &Open<'_>) -> (Vec<usize>, Vec<usize>) {
    let n_nodes = open.circuit.names.len();
    let mut uf: Vec<usize> = (0..n_nodes).collect();
    for part in &open.circuit.parts {
        if matches!(
            part.element,
            Element::Voltage { .. } | Element::Controlled(_)
        ) {
            uf_union(&mut uf, part.positive, part.negative);
        }
    }
    let mut touched = vec![false; n_nodes];
    let mut mark = |node: usize| {
        let r = uf_find(&mut uf, node);
        if r != 0 {
            touched[r] = true;
        }
    };
    let mut state_inductors = Vec::new();
    for (idx, part) in open.circuit.parts.iter().enumerate() {
        match part.element {
            Element::Capacitor { .. } => {
                mark(part.positive);
                mark(part.negative);
            }
            Element::Inductor { .. } => {
                state_inductors.push(idx);
            }
            _ => {}
        }
    }
    for d in &open.diodes {
        if d.model.stores() {
            for &n in &d.nodes {
                mark(n);
            }
        }
    }
    for b in &open.bipolars {
        for &n in &b.nodes {
            mark(n);
        }
    }
    for m in &open.mosfets {
        for &n in &m.nodes {
            mark(n);
        }
    }
    for p in &open.power_mosfets {
        for &n in &p.nodes {
            mark(n);
        }
    }
    let state_nodes: Vec<usize> = (1..n_nodes)
        .filter(|&i| uf_find(&mut uf, i) == i && touched[i])
        .collect();
    (state_nodes, state_inductors)
}

fn pack_state(
    volts: &[f64],
    amps: &[f64],
    state_nodes: &[usize],
    state_inductors: &[usize],
) -> Vec<f64> {
    let mut x = Vec::with_capacity(state_nodes.len() + state_inductors.len());
    for &n in state_nodes {
        x.push(volts[n]);
    }
    for &p in state_inductors {
        x.push(amps[p]);
    }
    x
}

fn solve_dense(n: usize, a: &mut [f64], b: &mut [f64]) -> Option<Vec<f64>> {
    let max_a = a.iter().fold(0_f64, |m, v| m.max(v.abs()));
    if max_a == 0. {
        return None;
    }
    for k in 0..n {
        let mut pivot = k;
        let mut best = a[k * n + k].abs();
        for i in (k + 1)..n {
            let v = a[i * n + k].abs();
            if v > best {
                best = v;
                pivot = i;
            }
        }
        if !best.is_finite() || best <= 1e-13 * max_a {
            return None;
        }
        if pivot != k {
            for j in k..n {
                a.swap(k * n + j, pivot * n + j);
            }
            b.swap(k, pivot);
        }
        let d = a[k * n + k];
        for i in (k + 1)..n {
            let f = a[i * n + k] / d;
            for j in (k + 1)..n {
                a[i * n + j] -= f * a[k * n + j];
            }
            b[i] -= f * b[k];
        }
    }
    let mut x = vec![0.; n];
    for k in (0..n).rev() {
        let mut s = b[k];
        for j in (k + 1)..n {
            s -= a[k * n + j] * x[j];
        }
        x[k] = s / a[k * n + k];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// Execute Shooting-Newton periodic steady-state analysis on `net`.
pub(super) fn run(
    net: &NonlinearCircuit<'_>,
    spec: &ShootingSpec,
    options: NewtonOptions,
    accuracy: TransientAccuracy,
) -> Result<ShootingResult, NonlinearError> {
    let period = spec.period.into_base();
    let tol = spec.tolerance.into_base();
    if !(period.is_finite()
        && period > 0.
        && spec.samples_per_period >= 4
        && spec.max_iterations >= 1
        && tol.is_finite()
        && tol > 0.)
    {
        return Err(MnaError::InvalidOptions.into());
    }
    let accuracy_arr = accuracy.validate()?;
    let circuit = &net.net.circuit;
    let step = period / spec.samples_per_period as f64;
    let tran_spec = Seconds {
        step,
        stop: period,
        start: 0.,
        max_step: step,
    };
    let defaults = Defaults {
        edge: step,
        span: period,
    };

    // Baseline t = 0 operating point.
    let mut start = Session::new(&net.net, options, None)?;
    let mut values = circuit.values();
    for (idx, part) in circuit.parts.iter().enumerate() {
        if let Some(wi) = part.waveform {
            let v = circuit.waveforms[wi].at(0., defaults);
            match &mut values.parts[idx].element {
                Element::Voltage { volts } => *volts = ElectricPotential::from_base(v),
                Element::Current { amperes } => *amperes = ElectricCurrent::from_base(v),
                _ => {}
            }
        }
    }
    let sums = vec![CurrentSum::default(); circuit.names.len()];
    start.values = Some((values, sums));
    start.refresh_sources()?;
    start.run(None)?;
    let dc_volts: Vec<f64> = start
        .point
        .linear
        .probes
        .volts
        .iter()
        .map(|(_, v)| v.into_base())
        .collect();
    let dc_amps: Vec<f64> = start
        .point
        .linear
        .probes
        .amperes
        .iter()
        .map(|(_, i)| i.into_base())
        .collect();

    let (open, init_volts) = net.net.open(&dc_volts).ok_or(MnaError::Arithmetic)?;
    let (state_nodes, state_inductors) = dynamic_state_indices(&open);
    let nv = state_nodes.len();
    let m = nv + state_inductors.len();

    let shoot = |state_x: &[f64],
                 base_amps: &[f64]|
     -> Result<(Transient, Vec<f64>, Vec<f64>), NonlinearError> {
        let clamps: Vec<(usize, f64)> = state_nodes
            .iter()
            .enumerate()
            .map(|(i, &node)| (node, state_x[i]))
            .collect();
        let ind_overrides: Vec<(usize, f64)> = state_inductors
            .iter()
            .enumerate()
            .map(|(i, &part)| (part, state_x[nv + i]))
            .collect();
        let (v0, a0) = solve_clamped_open_state(
            circuit,
            &open,
            &clamps,
            &ind_overrides,
            defaults,
            options,
            base_amps,
        )?;
        let (wf, end) = tran::run_from_open_state(
            circuit,
            clone_open(&open),
            &v0,
            &a0,
            tran_spec,
            options,
            accuracy_arr,
        )?;
        let next_x = pack_state(&end.volts, &end.amperes, &state_nodes, &state_inductors);
        Ok((wf, next_x, end.amperes))
    };

    if m == 0 {
        let (wf, end) = tran::run_from_open_state(
            circuit,
            clone_open(&open),
            &init_volts,
            &dc_amps,
            tran_spec,
            options,
            accuracy_arr,
        )?;
        let _ = end;
        return Ok(ShootingResult {
            period: spec.period,
            iterations: 0,
            periodicity_error_volts: ElectricPotential::default(),
            periodicity_error_amperes: ElectricCurrent::default(),
            waveform: wf,
            floquet_multipliers: Vec::new(),
            is_stable: true,
        });
    }

    let mut x = pack_state(&init_volts, &dc_amps, &state_nodes, &state_inductors);
    let mut base_amps = dc_amps;

    // Warm-up cycles to settle fast transients onto the attracting orbit.
    for _ in 0..spec.pre_cycles {
        let (_, next_x, end_amps) = shoot(&x, &base_amps)?;
        x = next_x;
        base_amps = end_amps;
    }

    let (mut wf, mut y, mut base_amps) = shoot(&x, &base_amps)?;

    let mut converged = false;
    let mut iters_done = 0usize;
    let mut err_v = 0_f64;
    let mut err_i = 0_f64;
    let mut final_jm = vec![0.; m * m];

    for iter in 0..spec.max_iterations {
        let mut r = vec![0.; m];
        err_v = 0.;
        err_i = 0.;
        let mut scale_v = 1_f64;
        let mut scale_i = 1_f64;
        for i in 0..m {
            r[i] = y[i] - x[i];
            if i < nv {
                err_v = err_v.max(r[i].abs());
                scale_v = scale_v.max(x[i].abs());
            } else {
                err_i = err_i.max(r[i].abs());
                scale_i = scale_i.max(x[i].abs());
            }
        }
        let r_norm = r.iter().map(|v| v * v).sum::<f64>().sqrt();
        let is_conv = err_v <= tol * scale_v && err_i <= tol * scale_i;

        // Compute monodromy matrix J_M = ∂Φ_T/∂x via forward finite differences.
        let mut jm = vec![0.; m * m];
        for j in 0..m {
            let delta = 1e-6 * (1. + x[j].abs());
            let mut xp = x.clone();
            xp[j] += delta;
            let (_, yp, _) = shoot(&xp, &base_amps)?;
            for i in 0..m {
                jm[i * m + j] = (yp[i] - y[i]) / delta;
            }
        }
        final_jm.copy_from_slice(&jm);

        if is_conv {
            converged = true;
            iters_done = iter;
            break;
        }

        // Solve (J_M - I) Δx = -r.
        let mut lhs = jm;
        for i in 0..m {
            lhs[i * m + i] -= 1.;
        }
        let mut rhs: Vec<f64> = r.iter().map(|v| -v).collect();
        let dx = solve_dense(m, &mut lhs, &mut rhs).ok_or(MnaError::RankDeficient)?;

        // Backtracking line search.
        let mut accepted = None;
        for alpha in [1.0_f64, 0.5, 0.25, 0.125] {
            let xn: Vec<f64> = x.iter().zip(&dx).map(|(xi, di)| xi + alpha * di).collect();
            if let Ok((wfn, yn, ampsn)) = shoot(&xn, &base_amps) {
                let rn = yn
                    .iter()
                    .zip(&xn)
                    .map(|(yi, xi)| (yi - xi) * (yi - xi))
                    .sum::<f64>()
                    .sqrt();
                if rn < r_norm || alpha == 0.125 {
                    accepted = Some((xn, yn, wfn, ampsn));
                    break;
                }
            }
        }
        let Some((xn, yn, wfn, ampsn)) = accepted else {
            return Err(NonlinearError::Convergence {
                iterations: iter + 1,
            });
        };
        x = xn;
        y = yn;
        wf = wfn;
        base_amps = ampsn;
        iters_done = iter + 1;
    }

    if !converged {
        // Check once more after the final update.
        let mut scale_v = 1_f64;
        let mut scale_i = 1_f64;
        err_v = 0.;
        err_i = 0.;
        for i in 0..m {
            let ri = (y[i] - x[i]).abs();
            if i < nv {
                err_v = err_v.max(ri);
                scale_v = scale_v.max(x[i].abs());
            } else {
                err_i = err_i.max(ri);
                scale_i = scale_i.max(x[i].abs());
            }
        }
        if err_v > tol * scale_v || err_i > tol * scale_i {
            return Err(NonlinearError::Convergence {
                iterations: spec.max_iterations,
            });
        }
    }

    let floquet_multipliers =
        electra_ac::vector_fit::real_eigenvalues(m, &mut final_jm).unwrap_or_default();
    let is_stable = floquet_multipliers.iter().all(|mu| mu.norm() < 1. + 1e-6);

    Ok(ShootingResult {
        period: spec.period,
        iterations: iters_done,
        periodicity_error_volts: ElectricPotential::from_base(err_v),
        periodicity_error_amperes: ElectricCurrent::from_base(err_i),
        waveform: wf,
        floquet_multipliers,
        is_stable,
    })
}
