//! Single-tone multi-harmonic balance (periodic steady-state & THD) solver.
//!
//! Uses a real Fourier basis (`N = 2H + 1`: DC, `cos(kωt)`, `sin(kωt)`) over the
//! opened nonlinear network so all semiconductor and behavioral currents and charges
//! contribute exact time-domain evaluations and Jacobians solved via sparse LU
//! (`direct::sparse::Replay`) with amplitude continuation and backtracking line search.
use super::circuit::Placed;
use super::device::Model;
use super::{MnaError, NewtonOptions, NonlinearCircuit, NonlinearError};
use crate::analysis::mna::System;
use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::{Dimensionless, ElectricCurrent, ElectricPotential, Element, Time};
use aequitas::systems::si::quantities::Angle;
use athena_core::LinearOperator;
use electra_ac::{Complex64, Frequency};
use std::collections::HashMap;
use std::f64::consts::TAU;

/// Independent source excitation for [`HarmonicBalanceSpec`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HbExcitation {
    /// Voltage source `dc + amplitude * cos(2πft + phase)`.
    Voltage {
        /// DC offset voltage.
        dc: ElectricPotential,
        /// Peak fundamental amplitude.
        amplitude: ElectricPotential,
        /// Initial phase angle.
        phase: Angle,
    },
    /// Current source `dc + amplitude * cos(2πft + phase)`.
    Current {
        /// DC offset current.
        dc: ElectricCurrent,
        /// Peak fundamental amplitude.
        amplitude: ElectricCurrent,
        /// Initial phase angle.
        phase: Angle,
    },
}

/// Configuration for a single-tone harmonic balance solve.
#[derive(Clone, Debug)]
pub struct HarmonicBalanceSpec {
    /// Fundamental frequency `f0` (must be finite and strictly positive).
    pub fundamental: Frequency,
    /// Number of positive harmonics `H >= 1` (`N = 2H + 1` real basis terms).
    pub harmonics: usize,
    /// Name of the driven independent voltage or current source (ASCII case-insensitive).
    pub source: String,
    /// DC + single-tone fundamental excitation applied to `source`.
    pub excitation: HbExcitation,
    /// Maximum Newton iterations per continuation stage.
    pub max_iterations: usize,
    /// Relative residual convergence tolerance.
    pub tolerance: Dimensionless,
}

/// Converged periodic steady-state solution from harmonic balance.
#[derive(Clone, Debug)]
pub struct HarmonicBalancePoint {
    fundamental: Frequency,
    harmonics: usize,
    iterations: usize,
    /// Node index lookup (ASCII lowercase).
    index: HashMap<String, usize>,
    /// Per-node real Fourier coefficients `[dc, c1, s1, c2, s2, ...]`, length `N` per node.
    coeffs: Vec<Vec<f64>>,
}

impl HarmonicBalancePoint {
    /// Fundamental frequency `f0`.
    #[must_use]
    pub fn fundamental(&self) -> Frequency {
        self.fundamental
    }

    /// Number of harmonics `H`.
    #[must_use]
    pub fn harmonics(&self) -> usize {
        self.harmonics
    }

    /// Total Newton iterations executed across continuation stages.
    #[must_use]
    pub fn iterations(&self) -> usize {
        self.iterations
    }

    /// Complex phasor of node `node` at harmonic `k` (`0..=harmonics`).
    ///
    /// Convention matches `Re(V_k * exp(j k ω t)) = c_k cos(kωt) + s_k sin(kωt)`, so
    /// `V_k = c_k - j s_k` for `k >= 1` and `V_0 = dc`.
    #[must_use]
    pub fn harmonic(&self, node: &str, k: usize) -> Option<ElectricPotential<Complex64>> {
        if k > self.harmonics {
            return None;
        }
        let key = node.to_ascii_lowercase();
        let coeffs = if key == "0" {
            return Some(ElectricPotential::from_base(Complex64::new(0., 0.)));
        } else {
            let idx = *self.index.get(&key)?;
            &self.coeffs[idx]
        };
        let z = if k == 0 {
            Complex64::new(coeffs[0], 0.)
        } else {
            Complex64::new(coeffs[2 * k - 1], -coeffs[2 * k])
        };
        Some(ElectricPotential::from_base(z))
    }

    /// Sample one full period `0..T` at `N = 2H + 1` evenly spaced points.
    #[must_use]
    pub fn waveform(&self, node: &str) -> Option<Vec<(Time, ElectricPotential)>> {
        let key = node.to_ascii_lowercase();
        let n = 2 * self.harmonics + 1;
        let period = self.fundamental.into_base().recip();
        if key == "0" {
            return Some(
                (0..n)
                    .map(|i| {
                        (
                            Time::from_base(i as f64 * period / n as f64),
                            ElectricPotential::from_base(0.),
                        )
                    })
                    .collect(),
            );
        }
        let idx = *self.index.get(&key)?;
        let c = &self.coeffs[idx];
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let theta = TAU * (i as f64) / (n as f64);
            let mut v = c[0];
            for k in 1..=self.harmonics {
                let (s, cs) = ((k as f64) * theta).sin_cos();
                v += c[2 * k - 1] * cs + c[2 * k] * s;
            }
            out.push((
                Time::from_base(i as f64 * period / n as f64),
                ElectricPotential::from_base(v),
            ));
        }
        Some(out)
    }

    /// Total harmonic distortion `sqrt(Σ_{k=2}^H |V_k|^2) / |V_1|` (dimensionless ratio).
    #[must_use]
    pub fn thd(&self, node: &str) -> Option<Dimensionless> {
        let v1 = self.harmonic(node, 1)?.into_base();
        let fund = v1.re.hypot(v1.im);
        if fund <= 0. {
            return None;
        }
        let mut h2 = 0.;
        for k in 2..=self.harmonics {
            let vk = self.harmonic(node, k)?.into_base();
            h2 += vk.re * vk.re + vk.im * vk.im;
        }
        Some(Dimensionless::from_base(h2.sqrt() / fund))
    }
}

/// Precomputed real DFT / IDFT matrices for `N = 2H + 1` uniform samples.
struct Fourier {
    n: usize,
    h: usize,
    /// `idft[t * n + m]` evaluates basis mode `m` at sample `t`.
    idft: Vec<f64>,
    /// `dft[m * n + t]` computes basis coefficient `m` from sample `t`.
    dft: Vec<f64>,
}

impl Fourier {
    fn new(h: usize) -> Self {
        let n = 2 * h + 1;
        let mut idft = vec![0.; n * n];
        let mut dft = vec![0.; n * n];
        let inv_n = 1. / (n as f64);
        for t in 0..n {
            let theta = TAU * (t as f64) * inv_n;
            idft[t * n] = 1.;
            dft[t] = inv_n;
            for k in 1..=h {
                let (s, c) = ((k as f64) * theta).sin_cos();
                idft[t * n + 2 * k - 1] = c;
                idft[t * n + 2 * k] = s;
                dft[(2 * k - 1) * n + t] = 2. * inv_n * c;
                dft[(2 * k) * n + t] = 2. * inv_n * s;
            }
        }
        Self { n, h, idft, dft }
    }
}

/// Add linear `(G, C)` stamp for `(row, col)` (1-based MNA indices; 0 ignored).
fn add_linear_entry(
    row: usize,
    col: usize,
    g: f64,
    c: f64,
    row_units: &[f64],
    g_map: &mut HashMap<(usize, usize), f64>,
    c_map: &mut HashMap<(usize, usize), f64>,
) {
    if row != 0 && col != 0 {
        let u = row_units[row];
        if g != 0. {
            *g_map.entry((row - 1, col - 1)).or_insert(0.) += g / u;
        }
        if c != 0. {
            *c_map.entry((row - 1, col - 1)).or_insert(0.) += c / u;
        }
    }
}

fn eval_device_sample<M: Model<N>, const N: usize>(
    devices: &[Placed<M, N>],
    v_full: &[f64],
    leakage: f64,
    i_node: &mut [f64],
    q_node: &mut [f64],
    g_entries: &mut Vec<(usize, usize, f64)>,
    c_entries: &mut Vec<(usize, usize, f64)>,
) -> Option<()> {
    for dev in devices {
        let across = dev.nodes.map(|n| v_full[n] - v_full[dev.nodes[N - 1]]);
        let load = dev.model.shunted(&across, leakage)?;
        let stored = dev.model.stored(&across)?;
        for (k, &row) in dev.nodes.iter().enumerate() {
            if row != 0 {
                i_node[row] += load.current[k];
            }
        }
        for (at, &[from, to]) in M::STORES.iter().enumerate() {
            let q = stored.charge[at];
            if from != 0 {
                q_node[dev.nodes[from]] += q;
            }
            if to != 0 {
                q_node[dev.nodes[to]] -= q;
            }
        }
        for (kr, &row) in dev.nodes.iter().enumerate() {
            if row == 0 {
                continue;
            }
            for (kc, &col) in dev.nodes.iter().enumerate() {
                if col == 0 {
                    continue;
                }
                let g = load.slope[kr][kc];
                if g != 0. {
                    g_entries.push((row - 1, col - 1, g));
                }
                let c = stored.slope[kr][kc];
                if c != 0. {
                    c_entries.push((row - 1, col - 1, c));
                }
            }
        }
    }
    Some(())
}

/// Execute single-tone harmonic balance around the converged DC operating point.
pub(super) fn run<'m>(
    net: &NonlinearCircuit<'m>,
    spec: &HarmonicBalanceSpec,
    options: NewtonOptions,
) -> Result<HarmonicBalancePoint, NonlinearError> {
    let f0 = spec.fundamental.into_base();
    if !(f0.is_finite() && f0 > 0.) {
        return Err(MnaError::InvalidOptions.into());
    }
    if spec.harmonics == 0 {
        return Err(NonlinearError::Source(
            "harmonic balance requires harmonics >= 1".into(),
        ));
    }
    let tol = spec.tolerance.into_base();
    if !(tol.is_finite() && tol > 0.) {
        return Err(MnaError::InvalidOptions.into());
    }
    let omega = TAU * f0;

    let dc = net.operating_point(options)?;
    let dc_volts: Vec<f64> = dc
        .linear
        .probes
        .volts
        .iter()
        .map(|(_, v)| v.into_base())
        .collect();
    let (open, open_volts) = net.net.open(&dc_volts).ok_or(MnaError::Arithmetic)?;
    let circuit = &open.circuit;
    let system = System::new(circuit, u32::MAX as usize, &open.paths())?;
    let nodes = system.node_count();
    let order = system.dimension();
    let m = order - 1;
    let ft = Fourier::new(spec.harmonics);
    let n = ft.n;
    let dim = m * n;

    let mut row_units = vec![1.; order];
    let mut col_units = vec![1.; order];
    for (node, unit) in row_units.iter_mut().enumerate().take(nodes).skip(1) {
        *unit = system.unit(node);
    }
    for (branch, src) in system.sources.iter().enumerate() {
        col_units[nodes + branch] = src.current_unit.into_base();
    }

    let mut g_map: HashMap<(usize, usize), f64> = HashMap::new();
    let mut c_map: HashMap<(usize, usize), f64> = HashMap::new();
    system.coefficients(|row, col, val| {
        if row != 0 && col != 0 {
            *g_map.entry((row - 1, col - 1)).or_insert(0.) += val;
        }
    });

    let mut next_branch = 0usize;
    let mut part_branches = Vec::with_capacity(circuit.parts.len());
    for part in &circuit.parts {
        let br = circuit.voltage_output(part).then(|| {
            let id = next_branch;
            next_branch += 1;
            id
        });
        part_branches.push(br);
        match (part.element, br) {
            (Element::Capacitor { farads }, _) => {
                let c = farads.into_base();
                for (r, col, sign) in [
                    (part.positive, part.positive, 1.),
                    (part.positive, part.negative, -1.),
                    (part.negative, part.positive, -1.),
                    (part.negative, part.negative, 1.),
                ] {
                    add_linear_entry(r, col, 0., sign * c, &row_units, &mut g_map, &mut c_map);
                }
            }
            (Element::Inductor { henries }, Some(br)) => {
                let at = nodes + br;
                add_linear_entry(
                    at,
                    at,
                    0.,
                    -henries.into_base() * col_units[at],
                    &row_units,
                    &mut g_map,
                    &mut c_map,
                );
            }
            _ => {}
        }
    }

    // Locate driven source and split DC + fundamental vectors.
    let src_idx = net
        .net
        .circuit
        .part_names
        .iter()
        .position(|s| s.eq_ignore_ascii_case(&spec.source))
        .ok_or_else(|| NonlinearError::Source(format!("{}: no such source", spec.source)))?;

    let mut b_dc = vec![0.; order];
    let _ = system.rhs(circuit, None, &mut b_dc)?;
    let mut rhs_dc = vec![0.; dim];
    let mut rhs_ac = vec![0.; dim];
    for r in 1..order {
        rhs_dc[(r - 1) * n] = b_dc[r];
    }

    let (dc_val, ac_cos, ac_sin, is_voltage) = match spec.excitation {
        HbExcitation::Voltage {
            dc,
            amplitude,
            phase,
        } => {
            let (s, c) = phase.into_base().sin_cos();
            let a = amplitude.into_base();
            (dc.into_base(), a * c, -a * s, true)
        }
        HbExcitation::Current {
            dc,
            amplitude,
            phase,
        } => {
            let (s, c) = phase.into_base().sin_cos();
            let a = amplitude.into_base();
            (dc.into_base(), a * c, -a * s, false)
        }
    };
    let part = &circuit.parts[src_idx];
    let mut add_src = |row: usize, dc_v: f64, cc: f64, ss: f64| {
        if row != 0 {
            let u = row_units[row];
            let base = (row - 1) * n;
            rhs_dc[base] = dc_v / u;
            rhs_ac[base + 1] += cc / u;
            rhs_ac[base + 2] += ss / u;
        }
    };
    match (part.element, part_branches[src_idx], is_voltage) {
        (Element::Voltage { .. }, Some(br), true) => {
            add_src(nodes + br, dc_val, ac_cos, ac_sin);
        }
        (Element::Current { .. }, _, false) => {
            if part.positive != 0 {
                let u = row_units[part.positive];
                let base = (part.positive - 1) * n;
                rhs_dc[base] -= (dc_val - part_current_nominal(part)) / u;
                rhs_ac[base + 1] -= ac_cos / u;
                rhs_ac[base + 2] -= ac_sin / u;
            }
            if part.negative != 0 {
                let u = row_units[part.negative];
                let base = (part.negative - 1) * n;
                rhs_dc[base] += (dc_val - part_current_nominal(part)) / u;
                rhs_ac[base + 1] += ac_cos / u;
                rhs_ac[base + 2] += ac_sin / u;
            }
        }
        _ => {
            return Err(NonlinearError::Source(format!(
                "{}: excitation kind does not match source element",
                spec.source
            )));
        }
    }

    // Initialize unknown vector X at DC operating point.
    let mut x = vec![0.; dim];
    for node in 1..nodes {
        x[(node - 1) * n] = open_volts[node];
    }
    for (br, src) in system.sources.iter().enumerate() {
        let name = circuit.part_names.get(src.part);
        if let Some((_, i)) = dc
            .linear
            .probes
            .amperes
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(name))
        {
            x[(nodes + br - 1) * n] = i.into_base() / col_units[nodes + br];
        }
    }

    let leakage = options.leakage.into_base();

    // Collect fixed sparse matrix coordinates: linear (G, C) + nonlinear couplings across all harmonics.
    let mut nl_couplings: HashMap<(usize, usize), ()> = HashMap::new();
    let add_pair = |r: usize, c: usize, map: &mut HashMap<(usize, usize), ()>| {
        if r != 0 && c != 0 {
            map.insert((r - 1, c - 1), ());
        }
    };
    for d in &open.diodes {
        for &r in &d.nodes {
            for &c in &d.nodes {
                add_pair(r, c, &mut nl_couplings);
            }
        }
    }
    for b in &open.bipolars {
        for &r in &b.nodes {
            for &c in &b.nodes {
                add_pair(r, c, &mut nl_couplings);
            }
        }
    }
    for mdev in &open.mosfets {
        for &r in &mdev.nodes {
            for &c in &mdev.nodes {
                add_pair(r, c, &mut nl_couplings);
            }
        }
    }
    for p in &open.power_mosfets {
        for &r in &p.nodes {
            for &c in &p.nodes {
                add_pair(r, c, &mut nl_couplings);
            }
        }
    }
    for bev in &open.behaviorals {
        for r in [bev.plus, bev.minus] {
            for &c in &bev.controls {
                add_pair(r, c, &mut nl_couplings);
            }
        }
    }

    let mut row_cols: Vec<Vec<usize>> = vec![Vec::new(); m];
    for &(r, c) in g_map.keys().chain(c_map.keys()).chain(nl_couplings.keys()) {
        row_cols[r].push(c);
    }
    for cols in &mut row_cols {
        cols.sort_unstable();
        cols.dedup();
    }

    // Build dense block coordinate map for fast Jacobian stamping into sparse Pattern.
    let mut j_entries: Vec<(usize, usize)> = Vec::new();
    for (r, cols) in row_cols.iter().enumerate() {
        for &c in cols {
            for m1 in 0..n {
                for m2 in 0..n {
                    if nl_couplings.contains_key(&(r, c))
                        || (m1 == m2 && g_map.contains_key(&(r, c)))
                        || (c_map.contains_key(&(r, c)) && couple_dt(m1, m2))
                    {
                        j_entries.push((r * n + m1, c * n + m2));
                    }
                }
            }
        }
    }

    let mut factor: Option<Replay> = None;
    let mut total_iters = 0usize;
    let max_per_stage = spec.max_iterations.max(1);
    let mut v_time = vec![vec![0.; order]; n];
    let mut i_time = vec![vec![0.; order]; n];
    let mut q_time = vec![vec![0.; order]; n];
    let mut g_time = vec![Vec::new(); n];
    let mut c_time = vec![Vec::new(); n];
    let mut rhs = vec![0.; dim];

    type EvalOut = (Vec<f64>, HashMap<(usize, usize), f64>);
    let eval_res_jac = |xv: &[f64],
                        rhs: &[f64],
                        want_jac: bool,
                        v_time: &mut [Vec<f64>],
                        i_time: &mut [Vec<f64>],
                        q_time: &mut [Vec<f64>],
                        g_time: &mut [Vec<(usize, usize, f64)>],
                        c_time: &mut [Vec<(usize, usize, f64)>]|
     -> Option<EvalOut> {
        // IDFT unknown voltages to time domain.
        for t in 0..n {
            v_time[t].fill(0.);
            i_time[t].fill(0.);
            q_time[t].fill(0.);
            g_time[t].clear();
            c_time[t].clear();
            for u in 0..m {
                let mut val = 0.;
                for k in 0..n {
                    val += ft.idft[t * n + k] * xv[u * n + k];
                }
                v_time[t][u + 1] = val;
            }
            eval_device_sample(
                &open.diodes,
                &v_time[t],
                leakage,
                &mut i_time[t],
                &mut q_time[t],
                &mut g_time[t],
                &mut c_time[t],
            )?;
            eval_device_sample(
                &open.bipolars,
                &v_time[t],
                leakage,
                &mut i_time[t],
                &mut q_time[t],
                &mut g_time[t],
                &mut c_time[t],
            )?;
            eval_device_sample(
                &open.mosfets,
                &v_time[t],
                leakage,
                &mut i_time[t],
                &mut q_time[t],
                &mut g_time[t],
                &mut c_time[t],
            )?;
            eval_device_sample(
                &open.power_mosfets,
                &v_time[t],
                leakage,
                &mut i_time[t],
                &mut q_time[t],
                &mut g_time[t],
                &mut c_time[t],
            )?;
            for bev in &open.behaviorals {
                let ctrl: Vec<f64> = bev.controls.iter().map(|&node| v_time[t][node]).collect();
                let (val, grad) = bev.expr.eval_with_grad(&ctrl)?;
                if bev.plus != 0 {
                    i_time[t][bev.plus] += val;
                }
                if bev.minus != 0 {
                    i_time[t][bev.minus] -= val;
                }
                for (&col, &g) in bev.controls.iter().zip(&grad) {
                    if col == 0 {
                        continue;
                    }
                    if bev.plus != 0 {
                        g_time[t].push((bev.plus - 1, col - 1, g));
                    }
                    if bev.minus != 0 {
                        g_time[t].push((bev.minus - 1, col - 1, -g));
                    }
                }
            }
        }

        // Linear residual: G X + C D_t X - rhs.
        let mut res = vec![0.; dim];
        for i in 0..dim {
            res[i] = -rhs[i];
        }
        for (&(r, c), &g) in &g_map {
            for k in 0..n {
                res[r * n + k] += g * xv[c * n + k];
            }
        }
        for (&(r, c), &cap) in &c_map {
            for k in 1..=ft.h {
                let kw = (k as f64) * omega * cap;
                res[r * n + 2 * k - 1] += kw * xv[c * n + 2 * k];
                res[r * n + 2 * k] -= kw * xv[c * n + 2 * k - 1];
            }
        }

        // Nonlinear residual: DFT(i) + D_t DFT(q).
        let mut q_freq = vec![0.; n];
        for r in 0..m {
            let u = row_units[r + 1];
            for k in 0..n {
                let mut isum = 0.;
                let mut qsum = 0.;
                for t in 0..n {
                    let w = ft.dft[k * n + t];
                    isum += w * i_time[t][r + 1];
                    qsum += w * q_time[t][r + 1];
                }
                res[r * n + k] += isum / u;
                q_freq[k] = qsum / u;
            }
            for k in 1..=ft.h {
                let kw = (k as f64) * omega;
                res[r * n + 2 * k - 1] += kw * q_freq[2 * k];
                res[r * n + 2 * k] -= kw * q_freq[2 * k - 1];
            }
        }

        let mut jac = HashMap::new();
        if want_jac {
            for (&(r, c), &g) in &g_map {
                for k in 0..n {
                    *jac.entry((r * n + k, c * n + k)).or_insert(0.) += g;
                }
            }
            for (&(r, c), &cap) in &c_map {
                for k in 1..=ft.h {
                    let kw = (k as f64) * omega * cap;
                    *jac.entry((r * n + 2 * k - 1, c * n + 2 * k)).or_insert(0.) += kw;
                    *jac.entry((r * n + 2 * k, c * n + 2 * k - 1)).or_insert(0.) -= kw;
                }
            }
            // Accumulate nonlinear conductance and capacitance frequency blocks.
            let mut g_blk: HashMap<(usize, usize), Vec<f64>> = HashMap::new();
            let mut c_blk: HashMap<(usize, usize), Vec<f64>> = HashMap::new();
            for t in 0..n {
                for &(r, c, g) in &g_time[t] {
                    g_blk.entry((r, c)).or_insert_with(|| vec![0.; n])[t] += g / row_units[r + 1];
                }
                for &(r, c, cap) in &c_time[t] {
                    c_blk.entry((r, c)).or_insert_with(|| vec![0.; n])[t] += cap / row_units[r + 1];
                }
            }
            for ((r, c), gt) in g_blk {
                for m1 in 0..n {
                    for m2 in 0..n {
                        let mut sum = 0.;
                        for (t, &gt_t) in gt.iter().enumerate() {
                            sum += ft.dft[m1 * n + t] * gt_t * ft.idft[t * n + m2];
                        }
                        if sum != 0. {
                            *jac.entry((r * n + m1, c * n + m2)).or_insert(0.) += sum;
                        }
                    }
                }
            }
            for ((r, c), ct) in c_blk {
                let mut qf = vec![0.; n];
                for m2 in 0..n {
                    for (k, qf_k) in qf.iter_mut().enumerate() {
                        let mut sum = 0.;
                        for (t, &ct_t) in ct.iter().enumerate() {
                            sum += ft.dft[k * n + t] * ct_t * ft.idft[t * n + m2];
                        }
                        *qf_k = sum;
                    }
                    for k in 1..=ft.h {
                        let kw = (k as f64) * omega;
                        let ec = kw * qf[2 * k];
                        let es = -kw * qf[2 * k - 1];
                        if ec != 0. {
                            *jac.entry((r * n + 2 * k - 1, c * n + m2)).or_insert(0.) += ec;
                        }
                        if es != 0. {
                            *jac.entry((r * n + 2 * k, c * n + m2)).or_insert(0.) += es;
                        }
                    }
                }
            }
        }
        Some((res, jac))
    };

    // Amplitude continuation from alpha = 0 (converged DC) to alpha = 1.
    let mut alpha = 0.;
    let mut d_alpha = 0.25_f64;
    let mut saved_x = x.clone();
    let mut step = vec![0.; dim];
    let mut pattern = Pattern::new(dim, |add| {
        for &(r, c) in &j_entries {
            add(r, c);
        }
    })?;

    while alpha < 1. {
        let next = (alpha + d_alpha).min(1.);
        for i in 0..dim {
            rhs[i] = rhs_dc[i] + next * rhs_ac[i];
        }
        let rhs_norm = rhs.iter().fold(1_f64, |m, v| m.max(v.abs()));
        let mut converged = false;
        for _ in 0..max_per_stage {
            total_iters += 1;
            let Some((res, jac)) = eval_res_jac(
                &x,
                &rhs,
                true,
                &mut v_time,
                &mut i_time,
                &mut q_time,
                &mut g_time,
                &mut c_time,
            ) else {
                break;
            };
            let res_norm = res.iter().fold(0_f64, |m, v| m.max(v.abs()));
            if res_norm <= tol * rhs_norm {
                converged = true;
                break;
            }
            pattern.clear();
            for &(r, c) in &j_entries {
                pattern.add(jac.get(&(r, c)).copied().unwrap_or(0.));
            }
            let reused = factor.as_mut().is_some_and(|f| f.refresh(&pattern));
            if !reused {
                factor = Some(Replay::new(&pattern)?);
            }
            let mut neg_res = res;
            for v in &mut neg_res {
                *v = -*v;
            }
            if let Some(f) = &mut factor {
                f.solve(&neg_res, &mut step);
            }
            let step_norm = step.iter().fold(0_f64, |m, v| m.max(v.abs()));
            if !step_norm.is_finite() {
                break;
            }
            // Backtracking line search ensuring monotone residual decrease.
            let mut lam = 1.;
            let mut accepted = false;
            for _ in 0..16 {
                let cand: Vec<f64> = x
                    .iter()
                    .zip(&step)
                    .map(|(&xi, &di)| xi + lam * di)
                    .collect();
                if let Some((cand_res, _)) = eval_res_jac(
                    &cand,
                    &rhs,
                    false,
                    &mut v_time,
                    &mut i_time,
                    &mut q_time,
                    &mut g_time,
                    &mut c_time,
                ) {
                    let cand_norm = cand_res.iter().fold(0_f64, |m, v| m.max(v.abs()));
                    if cand_norm < res_norm || cand_norm <= tol * rhs_norm {
                        x = cand;
                        accepted = true;
                        break;
                    }
                }
                lam *= 0.5;
            }
            if !accepted {
                break;
            }
        }
        if converged {
            alpha = next;
            saved_x.copy_from_slice(&x);
            d_alpha = (d_alpha * 1.5).min(1.);
        } else {
            x.copy_from_slice(&saved_x);
            d_alpha *= 0.5;
            if d_alpha < 1e-4 {
                return Err(NonlinearError::Convergence {
                    iterations: total_iters,
                });
            }
        }
    }

    let mut index = HashMap::new();
    let mut coeffs = Vec::with_capacity(nodes - 1);
    for node in 1..nodes {
        let name = circuit.names.get(node).to_ascii_lowercase();
        index.insert(name, node - 1);
        let base = (node - 1) * n;
        coeffs.push(x[base..base + n].to_vec());
    }
    Ok(HarmonicBalancePoint {
        fundamental: spec.fundamental,
        harmonics: spec.harmonics,
        iterations: total_iters,
        index,
        coeffs,
    })
}

fn couple_dt(m1: usize, m2: usize) -> bool {
    if m1 == 0 || m2 == 0 {
        return false;
    }
    let k1 = m1.div_ceil(2);
    let k2 = m2.div_ceil(2);
    k1 == k2 && m1 != m2
}

fn part_current_nominal(part: &crate::Part) -> f64 {
    match part.element {
        Element::Current { amperes } => amperes.into_base(),
        _ => 0.,
    }
}
