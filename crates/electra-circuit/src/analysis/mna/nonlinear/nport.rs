//! Measured Touchstone N-port (`S`-parameter) elements for operating point, small-signal AC,
//! and transient MNA simulation.
//!
//! - **Parsing & Passivity**: reuses [`electra_ac::touchstone::TouchstoneNP`] (v1 `.s1p`/`.s2p`/`.sNp`
//!   and v2.0) and rejects non-passive datasets (`σ_max(S(f)) > 1 + tol`) rather than silently
//!   stamping active/unstable data.
//! - **DC Operating Point**: uses exact tabulated `S(0)` when `0 Hz` is in-band (default strict
//!   policy [`TouchstoneDcPolicy::RequireDcPoint`] rejects DC extrapolation when `f_min > 0`;
//!   [`TouchstoneDcPolicy::FromRationalFit`] opts into passive rational `S_fit(0)`). Stamped via
//!   a singularity-free wave-variable VCCS network that works even when `I + S(0)` is singular
//!   (such as ideal through-lines or short circuits).
//! - **Small-Signal AC**: stamps exact tabulated `S(jω)` via piecewise-linear interpolation in
//!   frequency using the pole-free wave-variable equation `(I - S) R^{-1/2} V - (I + S) u = 0`,
//!   and strictly reports out-of-band frequencies (`f < f_min` or `f > f_max`) as errors.
//! - **Transient**: fits a common-pole passive rational scattering macromodel via
//!   [`electra_ac::vector_fit::fit_rational_matrix`] + passivity enforcement, stamped with
//!   shared-pole TR-BDF2 recursive convolution (`N * P` states) into the wave-variable MNA block.

use super::NonlinearError;
use crate::{ElectricConductance, ElectricCurrent, ElectricalImpedance, Element, Part};
use electra_ac::touchstone::{Touchstone1P, Touchstone2P, TouchstoneNP};
use electra_ac::vector_fit::{
    PassivityReport, RationalMatrixModel, VectorFitOptions, fit_rational_matrix,
};
use electra_ac::{Complex64, Frequency};
use std::fs;
use std::path::Path;

/// Policy governing DC (`0 Hz`) evaluation when a Touchstone table's lowest frequency is above `0 Hz`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TouchstoneDcPolicy {
    /// Fail closed if the Touchstone table does not include `0 Hz` (forbids silent DC extrapolation).
    #[default]
    RequireDcPoint,
    /// Opt in to evaluating DC (`0 Hz`) from the fitted passive rational scattering macromodel `S_fit(0)`.
    FromRationalFit,
}

/// Validated passive Touchstone N-port specification for MNA simulation.
#[derive(Clone, Debug)]
pub struct TouchstoneNPortSpec {
    data: TouchstoneNP,
    dc_policy: TouchstoneDcPolicy,
    passivity_tol: f64,
    fit_order: Option<usize>,
    fit_rms_tol: f64,
}

impl TouchstoneNPortSpec {
    /// Default scattering passivity tolerance (`σ_max(S) <= 1 + 1e-6`).
    pub const DEFAULT_PASSIVITY_TOL: f64 = 1e-6;
    /// Default target RMS error for automatic rational order selection.
    pub const DEFAULT_FIT_RMS_TOL: f64 = 5e-3;

    /// Construct a validated N-port specification from an [`electra_ac::touchstone::TouchstoneNP`].
    ///
    /// Rejects empty tables, invalid reference impedances, non-increasing frequencies, and
    /// non-passive datasets (`σ_max(S(f)) > 1 + DEFAULT_PASSIVITY_TOL`).
    pub fn from_touchstone(data: TouchstoneNP) -> Result<Self, NonlinearError> {
        let spec = Self {
            data,
            dc_policy: TouchstoneDcPolicy::RequireDcPoint,
            passivity_tol: Self::DEFAULT_PASSIVITY_TOL,
            fit_order: None,
            fit_rms_tol: Self::DEFAULT_FIT_RMS_TOL,
        };
        spec.validate()?;
        Ok(spec)
    }

    /// Construct from a 1-port [`Touchstone1P`] table.
    pub fn from_1p(data: Touchstone1P) -> Result<Self, NonlinearError> {
        Self::from_touchstone(TouchstoneNP::from(data))
    }

    /// Construct from a 2-port [`Touchstone2P`] table.
    pub fn from_2p(data: Touchstone2P) -> Result<Self, NonlinearError> {
        Self::from_touchstone(TouchstoneNP::from(data))
    }

    /// Parse a Touchstone v1 (`.s1p`/`.s2p`/`.sNp`) or v2.0 text document using
    /// [`TouchstoneNP::parse`], optionally renormalizing all ports to `reference`.
    pub fn parse_str(
        source: &str,
        ports: usize,
        reference: Option<ElectricalImpedance>,
    ) -> Result<Self, NonlinearError> {
        let mut data = TouchstoneNP::parse(source, ports)
            .map_err(|e| NonlinearError::Source(format!("Touchstone parse error: {e}")))?;
        if data.ports != ports {
            return Err(NonlinearError::Source(format!(
                "Touchstone file defines {} ports, expected {ports}",
                data.ports
            )));
        }
        if let Some(z0) = reference {
            let z0_val = z0.into_base();
            if !(z0_val.is_finite() && z0_val > 0.0) {
                return Err(NonlinearError::Source(
                    "Touchstone port reference impedance must be finite and positive".into(),
                ));
            }
            let same = data
                .references
                .iter()
                .all(|r| (r.into_base() - z0_val).abs() <= 1e-12 * z0_val);
            if !same {
                let refs = vec![z0; ports];
                data = data.renormalize(&refs).ok_or_else(|| {
                    NonlinearError::Source(
                        "Touchstone reference impedance renormalization failed".into(),
                    )
                })?;
            }
        }
        Self::from_touchstone(data)
    }

    /// Read and parse a Touchstone file from disk, optionally renormalizing to `reference`.
    pub fn parse_file(
        path: impl AsRef<Path>,
        ports: usize,
        reference: Option<ElectricalImpedance>,
    ) -> Result<Self, NonlinearError> {
        let path = path.as_ref();
        let text = fs::read_to_string(path).map_err(|e| {
            NonlinearError::Source(format!(
                "cannot read Touchstone file '{}': {e}",
                path.display()
            ))
        })?;
        Self::parse_str(&text, ports, reference)
    }

    /// Select DC (`0 Hz`) handling when the tabulated data starts above `0 Hz`.
    #[must_use]
    pub fn with_dc_policy(mut self, policy: TouchstoneDcPolicy) -> Self {
        self.dc_policy = policy;
        self
    }

    /// Set a fixed pole order for transient rational vector fitting.
    pub fn with_fit_order(mut self, order: usize) -> Result<Self, NonlinearError> {
        if order == 0 {
            return Err(NonlinearError::Source(
                "Touchstone rational fit order must be at least 1".into(),
            ));
        }
        self.fit_order = Some(order);
        Ok(self)
    }

    /// Override the scattering passivity tolerance (`σ_max(S) <= 1 + tol`) and re-validate.
    pub fn with_passivity_tolerance(mut self, tol: f64) -> Result<Self, NonlinearError> {
        if !(tol.is_finite() && tol >= 0.0) {
            return Err(NonlinearError::Source(
                "passivity tolerance must be finite and non-negative".into(),
            ));
        }
        self.passivity_tol = tol;
        self.validate()?;
        Ok(self)
    }

    /// Number of ports `N >= 1`.
    #[must_use]
    pub fn ports(&self) -> usize {
        self.data.ports
    }

    /// Inclusive tabulated frequency span `[f_min, f_max]`.
    #[must_use]
    pub fn frequency_bounds(&self) -> (Frequency, Frequency) {
        (
            self.data.points.first().unwrap().0,
            self.data.points.last().unwrap().0,
        )
    }

    /// Per-port real positive reference impedances.
    #[must_use]
    pub fn references(&self) -> &[ElectricalImpedance] {
        &self.data.references
    }

    /// Underlying validated [`TouchstoneNP`] dataset.
    #[must_use]
    pub fn data(&self) -> &TouchstoneNP {
        &self.data
    }

    fn validate(&self) -> Result<(), NonlinearError> {
        let n = self.data.ports;
        if n == 0 {
            return Err(NonlinearError::Source(
                "Touchstone network must have at least 1 port".into(),
            ));
        }
        if self.data.references.len() != n
            || !self
                .data
                .references
                .iter()
                .all(|r| r.into_base().is_finite() && r.into_base() > 0.0)
        {
            return Err(NonlinearError::Source(
                "Touchstone port reference impedances must be finite and positive".into(),
            ));
        }
        if self.data.points.is_empty() {
            return Err(NonlinearError::Source(
                "Touchstone dataset contains no frequency points".into(),
            ));
        }
        let mut prev: Option<f64> = None;
        for (freq, mat) in &self.data.points {
            let f = freq.into_base();
            if !(f.is_finite() && f >= 0.0) {
                return Err(NonlinearError::Source(
                    "Touchstone frequencies must be finite and non-negative".into(),
                ));
            }
            if prev.is_some_and(|p| f <= p) {
                return Err(NonlinearError::Source(
                    "Touchstone frequencies must be strictly increasing".into(),
                ));
            }
            prev = Some(f);
            if mat.len() != n * n || !mat.iter().all(|z| z.re.is_finite() && z.im.is_finite()) {
                return Err(NonlinearError::Source(
                    "Touchstone S-matrix entries must be finite and N x N".into(),
                ));
            }
        }
        let Some((sv, worst_f)) = self.data.max_singular_value() else {
            return Err(NonlinearError::Source(
                "Touchstone passivity check failed on non-finite data".into(),
            ));
        };
        if sv > 1.0 + self.passivity_tol {
            return Err(NonlinearError::Source(format!(
                "Touchstone dataset is non-passive: max singular value {sv:.6} exceeds 1 + {:.1e} at {:.6e} Hz",
                self.passivity_tol,
                worst_f.into_base()
            )));
        }
        Ok(())
    }

    /// Evaluate the tabulated `N × N` scattering matrix at `frequency` using piecewise-linear
    /// complex interpolation in frequency.
    ///
    /// Returns an explicit out-of-band error when `frequency` falls outside `[f_min, f_max]`.
    /// Because the unit operator-norm ball `{S : σ_max(S) <= 1}` is convex, linear interpolation
    /// between passive tabulated points preserves passivity at every in-band frequency.
    pub fn s_at(&self, frequency: Frequency) -> Result<Vec<Complex64>, NonlinearError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f >= 0.0) {
            return Err(NonlinearError::Source(
                "AC frequency must be finite and non-negative".into(),
            ));
        }
        let pts = &self.data.points;
        let f_min = pts.first().unwrap().0.into_base();
        let f_max = pts.last().unwrap().0.into_base();
        let tol_lo = 1e-12 * f_min;
        let tol_hi = 1e-12 * f_max;
        if f < f_min - tol_lo || f > f_max + tol_hi {
            return Err(NonlinearError::Source(format!(
                "AC frequency {f:.6e} Hz is out of band for Touchstone data [{f_min:.6e}, {f_max:.6e}] Hz (extrapolation forbidden)"
            )));
        }
        let f_clamped = f.clamp(f_min, f_max);
        if pts.len() == 1 || f_clamped <= f_min {
            return Ok(pts[0].1.clone());
        }
        if f_clamped >= f_max {
            return Ok(pts.last().unwrap().1.clone());
        }
        let hi = pts.partition_point(|(pf, _)| pf.into_base() < f_clamped);
        if hi == 0 {
            return Ok(pts[0].1.clone());
        }
        let lo = hi - 1;
        let f0 = pts[lo].0.into_base();
        let f1 = pts[hi].0.into_base();
        let alpha = ((f_clamped - f0) / (f1 - f0)).clamp(0.0, 1.0);
        let one_minus = 1.0 - alpha;
        let s0 = &pts[lo].1;
        let s1 = &pts[hi].1;
        Ok(s0
            .iter()
            .zip(s1)
            .map(|(&a, &b)| a * one_minus + b * alpha)
            .collect())
    }

    /// Evaluate the real `N × N` DC scattering matrix `S(0)` according to `self.dc_policy`.
    ///
    /// Fails closed when `f_min > 0 Hz` and `dc_policy == TouchstoneDcPolicy::RequireDcPoint`.
    pub fn dc_s_matrix(&self) -> Result<Vec<f64>, NonlinearError> {
        let (f_min, _) = self.frequency_bounds();
        if f_min.into_base() == 0.0 {
            let s0 = &self.data.points[0].1;
            let max_im = s0.iter().map(|z| z.im.abs()).fold(0_f64, f64::max);
            if max_im > 1e-6 {
                return Err(NonlinearError::Source(format!(
                    "Touchstone DC (0 Hz) S-matrix must be real, got max |Im| = {max_im:.3e}"
                )));
            }
            return Ok(s0.iter().map(|z| z.re).collect());
        }
        match self.dc_policy {
            TouchstoneDcPolicy::RequireDcPoint => Err(NonlinearError::Source(format!(
                "Touchstone dataset starts at {:.6e} Hz (no 0 Hz DC point); DC extrapolation is forbidden (set dc=fit or TouchstoneDcPolicy::FromRationalFit to opt in)",
                f_min.into_base()
            ))),
            TouchstoneDcPolicy::FromRationalFit => {
                let (model, _) = self.fit_passive_model()?;
                let s0 = model.at(Frequency::from_base(0.0));
                Ok(s0.iter().map(|z| z.re).collect())
            }
        }
    }

    /// Fit a common-pole passive rational scattering macromodel `S_fit(s)` via
    /// [`fit_rational_matrix`] and verify/enforce passivity across DC, the tabulated band,
    /// high frequencies, and `s -> ∞`.
    pub fn fit_passive_model(
        &self,
    ) -> Result<(RationalMatrixModel, PassivityReport), NonlinearError> {
        let n = self.data.ports;
        let k_pts = self.data.points.len();
        if k_pts < 3 {
            return Err(NonlinearError::Source(
                "Touchstone transient macromodel requires at least 3 frequency points".into(),
            ));
        }
        let max_order = k_pts.saturating_sub(2).min(24);
        let candidate_orders: Vec<usize> = match self.fit_order {
            Some(ord) => {
                if ord > k_pts.saturating_sub(2) {
                    return Err(NonlinearError::Source(format!(
                        "requested Touchstone rational fit order {ord} exceeds available frequency points ({k_pts})"
                    )));
                }
                vec![ord]
            }
            None => [4usize, 8, 12, 16, 20]
                .into_iter()
                .filter(|&o| o <= max_order)
                .chain(std::iter::once(max_order.clamp(1, 16)))
                .collect(),
        };

        let check_freqs = self.passivity_check_grid();
        let mut best: Option<(RationalMatrixModel, PassivityReport)> = None;

        for ord in candidate_orders {
            let opts = VectorFitOptions {
                order: ord,
                iterations: 10,
                relax: true,
                enforce_stability: true,
                fit_constant: true,
                fit_proportional: false,
            };
            let Ok(mut model) = fit_rational_matrix(n, n, &self.data.points, opts) else {
                continue;
            };
            if !model.is_stable() {
                continue;
            }
            let report = model.enforce_scattering_passivity_with_data(
                &self.data.points,
                &check_freqs,
                self.passivity_tol,
            );
            if !report.is_passive {
                continue;
            }
            let rms = model.rms_error;
            if best.as_ref().is_none_or(|(b, _)| rms < b.rms_error) {
                best = Some((model, report));
            }
            if self.fit_order.is_none() && rms <= self.fit_rms_tol {
                break;
            }
        }

        let Some((model, report)) = best else {
            return Err(NonlinearError::Source(
                "failed to construct a stable passive rational macromodel for Touchstone data"
                    .into(),
            ));
        };
        if !report.is_passive {
            return Err(NonlinearError::Source(format!(
                "fitted Touchstone macromodel is non-passive: σ_max = {:.6} at {:.6e} Hz",
                report.max_singular_value,
                report.worst_frequency.into_base()
            )));
        }
        Ok((model, report))
    }

    /// Dense frequency grid covering `[0, 10 * f_max]` plus every tabulated point for passivity checks.
    fn passivity_check_grid(&self) -> Vec<Frequency> {
        let mut freqs: Vec<Frequency> = self.data.points.iter().map(|(f, _)| *f).collect();
        let f_pos_min = self
            .data
            .points
            .iter()
            .map(|(f, _)| f.into_base())
            .filter(|&f| f > 0.0)
            .fold(f64::INFINITY, f64::min);
        let f_max = self.data.points.last().unwrap().0.into_base();
        if f_pos_min.is_finite() && f_max > 0.0 {
            let f_lo = (f_pos_min * 0.1).max(1e-6);
            let f_hi = f_max * 10.0;
            let n_log = 128usize;
            for i in 0..n_log {
                let u = i as f64 / (n_log - 1) as f64;
                freqs.push(Frequency::from_base(f_lo * (f_hi / f_lo).powf(u)));
            }
            let n_lin = 64usize;
            for i in 1..=n_lin {
                let u = i as f64 / n_lin as f64;
                freqs.push(Frequency::from_base(f_max * u));
            }
        }
        freqs
    }
}

/// Guard transconductance away from exact `0.0` so `Couplings::fill` preserves an invariant
/// sparse-matrix pattern across `System::refresh` calls during transient integration.
#[inline]
pub(crate) fn guard_vccs(value: f64) -> ElectricConductance {
    let v = if value.abs() < 1e-24 { 1e-24 } else { value };
    ElectricConductance::from_base(v)
}

/// Placed Touchstone N-port element inside a [`super::NonlinearCircuit`] / `Network`.
#[derive(Clone)]
pub(crate) struct PlacedNPort {
    /// Element name (for diagnostics).
    pub name: String,
    /// Port terminal pairs `[p_k, m_k]` (`k = 0..N`).
    pub ports: Vec<[usize; 2]>,
    /// Validated Touchstone specification.
    pub spec: TouchstoneNPortSpec,
    /// Auxiliary wave-current nodes `w_0 .. w_{N-1}` representing `u_k = sqrt(Z_{0,k}) * I_k`.
    pub aux_nodes: Vec<usize>,
    /// All part indices stamped into `Closed::circuit` for DC / transient realization
    /// (stripped when assembling tabulated [`super::SmallSignal`] AC).
    pub dc_parts: Vec<usize>,
    /// Indices into `circuit.controlled` for `(delta_{ij} + G_{S,ij})` VCCS entries (row-major `N*N`).
    pub u_controls: Vec<usize>,
    /// Indices into `circuit.controlled` for `-(delta_{ij} - G_{S,ij})/sqrt(Z_{0,j})` VCCS entries (`N*N`).
    pub v_controls: Vec<usize>,
    /// Indices into `circuit.parts` for the `N` history current sources `2 * h_{S,i}` at `w_i -> 0`.
    pub hist_parts: Vec<usize>,
}

/// Rounding grain scale for pole state LTE guards (matches `tran.rs`).
const POLE_ROUNDING: f64 = 4.0 * f64::EPSILON;

/// Shared real or conjugate-pair pole for an `N`-port rational scattering macromodel
/// (`dx_j/dt = p * x_j + a_j` for each port `j = 0..N`, contributing `Re(sum_j c_{ij} x_j)` to `b_i`).
#[derive(Clone, Debug)]
struct SharedPole {
    p: Complex64,
    /// Row-major `N × N` effective residue matrix (`R_k` for real pole, `2 * R_k` for conjugate pair).
    c: Vec<Complex64>,
    /// State vectors `x[slot][j]` at `[start, middle, end]`.
    x: [Vec<Complex64>; 3],
    /// State derivatives `dx[slot][j]` at `[start, middle, end]`.
    dx: [Vec<Complex64>; 3],
    /// Per-port state rounding grain for LTE filtering.
    grain: Vec<f64>,
    backup_x: Vec<Complex64>,
    backup_dx: Vec<Complex64>,
}

impl SharedPole {
    fn from_model(model: &RationalMatrixModel) -> Vec<Self> {
        let n = model.rows;
        let mut poles = Vec::new();
        let mut i = 0usize;
        while i < model.poles.len() {
            let p = model.poles[i].into_base();
            let r = &model.residues[i];
            if p.im.abs() > 1e-12 * p.re.abs().max(1.0) && i + 1 < model.poles.len() {
                let c: Vec<Complex64> = r.iter().map(|&z| z * 2.0).collect();
                poles.push(Self::new(n, p, c));
                i += 2;
            } else {
                let c: Vec<Complex64> = r.iter().map(|z| Complex64::new(z.re, 0.0)).collect();
                poles.push(Self::new(n, Complex64::new(p.re, 0.0), c));
                i += 1;
            }
        }
        poles
    }

    fn new(n: usize, p: Complex64, c: Vec<Complex64>) -> Self {
        let z = Complex64::new(0.0, 0.0);
        Self {
            p,
            c,
            x: [vec![z; n], vec![z; n], vec![z; n]],
            dx: [vec![z; n], vec![z; n], vec![z; n]],
            grain: vec![0.0; n],
            backup_x: vec![z; n],
            backup_dx: vec![z; n],
        }
    }

    fn init_dc(&mut self, a_dc: &[f64]) {
        let z = Complex64::new(0.0, 0.0);
        for (j, &a) in a_dc.iter().enumerate() {
            let x0 = Complex64::new(-a, 0.0) / self.p;
            self.x[0][j] = x0;
            self.x[1][j] = x0;
            self.x[2][j] = x0;
            self.dx[0][j] = z;
            self.dx[1][j] = z;
            self.dx[2][j] = z;
            self.grain[j] = POLE_ROUNDING * x0.norm();
            self.backup_x[j] = x0;
            self.backup_dx[j] = z;
        }
    }

    /// Accumulate this pole's contribution into `g_s` (`N*N`) and `h_s` (`N`) for the stage.
    fn add_companion(
        &self,
        n: usize,
        rate: f64,
        stage_kind: u8,
        ahead: f64,
        g_s: &mut [f64],
        h_s: &mut [f64],
    ) {
        let inv = Complex64::new(1.0, 0.0) / (Complex64::new(rate, 0.0) - self.p);
        let mut past_inv = Vec::with_capacity(n);
        for j in 0..n {
            let known = match stage_kind {
                0 => Complex64::new(0.0, 0.0),
                1 => self.dx[0][j] / rate,
                _ => (self.x[1][j] - self.x[0][j]) * ahead,
            };
            past_inv.push((self.x[0][j] + known) * rate * inv);
        }
        for i in 0..n {
            let mut h_acc = 0.0;
            for j in 0..n {
                let cij = self.c[i * n + j];
                g_s[i * n + j] += (cij * inv).re;
                h_acc += (cij * past_inv[j]).re;
            }
            h_s[i] += h_acc;
        }
    }

    fn update_stage(&mut self, n: usize, rate: f64, stage_kind: u8, ahead: f64, a_stage: &[f64]) {
        let inv = Complex64::new(1.0, 0.0) / (Complex64::new(rate, 0.0) - self.p);
        let slot = if stage_kind == 1 { 1 } else { 2 };
        for (j, &a_val) in a_stage.iter().enumerate().take(n) {
            let known = match stage_kind {
                0 => Complex64::new(0.0, 0.0),
                1 => self.dx[0][j] / rate,
                _ => (self.x[1][j] - self.x[0][j]) * ahead,
            };
            let past = (self.x[0][j] + known) * rate;
            let x_new = (Complex64::new(a_val, 0.0) + past) * inv;
            let dx_new = ((x_new - self.x[0][j]) - known) * rate;
            self.grain[j] = self.grain[j].max(POLE_ROUNDING * x_new.norm());
            self.x[slot][j] = x_new;
            self.dx[slot][j] = dx_new;
        }
    }

    /// Accumulate this pole's TR-BDF2 / Euler local truncation error contribution into `e_b`.
    fn add_lte(&self, n: usize, rate: f64, weights: [f64; 3], rough: f64, e_b: &mut [f64]) {
        let inv = Complex64::new(1.0, 0.0) / (Complex64::new(rate, 0.0) - self.p);
        let mut err_x = Vec::with_capacity(n);
        for j in 0..n {
            let e_flow = self.dx[0][j] * weights[0]
                + self.dx[1][j] * weights[1]
                + self.dx[2][j] * weights[2];
            let mag = e_flow.norm();
            let left = mag - rough * self.grain[j];
            let filtered = if left < 0.0 {
                Complex64::new(0.0, 0.0)
            } else if mag > 0.0 && left.is_finite() {
                e_flow * (left / mag)
            } else {
                e_flow
            };
            err_x.push(filtered * inv);
        }
        for (i, eb_i) in e_b.iter_mut().enumerate().take(n) {
            let mut acc = 0.0;
            for (j, &ex) in err_x.iter().enumerate().take(n) {
                acc += (self.c[i * n + j] * ex).re;
            }
            *eb_i += acc;
        }
    }

    fn accept(&mut self) {
        self.x.swap(0, 2);
        self.dx.swap(0, 2);
    }

    fn keep_start(&mut self, save: bool) {
        if save {
            self.backup_x.clone_from(&self.x[0]);
            self.backup_dx.clone_from(&self.dx[0]);
        } else {
            self.x[0].clone_from(&self.backup_x);
            self.dx[0].clone_from(&self.backup_dx);
        }
    }
}

/// Transient TR-BDF2 shared-pole recursive-convolution companion for a placed Touchstone N-port.
pub(crate) struct NPortCompanion {
    n: usize,
    ports: Vec<[usize; 2]>,
    aux_nodes: Vec<usize>,
    inv_sqrt_z0: Vec<f64>,
    u_controls: Vec<usize>,
    v_controls: Vec<usize>,
    hist_parts: Vec<usize>,
    d: Vec<f64>,
    poles: Vec<SharedPole>,
}

impl NPortCompanion {
    /// Fit a passive rational scattering macromodel and initialize states from the DC operating point.
    pub(crate) fn new(placed: &PlacedNPort, dc_volts: &[f64]) -> Result<Self, NonlinearError> {
        let n = placed.spec.ports();
        let (model, _report) = placed.spec.fit_passive_model()?;
        let inv_sqrt_z0: Vec<f64> = placed
            .spec
            .references()
            .iter()
            .map(|r| r.into_base().sqrt().recip())
            .collect();

        // Extract exact DC incident waves from converged DC OP to initialize pole states.
        let mut a_dc = vec![0.0; n];
        for k in 0..n {
            let [pk, mk] = placed.ports[k];
            let vk = dc_volts[pk] - dc_volts[mk];
            let uk = dc_volts[placed.aux_nodes[k]];
            let v_norm = vk * inv_sqrt_z0[k];
            a_dc[k] = 0.5 * (v_norm + uk);
        }

        let mut poles = SharedPole::from_model(&model);
        for pole in &mut poles {
            pole.init_dc(&a_dc);
        }

        Ok(Self {
            n,
            ports: placed.ports.clone(),
            aux_nodes: placed.aux_nodes.clone(),
            inv_sqrt_z0,
            u_controls: placed.u_controls.clone(),
            v_controls: placed.v_controls.clone(),
            hist_parts: placed.hist_parts.clone(),
            d: model.constant,
            poles,
        })
    }

    /// Update the wave-variable VCCS gains and history current sources in `circuit` for the stage.
    /// Returns `(matrix_changed, history_current_l1_norm)`.
    pub(crate) fn apply_stage(
        &self,
        circuit: &mut crate::Circuit,
        rate: f64,
        stage_kind: u8,
        ahead: f64,
    ) -> (bool, f64) {
        let n = self.n;
        let mut g_s = self.d.clone();
        let mut h_s = vec![0.0; n];
        for pole in &self.poles {
            pole.add_companion(n, rate, stage_kind, ahead, &mut g_s, &mut h_s);
        }
        let mut changed = false;
        let mut hist_sum = 0.0;
        for i in 0..n {
            for j in 0..n {
                let delta = if i == j { 1.0 } else { 0.0 };
                let g_ij = g_s[i * n + j];
                let u_coeff = guard_vccs(delta + g_ij);
                let v_coeff = guard_vccs(-(delta - g_ij) * self.inv_sqrt_z0[j]);
                let u_idx = self.u_controls[i * n + j];
                let v_idx = self.v_controls[i * n + j];
                if !matches!(
                    circuit.controlled[u_idx],
                    crate::device::Controlled::Transconductance(_, old) if old == u_coeff
                ) {
                    circuit.controlled[u_idx] = crate::device::Controlled::Transconductance(
                        [self.aux_nodes[j], 0],
                        u_coeff,
                    );
                    changed = true;
                }
                let [pj, mj] = self.ports[j];
                if !matches!(
                    circuit.controlled[v_idx],
                    crate::device::Controlled::Transconductance(_, old) if old == v_coeff
                ) {
                    circuit.controlled[v_idx] =
                        crate::device::Controlled::Transconductance([pj, mj], v_coeff);
                    changed = true;
                }
            }
            let h_val = 2.0 * h_s[i];
            hist_sum += h_val.abs();
            let h_part = self.hist_parts[i];
            circuit.parts[h_part].element = Element::Current {
                amperes: ElectricCurrent::from_base(h_val),
            };
        }
        (changed, hist_sum)
    }

    /// Update shared-pole states from converged stage voltages.
    pub(crate) fn finish_stage(
        &mut self,
        rate: f64,
        stage_kind: u8,
        ahead: f64,
        diff: impl Fn(usize, usize) -> f64,
    ) {
        let n = self.n;
        let mut a_stage = vec![0.0; n];
        for (j, a_out) in a_stage.iter_mut().enumerate().take(n) {
            let [pj, mj] = self.ports[j];
            let vj = diff(pj, mj);
            let uj = diff(self.aux_nodes[j], 0);
            *a_out = 0.5 * (vj * self.inv_sqrt_z0[j] + uj);
        }
        for pole in &mut self.poles {
            pole.update_stage(n, rate, stage_kind, ahead, &a_stage);
        }
    }

    /// Commit accepted step end states.
    pub(crate) fn accept(&mut self) {
        for pole in &mut self.poles {
            pole.accept();
        }
    }

    /// Save or restore state around `restart` trial steps.
    pub(crate) fn keep_start(&mut self, save: bool) {
        for pole in &mut self.poles {
            pole.keep_start(save);
        }
    }

    /// Inject the TR-BDF2 / Euler local truncation error currents at auxiliary wave nodes `w_i`
    /// into the linear error-response RHS (`leave(node, current)`).
    pub(crate) fn lte_respond(
        &self,
        rate: f64,
        weights: [f64; 3],
        rough: f64,
        leave: &mut impl FnMut(usize, f64),
    ) {
        if self.poles.is_empty() {
            return;
        }
        let mut e_b = vec![0.0; self.n];
        for pole in &self.poles {
            pole.add_lte(self.n, rate, weights, rough, &mut e_b);
        }
        for (&wi, &eb) in self.aux_nodes.iter().zip(&e_b) {
            leave(wi, 2.0 * eb);
        }
    }
}

/// Bookkeeping indices returned by [`stamp_nport_wave_block`].
pub(crate) struct WaveBlockSlots {
    pub aux_nodes: Vec<usize>,
    pub dc_parts: Vec<usize>,
    pub u_controls: Vec<usize>,
    pub v_controls: Vec<usize>,
    pub hist_parts: Vec<usize>,
}

/// Helper to stamp the wave-variable VCCS + history current source block for an N-port into `circuit`
/// at a given DC scattering matrix `dc_s`.
pub(crate) fn stamp_nport_wave_block(
    circuit: &mut crate::Circuit,
    name: &str,
    ports: &[[usize; 2]],
    references: &[ElectricalImpedance],
    dc_s: &[f64],
) -> WaveBlockSlots {
    let n = ports.len();
    let mut aux_nodes = Vec::with_capacity(n);
    let mut dc_parts = Vec::with_capacity(2 * n * n + 2 * n);
    let mut u_controls = Vec::with_capacity(n * n);
    let mut v_controls = Vec::with_capacity(n * n);
    let mut hist_parts = Vec::with_capacity(n);
    let inv_sqrt_z0: Vec<f64> = references
        .iter()
        .map(|r| r.into_base().sqrt().recip())
        .collect();

    for i in 0..n {
        aux_nodes.push(circuit.names.push(name, &format!("#w{i}")));
    }

    // Port current VCCSes: I_i = V(w_i) / sqrt(Z_{0,i}) entering port i from p_i to m_i.
    for (i, &[pi, mi]) in ports.iter().enumerate() {
        let ctrl_idx = circuit.controlled.len();
        circuit
            .controlled
            .push(crate::device::Controlled::Transconductance(
                [aux_nodes[i], 0],
                guard_vccs(inv_sqrt_z0[i]),
            ));
        circuit.part_names.push(name, &format!("#i{i}"));
        dc_parts.push(circuit.parts.len());
        circuit.parts.push(Part {
            positive: pi,
            negative: mi,
            element: Element::Controlled(ctrl_idx),
            waveform: None,
        });
    }

    // Wave-equation VCCSes at auxiliary nodes w_i:
    // sum_j (delta_{ij} + S_{ij}) V(w_j) - sum_j (delta_{ij} - S_{ij})/sqrt(Z_{0,j}) V_j + I_hist_i = 0.
    for i in 0..n {
        let wi = aux_nodes[i];
        for j in 0..n {
            let delta = if i == j { 1.0 } else { 0.0 };
            let sij = dc_s[i * n + j];
            let u_idx = circuit.controlled.len();
            circuit
                .controlled
                .push(crate::device::Controlled::Transconductance(
                    [aux_nodes[j], 0],
                    guard_vccs(delta + sij),
                ));
            u_controls.push(u_idx);
            circuit.part_names.push(name, &format!("#u{i}_{j}"));
            dc_parts.push(circuit.parts.len());
            circuit.parts.push(Part {
                positive: wi,
                negative: 0,
                element: Element::Controlled(u_idx),
                waveform: None,
            });

            let [pj, mj] = ports[j];
            let v_idx = circuit.controlled.len();
            circuit
                .controlled
                .push(crate::device::Controlled::Transconductance(
                    [pj, mj],
                    guard_vccs(-(delta - sij) * inv_sqrt_z0[j]),
                ));
            v_controls.push(v_idx);
            circuit.part_names.push(name, &format!("#v{i}_{j}"));
            dc_parts.push(circuit.parts.len());
            circuit.parts.push(Part {
                positive: wi,
                negative: 0,
                element: Element::Controlled(v_idx),
                waveform: None,
            });
        }

        // History current source at w_i -> 0 (0 A at DC; updated to 2 * h_{S,i} in transient).
        circuit.part_names.push(name, &format!("#h{i}"));
        let h_part = circuit.parts.len();
        hist_parts.push(h_part);
        dc_parts.push(h_part);
        circuit.parts.push(Part {
            positive: wi,
            negative: 0,
            element: Element::Current {
                amperes: ElectricCurrent::default(),
            },
            waveform: None,
        });
    }

    WaveBlockSlots {
        aux_nodes,
        dc_parts,
        u_controls,
        v_controls,
        hist_parts,
    }
}
