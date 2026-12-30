//! Distributed transmission-line elements (`T` lossless and `O` / `LTRA` lossy RLGC)
//! for operating point, small-signal AC, and transient MNA simulation.
//!
//! - **DC operating point**: exact DC limit (lossless short / 1:1 isolated bridge; lossy
//!   hyperbolic Pi network for total `R*LEN` and `G*LEN`).
//! - **Small-signal AC**: exact wave-variable MNA stamping
//!   `(I - S(jω)) V - Z_ref (I + S(jω)) I = 0` driven directly by
//!   [`electra_ac::interconnect::Line::at`], completely free of half-wave / short-circuit poles.
//! - **Transient**: exact Branin method-of-characteristics companion with Hermite/linear
//!   wave history and delayed breakpoints for lossless lines, and delay-extracted Method of
//!   Characteristics (`Y_c(s)` + `P(s) = exp(s TD - γ(s))` fitted via
//!   [`electra_ac::vector_fit::fit_rational`]) with TR-BDF2 recursive convolution for lossy lines.

use super::NonlinearError;
use crate::{Capacitance, ElectricConductance, ElectricalImpedance, Inductance, Time};
use aequitas::systems::si::quantities::Length;
use electra_ac::interconnect::{Line, TwoPort};
use electra_ac::vector_fit::{RationalModel, VectorFitOptions, fit_rational};
use electra_ac::{Complex64, Frequency};
use std::f64::consts::TAU;
use std::ops::Div;

/// Series resistance per unit length (`Ω/m`).
pub type ResistancePerLength = <ElectricalImpedance as Div<Length>>::Output;
/// Series inductance per unit length (`H/m`).
pub type InductancePerLength = <Inductance as Div<Length>>::Output;
/// Shunt conductance per unit length (`S/m`).
pub type ConductancePerLength = <ElectricConductance as Div<Length>>::Output;
/// Shunt capacitance per unit length (`F/m`).
pub type CapacitancePerLength = <Capacitance as Div<Length>>::Output;

/// Parameters of a lossless two-port transmission line (`T` card).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LosslessLineSpec {
    /// Characteristic impedance `Z0` (finite, positive).
    pub impedance: ElectricalImpedance,
    /// One-way propagation delay `TD` (finite, positive).
    pub delay: Time,
}

impl LosslessLineSpec {
    /// Construct a validated lossless transmission-line specification from `Z0` and `TD`.
    pub fn new(impedance: ElectricalImpedance, delay: Time) -> Result<Self, NonlinearError> {
        let z0 = impedance.into_base();
        let td = delay.into_base();
        if !(z0.is_finite() && z0 > 0.0 && td.is_finite() && td > 0.0) {
            return Err(NonlinearError::Source(
                "lossless transmission line requires finite positive Z0 and TD".into(),
            ));
        }
        let spec = Self { impedance, delay };
        if spec.try_line().is_none() {
            return Err(NonlinearError::Source(
                "lossless transmission line L=Z0*TD or C=TD/Z0 overflowed or underflowed finite positive range"
                    .into(),
            ));
        }
        Ok(spec)
    }

    /// Construct a validated lossless transmission line from `Z0`, reference frequency `F`,
    /// and normalized electrical length `NL` (`TD = NL / F`, SPICE default `NL = 0.25`).
    pub fn from_frequency(
        impedance: ElectricalImpedance,
        frequency: Frequency,
        normalized_length: f64,
    ) -> Result<Self, NonlinearError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f > 0.0 && normalized_length.is_finite() && normalized_length > 0.0) {
            return Err(NonlinearError::Source(
                "lossless transmission line requires finite positive F and NL".into(),
            ));
        }
        Self::new(impedance, Time::from_base(normalized_length / f))
    }

    fn try_line(self) -> Option<Line> {
        let z0 = self.impedance.into_base();
        let td = self.delay.into_base();
        Line::new(
            ElectricalImpedance::default(),
            Inductance::from_base(z0 * td),
            ElectricConductance::default(),
            Capacitance::from_base(td / z0),
        )
    }

    /// Convert to the integrated [`electra_ac::interconnect::Line`] (`L = Z0 * TD`, `C = TD / Z0`).
    #[must_use]
    pub fn to_line(self) -> Line {
        self.try_line()
            .expect("validated lossless line has finite positive L and C")
    }
}

/// Parameters of a uniform lossy RLGC transmission line (`O` card / `.model ... LTRA`).
///
/// ```compile_fail
/// use aequitas::systems::si::quantities::Length;
/// use electra_circuit::nonlinear::{
///     CapacitancePerLength, ConductancePerLength, InductancePerLength, LossyLineSpec,
///     ResistancePerLength,
/// };
/// // Swapping R' and L' fails at compile time.
/// let _ = LossyLineSpec::new(
///     InductancePerLength::from_base(250e-9),
///     ResistancePerLength::from_base(1.0),
///     ConductancePerLength::from_base(0.0),
///     CapacitancePerLength::from_base(100e-12),
///     Length::from_base(1.0),
/// );
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LossyLineSpec {
    /// Series resistance per unit length (`>= 0`).
    pub r_per_length: ResistancePerLength,
    /// Series inductance per unit length (`> 0`).
    pub l_per_length: InductancePerLength,
    /// Shunt conductance per unit length (`>= 0`).
    pub g_per_length: ConductancePerLength,
    /// Shunt capacitance per unit length (`> 0`).
    pub c_per_length: CapacitancePerLength,
    /// Physical length (`> 0`).
    pub length: Length,
}

impl LossyLineSpec {
    /// Construct a validated uniform RLGC line specification.
    pub fn new(
        r_per_length: ResistancePerLength,
        l_per_length: InductancePerLength,
        g_per_length: ConductancePerLength,
        c_per_length: CapacitancePerLength,
        length: Length,
    ) -> Result<Self, NonlinearError> {
        let r = r_per_length.into_base();
        let l = l_per_length.into_base();
        let g = g_per_length.into_base();
        let c = c_per_length.into_base();
        let len = length.into_base();
        if !([r, l, g, c, len].iter().all(|v| v.is_finite())
            && r >= 0.0
            && g >= 0.0
            && l > 0.0
            && c > 0.0
            && len > 0.0)
        {
            return Err(NonlinearError::Source(
                "lossy transmission line requires finite R>=0, G>=0, L>0, C>0, LEN>0".into(),
            ));
        }
        let spec = Self {
            r_per_length,
            l_per_length,
            g_per_length,
            c_per_length,
            length,
        };
        if spec.try_line().is_none() {
            return Err(NonlinearError::Source(
                "lossy transmission line totals overflowed finite range".into(),
            ));
        }
        let z_hf = spec.high_freq_impedance().into_base();
        let td = spec.flight_time().into_base();
        if !(z_hf.is_finite() && z_hf > 0.0 && td.is_finite() && td > 0.0) {
            return Err(NonlinearError::Source(
                "lossy transmission line high-frequency impedance or flight time is out of finite positive range"
                    .into(),
            ));
        }
        Ok(spec)
    }

    fn try_line(self) -> Option<Line> {
        let len = self.length.into_base();
        Line::new(
            ElectricalImpedance::from_base(self.r_per_length.into_base() * len),
            Inductance::from_base(self.l_per_length.into_base() * len),
            ElectricConductance::from_base(self.g_per_length.into_base() * len),
            Capacitance::from_base(self.c_per_length.into_base() * len),
        )
    }

    /// Convert to the integrated [`electra_ac::interconnect::Line`].
    #[must_use]
    pub fn to_line(self) -> Line {
        self.try_line()
            .expect("validated lossy line has finite positive L and C")
    }

    /// High-frequency one-way propagation delay `LEN * sqrt(L' * C')`.
    #[must_use]
    pub fn flight_time(self) -> Time {
        self.to_line().flight_time()
    }

    /// High-frequency characteristic impedance `sqrt(L' / C')`.
    #[must_use]
    pub fn high_freq_impedance(self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(
            self.l_per_length.into_base().sqrt() / self.c_per_length.into_base().sqrt(),
        )
    }
}

/// Distributed two-port transmission-line model (`T` lossless or `O`/`LTRA` lossy).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TransmissionLine {
    /// Lossless transmission line (`T` card).
    Lossless(LosslessLineSpec),
    /// Uniform lossy RLGC transmission line (`O` card / `LTRA` model).
    Lossy(LossyLineSpec),
}

impl TransmissionLine {
    /// Integrated [`electra_ac::interconnect::Line`] over the full length.
    #[must_use]
    pub fn to_line(self) -> Line {
        match self {
            Self::Lossless(s) => s.to_line(),
            Self::Lossy(s) => s.to_line(),
        }
    }

    /// Reference impedance (`Z0` for lossless, `sqrt(L'/C')` for lossy).
    #[must_use]
    pub fn reference_impedance(self) -> ElectricalImpedance {
        match self {
            Self::Lossless(s) => s.impedance,
            Self::Lossy(s) => s.high_freq_impedance(),
        }
    }

    /// High-frequency one-way flight time `TD`.
    #[must_use]
    pub fn flight_time(self) -> Time {
        match self {
            Self::Lossless(s) => s.delay,
            Self::Lossy(s) => s.flight_time(),
        }
    }

    /// Total integrated DC series resistance and shunt conductance `(R_tot, G_tot)`.
    #[must_use]
    pub fn dc_totals(self) -> (ElectricalImpedance, ElectricConductance) {
        match self {
            Self::Lossless(_) => (
                ElectricalImpedance::default(),
                ElectricConductance::default(),
            ),
            Self::Lossy(s) => (
                ElectricalImpedance::from_base(s.r_per_length.into_base() * s.length.into_base()),
                ElectricConductance::from_base(s.g_per_length.into_base() * s.length.into_base()),
            ),
        }
    }

    /// Exact DC Pi equivalent `(r_series, g_shunt)` of the uniform line.
    #[must_use]
    pub(crate) fn dc_pi(self) -> (f64, f64) {
        let (r_qty, g_qty) = self.dc_totals();
        let (r_tot, g_tot) = (r_qty.into_base(), g_qty.into_base());
        let gamma = r_tot.sqrt() * g_tot.sqrt();
        let r_series = if gamma > 1e-12 {
            let factor = gamma.sinh() / gamma;
            if factor.is_finite() {
                r_tot * factor
            } else {
                f64::INFINITY
            }
        } else {
            r_tot
        };
        let g_shunt = if gamma > 1.0 {
            (g_tot.sqrt() / r_tot.sqrt()) * (0.5 * gamma).tanh()
        } else if gamma > 1e-12 {
            g_tot * ((0.5 * gamma).tanh() / gamma)
        } else {
            0.5 * g_tot
        };
        (r_series, g_shunt)
    }

    /// Exact power-wave scattering [`TwoPort`] at `frequency` (including `f = 0`)
    /// with reference impedance `self.reference_impedance()`.
    #[must_use]
    pub(crate) fn ac_two_port(self, frequency: Frequency) -> Option<TwoPort> {
        let z0_qty = self.reference_impedance();
        let z0 = z0_qty.into_base();
        let f = frequency.into_base();
        if !f.is_finite() || f < 0.0 || !z0.is_finite() || z0 <= 0.0 {
            return None;
        }
        if f > 0.0 {
            return self.to_line().at(frequency, z0_qty);
        }
        // Exact DC limit (overflow-free hyperbolic form matching `Line::at`).
        let (r_qty, g_qty) = self.dc_totals();
        let (r_tot, g_tot) = (r_qty.into_base(), g_qty.into_base());
        let gamma = r_tot.sqrt() * g_tot.sqrt();
        let (s11, s21) = if gamma == 0.0 {
            if r_tot == 0.0 && g_tot == 0.0 {
                (0.0, 1.0)
            } else if g_tot == 0.0 {
                let u = r_tot / z0;
                if u.is_finite() {
                    (u / (2.0 + u), 2.0 / (2.0 + u))
                } else {
                    (1.0, 0.0)
                }
            } else {
                let v = g_tot * z0;
                if v.is_finite() {
                    (-v / (2.0 + v), 2.0 / (2.0 + v))
                } else {
                    (-1.0, 0.0)
                }
            }
        } else {
            let half_rise = -0.5 * (-2.0 * gamma).exp_m1();
            let (series, shunt) = if gamma <= 1.0 {
                let sinhc = half_rise / gamma;
                ((r_tot / z0) * sinhc, (g_tot * z0) * sinhc)
            } else {
                let z_dc = r_tot.sqrt() / g_tot.sqrt();
                (half_rise * (z_dc / z0), half_rise * (z0 / z_dc))
            };
            if !series.is_finite() {
                (1.0, 0.0)
            } else if !shunt.is_finite() {
                (-1.0, 0.0)
            } else {
                let denom = (2.0 - 2.0 * half_rise) + series + shunt;
                ((series - shunt) / denom, (-gamma).exp() * 2.0 / denom)
            }
        };
        Some(TwoPort {
            reflection: Complex64::new(s11, 0.0),
            transmission: Complex64::new(s21, 0.0),
        })
    }
}

/// Placed transmission line inside a `NonlinearCircuit` / `Network`.
#[derive(Clone)]
pub(crate) struct PlacedLine {
    /// Port nodes `[n1p, n1n, n2p, n2n]`.
    pub nodes: [usize; 4],
    pub spec: TransmissionLine,
    /// Part indices added to `Closed::circuit` to realize the DC operating point.
    pub dc_parts: Vec<usize>,
    /// Internal isolation nodes created only for floating-return DC bridges.
    pub dc_iso_nodes: Vec<usize>,
    /// Part index carrying the DC through-current from port 1 to port 2 (0 V source or R_series),
    /// or `None` when the line is DC-isolated (`r_series` infinite).
    pub dc_series_part: Option<usize>,
    /// Whether `dc_series_part` is a 0 V `Element::Voltage` (true) or `Element::Resistor` (false).
    pub dc_series_is_voltage: bool,
    /// Series DC resistance (`r_series`, `> 0` when `!dc_series_is_voltage`).
    pub dc_series_r: f64,
    /// Shunt DC conductance at each port (`g_shunt`).
    pub dc_shunt_g: f64,
}

impl PlacedLine {
    /// Extract exact DC port currents `[I1_dc, I2_dc]` (positive flowing into `n1p` / `n2p`)
    /// from the converged DC operating point `(volts, amperes)`.
    pub(crate) fn dc_port_currents(&self, volts: &[f64], amperes: &[f64]) -> [f64; 2] {
        let [n1p, n1n, n2p, n2n] = self.nodes;
        let v1 = volts[n1p] - volts[n1n];
        let v2 = volts[n2p] - volts[n2n];
        let i_thru = if self.dc_series_is_voltage {
            self.dc_series_part
                .and_then(|idx| amperes.get(idx).copied())
                .unwrap_or(0.0)
        } else if self.dc_series_r.is_finite() && self.dc_series_r > 0.0 {
            (v1 - v2) / self.dc_series_r
        } else {
            0.0
        };
        [
            i_thru + self.dc_shunt_g * v1,
            -i_thru + self.dc_shunt_g * v2,
        ]
    }
}

/// Rounding grain scale for pole state LTE guards (matches `tran.rs`).
const POLE_ROUNDING: f64 = 4.0 * f64::EPSILON;

/// Real or conjugate-pair pole term `r / (s - p)` (or `2 Re(r / (s - p))` for conjugate pairs)
/// integrated with exact TR-BDF2 recursive convolution.
#[derive(Clone, Debug)]
struct PoleTerm {
    /// Pole location (`re < 0`, `im == 0` for real pole, `im > 0` for conjugate pair).
    p: Complex64,
    /// Effective residue multiplier (`r` for real pole, `2 * r` for conjugate pair so output is `Re(c * x)`).
    c: Complex64,
    /// State `x` at `[start, middle, end]` of the current TR-BDF2 step.
    x: [Complex64; 3],
    /// Derivative `dx/dt = p * x + u` at `[start, middle, end]` of the current step.
    dx: [Complex64; 3],
    /// State rounding grain for LTE filtering.
    grain: f64,
    /// Saved state for `keep_start` rollback during `restart`.
    kept_x: Complex64,
    kept_dx: Complex64,
    /// Saved state for `keep_start(true)` -> `keep_start(false)` inside `restart`.
    backup_x: Complex64,
    backup_dx: Complex64,
}

impl PoleTerm {
    fn from_rational(model: &RationalModel) -> (f64, Vec<Self>) {
        let mut terms = Vec::new();
        let mut i = 0usize;
        while i < model.poles.len() {
            let p = model.poles[i];
            let r = model.residues[i];
            if p.im.abs() > 1e-12 * p.re.abs().max(1.0) && i + 1 < model.poles.len() {
                // Conjugate pair: combine `(p, r)` and `(p*, r*)` into `2 * Re(r / (s - p))`.
                terms.push(Self::new(p, r * 2.0));
                i += 2;
            } else {
                terms.push(Self::new(
                    Complex64::new(p.re, 0.0),
                    Complex64::new(r.re, 0.0),
                ));
                i += 1;
            }
        }
        (model.constant, terms)
    }

    fn new(p: Complex64, c: Complex64) -> Self {
        let z = Complex64::new(0.0, 0.0);
        Self {
            p,
            c,
            x: [z; 3],
            dx: [z; 3],
            grain: 0.0,
            kept_x: z,
            kept_dx: z,
            backup_x: z,
            backup_dx: z,
        }
    }

    fn init_dc(&mut self, u_dc: f64) {
        let x0 = Complex64::new(-u_dc, 0.0) / self.p;
        let z = Complex64::new(0.0, 0.0);
        self.x = [x0, x0, x0];
        self.dx = [z; 3];
        self.grain = POLE_ROUNDING * x0.norm();
        self.kept_x = x0;
        self.kept_dx = z;
        self.backup_x = x0;
        self.backup_dx = z;
    }

    /// Evaluate `(gain, hist)` such that `Re(c * x_stage) = gain * u_stage + hist`.
    fn companion(&self, rate: f64, stage_kind: u8, ahead: f64) -> (f64, f64) {
        let known = match stage_kind {
            0 => Complex64::new(0.0, 0.0),        // Euler
            1 => self.dx[0] / rate,               // Trapezoid
            _ => (self.x[1] - self.x[0]) * ahead, // Backward (BDF2)
        };
        let past = (self.x[0] + known) * rate;
        let inv = Complex64::new(1.0, 0.0) / (Complex64::new(rate, 0.0) - self.p);
        let gain = (self.c * inv).re;
        let hist = (self.c * past * inv).re;
        (gain, hist)
    }

    fn update_stage(&mut self, rate: f64, stage_kind: u8, ahead: f64, u_stage: f64) {
        let known = match stage_kind {
            0 => Complex64::new(0.0, 0.0),
            1 => self.dx[0] / rate,
            _ => (self.x[1] - self.x[0]) * ahead,
        };
        let past = (self.x[0] + known) * rate;
        let inv = Complex64::new(1.0, 0.0) / (Complex64::new(rate, 0.0) - self.p);
        let x_new = (Complex64::new(u_stage, 0.0) + past) * inv;
        let dx_new = ((x_new - self.x[0]) - known) * rate;
        self.grain = self.grain.max(POLE_ROUNDING * x_new.norm());
        let slot = if stage_kind == 1 { 1 } else { 2 };
        self.x[slot] = x_new;
        self.dx[slot] = dx_new;
    }

    fn lte(&self, rate: f64, weights: [f64; 3], rough: f64) -> f64 {
        let e_flow = self.dx[0] * weights[0] + self.dx[1] * weights[1] + self.dx[2] * weights[2];
        let mag = e_flow.norm();
        let left = mag - rough * self.grain;
        let filtered = if left < 0.0 {
            Complex64::new(0.0, 0.0)
        } else if mag > 0.0 && left.is_finite() {
            e_flow * (left / mag)
        } else {
            e_flow
        };
        let inv = Complex64::new(1.0, 0.0) / (Complex64::new(rate, 0.0) - self.p);
        (self.c * filtered * inv).re
    }

    fn accept(&mut self) {
        self.x[0] = self.x[2];
        self.dx[0] = self.dx[2];
        self.kept_x = self.x[0];
        self.kept_dx = self.dx[0];
    }

    fn keep_start(&mut self, save: bool) {
        if save {
            self.backup_x = self.x[0];
            self.backup_dx = self.dx[0];
        } else {
            self.x[0] = self.backup_x;
            self.dx[0] = self.backup_dx;
            self.kept_x = self.backup_x;
            self.kept_dx = self.backup_dx;
        }
    }
}

/// Rational transfer filter `H(s) = d + sum Re(c_k / (s - p_k))` with per-stage TR-BDF2 state.
#[derive(Clone, Debug)]
struct RationalFilter {
    d: f64,
    poles: Vec<PoleTerm>,
}

impl RationalFilter {
    fn from_model(model: &RationalModel) -> Self {
        let (d, poles) = PoleTerm::from_rational(model);
        Self { d, poles }
    }

    fn constant(d: f64) -> Self {
        Self {
            d,
            poles: Vec::new(),
        }
    }

    fn init_dc(&mut self, u_dc: f64) {
        for p in &mut self.poles {
            p.init_dc(u_dc);
        }
    }

    /// Returns `(gain, hist)` such that `y = gain * u + hist` at the current stage.
    fn companion(&self, rate: f64, stage_kind: u8, ahead: f64) -> (f64, f64) {
        let mut gain = self.d;
        let mut hist = 0.0;
        for p in &self.poles {
            let (g, h) = p.companion(rate, stage_kind, ahead);
            gain += g;
            hist += h;
        }
        (gain, hist)
    }

    fn update_stage(&mut self, rate: f64, stage_kind: u8, ahead: f64, u_stage: f64) -> f64 {
        let mut y = self.d * u_stage;
        for p in &mut self.poles {
            p.update_stage(rate, stage_kind, ahead, u_stage);
            let slot = if stage_kind == 1 { 1 } else { 2 };
            y += (p.c * p.x[slot]).re;
        }
        y
    }

    fn accept(&mut self) {
        for p in &mut self.poles {
            p.accept();
        }
    }

    fn keep_start(&mut self, save: bool) {
        for p in &mut self.poles {
            p.keep_start(save);
        }
    }

    fn lte(&self, rate: f64, weights: [f64; 3], rough: f64) -> f64 {
        self.poles.iter().map(|p| p.lte(rate, weights, rough)).sum()
    }
}

/// Time-stamped traveling-wave history buffer supporting exact jump discontinuities
/// (duplicate timestamps) and monotone cubic-Hermite / piecewise-linear interpolation.
#[derive(Clone, Debug)]
struct WaveHistory {
    /// Accepted `(t, f12, f21)` samples in non-decreasing time order.
    samples: Vec<(f64, f64, f64)>,
    /// Number of samples committed before `restart` (`keep_start(true)`).
    backup_len: usize,
}

impl WaveHistory {
    fn new(f12_dc: f64, f21_dc: f64) -> Self {
        Self {
            samples: vec![(0.0, f12_dc, f21_dc)],
            backup_len: 1,
        }
    }

    fn push(&mut self, t: f64, f12: f64, f21: f64) {
        if let Some(&(last_t, _, _)) = self.samples.last() {
            let tol = 1e-15 * last_t.abs().max(t.abs());
            if t < last_t - tol {
                // Roll back stale samples after a restart/rejection.
                while self.samples.len() > 1 && self.samples[self.samples.len() - 1].0 > t {
                    self.samples.pop();
                }
                if self.samples.len() == 1 && self.samples[0].0 > t {
                    self.samples[0] = (t, f12, f21);
                    return;
                }
            }
        }
        let len = self.samples.len();
        if len > 0 {
            let last_t = self.samples[len - 1].0;
            let tol = 1e-15 * last_t.abs().max(t.abs());
            let t_clamped = if t < last_t { last_t } else { t };
            if (t_clamped - last_t).abs() <= tol {
                // Keep at most two entries at a jump instant (pre-jump and post-jump).
                if len >= 2 && (self.samples[len - 2].0 - last_t).abs() <= tol {
                    self.samples[len - 1] = (t_clamped, f12, f21);
                    return;
                }
            }
            self.samples.push((t_clamped, f12, f21));
            return;
        }
        self.samples.push((t, f12, f21));
    }

    fn keep_start(&mut self, save: bool) {
        if save {
            self.backup_len = self.samples.len();
        } else {
            self.samples.truncate(self.backup_len.max(1));
        }
    }

    /// Evaluate `(f12(t), f21(t))` from the accepted history buffer using monotone cubic
    /// Hermite interpolation on smooth spans and exact linear/jump evaluation at corners.
    fn eval(&self, t: f64) -> (f64, f64) {
        let first = self.samples[0];
        if t <= first.0 {
            return (first.1, first.2);
        }
        let last = *self.samples.last().unwrap();
        if t >= last.0 {
            return (last.1, last.2);
        }
        // Find the rightmost index `lo` with `samples[lo].0 <= t`.
        let hi = self.samples.partition_point(|s| s.0 <= t);
        let lo = hi.saturating_sub(1);
        let a = self.samples[lo];
        let b = self.samples[hi];
        let dt = b.0 - a.0;
        if dt <= 0.0 {
            return (b.1, b.2);
        }
        let u = ((t - a.0) / dt).clamp(0.0, 1.0);
        // Compute Fritsch-Carlson monotone Hermite tangents using neighbors when smooth.
        let interp = |pick: fn(&(f64, f64, f64)) -> f64| -> f64 {
            let y0 = pick(&a);
            let y1 = pick(&b);
            let sec = (y1 - y0) / dt;
            let m0 = if lo > 0 && a.0 > self.samples[lo - 1].0 {
                let prev = self.samples[lo - 1];
                let d_prev = (y0 - pick(&prev)) / (a.0 - prev.0);
                if d_prev * sec > 0.0 {
                    2.0 * d_prev * sec / (d_prev + sec)
                } else {
                    0.0
                }
            } else {
                sec
            };
            let m1 = if hi + 1 < self.samples.len() && self.samples[hi + 1].0 > b.0 {
                let next = self.samples[hi + 1];
                let d_next = (pick(&next) - y1) / (next.0 - b.0);
                if d_next * sec > 0.0 {
                    2.0 * d_next * sec / (d_next + sec)
                } else {
                    0.0
                }
            } else {
                sec
            };
            let u2 = u * u;
            let u3 = u2 * u;
            let h00 = 2.0 * u3 - 3.0 * u2 + 1.0;
            let h10 = u3 - 2.0 * u2 + u;
            let h01 = -2.0 * u3 + 3.0 * u2;
            let h11 = u3 - u2;
            h00 * y0 + h10 * dt * m0 + h01 * y1 + h11 * dt * m1
        };
        (interp(|s| s.1), interp(|s| s.2))
    }
}

/// Transient companion state for one placed transmission line (`T` or `O`).
///
/// Each port `k ∈ {0, 1}` is stamped into the transient MNA circuit as a parallel conductance
/// `branches[k]` and current source `sources[k]` (positive from `p+` to `p-`).
///
/// Uses fixed-reference (`Y_0 = 1 / Z_inf`) delay-extracted scattering waves:
/// - `a_k = Y_0 V_k + I_k`, `b_k = Y_0 V_k - I_k`
/// - `b_1(s) = S_{11}(s) a_1(s) + S_{21,de}(s) e^{-s TD} a_2(s)`
/// - `b_2(s) = S_{11}(s) a_2(s) + S_{21,de}(s) e^{-s TD} a_1(s)`
///
/// For lossless and Heaviside distortionless lines, `S_{11} = 0` and `S_{21,de} = exp(-sqrt(RG))`,
/// reducing identically to exact Branin Method of Characteristics. For general dispersive RLGC
/// lines (`R > 0`, `G >= 0`), `S_{11}(s)` and `S_{21,de}(s)` are completely analytic at `s = 0`
/// (free of the `sqrt(s)` branch point of `Y_c(s)`), giving exact DC resistance, strictly physical
/// pole time constants, and guaranteed passivity with zero phantom DC bias.
pub(crate) struct LineCompanion {
    pub nodes: [usize; 4],
    pub delay: f64,
    /// Constant high-frequency reference admittance `Y_0 = 1 / Z_inf`.
    y0: f64,
    /// Circuit `branches` indices for port 1 and port 2 conductances.
    pub branches: [usize; 2],
    /// Circuit `parts` indices for port 1 and port 2 history current sources.
    pub sources: [usize; 2],
    /// Reflection scattering filter `S_{11}(s)` for port 1 and port 2.
    s11: [RationalFilter; 2],
    /// Delay-extracted transmission filter `S_{21,de}(s) = S_{21}(s) e^{+s TD}` for ports 1 and 2.
    s21: [RationalFilter; 2],
    /// Incident-wave history `(t, a1, a2)` where `a_k = Y_0 V_k + I_k`.
    history: WaveHistory,
    /// Stage-computed incident waves `[a1, a2]` at `[start, middle, end]`.
    last_waves: [[f64; 2]; 3],
    /// Last stage reflection companion gain `G_{11}` (for LTE current conversion).
    last_g11: f64,
}

impl LineCompanion {
    /// Build a transient companion model initialized at the converged DC operating point.
    pub(crate) fn new(
        placed: &PlacedLine,
        branches: [usize; 2],
        sources: [usize; 2],
        dc_volts: &[f64],
        dc_amperes: &[f64],
        t_step: f64,
        _t_stop: f64,
    ) -> Result<Self, NonlinearError> {
        let [n1p, n1n, n2p, n2n] = placed.nodes;
        let v1_dc = dc_volts[n1p] - dc_volts[n1n];
        let v2_dc = dc_volts[n2p] - dc_volts[n2n];
        let [i1_dc, i2_dc] = placed.dc_port_currents(dc_volts, dc_amperes);
        let delay = placed.spec.flight_time().into_base();
        let z_inf = placed.spec.reference_impedance().into_base();
        let y0 = 1.0 / z_inf;

        let (mut s11_proto, mut s21_proto) = match placed.spec {
            TransmissionLine::Lossless(_) => {
                (RationalFilter::constant(0.0), RationalFilter::constant(1.0))
            }
            TransmissionLine::Lossy(s) => {
                let len = s.length.into_base();
                let r_tot = s.r_per_length.into_base() * len;
                let l_tot = s.l_per_length.into_base() * len;
                let g_tot = s.g_per_length.into_base() * len;
                let c_tot = s.c_per_length.into_base() * len;
                if r_tot == 0.0 && g_tot == 0.0 {
                    (RationalFilter::constant(0.0), RationalFilter::constant(1.0))
                } else if (r_tot / l_tot - g_tot / c_tot).abs()
                    <= 1e-12 * (r_tot / l_tot).max(g_tot / c_tot)
                {
                    // Exact Heaviside distortionless line: S_11 = 0, S_21_de = exp(-sqrt(R*G)).
                    let atten = (-(r_tot * g_tot).sqrt()).exp();
                    (
                        RationalFilter::constant(0.0),
                        RationalFilter::constant(atten),
                    )
                } else {
                    fit_lossy_scattering(placed.spec, r_tot, l_tot, g_tot, c_tot, delay, t_step)?
                }
            }
        };

        let a1_dc = y0 * v1_dc + i1_dc;
        let a2_dc = y0 * v2_dc + i2_dc;

        let mut s11_2 = s11_proto.clone();
        s11_proto.init_dc(a1_dc);
        s11_2.init_dc(a2_dc);

        let mut s21_2 = s21_proto.clone();
        s21_proto.init_dc(a2_dc);
        s21_2.init_dc(a1_dc);

        Ok(Self {
            nodes: placed.nodes,
            delay,
            y0,
            branches,
            sources,
            s11: [s11_proto, s11_2],
            s21: [s21_proto, s21_2],
            history: WaveHistory::new(a1_dc, a2_dc),
            last_waves: [[a1_dc, a2_dc]; 3],
            last_g11: 0.0,
        })
    }

    /// Initial companion conductance at `rate` for both ports.
    pub(crate) fn conductance(&self, rate: f64) -> f64 {
        let (g11, _) = self.s11[0].companion(rate, 2, 0.0);
        let denom = (1.0 + g11).max(1e-12);
        (self.y0 * (1.0 - g11) / denom).max(1e-15)
    }

    /// Compute the stage companion `(g_eq, [i_h1, i_h2])` at time `t`, TR-BDF2 `rate`,
    /// and stage kind (`0 = Euler, 1 = Trapezoid, 2 = Backward`).
    pub(crate) fn stage_companion(
        &mut self,
        t: f64,
        rate: f64,
        stage_kind: u8,
        ahead: f64,
    ) -> (f64, [f64; 2]) {
        let (a1_del, a2_del) = self.history.eval(t - self.delay);
        let (g11, h11_1) = self.s11[0].companion(rate, stage_kind, ahead);
        let (_, h11_2) = self.s11[1].companion(rate, stage_kind, ahead);
        let (g21_1, h21_1) = self.s21[0].companion(rate, stage_kind, ahead);
        let (g21_2, h21_2) = self.s21[1].companion(rate, stage_kind, ahead);
        let b12 = g21_1 * a2_del + h21_1;
        let b21 = g21_2 * a1_del + h21_2;
        let denom = (1.0 + g11).max(1e-12);
        let g_eq = (self.y0 * (1.0 - g11) / denom).max(1e-15);
        let ih1 = -(h11_1 + b12) / denom;
        let ih2 = -(h11_2 + b21) / denom;
        self.last_g11 = g11;
        (g_eq, [ih1, ih2])
    }

    /// Update internal rational convolution states after a stage solve at time `t`.
    pub(crate) fn finish_stage(
        &mut self,
        t: f64,
        rate: f64,
        stage_kind: u8,
        ahead: f64,
        v1: f64,
        v2: f64,
    ) {
        let (a1_del, a2_del) = self.history.eval(t - self.delay);
        let (g11, h11_1) = self.s11[0].companion(rate, stage_kind, ahead);
        let (_, h11_2) = self.s11[1].companion(rate, stage_kind, ahead);
        let b12 = self.s21[0].update_stage(rate, stage_kind, ahead, a2_del);
        let b21 = self.s21[1].update_stage(rate, stage_kind, ahead, a1_del);
        let denom = (1.0 + g11).max(1e-12);
        let a1 = (2.0 * self.y0 * v1 - (h11_1 + b12)) / denom;
        let a2 = (2.0 * self.y0 * v2 - (h11_2 + b21)) / denom;
        self.s11[0].update_stage(rate, stage_kind, ahead, a1);
        self.s11[1].update_stage(rate, stage_kind, ahead, a2);
        let slot = if stage_kind == 1 { 1 } else { 2 };
        self.last_waves[slot] = [a1, a2];
        self.last_g11 = g11;
    }

    /// Commit accepted step end state at time `t_end` into wave history and pole states.
    pub(crate) fn accept(&mut self, t_end: f64) {
        self.s11[0].accept();
        self.s11[1].accept();
        self.s21[0].accept();
        self.s21[1].accept();
        self.last_waves[0] = self.last_waves[2];
        let [a1, a2] = self.last_waves[0];
        self.history.push(t_end, a1, a2);
    }

    /// Save or restore state around `restart` trial steps.
    pub(crate) fn keep_start(&mut self, save: bool) {
        self.s11[0].keep_start(save);
        self.s11[1].keep_start(save);
        self.s21[0].keep_start(save);
        self.s21[1].keep_start(save);
        self.history.keep_start(save);
    }

    /// Inject TR-BDF2 / Euler local truncation error currents for the lossy rational poles
    /// across both ports into the linear error-response RHS (`leave(node, current)`).
    pub(crate) fn lte_respond(
        &self,
        rate: f64,
        weights: [f64; 3],
        rough: f64,
        leave: &mut impl FnMut(usize, f64),
    ) {
        if self.s11[0].poles.is_empty() && self.s21[0].poles.is_empty() {
            return;
        }
        let denom = (1.0 + self.last_g11).max(1e-12);
        let [p1, m1, p2, m2] = self.nodes;
        let e1 = -(self.s11[0].lte(rate, weights, rough) + self.s21[0].lte(rate, weights, rough))
            / denom;
        let e2 = -(self.s11[1].lte(rate, weights, rough) + self.s21[1].lte(rate, weights, rough))
            / denom;
        leave(p1, e1);
        leave(m1, -e1);
        leave(p2, e2);
        leave(m2, -e2);
    }
}

/// Fit passive fixed-reference (`Z_inf`) delay-extracted scattering filters
/// `(S_{11}(s), S_{21}(s) e^{+s TD})` for a uniform dispersive RLGC line.
///
/// Both `S_{11}(s)` and `S_{21,de}(s)` are analytic at `s = 0` (no `sqrt(s)` singularity),
/// match the exact DC resistance/conductance without any phantom bias, and are verified passive
/// (`max(|S_{11} ± S_{21,de} e^{-jωTD}|) <= 1 + tol`) across DC, `∞`, the sample grid, and
/// every fitted pole resonance.
fn fit_lossy_scattering(
    spec: TransmissionLine,
    r_tot: f64,
    l_tot: f64,
    g_tot: f64,
    c_tot: f64,
    delay: f64,
    t_step: f64,
) -> Result<(RationalFilter, RationalFilter), NonlinearError> {
    // Physical transition timescale of the finite RLGC line (never stretched arbitrarily by t_stop).
    let tau_rc = r_tot * c_tot;
    let tau_rl = if r_tot > 0.0 { l_tot / r_tot } else { 0.0 };
    let tau_gc = if g_tot > 0.0 { c_tot / g_tot } else { 0.0 };
    let tau_phys = delay.max(tau_rc).max(tau_rl).max(tau_gc);
    let f_phys = 1.0 / (TAU * tau_phys);
    let f_lo = (0.01 * f_phys).min(0.01 / delay).max(1e-9);
    let f_hi = (10.0 / t_step.min(delay))
        .max(50.0 / delay)
        .max(100.0 * f_phys);

    let n_log = 96usize;
    let mut s11_samples = Vec::with_capacity(n_log + 1);
    let mut s21_samples = Vec::with_capacity(n_log + 1);
    let mut check_w = Vec::with_capacity(n_log + 65);

    // Exact analytic DC point (f = 0).
    let dc_tp = spec
        .ac_two_port(Frequency::from_base(0.0))
        .ok_or_else(|| NonlinearError::Source("lossy line DC scattering failed".into()))?;
    s11_samples.push((Frequency::from_base(0.0), dc_tp.reflection));
    s21_samples.push((Frequency::from_base(0.0), dc_tp.transmission));
    check_w.push(0.0);

    for i in 0..n_log {
        let u = i as f64 / (n_log - 1) as f64;
        let f = f_lo * (f_hi / f_lo).powf(u);
        let freq = Frequency::from_base(f);
        let tp = spec
            .ac_two_port(freq)
            .ok_or_else(|| NonlinearError::Source("lossy line AC scattering failed".into()))?;
        let w = TAU * f;
        let de = Complex64::cis(w * delay);
        s11_samples.push((freq, tp.reflection));
        s21_samples.push((freq, tp.transmission * de));
        check_w.push(w);
    }
    for i in 1..=64 {
        let u = i as f64 / 64.0;
        check_w.push(TAU * f_hi * 10.0 * u);
    }

    let check_pair_passivity = |m11: &RationalModel, m21: &RationalModel| -> f64 {
        let mut worst =
            (m11.constant.abs() + m21.constant.abs()).max((m11.constant - m21.constant).abs());
        let eval_at = |w: f64| -> f64 {
            let s = Complex64::new(0.0, w);
            let s11 = m11.eval(s);
            let s21 = m21.eval(s) * Complex64::cis(-w * delay);
            (s11 + s21).norm().max((s11 - s21).norm())
        };
        for &w in &check_w {
            worst = worst.max(eval_at(w));
        }
        for p in m11.poles.iter().chain(&m21.poles) {
            if p.im >= 0.0 {
                let sig = p.re.abs();
                for c in [-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0] {
                    let w = p.im + c * sig;
                    if w >= 0.0 && w.is_finite() {
                        worst = worst.max(eval_at(w));
                    }
                }
            }
        }
        worst
    };

    let mut best: Option<(RationalModel, RationalModel, f64)> = None;
    for order in [4usize, 6, 8, 10, 12] {
        let opts = VectorFitOptions {
            order,
            iterations: 12,
            fit_constant: true,
            fit_proportional: false,
            enforce_stability: true,
            relax: true,
        };
        let Ok(mut m11) = fit_rational(&s11_samples, opts) else {
            continue;
        };
        let Ok(mut m21) = fit_rational(&s21_samples, opts) else {
            continue;
        };
        if !m11.is_stable() || !m21.is_stable() {
            continue;
        }
        let peak = check_pair_passivity(&m11, &m21);
        if !peak.is_finite() {
            continue;
        }
        if peak > 1.0 + 1e-6 {
            let scale = 1.0 / (peak * (1.0 + 1e-9));
            m11.constant *= scale;
            for r in &mut m11.residues {
                *r *= scale;
            }
            m21.constant *= scale;
            for r in &mut m21.residues {
                *r *= scale;
            }
            // Recompute RMS error after contraction so selection reflects actual accuracy.
            let mut sq = 0.0;
            for ((f, ref11), (_, ref21)) in s11_samples.iter().zip(&s21_samples) {
                let e11 = (m11.at(*f) - *ref11).norm();
                let e21 = (m21.at(*f) - *ref21).norm();
                sq += e11 * e11 + e21 * e21;
            }
            let rms = (sq / (2 * s11_samples.len()) as f64).sqrt();
            m11.rms_error = rms;
            m21.rms_error = rms;
        }
        let err = m11.rms_error.hypot(m21.rms_error);
        if best.as_ref().is_none_or(|b| err < b.2) {
            best = Some((m11, m21, err));
        }
        if err < 5e-4 {
            break;
        }
    }

    let (m11, m21, _) = best.ok_or_else(|| {
        NonlinearError::Source("lossy line delay-extracted scattering macromodel fit failed".into())
    })?;
    Ok((
        RationalFilter::from_model(&m11),
        RationalFilter::from_model(&m21),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn r8_2_dc_pi_and_ac_zero_hz_do_not_overflow_at_extreme_loss() {
        let spec = LossyLineSpec::new(
            ResistancePerLength::from_base(1e100),
            InductancePerLength::from_base(1e-6),
            ConductancePerLength::from_base(1e100),
            CapacitancePerLength::from_base(1e-10),
            Length::from_base(1e60),
        )
        .unwrap();
        let line = TransmissionLine::Lossy(spec);
        let (r_series, g_shunt) = line.dc_pi();
        assert!(
            r_series.is_infinite() && r_series.is_sign_positive(),
            "expected +inf series resistance for gamma=1e160, got {r_series}"
        );
        assert!(
            (g_shunt - 1.0).abs() < 1e-12,
            "expected semi-infinite DC shunt conductance sqrt(G/R)=1 S, got {g_shunt}"
        );

        let tp = line.ac_two_port(Frequency::from_base(0.0)).unwrap();
        let z0 = spec.high_freq_impedance().into_base(); // sqrt(1e-6 / 1e-10) = 100 Ohm
        let expected_s11 = (1.0 - z0) / (1.0 + z0);
        assert!(
            (tp.reflection.re - expected_s11).abs() < 1e-12 && tp.reflection.im == 0.0,
            "expected semi-infinite DC reflection {expected_s11}, got {:?}",
            tp.reflection
        );
        assert!(
            tp.transmission.norm() < 1e-15,
            "expected zero DC transmission for gamma=1e160, got {:?}",
            tp.transmission
        );
    }

    #[test]
    fn r8_2_extreme_aspect_ratio_small_gamma_does_not_overflow_dc_pi_or_ac_zero_hz() {
        // Case A: r_tot = 1e-318, g_tot = 1e308 => gamma = 1e-5 <= 1.
        // True g_shunt = 0.5 * g_tot = 5e307 S (finite), NOT +inf from sqrt(g_tot)/sqrt(r_tot).
        let spec_shunt = LossyLineSpec::new(
            ResistancePerLength::from_base(1e-318),
            InductancePerLength::from_base(1e-10),
            ConductancePerLength::from_base(1e308),
            CapacitancePerLength::from_base(1e-10),
            Length::from_base(1.0),
        )
        .unwrap();
        let (_, g_shunt) = TransmissionLine::Lossy(spec_shunt).dc_pi();
        assert!(
            g_shunt.is_finite() && (g_shunt - 5e307).abs() / 5e307 < 1e-9,
            "expected finite g_shunt ~ 5e307 S for gamma=1e-5, got {g_shunt}"
        );

        // Case B: r_tot = 1e308, g_tot = 1e-318, z0 = 1e308 => gamma = 1e-5 <= 1, r_tot/z0 = 1.
        // True DC S-parameters: S11 = +1/3, S21 = 2/3, NOT (1.0, 0.0) from z_dc overflow.
        let spec_series = LossyLineSpec::new(
            ResistancePerLength::from_base(1e308),
            InductancePerLength::from_base(1e300),
            ConductancePerLength::from_base(1e-318),
            CapacitancePerLength::from_base(1e-316),
            Length::from_base(1.0),
        )
        .unwrap();
        let tp = TransmissionLine::Lossy(spec_series)
            .ac_two_port(Frequency::from_base(0.0))
            .unwrap();
        let u = 1e308 / spec_series.high_freq_impedance().into_base();
        let expected_s11 = u / (2.0 + u);
        let expected_s21 = 2.0 / (2.0 + u);
        assert!(
            (tp.reflection.re - expected_s11).abs() < 1e-9 && tp.reflection.im == 0.0,
            "expected DC S11 = {expected_s11}, got {:?}",
            tp.reflection
        );
        assert!(
            (tp.transmission.re - expected_s21).abs() < 1e-9 && tp.transmission.im == 0.0,
            "expected DC S21 = {expected_s21}, got {:?}",
            tp.transmission
        );
    }

    #[test]
    fn r8_4_wave_history_preserves_sub_ps_samples_and_sorted_order() {
        let mut h = WaveHistory::new(0.0, 0.0);
        // Sub-femtosecond samples must NOT be merged into t=0 by an absolute 1e-15 tol.
        h.push(1e-16, 1.0, -1.0);
        h.push(2e-16, 2.0, -2.0);
        h.push(3e-16, 3.0, -3.0);
        assert_eq!(h.samples.len(), 4);
        let (f12, f21) = h.eval(1.5e-16);
        assert!(
            (f12 - 1.5).abs() < 1e-9 && (f21 + 1.5).abs() < 1e-9,
            "expected interpolated (1.5, -1.5), got ({f12}, {f21})"
        );

        // Slightly backward timestamp within relative tolerance must preserve non-decreasing order.
        let t_back = 3e-16 * (1.0 - 0.25e-15);
        h.push(t_back, 3.5, -3.5);
        for win in h.samples.windows(2) {
            assert!(
                win[0].0 <= win[1].0,
                "WaveHistory timestamps became unsorted: {:?} > {:?}",
                win[0].0,
                win[1].0
            );
        }
    }
}
