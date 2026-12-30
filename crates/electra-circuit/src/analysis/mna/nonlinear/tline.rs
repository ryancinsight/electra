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
use electra_ac::interconnect::{Line, TwoPort};
use electra_ac::vector_fit::{RationalModel, VectorFitOptions, fit_rational};
use electra_ac::{Complex64, Frequency};
use std::f64::consts::TAU;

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
        Ok(Self { impedance, delay })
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

    /// Convert to the integrated [`electra_ac::interconnect::Line`] (`L = Z0 * TD`, `C = TD / Z0`).
    #[must_use]
    pub fn to_line(self) -> Line {
        let z0 = self.impedance.into_base();
        let td = self.delay.into_base();
        Line::new(
            ElectricalImpedance::default(),
            Inductance::from_base(z0 * td),
            ElectricConductance::default(),
            Capacitance::from_base(td / z0),
        )
        .expect("validated lossless line has finite positive L and C")
    }
}

/// Parameters of a uniform lossy RLGC transmission line (`O` card / `.model ... LTRA`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LossyLineSpec {
    /// Series resistance per unit length (`Ohm / m`, `>= 0`).
    pub r_per_length: f64,
    /// Series inductance per unit length (`H / m`, `> 0`).
    pub l_per_length: f64,
    /// Shunt conductance per unit length (`S / m`, `>= 0`).
    pub g_per_length: f64,
    /// Shunt capacitance per unit length (`F / m`, `> 0`).
    pub c_per_length: f64,
    /// Physical length (`m`, `> 0`).
    pub length: f64,
}

impl LossyLineSpec {
    /// Construct a validated uniform RLGC line specification.
    pub fn new(
        r_per_length: f64,
        l_per_length: f64,
        g_per_length: f64,
        c_per_length: f64,
        length: f64,
    ) -> Result<Self, NonlinearError> {
        if !([
            r_per_length,
            l_per_length,
            g_per_length,
            c_per_length,
            length,
        ]
        .iter()
        .all(|v| v.is_finite())
            && r_per_length >= 0.0
            && g_per_length >= 0.0
            && l_per_length > 0.0
            && c_per_length > 0.0
            && length > 0.0)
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
        Ok(spec)
    }

    fn try_line(self) -> Option<Line> {
        Line::new(
            ElectricalImpedance::from_base(self.r_per_length * self.length),
            Inductance::from_base(self.l_per_length * self.length),
            ElectricConductance::from_base(self.g_per_length * self.length),
            Capacitance::from_base(self.c_per_length * self.length),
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
        ElectricalImpedance::from_base((self.l_per_length / self.c_per_length).sqrt())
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

    /// Reference impedance (`Z0` for lossless, `sqrt(L'/C')` for lossy) in Ohms.
    #[must_use]
    pub fn reference_impedance_ohm(self) -> f64 {
        match self {
            Self::Lossless(s) => s.impedance.into_base(),
            Self::Lossy(s) => s.high_freq_impedance().into_base(),
        }
    }

    /// High-frequency one-way flight time `TD` in seconds.
    #[must_use]
    pub fn flight_time_s(self) -> f64 {
        match self {
            Self::Lossless(s) => s.delay.into_base(),
            Self::Lossy(s) => s.flight_time().into_base(),
        }
    }

    /// Total integrated DC series resistance and shunt conductance `(R_tot, G_tot)`.
    #[must_use]
    pub fn dc_totals(self) -> (f64, f64) {
        match self {
            Self::Lossless(_) => (0.0, 0.0),
            Self::Lossy(s) => (s.r_per_length * s.length, s.g_per_length * s.length),
        }
    }

    /// Exact DC Pi equivalent `(r_series, g_shunt)` of the uniform line.
    #[must_use]
    pub(crate) fn dc_pi(self) -> (f64, f64) {
        let (r_tot, g_tot) = self.dc_totals();
        let gamma = (r_tot * g_tot).sqrt();
        let r_series = if gamma > 1e-12 {
            r_tot * gamma.sinh() / gamma
        } else {
            r_tot
        };
        let g_shunt = if gamma > 1e-12 {
            g_tot * (0.5 * gamma).tanh() / gamma
        } else {
            0.5 * g_tot
        };
        (r_series, g_shunt)
    }

    /// Exact power-wave scattering [`TwoPort`] at `frequency` (including `f = 0`)
    /// with reference impedance `self.reference_impedance_ohm()`.
    #[must_use]
    pub(crate) fn ac_two_port(self, frequency: Frequency) -> Option<TwoPort> {
        let z0 = self.reference_impedance_ohm();
        let f = frequency.into_base();
        if !f.is_finite() || f < 0.0 {
            return None;
        }
        if f > 0.0 {
            return self
                .to_line()
                .at(frequency, ElectricalImpedance::from_base(z0));
        }
        // Exact DC limit (overflow-free hyperbolic form matching `Line::at`).
        let (r_tot, g_tot) = self.dc_totals();
        let gamma = (r_tot * g_tot).sqrt();
        let rise = -(-2.0 * gamma).exp_m1();
        let sinhc = if gamma == 0.0 {
            1.0
        } else {
            rise * 0.5 / gamma
        };
        let series = r_tot / z0 * sinhc;
        let shunt = g_tot * z0 * sinhc;
        let denom = 2.0 - rise + series + shunt;
        Some(TwoPort {
            reflection: Complex64::new((series - shunt) / denom, 0.0),
            transmission: Complex64::new((-gamma).exp() * 2.0 / denom, 0.0),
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
    /// Part index carrying the DC through-current from port 1 to port 2 (0 V source or R_series).
    pub dc_series_part: usize,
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
            amperes.get(self.dc_series_part).copied().unwrap_or(0.0)
        } else {
            (v1 - v2) / self.dc_series_r
        };
        [
            i_thru + self.dc_shunt_g * v1,
            -i_thru + self.dc_shunt_g * v2,
        ]
    }
}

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
        let slot = if stage_kind == 1 { 1 } else { 2 };
        self.x[slot] = x_new;
        self.dx[slot] = dx_new;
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

    fn dc_value(&self) -> f64 {
        let mut val = self.d;
        for p in &self.poles {
            val += (p.c / (-p.p)).re;
        }
        val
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
        let len = self.samples.len();
        if len > 0 {
            let last_t = self.samples[len - 1].0;
            let tol = 1e-15 * last_t.abs().max(1.0);
            if t < last_t - tol {
                // Roll back stale samples after a restart/rejection.
                while self.samples.len() > 1 && self.samples[self.samples.len() - 1].0 > t {
                    self.samples.pop();
                }
            } else if (t - last_t).abs() <= tol {
                // Keep at most two entries at a jump instant (pre-jump and post-jump).
                if len >= 2 && (self.samples[len - 2].0 - last_t).abs() <= tol {
                    self.samples[len - 1] = (t, f12, f21);
                    return;
                }
            }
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
pub(crate) struct LineCompanion {
    pub nodes: [usize; 4],
    pub delay: f64,
    /// Circuit `branches` indices for port 1 and port 2 conductances.
    pub branches: [usize; 2],
    /// Circuit `parts` indices for port 1 and port 2 history current sources.
    pub sources: [usize; 2],
    /// Characteristic admittance filter `Y_c(s)` for port 1 and port 2.
    yc: [RationalFilter; 2],
    /// Delay-extracted propagation filter `P(s)` for port 1 (from 2) and port 2 (from 1).
    prop: [RationalFilter; 2],
    /// Constant DC residual offset `[bias1, bias2]` so `t = 0` matches the exact DC OP.
    dc_bias: [f64; 2],
    /// Traveling-wave outgoing current history `(t, f12, f21)` where `f_k = (Y_c * V_k) + I_k`.
    history: WaveHistory,
    /// Stage-computed outgoing waves `[f12, f21]` at `[start, middle, end]`.
    last_waves: [[f64; 2]; 3],
    /// Last applied history current sources `[i_h1, i_h2]` for stage wave reconstruction.
    last_hist_currents: [f64; 2],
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
        t_stop: f64,
    ) -> Result<Self, NonlinearError> {
        let [n1p, n1n, n2p, n2n] = placed.nodes;
        let v1_dc = dc_volts[n1p] - dc_volts[n1n];
        let v2_dc = dc_volts[n2p] - dc_volts[n2n];
        let [i1_dc, i2_dc] = placed.dc_port_currents(dc_volts, dc_amperes);
        let delay = placed.spec.flight_time_s();
        let z_inf = placed.spec.reference_impedance_ohm();
        let y_inf = 1.0 / z_inf;

        let (mut yc_proto, mut prop_proto) = match placed.spec {
            TransmissionLine::Lossless(_) => (
                RationalFilter::constant(y_inf),
                RationalFilter::constant(1.0),
            ),
            TransmissionLine::Lossy(s) => {
                let r_tot = s.r_per_length * s.length;
                let l_tot = s.l_per_length * s.length;
                let g_tot = s.g_per_length * s.length;
                let c_tot = s.c_per_length * s.length;
                if r_tot == 0.0 && g_tot == 0.0 {
                    (
                        RationalFilter::constant(y_inf),
                        RationalFilter::constant(1.0),
                    )
                } else if (r_tot / l_tot - g_tot / c_tot).abs()
                    <= 1e-12 * (r_tot / l_tot).max(g_tot / c_tot)
                {
                    // Exact Heaviside distortionless line: Y_c(s) = Y_inf, P(s) = exp(-sqrt(R*G)).
                    let atten = (-(r_tot * g_tot).sqrt()).exp();
                    (
                        RationalFilter::constant(y_inf),
                        RationalFilter::constant(atten),
                    )
                } else {
                    fit_lossy_moc(r_tot, l_tot, g_tot, c_tot, delay, t_step, t_stop)?
                }
            }
        };

        let mut yc2 = yc_proto.clone();
        yc_proto.init_dc(v1_dc);
        yc2.init_dc(v2_dc);

        let yc0 = yc_proto.dc_value();
        let f12_dc = yc0 * v1_dc + i1_dc;
        let f21_dc = yc0 * v2_dc + i2_dc;

        let mut prop2 = prop_proto.clone();
        prop_proto.init_dc(f21_dc);
        prop2.init_dc(f12_dc);

        let p0 = prop_proto.dc_value();
        let bias1 = i1_dc - (yc0 * v1_dc - p0 * f21_dc);
        let bias2 = i2_dc - (yc0 * v2_dc - p0 * f12_dc);

        Ok(Self {
            nodes: placed.nodes,
            delay,
            branches,
            sources,
            yc: [yc_proto, yc2],
            prop: [prop_proto, prop2],
            dc_bias: [bias1, bias2],
            history: WaveHistory::new(f12_dc, f21_dc),
            last_waves: [[f12_dc, f21_dc]; 3],
            last_hist_currents: [i1_dc - yc0 * v1_dc, i2_dc - yc0 * v2_dc],
        })
    }

    /// Initial companion conductance at `rate` for both ports.
    pub(crate) fn conductance(&self, rate: f64) -> f64 {
        // Both ports share the same `Y_c(s)` poles and constant.
        let (g, _) = self.yc[0].companion(rate, 2, 0.0);
        g.max(1e-15)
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
        let (f12_del, f21_del) = self.history.eval(t - self.delay);
        let (g1, h_yc1) = self.yc[0].companion(rate, stage_kind, ahead);
        let (_, h_yc2) = self.yc[1].companion(rate, stage_kind, ahead);
        let (gp1, h_p1) = self.prop[0].companion(rate, stage_kind, ahead);
        let (gp2, h_p2) = self.prop[1].companion(rate, stage_kind, ahead);
        let b1 = gp1 * f21_del + h_p1;
        let b2 = gp2 * f12_del + h_p2;
        let ih1 = h_yc1 - b1 + self.dc_bias[0];
        let ih2 = h_yc2 - b2 + self.dc_bias[1];
        self.last_hist_currents = [ih1, ih2];
        (g1.max(1e-15), [ih1, ih2])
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
        let (f12_del, f21_del) = self.history.eval(t - self.delay);
        let yc1_v1 = self.yc[0].update_stage(rate, stage_kind, ahead, v1);
        let yc2_v2 = self.yc[1].update_stage(rate, stage_kind, ahead, v2);
        let b1 = self.prop[0].update_stage(rate, stage_kind, ahead, f21_del);
        let b2 = self.prop[1].update_stage(rate, stage_kind, ahead, f12_del);
        let i1 = yc1_v1 - b1 + self.dc_bias[0];
        let i2 = yc2_v2 - b2 + self.dc_bias[1];
        let f12 = yc1_v1 + i1;
        let f21 = yc2_v2 + i2;
        let slot = if stage_kind == 1 { 1 } else { 2 };
        self.last_waves[slot] = [f12, f21];
    }

    /// Commit accepted step end state at time `t_end` into wave history and pole states.
    pub(crate) fn accept(&mut self, t_end: f64) {
        self.yc[0].accept();
        self.yc[1].accept();
        self.prop[0].accept();
        self.prop[1].accept();
        self.last_waves[0] = self.last_waves[2];
        let [f12, f21] = self.last_waves[0];
        self.history.push(t_end, f12, f21);
    }

    /// Save or restore state around `restart` trial steps.
    pub(crate) fn keep_start(&mut self, save: bool) {
        self.yc[0].keep_start(save);
        self.yc[1].keep_start(save);
        self.prop[0].keep_start(save);
        self.prop[1].keep_start(save);
        self.history.keep_start(save);
    }
}

/// Fit `Y_c(s)` and delay-extracted `P(s) = exp(s TD - γ(s))` for a lossy RLGC line
/// using [`electra_ac::vector_fit::fit_rational`].
fn fit_lossy_moc(
    r_tot: f64,
    l_tot: f64,
    g_tot: f64,
    c_tot: f64,
    delay: f64,
    t_step: f64,
    t_stop: f64,
) -> Result<(RationalFilter, RationalFilter), NonlinearError> {
    let f_lo = (0.01 / t_stop.max(delay)).min(0.01 / delay).max(1e-9);
    let f_hi = (10.0 / t_step.min(delay)).max(50.0 / delay);
    let n_pts = 64usize;
    let mut yc_samples = Vec::with_capacity(n_pts);
    let mut prop_samples = Vec::with_capacity(n_pts);
    for i in 0..n_pts {
        let u = i as f64 / (n_pts - 1) as f64;
        let f = f_lo * (f_hi / f_lo).powf(u);
        let w = TAU * f;
        let z = Complex64::new(r_tot, w * l_tot);
        let y = Complex64::new(g_tot, w * c_tot);
        let yc = (y / z).sqrt();
        let gamma = (z * y).sqrt();
        let p = (Complex64::new(0.0, w * delay) - gamma).exp();
        yc_samples.push((Frequency::from_base(f), yc));
        prop_samples.push((Frequency::from_base(f), p));
    }
    let opts = VectorFitOptions {
        order: 6,
        iterations: 10,
        fit_constant: true,
        fit_proportional: false,
        enforce_stability: true,
        relax: true,
    };
    let yc_model = fit_rational(&yc_samples, opts)
        .map_err(|e| NonlinearError::Source(format!("lossy line Y_c fit failed: {e}")))?;
    let prop_model = fit_rational(&prop_samples, opts)
        .map_err(|e| NonlinearError::Source(format!("lossy line propagation fit failed: {e}")))?;
    Ok((
        RationalFilter::from_model(&yc_model),
        RationalFilter::from_model(&prop_model),
    ))
}
