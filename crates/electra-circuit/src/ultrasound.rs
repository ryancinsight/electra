//! Ultrasound HV pulsers, T/R switches, and reactive-tuning models.
//!
//! Provides `aequitas`-typed, zero-cost (ZST topology markers and typestate builders)
//! electrical models for ultrasound transmit/receive chains, consolidating the pulser,
//! multilevel charge-recovery, T/R switch, and reactive-tuning physics previously
//! duplicated in raw `f64` by downstream drivers.
//!
//! Both fast analytical estimators (switching loss, MOSFET gate/recovery/`C_oss` loss,
//! T/R clamp dissipation and noise figure, reactive tuning) and exact `NonlinearCircuit`
//! MNA stamps for DC, AC small-signal, and transient verification are provided.

use crate::nonlinear::{NonlinearCircuit, NonlinearError};
use crate::{
    BehavioralExpr, Capacitance, Dimensionless, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Frequency, Inductance, Time,
};
use aequitas::systems::si::quantities::{ElectricCharge, Energy, Power};
use std::f64::consts::{PI, TAU};
use std::fmt;
use std::marker::PhantomData;

pub use aequitas::systems::si::levels::{Decibel, NoiseFigure, PowerLevel};

/// Maximum rate of change of the output potential (V/s).
pub type VoltageSlewRate = <ElectricPotential as std::ops::Div<Time>>::Output;

/// Errors returned when constructing or validating ultrasound TX/RX hardware models.
#[derive(Clone, Debug, PartialEq)]
pub enum UltrasoundError {
    /// A parameter is non-finite or outside its physical domain.
    InvalidParameter(&'static str),
    /// A rail voltage range is inverted or non-finite.
    InvalidVoltageRange(&'static str),
    /// A multilevel pulser has fewer than 2 levels.
    InvalidLevelCount(usize),
}

impl fmt::Display for UltrasoundError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter(msg) => write!(f, "invalid ultrasound parameter: {msg}"),
            Self::InvalidVoltageRange(msg) => write!(f, "invalid voltage range: {msg}"),
            Self::InvalidLevelCount(n) => {
                write!(f, "pulser requires at least 2 output levels, got {n}")
            }
        }
    }
}

impl std::error::Error for UltrasoundError {}

// ---------------------------------------------------------------------------
// Voltage Range
// ---------------------------------------------------------------------------

/// Inclusive voltage excursion or rating envelope `[min, max]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VoltageRange {
    /// Most negative rated or excursion voltage.
    pub min: ElectricPotential,
    /// Most positive rated or excursion voltage.
    pub max: ElectricPotential,
}

impl VoltageRange {
    /// Construct a validated voltage range `[min, max]` with `min <= max`.
    pub fn new(min: ElectricPotential, max: ElectricPotential) -> Result<Self, UltrasoundError> {
        let lo = min.into_base();
        let hi = max.into_base();
        if !lo.is_finite() || !hi.is_finite() || lo > hi {
            return Err(UltrasoundError::InvalidVoltageRange(
                "min and max must be finite with min <= max",
            ));
        }
        Ok(Self { min, max })
    }

    /// Symmetric bipolar range `[-v_peak, +v_peak]`.
    pub fn bipolar(v_peak: ElectricPotential) -> Result<Self, UltrasoundError> {
        let v = v_peak.into_base();
        if !v.is_finite() || v < 0.0 {
            return Err(UltrasoundError::InvalidVoltageRange(
                "bipolar peak voltage must be finite and non-negative",
            ));
        }
        Ok(Self {
            min: ElectricPotential::from_base(-v),
            max: v_peak,
        })
    }

    /// Unipolar range `[0, +v_max]`.
    pub fn unipolar(v_max: ElectricPotential) -> Result<Self, UltrasoundError> {
        let v = v_max.into_base();
        if !v.is_finite() || v < 0.0 {
            return Err(UltrasoundError::InvalidVoltageRange(
                "unipolar voltage must be finite and non-negative",
            ));
        }
        Ok(Self {
            min: ElectricPotential::from_base(0.0),
            max: v_max,
        })
    }

    /// Peak-to-peak span `max - min`.
    #[must_use]
    pub fn peak_to_peak(self) -> ElectricPotential {
        ElectricPotential::from_base(self.max.into_base() - self.min.into_base())
    }

    /// Returns `true` if `other` lies completely within `self`.
    #[must_use]
    pub fn contains(self, other: Self) -> bool {
        self.min.into_base() <= other.min.into_base()
            && other.max.into_base() <= self.max.into_base()
    }
}

// ---------------------------------------------------------------------------
// ZST Pulser Topology Markers
// ---------------------------------------------------------------------------

/// Zero-sized marker for a 2-level unipolar pulser (`0 -> +V_pp -> 0`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Unipolar;

/// Zero-sized marker for a 3-level return-to-zero bipolar pulser (`0 -> +V -> 0 -> -V -> 0`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Bipolar;

/// Zero-sized marker for an `N`-level stepped charge-recovery pulser (`LEVELS >= 2`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MultiLevel<const LEVELS: usize>;

/// Zero-sized marker for a switching Class-D resonant/bridge driver.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ClassD;

/// Zero-sized marker for a resonant zero-voltage-switching Class-E driver.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ClassE;

/// Zero-sized marker for a linear push-pull Class-AB transmitter.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LinearClassAB;

/// Compile-time topology descriptor for ultrasound HV pulsers and transmitters.
pub trait PulserTopology: Copy {
    /// Number of discrete output voltage levels (`>= 2`).
    const LEVELS: usize;
    /// Whether intermediate rails can recycle charge (`LEVELS >= 4`).
    const SUPPORTS_CHARGE_RECOVERY: bool;

    /// Dynamic loss factor `k(N, eta_cr)` relative to 2-level `C * V_pp^2` per cycle.
    #[must_use]
    fn level_loss_factor(cr_efficiency: f64) -> f64 {
        level_loss_factor_n(Self::LEVELS, cr_efficiency)
    }

    /// Number of HV supply rail pairs required by this topology.
    #[must_use]
    fn rail_count() -> usize {
        nlevel_rails(Self::LEVELS)
    }

    /// Voltage step per switching edge for peak-to-peak swing `v_pp`.
    #[must_use]
    fn edge_step(v_pp: ElectricPotential) -> ElectricPotential {
        if Self::LEVELS < 2 {
            ElectricPotential::from_base(f64::NAN)
        } else {
            ElectricPotential::from_base(v_pp.into_base() / (Self::LEVELS - 1) as f64)
        }
    }
}

impl PulserTopology for Unipolar {
    const LEVELS: usize = 2;
    const SUPPORTS_CHARGE_RECOVERY: bool = false;
}

impl PulserTopology for Bipolar {
    const LEVELS: usize = 3;
    const SUPPORTS_CHARGE_RECOVERY: bool = false;
}

impl<const LEVELS: usize> PulserTopology for MultiLevel<LEVELS> {
    const LEVELS: usize = LEVELS;
    const SUPPORTS_CHARGE_RECOVERY: bool = LEVELS >= 4;
}

impl PulserTopology for ClassD {
    const LEVELS: usize = 2;
    const SUPPORTS_CHARGE_RECOVERY: bool = false;
}

impl PulserTopology for ClassE {
    const LEVELS: usize = 2;
    const SUPPORTS_CHARGE_RECOVERY: bool = false;
}

impl PulserTopology for LinearClassAB {
    const LEVELS: usize = 2;
    const SUPPORTS_CHARGE_RECOVERY: bool = false;
}

// ---------------------------------------------------------------------------
// Stepwise / N-Level Charge-Recovery Physics (ported from kwavers-driver)
// ---------------------------------------------------------------------------

/// Fraction of edge step remaining when an edge is considered settled (1%).
pub const EDGE_SETTLE_FRACTION: f64 = 0.01;

/// Loss factor `k(N, eta_cr)` of an `N`-level drive relative to 2-level `C * V_pp^2`.
///
/// - `N = 2`: `1.0` (two `V_pp` edges/cycle)
/// - `N = 3`: `0.5` (four `V_pp/2` return-to-zero edges; ground absorbs/returns charge freely)
/// - `N >= 4`: `0.5 * (1 - eta_cr * (1 - 2/(N - 1)))` (Svensson & Koller 1994)
/// - `N < 2`: `NaN`
#[must_use]
pub fn level_loss_factor_n(n_levels: usize, cr_efficiency: f64) -> f64 {
    match n_levels {
        0 | 1 => f64::NAN,
        2 => 1.0,
        _ => {
            let ideal_vs_3lv = 2.0 / (n_levels as f64 - 1.0);
            0.5 * (1.0 - cr_efficiency * (1.0 - ideal_vs_3lv))
        }
    }
}

/// Dynamic (charge/discharge) switching power loss of an `n_levels`-level pulser
/// driving capacitive load `c_load` through peak-to-peak swing `v_pp`.
///
/// `P = duty * f * C * V_pp^2 * k(N, eta_cr)`.
#[must_use]
pub fn dynamic_switching_loss(
    c_load: Capacitance,
    v_pp: ElectricPotential,
    freq: Frequency,
    duty: Dimensionless,
    n_levels: usize,
    cr_efficiency: Dimensionless,
) -> Power {
    let v = v_pp.into_base();
    let p = duty.into_base()
        * freq.into_base()
        * c_load.into_base()
        * v
        * v
        * level_loss_factor_n(n_levels, cr_efficiency.into_base());
    Power::from_base(p)
}

/// Dynamic switching power loss for an `n_levels`-level pulser relative to
/// 3-level return-to-zero dynamic loss `p_3lv`: `2 * p_3lv * k(N, eta_cr)`.
#[must_use]
pub fn nlevel_dynamic_loss(p_3lv: Power, n_levels: usize, cr_efficiency: Dimensionless) -> Power {
    Power::from_base(
        2.0 * p_3lv.into_base() * level_loss_factor_n(n_levels, cr_efficiency.into_base()),
    )
}

/// Dynamic power saved by an `n_levels`-level drive relative to 3-level return-to-zero.
#[must_use]
pub fn nlevel_power_saving(p_3lv: Power, n_levels: usize, cr_efficiency: Dimensionless) -> Power {
    Power::from_base(
        p_3lv.into_base() - nlevel_dynamic_loss(p_3lv, n_levels, cr_efficiency).into_base(),
    )
}

/// Energy dissipated per full drive cycle for an `n_levels`-level pulser.
#[must_use]
pub fn nlevel_energy_per_cycle(
    c_load: Capacitance,
    v_pp: ElectricPotential,
    n_levels: usize,
    cr_efficiency: Dimensionless,
) -> Energy {
    let v = v_pp.into_base();
    Energy::from_base(
        c_load.into_base() * v * v * level_loss_factor_n(n_levels, cr_efficiency.into_base()),
    )
}

/// Electrical-to-acoustic efficiency `P_acoustic / (P_acoustic + P_loss)`.
#[must_use]
pub fn driver_efficiency(p_acoustic: Power, p_loss: Power) -> Dimensionless {
    let pa = p_acoustic.into_base();
    let total = pa + p_loss.into_base();
    if total > 0.0 {
        Dimensionless::from_base(pa / total)
    } else {
        Dimensionless::from_base(0.0)
    }
}

/// Electrical-to-acoustic efficiency for an `n_levels`-level pulser given 3-level reference loss.
#[must_use]
pub fn nlevel_efficiency(
    p_acoustic: Power,
    p_3lv_dynamic: Power,
    n_levels: usize,
    cr_efficiency: Dimensionless,
) -> Dimensionless {
    driver_efficiency(
        p_acoustic,
        nlevel_dynamic_loss(p_3lv_dynamic, n_levels, cr_efficiency),
    )
}

/// Number of HV supply rail pairs required for an `n_levels`-level pulser.
#[must_use]
pub const fn nlevel_rails(n_levels: usize) -> usize {
    if n_levels <= 3 {
        1
    } else if n_levels <= 5 {
        2
    } else {
        n_levels - 2
    }
}

/// Comparison row for standard 3-level vs 5-level drive topologies.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LevelComparison {
    /// Human-readable topology label.
    pub label: &'static str,
    /// Number of discrete output levels.
    pub n_levels: usize,
    /// Charge-recycling efficiency `eta_cr`.
    pub cr_efficiency: Dimensionless,
    /// Dynamic switching power loss.
    pub dynamic_loss: Power,
    /// Power saved relative to 3-level return-to-zero.
    pub power_saving: Power,
    /// Electrical-to-acoustic efficiency.
    pub efficiency: Dimensionless,
    /// Extra HV rail pairs needed beyond 3-level.
    pub additional_rails: usize,
}

/// Zero-allocation comparison of 3-level RTZ, 5-level integrated (eta=0.85), and
/// 5-level external-FET (eta=0.70) charge-recovery topologies.
#[must_use]
pub fn compare_drive_topologies(
    c_load: Capacitance,
    v_pp: ElectricPotential,
    freq: Frequency,
    duty: Dimensionless,
    p_acoustic: Power,
) -> [LevelComparison; 3] {
    let presets: [(&'static str, usize, f64); 3] = [
        ("3-level return-to-zero", 3, 0.0),
        ("5-level integrated", 5, 0.85),
        ("5-level external FET", 5, 0.70),
    ];
    let p_3lv = dynamic_switching_loss(c_load, v_pp, freq, duty, 3, Dimensionless::from_base(0.0));
    presets.map(|(label, n, eta)| {
        let cr = Dimensionless::from_base(eta);
        let dyn_loss = dynamic_switching_loss(c_load, v_pp, freq, duty, n, cr);
        LevelComparison {
            label,
            n_levels: n,
            cr_efficiency: cr,
            dynamic_loss: dyn_loss,
            power_saving: Power::from_base(p_3lv.into_base() - dyn_loss.into_base()),
            efficiency: driver_efficiency(p_acoustic, dyn_loss),
            additional_rails: nlevel_rails(n).saturating_sub(nlevel_rails(3)),
        }
    })
}

// ---------------------------------------------------------------------------
// Reactive Tuning & Class-AB / Class-E Helpers (ported from kwavers-driver)
// ---------------------------------------------------------------------------

/// Reactive drive power `P = duty * f * C * V^2`.
#[must_use]
pub fn reactive_drive_power(
    c: Capacitance,
    v: ElectricPotential,
    freq: Frequency,
    duty: Dimensionless,
) -> Power {
    let vv = v.into_base();
    Power::from_base(duty.into_base() * freq.into_base() * c.into_base() * vv * vv)
}

/// Series or parallel tuning inductor resonating out static capacitance `c0` at `f0`:
/// `L = 1 / ((2 pi f0)^2 C0)`.
#[must_use]
pub fn tuning_inductor(c0: Capacitance, f0: Frequency) -> Inductance {
    let c = c0.into_base();
    let f = f0.into_base();
    if c <= 0.0 || f <= 0.0 {
        return Inductance::from_base(f64::INFINITY);
    }
    let w = TAU * f;
    Inductance::from_base(1.0 / (w * w * c))
}

/// Electrical quality factor `Q = X_C / R_series = 1 / (2 pi f0 C0 R_series)`.
#[must_use]
pub fn load_quality_factor(
    c0: Capacitance,
    f0: Frequency,
    r_series: ElectricalImpedance,
) -> Dimensionless {
    let r = r_series.into_base();
    if r <= 0.0 {
        return Dimensionless::from_base(f64::INFINITY);
    }
    let xc = 1.0 / (TAU * f0.into_base() * c0.into_base());
    Dimensionless::from_base(xc / r)
}

/// Series damping resistor targeting electrical quality factor `q_target`:
/// `R_damp = 1 / (2 pi f0 C0 Q_target)`.
#[must_use]
pub fn damping_resistor(
    c0: Capacitance,
    f0: Frequency,
    q_target: Dimensionless,
) -> ElectricalImpedance {
    let q = q_target.into_base();
    if q <= 0.0 {
        return ElectricalImpedance::from_base(f64::INFINITY);
    }
    ElectricalImpedance::from_base(1.0 / (TAU * f0.into_base() * c0.into_base() * q))
}

/// Approximate 1/e ringdown duration in carrier cycles: `Q / pi`.
#[must_use]
pub fn ringdown_cycles(q: Dimensionless) -> Dimensionless {
    Dimensionless::from_base(q.into_base() / PI)
}

/// Switching-node LC ringing peak overshoot voltage above the supply rail:
/// `V_ring = I_peak * sqrt(L_loop / C_sw)`.
#[must_use]
pub fn switching_node_ringing(
    i_peak: ElectricCurrent,
    l_loop: Inductance,
    c_sw: Capacitance,
) -> ElectricPotential {
    let l = l_loop.into_base();
    let c = c_sw.into_base();
    if l <= 0.0 || c <= 0.0 {
        return ElectricPotential::from_base(0.0);
    }
    ElectricPotential::from_base(i_peak.into_base() * (l / c).sqrt())
}

/// Ideal push-pull Class-AB conduction efficiency `(pi / 4) * (V_peak / V_rail)`
/// clamped to `[0, pi/4]`.
#[must_use]
pub fn class_ab_conduction_efficiency(
    v_peak: ElectricPotential,
    v_rail: ElectricPotential,
) -> Dimensionless {
    let vr = v_rail.into_base();
    if vr <= 0.0 {
        return Dimensionless::from_base(0.0);
    }
    let m = (v_peak.into_base() / vr).clamp(0.0, 1.0);
    Dimensionless::from_base((PI / 4.0) * m)
}

/// Nominal Sokal (1975) optimum Class-E shunt capacitance for 50% duty cycle:
/// `C_shunt = 1 / (2 pi f0 R_load * 5.447)`.
#[must_use]
pub fn class_e_shunt_capacitance(f0: Frequency, r_load: ElectricalImpedance) -> Capacitance {
    let w = TAU * f0.into_base();
    let r = r_load.into_base();
    if w <= 0.0 || r <= 0.0 {
        return Capacitance::from_base(0.0);
    }
    Capacitance::from_base(1.0 / (w * r * 5.447))
}

/// Nominal Sokal (1975) Class-E series tank inductance for loaded quality factor `Q_L`:
/// `L_series = Q_L * R_load / (2 pi f0)`.
#[must_use]
pub fn class_e_series_inductance(
    f0: Frequency,
    r_load: ElectricalImpedance,
    q_l: Dimensionless,
) -> Inductance {
    let w = TAU * f0.into_base();
    if w <= 0.0 {
        return Inductance::from_base(0.0);
    }
    Inductance::from_base(q_l.into_base() * r_load.into_base() / w)
}

// ---------------------------------------------------------------------------
// Output Stage, Dwell Pattern, and Pulser Dissipation (ported from kwavers-driver)
// ---------------------------------------------------------------------------

/// One MOSFET conduction path (source, sink, or active return-to-zero clamp).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OutputPath {
    /// On-state channel resistance `R_on`.
    pub r_on: ElectricalImpedance,
    /// Peak current capability `I_peak` (`INFINITY` for purely resistive model).
    pub peak_current: ElectricCurrent,
}

impl OutputPath {
    /// Construct an output path with explicit `R_on` and peak current limit.
    #[must_use]
    pub const fn new(r_on: ElectricalImpedance, peak_current: ElectricCurrent) -> Self {
        Self { r_on, peak_current }
    }

    /// Construct a purely resistive path with no current saturation.
    #[must_use]
    pub const fn resistive(r_on: ElectricalImpedance) -> Self {
        Self::new(r_on, ElectricCurrent::from_base(f64::INFINITY))
    }

    /// Unclamped peak current demanded by an edge of magnitude `step` through `r_on + r_series`.
    #[must_use]
    pub fn demanded_current(
        self,
        step: ElectricPotential,
        r_series: ElectricalImpedance,
    ) -> ElectricCurrent {
        let r = self.r_on.into_base() + r_series.into_base();
        if r > 0.0 {
            ElectricCurrent::from_base(step.into_base().abs() / r)
        } else {
            ElectricCurrent::from_base(f64::INFINITY)
        }
    }

    /// Returns `true` if the path enters current-limited slewing for this edge.
    #[must_use]
    pub fn saturates(self, step: ElectricPotential, r_series: ElectricalImpedance) -> bool {
        self.demanded_current(step, r_series).into_base() > self.peak_current.into_base()
    }

    /// Fraction of edge energy dissipated in the external series resistor `r_series`
    /// (accounting for constant-current saturation during slewing).
    #[must_use]
    pub fn series_share(self, step: ElectricPotential, r_series: ElectricalImpedance) -> f64 {
        let rs = r_series.into_base();
        let r = self.r_on.into_base() + rs;
        if r <= 0.0 {
            return 0.0;
        }
        let s = step.into_base().abs();
        if !self.saturates(step, r_series) {
            return rs / r;
        }
        let i_sat = self.peak_current.into_base();
        rs * i_sat * (2.0 * s - i_sat * r) / (s * s)
    }

    /// Time to settle within `EDGE_SETTLE_FRACTION` (1%) of an edge step into `c_load`.
    #[must_use]
    pub fn edge_time(
        self,
        step: ElectricPotential,
        r_series: ElectricalImpedance,
        c_load: Capacitance,
    ) -> Time {
        let s = step.into_base().abs();
        if s == 0.0 {
            return Time::from_base(0.0);
        }
        let r = self.r_on.into_base() + r_series.into_base();
        let c = c_load.into_base();
        let settled = EDGE_SETTLE_FRACTION * s;
        let i_sat = self.peak_current.into_base();
        let v1 = if self.saturates(step, r_series) {
            i_sat * r
        } else {
            s
        };
        let slew = if v1 < s {
            c * (s - v1.max(settled)) / i_sat
        } else {
            0.0
        };
        let tail = if v1 > settled {
            r * c * (v1 / settled).ln()
        } else {
            0.0
        };
        Time::from_base(slew + tail)
    }
}

/// Complete MOSFET output stage of an HV pulser.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OutputStage {
    /// High-side sourcing switch path.
    pub source: OutputPath,
    /// Low-side sinking switch path.
    pub sink: OutputPath,
    /// Optional dedicated active return-to-zero clamp path.
    pub zero_clamp: Option<OutputPath>,
}

impl OutputStage {
    /// Symmetric purely resistive output stage with no separate clamp path.
    #[must_use]
    pub const fn resistive(r_on: ElectricalImpedance) -> Self {
        Self {
            source: OutputPath::resistive(r_on),
            sink: OutputPath::resistive(r_on),
            zero_clamp: None,
        }
    }

    /// Scale all on-resistances by `factor` (e.g. for junction-temperature derating).
    #[must_use]
    pub fn with_r_on_scaled(self, factor: f64) -> Self {
        let scale = |p: OutputPath| {
            OutputPath::new(
                ElectricalImpedance::from_base(p.r_on.into_base() * factor),
                p.peak_current,
            )
        };
        Self {
            source: scale(self.source),
            sink: scale(self.sink),
            zero_clamp: self.zero_clamp.map(scale),
        }
    }
}

/// Dwell timing pattern across output steps in a single drive cycle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DwellPattern {
    /// Equal dwell time on every step (`1 / (2 * (N - 1))` of period).
    Equal,
    /// Explicit fractions of the carrier period spent on rail steps and zero-clamp steps.
    Asymmetric {
        /// Fraction of the drive period per rail step.
        rail_fraction: f64,
        /// Fraction of the drive period per zero-clamp step.
        zero_fraction: f64,
    },
}

impl DwellPattern {
    /// Returns `(rail_step_fraction, zero_step_fraction)` of one drive period.
    #[must_use]
    pub fn path_fractions(self, n_levels: usize) -> (f64, f64) {
        match self {
            Self::Equal => {
                let steps = 2.0 * n_levels.saturating_sub(1).max(1) as f64;
                let frac = 1.0 / steps;
                (frac, frac)
            }
            Self::Asymmetric {
                rail_fraction,
                zero_fraction,
            } => (rail_fraction, zero_fraction),
        }
    }
}

/// Complete power-loss and timing breakdown for an HV pulser operating point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PulserDissipation {
    /// Total capacitive charge/discharge switching loss (device + external series R).
    pub dynamic_total: Power,
    /// Dynamic loss dissipated inside the pulser MOSFETs.
    pub dynamic_device: Power,
    /// Dynamic loss dissipated in the external series damping/matching resistor.
    pub dynamic_series_r: Power,
    /// MOSFET gate-drive loss `duty * Q_g * V_gate * f`.
    pub gate: Power,
    /// Body-diode reverse-recovery loss `duty * Q_rr * V_pp * f`.
    pub recovery: Power,
    /// Output capacitance self-switching loss `duty * C_oss * V_pp^2 * f * k(N, eta_cr)`.
    pub c_oss_loss: Power,
    /// Total power dissipated inside the pulser IC/MOSFETs.
    pub device_total: Power,
    /// Peak demanded edge current across all active switch paths.
    pub peak_edge_current: ElectricCurrent,
    /// Whether any switch path saturates its peak current limit.
    pub current_limited: bool,
    /// Worst-case 1%-settling edge duration.
    pub edge_time: Time,
    /// Available dwell time for the governing transition.
    pub step_time: Time,
}

impl PulserDissipation {
    /// Reject estimates from invalid or unrepresentable operating points.
    pub fn checked(self) -> Result<Self, UltrasoundError> {
        if !self.step_time.into_base().is_finite()
            || !self.device_total.into_base().is_finite()
            || !self.edge_time.into_base().is_finite()
        {
            return Err(UltrasoundError::InvalidParameter(
                "invalid pulser operating point",
            ));
        }
        Ok(self)
    }
    /// Returns `true` if the slowest edge settles within its available step dwell time.
    #[must_use]
    pub fn edges_settle(&self) -> bool {
        let edge = self.edge_time.into_base();
        let dwell = self.step_time.into_base();
        edge.is_finite() && edge >= 0.0 && dwell.is_finite() && dwell > 0.0 && edge <= dwell
    }
}

// ---------------------------------------------------------------------------
// Typestate HV Pulser Model + MNA Transient Stamp
// ---------------------------------------------------------------------------

/// Typestate marker: rails not yet configured.
#[derive(Clone, Copy, Debug, Default)]
pub struct Unconfigured;

/// Typestate marker: rails configured, output stage not yet configured.
#[derive(Clone, Copy, Debug, Default)]
pub struct WithRails;

/// Typestate marker: ready to build an [`HvPulser`].
#[derive(Clone, Copy, Debug, Default)]
pub struct Ready;

/// Compile-time typestate builder for [`HvPulser<T>`].
#[derive(Clone, Copy, Debug)]
pub struct PulserBuilder<T: PulserTopology, S> {
    rails: Option<VoltageRange>,
    output: Option<OutputStage>,
    q_g: ElectricCharge,
    v_gate: ElectricPotential,
    q_rr: ElectricCharge,
    c_oss: Capacitance,
    dead_time: Time,
    slew_rate_v_per_s: Option<f64>,
    cr_efficiency: Dimensionless,
    _marker: PhantomData<(T, S)>,
}

impl<T: PulserTopology> Default for PulserBuilder<T, Unconfigured> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: PulserTopology> PulserBuilder<T, Unconfigured> {
    /// Start building an HV pulser with topology `T`.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            rails: None,
            output: None,
            q_g: ElectricCharge::from_base(0.0),
            v_gate: ElectricPotential::from_base(10.0),
            q_rr: ElectricCharge::from_base(0.0),
            c_oss: Capacitance::from_base(0.0),
            dead_time: Time::from_base(0.0),
            slew_rate_v_per_s: None,
            cr_efficiency: Dimensionless::from_base(0.0),
            _marker: PhantomData,
        }
    }

    /// Configure the HV supply rail envelope.
    #[must_use]
    pub const fn rails(self, rails: VoltageRange) -> PulserBuilder<T, WithRails> {
        PulserBuilder {
            rails: Some(rails),
            output: self.output,
            q_g: self.q_g,
            v_gate: self.v_gate,
            q_rr: self.q_rr,
            c_oss: self.c_oss,
            dead_time: self.dead_time,
            slew_rate_v_per_s: self.slew_rate_v_per_s,
            cr_efficiency: self.cr_efficiency,
            _marker: PhantomData,
        }
    }
}

impl<T: PulserTopology> PulserBuilder<T, WithRails> {
    /// Configure the MOSFET output stage (`R_on`, peak current limits, optional RTZ clamp).
    #[must_use]
    pub const fn output_stage(self, output: OutputStage) -> PulserBuilder<T, Ready> {
        PulserBuilder {
            rails: self.rails,
            output: Some(output),
            q_g: self.q_g,
            v_gate: self.v_gate,
            q_rr: self.q_rr,
            c_oss: self.c_oss,
            dead_time: self.dead_time,
            slew_rate_v_per_s: self.slew_rate_v_per_s,
            cr_efficiency: self.cr_efficiency,
            _marker: PhantomData,
        }
    }
}

impl<T: PulserTopology> PulserBuilder<T, Ready> {
    /// Configure total gate charge `Q_g` and gate drive voltage `V_gate`.
    #[must_use]
    pub const fn gate_charge(mut self, q_g: ElectricCharge, v_gate: ElectricPotential) -> Self {
        self.q_g = q_g;
        self.v_gate = v_gate;
        self
    }

    /// Configure body-diode reverse-recovery charge `Q_rr`.
    #[must_use]
    pub const fn reverse_recovery(mut self, q_rr: ElectricCharge) -> Self {
        self.q_rr = q_rr;
        self
    }

    /// Configure MOSFET output capacitance `C_oss`.
    #[must_use]
    pub const fn c_oss(mut self, c_oss: Capacitance) -> Self {
        self.c_oss = c_oss;
        self
    }

    /// Configure shoot-through dead time between high-side and low-side switches.
    #[must_use]
    pub const fn dead_time(mut self, dead_time: Time) -> Self {
        self.dead_time = dead_time;
        self
    }

    /// Configure the maximum absolute rate of change of output voltage.
    #[must_use]
    pub fn slew_rate(self, slew_rate: VoltageSlewRate) -> Self {
        self.slew_rate_v_per_s(slew_rate.into_base())
    }

    /// Compatibility input in V/s. Prefer [Self::slew_rate].
    #[must_use]
    pub const fn slew_rate_v_per_s(mut self, slew_rate: f64) -> Self {
        self.slew_rate_v_per_s = Some(slew_rate);
        self
    }

    /// Configure intermediate-rail charge-recycling efficiency `eta_cr in [0, 1]`.
    #[must_use]
    pub const fn cr_efficiency(mut self, eta: Dimensionless) -> Self {
        self.cr_efficiency = eta;
        self
    }

    /// Validate parameters and produce the configured [`HvPulser<T>`].
    pub fn build(self) -> Result<HvPulser<T>, UltrasoundError> {
        if T::LEVELS < 2 {
            return Err(UltrasoundError::InvalidLevelCount(T::LEVELS));
        }
        let rails = self
            .rails
            .ok_or(UltrasoundError::InvalidVoltageRange("missing rails"))?;
        let output = self
            .output
            .ok_or(UltrasoundError::InvalidParameter("missing output stage"))?;
        VoltageRange::new(rails.min, rails.max)?;
        if self
            .slew_rate_v_per_s
            .is_some_and(|v| !v.is_finite() || v <= 0.0)
        {
            return Err(UltrasoundError::InvalidParameter(
                "slew must be finite and positive",
            ));
        }
        for path in [Some(output.source), Some(output.sink), output.zero_clamp]
            .into_iter()
            .flatten()
        {
            let r = path.r_on.into_base();
            let peak = path.peak_current.into_base();
            if !r.is_finite() || r < 0.0 || peak.is_nan() || peak <= 0.0 {
                return Err(UltrasoundError::InvalidParameter(
                    "invalid resistance or current limit",
                ));
            }
        }
        if [
            self.q_g.into_base(),
            self.v_gate.into_base(),
            self.q_rr.into_base(),
        ]
        .iter()
        .any(|x| !x.is_finite() || *x < 0.0)
        {
            return Err(UltrasoundError::InvalidParameter(
                "gate and recovery parameters must be finite and nonnegative",
            ));
        }
        let eta = self.cr_efficiency.into_base();
        if !eta.is_finite() || !(0.0..=1.0).contains(&eta) {
            return Err(UltrasoundError::InvalidParameter(
                "charge-recycling efficiency must be in [0, 1]",
            ));
        }
        if self.c_oss.into_base() < 0.0 || !self.c_oss.into_base().is_finite() {
            return Err(UltrasoundError::InvalidParameter(
                "c_oss must be finite and >= 0",
            ));
        }
        if self.dead_time.into_base() < 0.0 || !self.dead_time.into_base().is_finite() {
            return Err(UltrasoundError::InvalidParameter(
                "dead_time must be finite and >= 0",
            ));
        }
        Ok(HvPulser {
            rails,
            output,
            q_g: self.q_g,
            v_gate: self.v_gate,
            q_rr: self.q_rr,
            c_oss: self.c_oss,
            dead_time: self.dead_time,
            slew_rate_v_per_s: self.slew_rate_v_per_s,
            cr_efficiency: self.cr_efficiency,
            _topo: PhantomData,
        })
    }
}

/// Typed, monomorphized ultrasound HV pulser parameterized by its ZST topology `T`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HvPulser<T: PulserTopology> {
    /// Rated HV supply rail envelope.
    pub rails: VoltageRange,
    /// MOSFET output stage resistances and current limits.
    pub output: OutputStage,
    /// Total gate charge `Q_g`.
    pub q_g: ElectricCharge,
    /// Gate drive voltage `V_gate`.
    pub v_gate: ElectricPotential,
    /// Body-diode reverse-recovery charge `Q_rr`.
    pub q_rr: ElectricCharge,
    /// MOSFET output capacitance `C_oss`.
    pub c_oss: Capacitance,
    /// Shoot-through dead time.
    pub dead_time: Time,
    /// Optional controlled slew rate (V/s).
    pub slew_rate_v_per_s: Option<f64>,
    /// Intermediate-rail charge-recycling efficiency `eta_cr`.
    pub cr_efficiency: Dimensionless,
    _topo: PhantomData<T>,
}

impl<T: PulserTopology> HvPulser<T> {
    /// Start a typestate builder for this pulser topology.
    #[must_use]
    pub const fn builder() -> PulserBuilder<T, Unconfigured> {
        PulserBuilder::new()
    }

    /// Number of discrete output levels of this topology.
    #[must_use]
    pub const fn levels(&self) -> usize {
        T::LEVELS
    }

    /// Number of HV supply rail pairs required by this topology.
    #[must_use]
    pub fn rail_count(&self) -> usize {
        T::rail_count()
    }

    /// Evaluate complete analytical power dissipation and edge-settling timing
    /// for a given operating point.
    #[must_use]
    pub fn dissipation(
        &self,
        drive_freq: Frequency,
        duty: Dimensionless,
        c_load: Capacitance,
        v_pp: ElectricPotential,
        r_series: ElectricalImpedance,
        dwell: DwellPattern,
    ) -> PulserDissipation {
        self.dissipation_for_levels(T::LEVELS, drive_freq, duty, c_load, v_pp, r_series, dwell)
    }

    /// Checked estimate. Reject operating points outside the rail span or physical domain.
    pub fn try_dissipation(
        &self,
        drive_freq: Frequency,
        duty: Dimensionless,
        c_load: Capacitance,
        v_pp: ElectricPotential,
        r_series: ElectricalImpedance,
        dwell: DwellPattern,
    ) -> Result<PulserDissipation, UltrasoundError> {
        let est = self.dissipation(drive_freq, duty, c_load, v_pp, r_series, dwell);
        est.checked()
    }

    /// Evaluate a programmable driver with runtime-selected active level count.
    /// Invalid operating points cannot pass [PulserDissipation::edges_settle].
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub fn dissipation_for_levels(
        &self,
        levels: usize,
        drive_freq: Frequency,
        duty: Dimensionless,
        c_load: Capacitance,
        v_pp: ElectricPotential,
        r_series: ElectricalImpedance,
        dwell: DwellPattern,
    ) -> PulserDissipation {
        let dynamic_total =
            dynamic_switching_loss(c_load, v_pp, drive_freq, duty, levels, self.cr_efficiency);
        let c_oss_loss = dynamic_switching_loss(
            self.c_oss,
            v_pp,
            drive_freq,
            duty,
            levels,
            self.cr_efficiency,
        );
        let step =
            ElectricPotential::from_base(v_pp.into_base() / levels.saturating_sub(1).max(1) as f64);
        // A voltage slew limit is equivalent to an additional current ceiling I=C·dV/dt.
        // Combine limits before solving the constant-current and exponential phases.
        let cap = c_load.into_base() + self.c_oss.into_base();
        let edge_cap = Capacitance::from_base(cap);
        let limited = |mut path: OutputPath| {
            if let Some(rate) = self.slew_rate_v_per_s
                && cap > 0.0
            {
                path.peak_current =
                    ElectricCurrent::from_base(path.peak_current.into_base().min(cap * rate));
            }
            path
        };
        let (source, sink) = (limited(self.output.source), limited(self.output.sink));
        let (rail, zero) = dwell.path_fractions(levels);
        let mut series_share =
            0.5 * (source.series_share(step, r_series) + sink.series_share(step, r_series));
        let mut peak_edge_current = source
            .demanded_current(step, r_series)
            .into_base()
            .max(sink.demanded_current(step, r_series).into_base());
        let mut current_limited =
            source.saturates(step, r_series) || sink.saturates(step, r_series);
        let mut edge_time_s = source
            .edge_time(step, r_series, edge_cap)
            .into_base()
            .max(sink.edge_time(step, r_series, edge_cap).into_base());
        let dead = self.dead_time.into_base();
        let f = drive_freq.into_base();
        let available = |fraction: f64| (fraction / f - dead).max(0.0);
        let mut dwell_time = available(rail.min(zero));

        if let Some(clamp) = self
            .output
            .zero_clamp
            .filter(|_| levels >= 3 && levels % 2 == 1)
            .map(limited)
        {
            series_share +=
                (clamp.series_share(step, r_series) - series_share) / (levels - 1) as f64;
            peak_edge_current =
                peak_edge_current.max(clamp.demanded_current(step, r_series).into_base());
            current_limited |= clamp.saturates(step, r_series);
            let clamp_time = clamp.edge_time(step, r_series, edge_cap).into_base();
            if available(zero) == 0.0
                || clamp_time * available(rail) > edge_time_s * available(zero)
            {
                edge_time_s = clamp_time;
                dwell_time = available(zero);
            } else {
                dwell_time = available(rail);
            }
        }

        let dyn_tot = dynamic_total.into_base();
        let dynamic_series_r = dyn_tot * series_share;
        let dynamic_device = dyn_tot - dynamic_series_r;
        let d = duty.into_base();
        let v = v_pp.into_base();
        let rs = r_series.into_base();
        if !(levels >= 2
            && f.is_finite()
            && f > 0.0
            && (0.0..=1.0).contains(&d)
            && cap.is_finite()
            && c_load.into_base() >= 0.0
            && rs.is_finite()
            && rs >= 0.0
            && v.is_finite()
            && v >= 0.0
            && v <= self.rails.peak_to_peak().into_base()
            && dead.is_finite()
            && dead >= 0.0
            && rail > 0.0
            && rail <= 1.0
            && ((zero > 0.0 && zero <= 1.0) || (levels.is_multiple_of(2) && zero == f64::INFINITY))
            && self
                .slew_rate_v_per_s
                .is_none_or(|rate| rate.is_finite() && rate > 0.0))
        {
            dwell_time = f64::NAN;
        }
        if let Some(rate) = self.slew_rate_v_per_s {
            edge_time_s = edge_time_s.max((1.0 - EDGE_SETTLE_FRACTION) * step.into_base() / rate);
        }
        let gate = d * self.q_g.into_base() * self.v_gate.into_base() * f;
        let recovery = d * self.q_rr.into_base() * v_pp.into_base() * f;
        let coss = c_oss_loss.into_base();

        PulserDissipation {
            dynamic_total,
            dynamic_device: Power::from_base(dynamic_device),
            dynamic_series_r: Power::from_base(dynamic_series_r),
            gate: Power::from_base(gate),
            recovery: Power::from_base(recovery),
            c_oss_loss,
            device_total: Power::from_base(dynamic_device + gate + recovery + coss),
            peak_edge_current: ElectricCurrent::from_base(peak_edge_current),
            current_limited,
            edge_time: Time::from_base(edge_time_s),
            step_time: Time::from_base(dwell_time),
        }
    }

    /// Stamp one full stepped `N`-level drive cycle into a [`NonlinearCircuit`] between
    /// `[out, gnd]` through the pulser's on-resistance `R_on` (and optional `C_oss`),
    /// returning the internal drive node name (before `R_on`) so transient current
    /// `i(t) = (V(drive) - V(out)) / R_on` and dissipated energy `integral(i^2 R_on dt)`
    /// can be measured directly from the MNA solution.
    ///
    /// The waveform steps smoothly via `tanh` transitions of characteristic width `t_edge`
    /// from `v_low` up through `N - 1` equal steps to `v_high = v_low + v_pp` and back
    /// down through `N - 1` equal steps to `v_low`, with uniform step dwell `step_dwell`.
    /// With controlled slew or dead time, use bounded linear source ramps after a
    /// hold interval. This Thévenin approximation does not model a tri-stated
    /// bridge or individual switch conduction during the hold interval.
    #[allow(clippy::too_many_arguments)]
    pub fn stamp_multilevel_cycle(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [out, gnd]: [&str; 2],
        v_low: ElectricPotential,
        v_pp: ElectricPotential,
        step_dwell: Time,
        t_edge: Time,
    ) -> Result<String, NonlinearError> {
        let steps = T::LEVELS.saturating_sub(1).max(1);
        let dv = v_pp.into_base() / steps as f64;
        let dt = step_dwell.into_base();
        let te = t_edge.into_base();
        let v0 = v_low.into_base();
        let dead = self.dead_time.into_base();
        let range = VoltageRange::new(v_low, ElectricPotential::from_base(v0 + v_pp.into_base()))
            .map_err(|e| NonlinearError::Source(e.to_string()))?;
        if !(self.rails.contains(range)
            && dt.is_finite()
            && dt > 0.0
            && te.is_finite()
            && te > 0.0
            && dv.is_finite()
            && dv >= 0.0
            && dead >= 0.0
            && dead < dt
            && self
                .slew_rate_v_per_s
                .is_none_or(|rate| rate.is_finite() && rate > 0.0))
        {
            return Err(NonlinearError::Source(
                "invalid pulser swing or edge timing".into(),
            ));
        }
        let ramp = if dead > 0.0 || self.slew_rate_v_per_s.is_some() {
            let width = (2.0 * te).max(dv / self.slew_rate_v_per_s.unwrap_or(f64::INFINITY));
            if width > dt - dead {
                return Err(NonlinearError::Source(
                    "pulser ramp exceeds available dwell".into(),
                ));
            }
            Some(width)
        } else {
            None
        };
        let mut expr = format!("{v0:.17e}");
        for (leg, sign) in [(0, "+"), (1, "-")] {
            for k in 0..steps {
                let t_k = dt * (leg * steps + k + 1) as f64 + dead;
                if let Some(width) = ramp {
                    expr.push_str(&format!(
                        " {sign} {dv:.17e} * min(1,max(0,(time - {t_k:.17e}) / {width:.17e}))"
                    ));
                } else {
                    expr.push_str(&format!(
                        " {sign} {dv:.17e} * 0.5 * (1 + tanh((time - {t_k:.17e}) / {te:.17e}))"
                    ));
                }
            }
        }

        let drv_node = format!("{name}_drv");
        let bexpr = BehavioralExpr::parse(&expr).map_err(NonlinearError::Source)?;
        circuit.behavioral_voltage(&format!("{name}_Vdrv"), [&drv_node, gnd], bexpr)?;

        let r_on_eff =
            0.5 * (self.output.source.r_on.into_base() + self.output.sink.r_on.into_base());
        circuit.add_resistor(
            &format!("{name}_Ron"),
            [&drv_node, out],
            ElectricalImpedance::from_base(r_on_eff.max(1e-6)),
        )?;
        if self.c_oss.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Coss"), [out, gnd], self.c_oss)?;
        }
        Ok(drv_node)
    }
}

// ---------------------------------------------------------------------------
// HV T/R Switch Model + MNA Stamp (ported from kwavers-driver)
// ---------------------------------------------------------------------------

/// ZST marker for an external diode-bridge / diode-clamp HV T/R switch.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DiodeBridge;

/// ZST marker for an integrated HV MOSFET T/R switch (e.g. MAX14815 / MD0100).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct IntegratedMosfet;

/// Typed HV Transmit/Receive (T/R) switch protecting the low-voltage RX LNA
/// from high-voltage TX pulses while presenting low `R_on` during RX echoes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrSwitch<K = IntegratedMosfet> {
    /// Clamping / isolation threshold voltage `V_clamp`.
    pub clamp_voltage: ElectricPotential,
    /// Small-signal RX on-resistance `R_on`.
    pub r_on: ElectricalImpedance,
    /// Off-state HV blocking resistance `R_off`.
    pub r_off: ElectricalImpedance,
    /// Off-state feedthrough capacitance `C_off`.
    pub c_off: Capacitance,
    /// Rated TX voltage excursion envelope.
    pub rating: VoltageRange,
    /// TX-to-RX recovery time after a high-voltage pulse.
    pub recovery_time: Time,
    /// Switching charge injection into the RX node.
    pub charge_injection: ElectricCharge,
    /// Whether the switch is integrated in the pulser IC.
    pub integrated: bool,
    _kind: PhantomData<K>,
}

impl TrSwitch<IntegratedMosfet> {
    /// Preset matching the MAX14815 integrated HV T/R switch (`kwavers-driver` reference).
    #[must_use]
    pub fn max14815() -> Self {
        Self {
            clamp_voltage: ElectricPotential::from_base(1.5),
            r_on: ElectricalImpedance::from_base(12.0),
            r_off: ElectricalImpedance::from_base(1e6),
            c_off: Capacitance::from_base(2.5e-12),
            rating: VoltageRange {
                min: ElectricPotential::from_base(-100.0),
                max: ElectricPotential::from_base(100.0),
            },
            recovery_time: Time::from_base(20e-9),
            charge_injection: ElectricCharge::from_base(50e-12),
            integrated: true,
            _kind: PhantomData,
        }
    }
}

impl TrSwitch<DiodeBridge> {
    /// Preset matching an external diode-bridge clamp (`kwavers-driver` reference).
    #[must_use]
    pub fn external_diode_clamp() -> Self {
        Self {
            clamp_voltage: ElectricPotential::from_base(0.7),
            r_on: ElectricalImpedance::from_base(5.0),
            r_off: ElectricalImpedance::from_base(1e6),
            c_off: Capacitance::from_base(1.5e-12),
            rating: VoltageRange {
                min: ElectricPotential::from_base(-100.0),
                max: ElectricPotential::from_base(100.0),
            },
            recovery_time: Time::from_base(15e-9),
            charge_injection: ElectricCharge::from_base(20e-12),
            integrated: false,
            _kind: PhantomData,
        }
    }

    /// Preset matching HV7355 + external limiter (`kwavers-driver` reference).
    #[must_use]
    pub fn hv7355_external_limiter() -> Self {
        Self {
            clamp_voltage: ElectricPotential::from_base(1.8),
            r_on: ElectricalImpedance::from_base(15.0),
            r_off: ElectricalImpedance::from_base(1e6),
            c_off: Capacitance::from_base(3.0e-12),
            rating: VoltageRange {
                min: ElectricPotential::from_base(0.0),
                max: ElectricPotential::from_base(150.0),
            },
            recovery_time: Time::from_base(30e-9),
            charge_injection: ElectricCharge::from_base(40e-12),
            integrated: false,
            _kind: PhantomData,
        }
    }
}

impl<K> TrSwitch<K> {
    /// Construct a custom T/R switch with validated parameters.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        clamp_voltage: ElectricPotential,
        r_on: ElectricalImpedance,
        r_off: ElectricalImpedance,
        c_off: Capacitance,
        rating: VoltageRange,
        recovery_time: Time,
        charge_injection: ElectricCharge,
        integrated: bool,
    ) -> Result<Self, UltrasoundError> {
        if clamp_voltage.into_base() <= 0.0 || !clamp_voltage.into_base().is_finite() {
            return Err(UltrasoundError::InvalidParameter(
                "clamp_voltage must be > 0",
            ));
        }
        if r_on.into_base() <= 0.0 || !r_on.into_base().is_finite() {
            return Err(UltrasoundError::InvalidParameter("r_on must be > 0"));
        }
        if r_off.into_base() < r_on.into_base() || !r_off.into_base().is_finite() {
            return Err(UltrasoundError::InvalidParameter("r_off must be >= r_on"));
        }
        if c_off.into_base() < 0.0 || !c_off.into_base().is_finite() {
            return Err(UltrasoundError::InvalidParameter("c_off must be >= 0"));
        }
        Ok(Self {
            clamp_voltage,
            r_on,
            r_off,
            c_off,
            rating,
            recovery_time,
            charge_injection,
            integrated,
            _kind: PhantomData,
        })
    }

    /// Average power dissipated in the T/R switch clamp during HV TX pulses:
    /// `P = ((V_tx - V_clamp)^2 / R_on) * pulse_width * PRF`.
    #[must_use]
    pub fn clamp_dissipation(
        &self,
        tx_pulse: ElectricPotential,
        prf: Frequency,
        pulse_width: Time,
    ) -> Power {
        let v_tx = tx_pulse.into_base();
        let v_cl = self.clamp_voltage.into_base();
        if v_tx <= v_cl {
            return Power::from_base(0.0);
        }
        let overdrive = v_tx - v_cl;
        let i_clamp = overdrive / self.r_on.into_base();
        let p_pulse = i_clamp * overdrive;
        Power::from_base(p_pulse * pulse_width.into_base() * prf.into_base())
    }

    /// Noise figure contribution of the series `R_on` in a reference impedance `z_ref`
    /// (typically 50 ohm): `NF = 10 log10(1 + R_on / Z_ref)`.
    #[must_use]
    pub fn noise_figure_db(&self, z_ref: ElectricalImpedance) -> NoiseFigure {
        let f = Dimensionless::from_base(1.0 + self.r_on.into_base() / z_ref.into_base());
        NoiseFigure::from_noise_factor(f).unwrap_or_else(|| NoiseFigure::from_unit::<Decibel>(0.0))
    }

    /// Off-state capacitive feedthrough isolation in dB at frequency `freq` into `z_load`:
    /// `ISO = -20 log10(|Z_load / (Z_load + 1/(j omega C_off) || R_off)|)`.
    #[must_use]
    pub fn off_isolation_db(&self, freq: Frequency, z_load: ElectricalImpedance) -> PowerLevel {
        let w = TAU * freq.into_base();
        let g_off = 1.0 / self.r_off.into_base();
        let b_off = w * self.c_off.into_base();
        let y_off_mag = g_off.hypot(b_off);
        let z_l = z_load.into_base();
        // |H| = |Y_off * Z_L / (1 + Y_off * Z_L)|
        let re = 1.0 + g_off * z_l;
        let im = b_off * z_l;
        let h_mag = (y_off_mag * z_l) / re.hypot(im);
        PowerLevel::from_unit::<Decibel>(-20.0 * h_mag.max(1e-18).log10())
    }

    /// PCB area saved per channel vs. an external diode clamp (mm^2).
    #[must_use]
    pub const fn area_saving_mm2(&self) -> f64 {
        if self.integrated { 5.0 } else { 0.0 }
    }

    /// Returns `true` if the switch voltage rating covers the TX excursion.
    #[must_use]
    pub fn is_adequate(&self, tx_excursion: VoltageRange) -> bool {
        self.rating.contains(tx_excursion)
    }

    /// Stamp the nonlinear HV T/R switch between `[tx, rx, gnd]` in a [`NonlinearCircuit`].
    ///
    /// - For small RX signals (`|V(tx) - V(gnd)| << V_clamp`), the series conductance
    ///   smoothly equals `1 / R_on`, giving exact small-signal AC transmission and insertion loss.
    /// - For HV TX pulses (`|V(tx) - V(gnd)| > V_clamp`), the series switch smoothly
    ///   transitions to `1 / R_off` (isolating the RX port), `C_off` models off-state
    ///   feedthrough, and a smooth bidirectional clamp limits `|V(rx) - V(gnd)|` near `V_clamp`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [tx, rx, gnd]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        let g_on = 1.0 / self.r_on.into_base();
        let g_off = 1.0 / self.r_off.into_base();
        let v_cl = self.clamp_voltage.into_base();
        let v_scale = (0.15 * v_cl).max(0.05);

        // Smooth even gate function: 1 when |V_tx| << V_clamp, 0 when |V_tx| >> V_clamp.
        // Using 0.5 * (tanh((V_cl - V_tx)/vs) + tanh((V_cl + V_tx)/vs)) which is C-infinity
        // and equals ~1 at V_tx = 0 (strictly smooth at 0, avoiding |x| derivative kink).
        let v_tx = if gnd == "0" {
            format!("V({tx})")
        } else {
            format!("(V({tx}) - V({gnd}))")
        };
        let v_rx = if gnd == "0" {
            format!("V({rx})")
        } else {
            format!("(V({rx}) - V({gnd}))")
        };
        let v_diff = format!("(V({tx}) - V({rx}))");

        let series_expr = format!(
            "({g_off:.17e} + ({g_on:.17e} - {g_off:.17e}) * 0.5 * (tanh(({v_cl:.17e} - {v_tx}) / {v_scale:.17e}) + tanh(({v_cl:.17e} + {v_tx}) / {v_scale:.17e}))) * {v_diff}"
        );
        let bexpr_series = BehavioralExpr::parse(&series_expr).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Gsw"), [tx, rx], bexpr_series)?;

        if self.c_off.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Coff"), [tx, rx], self.c_off)?;
        }

        // Smooth bidirectional RX clamp to gnd (negligible conductance for |V_rx| < V_clamp,
        // strong clamping conductance g_clamp when |V_rx| > V_clamp).
        let g_clamp = (5.0 * g_on).max(0.1);
        let clamp_expr = format!(
            "{g_clamp:.17e} * (({v_rx} - {v_cl:.17e}) * 0.5 * (1 + tanh(({v_rx} - {v_cl:.17e}) / {v_scale:.17e})) + ({v_rx} + {v_cl:.17e}) * 0.5 * (1 - tanh(({v_rx} + {v_cl:.17e}) / {v_scale:.17e})))"
        );
        let bexpr_clamp = BehavioralExpr::parse(&clamp_expr).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Gclamp"), [rx, gnd], bexpr_clamp)?;

        Ok(())
    }
}
