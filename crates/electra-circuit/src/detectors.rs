//! Optical and radiation detector equivalent circuits and low-noise readout front ends (#571).
//!
//! Serves as the shared electrical layer for light and radiation detectors across Atlas
//! repositories (`hyperion`, `helios`, `asclepius`, `ritk`):
//!
//! - **Optical detectors** (ZST markers `PnPhotodiode`, `PinPhotodiode`, `Apd`, `SiPm`, `Pmt`):
//!   bias-dependent junction capacitance `C_j(V)`, shunt/series parasitics, McIntyre avalanche
//!   excess noise `F(M) = k_eff M + (1 - k_eff)(2 - 1/M)`, shot + Johnson noise PSD, SiPM
//!   microcell recovery `tau_rec = R_q (C_d + C_q)`, PMT dynode cascade gain & ENF, zero-copy
//!   slice photon-flux ingestion, and `NonlinearCircuit` MNA stamps.
//! - **Radiation detectors** (ZST marker `DirectSemiconductor`, plus `ScintillatorPulse`):
//!   Si/Ge/CdTe/CZT ionization energy `W`, Hecht / Ramo-Shockley charge collection efficiency
//!   `eta(x)`, leakage/capacitance MNA stamps, and bi-exponential scintillation pulses.
//! - **Readout front ends** (ZST markers `Tia`, `Csa<const SHAPER_ORDER: usize>`):
//!   Transimpedance Amplifier (TIA) Butterworth / phase-margin `C_f` synthesis, closed-loop
//!   bandwidth, noise-peaking PSD, NEP/`D*`, and AC-verifiable MNA stamps; Charge-Sensitive
//!   Amplifier (CSA) + CR-RC^n pulse shaper with exact Radeka ENC decomposition, optimal
//!   shaping time `tau_opt`, ballistic deficit, pile-up probability, and transient MNA stamps.

use crate::nonlinear::{NonlinearCircuit, NonlinearError};
use crate::{
    BehavioralExpr, Capacitance, Dimensionless, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Frequency, Instant, Time,
};
use aequitas::systems::si::constants::{
    BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE, PLANCK_CONSTANT, SPEED_OF_LIGHT,
};
use aequitas::systems::si::quantities::{
    Area, CurrentNoisePsd, ElectricCharge, Energy, Length, Power, ThermodynamicTemperature,
};
use aequitas::systems::si::spectral::{
    CurrentAmplitudeSpectralDensity, VoltageAmplitudeSpectralDensity,
};
use electra_ac::Complex64;
use std::f64::consts::{E, TAU};
use std::fmt;
use std::marker::PhantomData;

pub use aequitas::systems::si::quantities::{PhotonFlux, Responsivity};
pub use aequitas::systems::si::spectral::{NoiseEquivalentPower, SpecificDetectivity};

fn nonnegative(value: f64, label: &'static str) -> Result<f64, DetectorError> {
    if value.is_finite() && value >= 0.0 {
        Ok(value)
    } else {
        Err(DetectorError::InvalidParameter(label))
    }
}

/// Errors returned by detector or readout front-end construction and evaluation.
#[derive(Clone, Debug, PartialEq)]
pub enum DetectorError {
    /// A physical parameter is non-finite or outside its valid domain.
    InvalidParameter(&'static str),
    /// Input and output slice lengths do not match.
    LengthMismatch {
        /// Input slice length.
        input: usize,
        /// Output slice length.
        output: usize,
    },
}

impl fmt::Display for DetectorError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter(msg) => write!(f, "invalid detector parameter: {msg}"),
            Self::LengthMismatch { input, output } => {
                write!(f, "slice length mismatch: input={input}, output={output}")
            }
        }
    }
}

impl std::error::Error for DetectorError {}

// ---------------------------------------------------------------------------
// ZST Detector-Family and Front-End Markers
// ---------------------------------------------------------------------------

/// ZST marker for a standard PN junction photodiode (`M = 1`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PnPhotodiode;

/// ZST marker for a wide-intrinsic PIN photodiode (`M = 1`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PinPhotodiode;

/// ZST marker for an Avalanche Photodiode (APD) with Miller gain and McIntyre excess noise.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Apd;

/// ZST marker for a Silicon Photomultiplier (SiPM) / SPAD microcell array.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SiPm;

/// ZST marker for a Photomultiplier Tube (PMT) with dynode cascade.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Pmt;

/// ZST marker for a direct-conversion semiconductor radiation detector (Si, Ge, CdTe, CZT).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DirectSemiconductor;

/// ZST marker for a Transimpedance Amplifier (TIA) readout front end.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Tia;

/// ZST marker for a Charge-Sensitive Amplifier (CSA) with CR-RC^n shaper of order `SHAPER_ORDER`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Csa<const SHAPER_ORDER: usize>;

/// Compile-time marker trait for PN / PIN / APD optical photodiode families.
pub trait OpticalDetectorFamily: Copy {
    /// Whether this family exhibits internal avalanche multiplication (`true` for `Apd`).
    const HAS_AVALANCHE: bool;
}

impl OpticalDetectorFamily for PnPhotodiode {
    const HAS_AVALANCHE: bool = false;
}

impl OpticalDetectorFamily for PinPhotodiode {
    const HAS_AVALANCHE: bool = false;
}

impl OpticalDetectorFamily for Apd {
    const HAS_AVALANCHE: bool = true;
}

// ---------------------------------------------------------------------------
// Optical Photodiode (PN / PIN / APD) with Parasitics, Noise & MNA Stamp
// ---------------------------------------------------------------------------

/// Full equivalent-circuit optical detector (`PnPhotodiode`, `PinPhotodiode`, or `Apd`):
/// photocurrent + dark current in parallel with bias-dependent `C_j(V)` and `R_sh`,
/// in series with `R_s`, plus McIntyre shot noise and Johnson thermal noise.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OpticalDetector<K: OpticalDetectorFamily> {
    /// Primary (unity-gain) responsivity `R` (`A / W`).
    pub responsivity: Responsivity,
    /// Bulk dark current `I_db` (multiplied by avalanche gain `M` in an APD).
    pub dark_current_bulk: ElectricCurrent,
    /// Surface leakage dark current `I_ds` (unmultiplied).
    pub dark_current_surface: ElectricCurrent,
    /// Zero-bias junction capacitance `C_j0`.
    pub c_j0: Capacitance,
    /// Built-in junction potential `V_bi`.
    pub v_bi: ElectricPotential,
    /// Junction grading exponent `m` (0.5 abrupt, 0.333 linearly graded).
    pub grading_m: f64,
    /// Shunt resistance `R_sh`.
    pub r_sh: ElectricalImpedance,
    /// Series resistance `R_s`.
    pub r_s: ElectricalImpedance,
    /// McIntyre ionization ratio `k_eff` (0..=1, used for `Apd`).
    pub k_eff: f64,
    /// Avalanche breakdown voltage `V_br` (used for `Apd`).
    pub v_br: ElectricPotential,
    /// Miller multiplication exponent `n` (used for `Apd`).
    pub miller_n: f64,
    /// Active optical sensing area `A`.
    pub active_area: Area,
    _family: PhantomData<K>,
}

impl<K: OpticalDetectorFamily> OpticalDetector<K> {
    /// Construct a validated optical detector of family `K`.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        responsivity: Responsivity,
        dark_current_bulk: ElectricCurrent,
        dark_current_surface: ElectricCurrent,
        c_j0: Capacitance,
        v_bi: ElectricPotential,
        grading_m: f64,
        r_sh: ElectricalImpedance,
        r_s: ElectricalImpedance,
        k_eff: f64,
        v_br: ElectricPotential,
        miller_n: f64,
        active_area: Area,
    ) -> Result<Self, DetectorError> {
        if !responsivity.into_base().is_finite() || responsivity.into_base() < 0.0 {
            return Err(DetectorError::InvalidParameter(
                "responsivity must be finite and >= 0",
            ));
        }
        if !dark_current_bulk.into_base().is_finite() || dark_current_bulk.into_base() < 0.0 {
            return Err(DetectorError::InvalidParameter(
                "dark_current_bulk must be >= 0",
            ));
        }
        if !dark_current_surface.into_base().is_finite() || dark_current_surface.into_base() < 0.0 {
            return Err(DetectorError::InvalidParameter(
                "dark_current_surface must be >= 0",
            ));
        }
        if !c_j0.into_base().is_finite() || c_j0.into_base() < 0.0 {
            return Err(DetectorError::InvalidParameter("c_j0 must be >= 0"));
        }
        if !v_bi.into_base().is_finite() || v_bi.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("v_bi must be > 0"));
        }
        if !grading_m.is_finite() || grading_m <= 0.0 {
            return Err(DetectorError::InvalidParameter("grading_m must be > 0"));
        }
        if !r_sh.into_base().is_finite() || r_sh.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("r_sh must be > 0"));
        }
        if !r_s.into_base().is_finite() || r_s.into_base() < 0.0 {
            return Err(DetectorError::InvalidParameter("r_s must be >= 0"));
        }
        if K::HAS_AVALANCHE {
            if !k_eff.is_finite() || !(0.0..=1.0).contains(&k_eff) {
                return Err(DetectorError::InvalidParameter("k_eff must be in [0, 1]"));
            }
            if !v_br.into_base().is_finite() || v_br.into_base() <= 0.0 {
                return Err(DetectorError::InvalidParameter("v_br must be > 0"));
            }
            if !miller_n.is_finite() || miller_n <= 0.0 {
                return Err(DetectorError::InvalidParameter("miller_n must be > 0"));
            }
        }
        if !active_area.into_base().is_finite() || active_area.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("active_area must be > 0"));
        }
        Ok(Self {
            responsivity,
            dark_current_bulk,
            dark_current_surface,
            c_j0,
            v_bi,
            grading_m,
            r_sh,
            r_s,
            k_eff,
            v_br,
            miller_n,
            active_area,
            _family: PhantomData,
        })
    }

    /// Bias-dependent junction capacitance `C_j(V_rev) = C_j0 / (1 + V_rev / V_bi)^m`.
    #[must_use]
    pub fn junction_capacitance(&self, v_rev: ElectricPotential) -> Capacitance {
        let v = v_rev.into_base().max(0.0);
        let denom = (1.0 + v / self.v_bi.into_base()).powf(self.grading_m);
        Capacitance::from_base(self.c_j0.into_base() / denom)
    }

    /// Avalanche multiplication gain `M(V_rev)` (compile-time `1.0` for PN/PIN).
    pub fn gain(&self, v_rev: ElectricPotential) -> Result<Dimensionless, DetectorError> {
        nonnegative(v_rev.into_base(), "invalid reverse bias")?;
        if !K::HAS_AVALANCHE {
            return Ok(Dimensionless::from_base(1.0));
        }
        let v = v_rev.into_base();
        let vbr = self.v_br.into_base();
        if !v.is_finite() || v < 0.0 || v >= vbr {
            return Err(DetectorError::InvalidParameter(
                "APD reverse bias must satisfy 0 <= V_rev < V_br",
            ));
        }
        let r = v / vbr;
        let m = 1.0 / (1.0 - r.powf(self.miller_n));
        Ok(Dimensionless::from_base(m))
    }

    /// McIntyre excess noise factor `F(M) = k_eff * M + (1 - k_eff) * (2 - 1 / M)`
    /// (compile-time `1.0` for PN/PIN).
    pub fn excess_noise_factor(
        &self,
        v_rev: ElectricPotential,
    ) -> Result<Dimensionless, DetectorError> {
        if !K::HAS_AVALANCHE {
            return Ok(Dimensionless::from_base(1.0));
        }
        let m = self.gain(v_rev)?.into_base();
        let f = self.k_eff * m + (1.0 - self.k_eff) * (2.0 - 1.0 / m);
        Ok(Dimensionless::from_base(f))
    }

    /// Total reverse current `I = M * (R * P_opt + I_db) + I_ds`.
    pub fn photocurrent(
        &self,
        optical_power: Power,
        v_rev: ElectricPotential,
    ) -> Result<ElectricCurrent, DetectorError> {
        let p = nonnegative(optical_power.into_base(), "invalid optical power")?;
        let m = self.gain(v_rev)?.into_base();
        let i_tot = m * (self.responsivity.into_base() * p + self.dark_current_bulk.into_base())
            + self.dark_current_surface.into_base();
        Ok(ElectricCurrent::from_base(i_tot))
    }

    /// One-sided shot + Johnson current noise PSD:
    /// `S_i = 2 q M^2 F(M) (R P_opt + I_db) + 2 q I_ds + 4 k_B T / R_sh`.
    pub fn noise_current_psd(
        &self,
        optical_power: Power,
        v_rev: ElectricPotential,
        temp: ThermodynamicTemperature,
    ) -> Result<CurrentNoisePsd, DetectorError> {
        let t_k = temp.into_base();
        if !t_k.is_finite() || t_k <= 0.0 {
            return Err(DetectorError::InvalidParameter("temperature must be > 0 K"));
        }
        let q = *ELEMENTARY_CHARGE.as_base();
        let kb = *BOLTZMANN_CONSTANT.as_base();
        let m = self.gain(v_rev)?.into_base();
        let f_m = self.excess_noise_factor(v_rev)?.into_base();
        let p = nonnegative(optical_power.into_base(), "invalid optical power")?;
        let i_primary = self.responsivity.into_base() * p + self.dark_current_bulk.into_base();
        let shot_mult = 2.0 * q * m * m * f_m * i_primary;
        let shot_surf = 2.0 * q * self.dark_current_surface.into_base();
        let johnson = 4.0 * kb * t_k / self.r_sh.into_base();
        Ok(CurrentNoisePsd::from_base(shot_mult + shot_surf + johnson))
    }

    /// Zero-copy slice evaluation of photocurrent from optical power samples.
    pub fn photocurrent_into(
        &self,
        optical_power: &[Power],
        v_rev: ElectricPotential,
        out: &mut [ElectricCurrent],
    ) -> Result<(), DetectorError> {
        if optical_power.len() != out.len() {
            return Err(DetectorError::LengthMismatch {
                input: optical_power.len(),
                output: out.len(),
            });
        }
        let m = self.gain(v_rev)?.into_base();
        let r = self.responsivity.into_base();
        let idb = self.dark_current_bulk.into_base();
        let ids = self.dark_current_surface.into_base();
        for sample in optical_power {
            nonnegative(sample.into_base(), "invalid optical power")?;
        }
        for (&p, dst) in optical_power.iter().zip(out.iter_mut()) {
            *dst = ElectricCurrent::from_base(m * (r * p.into_base() + idb) + ids);
        }
        Ok(())
    }

    /// Zero-copy slice evaluation of photocurrent from monochromatic photon flux samples
    /// at wavelength `wavelength` (`P_opt = flux * h * c / lambda`).
    pub fn photocurrent_from_flux_into(
        &self,
        flux: &[PhotonFlux],
        wavelength: Length,
        v_rev: ElectricPotential,
        out: &mut [ElectricCurrent],
    ) -> Result<(), DetectorError> {
        if flux.len() != out.len() {
            return Err(DetectorError::LengthMismatch {
                input: flux.len(),
                output: out.len(),
            });
        }
        let lam = wavelength.into_base();
        if !lam.is_finite() || lam <= 0.0 {
            return Err(DetectorError::InvalidParameter("wavelength must be > 0"));
        }
        let e_ph = (*PLANCK_CONSTANT.as_base()) * (*SPEED_OF_LIGHT.as_base()) / lam;
        let m = self.gain(v_rev)?.into_base();
        let r = self.responsivity.into_base();
        let idb = self.dark_current_bulk.into_base();
        let ids = self.dark_current_surface.into_base();
        for sample in flux {
            nonnegative(sample.into_base(), "invalid photon flux")?;
        }
        for (&phi, dst) in flux.iter().zip(out.iter_mut()) {
            let p_opt = phi.into_base() * e_ph;
            *dst = ElectricCurrent::from_base(m * (r * p_opt + idb) + ids);
        }
        Ok(())
    }

    /// Stamp the photodiode small-signal / DC / transient equivalent circuit between
    /// `[cathode, anode]` at operating reverse bias `v_rev` and optical power `optical_power`.
    ///
    /// Topology: internal junction node `{name}_j` connected to `cathode` via `R_s`,
    /// with `I_ph + I_dark`, `C_j(V_rev)`, and `R_sh` in parallel from `{name}_j` to `anode`.
    /// Returns the internal junction node name.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [cathode, anode]: [&str; 2],
        optical_power: Power,
        v_rev: ElectricPotential,
    ) -> Result<String, NonlinearError> {
        let i_tot = self
            .photocurrent(optical_power, v_rev)
            .map_err(|e| NonlinearError::Source(e.to_string()))?;
        let c_j = self.junction_capacitance(v_rev);
        let j_node = if self.r_s.into_base() > 0.0 {
            let jn = format!("{name}_j");
            circuit.add_resistor(&format!("{name}_Rs"), [cathode, &jn], self.r_s)?;
            jn
        } else {
            cathode.to_string()
        };
        circuit.add_resistor(&format!("{name}_Rsh"), [&j_node, anode], self.r_sh)?;
        if c_j.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Cj"), [&j_node, anode], c_j)?;
        }
        let i_expr = BehavioralExpr::parse(&format!("{:.17e}", i_tot.into_base()))
            .map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Iph"), [&j_node, anode], i_expr)?;
        Ok(j_node)
    }
}

// ---------------------------------------------------------------------------
// SiPM / SPAD Microcell Array Model
// ---------------------------------------------------------------------------

/// Silicon Photomultiplier (SiPM) / SPAD microcell array model (`SiPm` marker).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SiPmDetector {
    /// Total number of microcells `N_cells`.
    pub n_cells: usize,
    /// Microcell quenching resistance `R_q`.
    pub r_q: ElectricalImpedance,
    /// Microcell diode junction capacitance `C_d`.
    pub c_d: Capacitance,
    /// Quenching-resistor parasitic capacitance `C_q`.
    pub c_q: Capacitance,
    /// Breakdown voltage `V_bd`.
    pub v_bd: ElectricPotential,
    /// Applied overvoltage `V_ov = V_bias - V_bd > 0`.
    pub v_ov: ElectricPotential,
    /// Photon Detection Efficiency (`PDE in [0, 1]`).
    pub pde: Dimensionless,
    /// Dark Count Rate (`DCR`, Hz).
    pub dcr: Frequency,
    /// Prompt optical crosstalk probability `P_xt in [0, 1)`.
    pub p_xtalk: Dimensionless,
    /// Afterpulsing probability `P_ap in [0, 1)`.
    pub p_afterpulse: Dimensionless,
    _marker: PhantomData<SiPm>,
}

impl SiPmDetector {
    /// Construct a validated SiPM microcell array detector.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        n_cells: usize,
        r_q: ElectricalImpedance,
        c_d: Capacitance,
        c_q: Capacitance,
        v_bd: ElectricPotential,
        v_ov: ElectricPotential,
        pde: Dimensionless,
        dcr: Frequency,
        p_xtalk: Dimensionless,
        p_afterpulse: Dimensionless,
    ) -> Result<Self, DetectorError> {
        if n_cells == 0 {
            return Err(DetectorError::InvalidParameter("n_cells must be >= 1"));
        }
        if !r_q.into_base().is_finite() || r_q.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("r_q must be > 0"));
        }
        if !c_d.into_base().is_finite() || c_d.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("c_d must be > 0"));
        }
        if !c_q.into_base().is_finite() || c_q.into_base() < 0.0 {
            return Err(DetectorError::InvalidParameter("c_q must be >= 0"));
        }
        if !v_ov.into_base().is_finite() || v_ov.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("v_ov must be > 0"));
        }
        if !p_xtalk.into_base().is_finite() || !(0.0..1.0).contains(&p_xtalk.into_base()) {
            return Err(DetectorError::InvalidParameter("p_xtalk must be in [0, 1)"));
        }
        if !p_afterpulse.into_base().is_finite() || !(0.0..1.0).contains(&p_afterpulse.into_base())
        {
            return Err(DetectorError::InvalidParameter(
                "p_afterpulse must be in [0, 1)",
            ));
        }
        Ok(Self {
            n_cells,
            r_q,
            c_d,
            c_q,
            v_bd,
            v_ov,
            pde,
            dcr,
            p_xtalk,
            p_afterpulse,
            _marker: PhantomData,
        })
    }

    /// Microcell recharge / recovery time constant `tau_rec = R_q * (C_d + C_q)`.
    #[must_use]
    pub fn recovery_time(&self) -> Time {
        Time::from_base(self.r_q.into_base() * (self.c_d.into_base() + self.c_q.into_base()))
    }

    /// Single-microcell avalanche charge `Q_1 = (C_d + C_q) * V_ov`.
    #[must_use]
    pub fn single_cell_charge(&self) -> ElectricCharge {
        ElectricCharge::from_base(
            (self.c_d.into_base() + self.c_q.into_base()) * self.v_ov.into_base(),
        )
    }

    /// Single-microcell avalanche gain `G = Q_1 / q`.
    #[must_use]
    pub fn single_cell_gain(&self) -> Dimensionless {
        Dimensionless::from_base(
            self.single_cell_charge().into_base() / (*ELEMENTARY_CHARGE.as_base()),
        )
    }

    /// Effective excess noise factor due to geometric optical crosstalk and afterpulsing:
    /// `ENF = (1 + p_xt) / (1 - p_xt) * (1 + p_ap)`.
    #[must_use]
    pub fn excess_noise_factor(&self) -> Dimensionless {
        let p_xt = self.p_xtalk.into_base();
        let p_ap = self.p_afterpulse.into_base();
        Dimensionless::from_base(((1.0 + p_xt) / (1.0 - p_xt)) * (1.0 + p_ap))
    }

    /// Zero-copy single-cell exponential recharge current waveform:
    /// `i(t) = (V_ov / R_q) * exp(-(t - t_fire) / tau_rec)` for `t >= t_fire`, `0` otherwise.
    pub fn cell_recharge_into(
        &self,
        times: &[Instant],
        t_fire: Instant,
        out: &mut [ElectricCurrent],
    ) -> Result<(), DetectorError> {
        if times.len() != out.len() {
            return Err(DetectorError::LengthMismatch {
                input: times.len(),
                output: out.len(),
            });
        }
        let t0 = t_fire.into_time().into_base();
        let i0 = self.v_ov.into_base() / self.r_q.into_base();
        let tau = self.recovery_time().into_base();
        for (&t, dst) in times.iter().zip(out.iter_mut()) {
            let dt = t.into_time().into_base() - t0;
            if dt < 0.0 {
                *dst = ElectricCurrent::from_base(0.0);
            } else {
                *dst = ElectricCurrent::from_base(i0 * (-dt / tau).exp());
            }
        }
        Ok(())
    }

    /// Stamp one SiPM microcell equivalent circuit between `[bias, out]`:
    /// `R_q || C_q` from `bias` to internal node `{name}_cell`, and `C_d` from `{name}_cell` to `out`.
    pub fn stamp_microcell(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [bias, out]: [&str; 2],
    ) -> Result<String, NonlinearError> {
        let cell = format!("{name}_cell");
        circuit.add_resistor(&format!("{name}_Rq"), [bias, &cell], self.r_q)?;
        if self.c_q.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Cq"), [bias, &cell], self.c_q)?;
        }
        circuit.add_capacitor(&format!("{name}_Cd"), [&cell, out], self.c_d)?;
        Ok(cell)
    }
}

// ---------------------------------------------------------------------------
// Photomultiplier Tube (PMT) Model
// ---------------------------------------------------------------------------

/// Photomultiplier Tube (`Pmt` marker) with `N`-stage Poisson dynode cascade.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PmtDetector {
    /// Photocathode radiant sensitivity `R_k` (`A / W`).
    pub cathode_responsivity: Responsivity,
    /// Number of dynode multiplication stages `N`.
    pub dynode_stages: usize,
    /// Mean secondary emission ratio per dynode stage `delta > 1`.
    pub stage_gain: f64,
    /// Photocathode dark current `I_dk`.
    pub dark_current_cathode: ElectricCurrent,
    /// Anode output capacitance `C_a`.
    pub c_anode: Capacitance,
    /// Anode load/shunt resistance `R_a`.
    pub r_anode: ElectricalImpedance,
    /// Transit-time spread (FWHM).
    pub transit_time_spread: Time,
    _marker: PhantomData<Pmt>,
}

impl PmtDetector {
    /// Construct a validated PMT detector.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        cathode_responsivity: Responsivity,
        dynode_stages: usize,
        stage_gain: f64,
        dark_current_cathode: ElectricCurrent,
        c_anode: Capacitance,
        r_anode: ElectricalImpedance,
        transit_time_spread: Time,
    ) -> Result<Self, DetectorError> {
        if !cathode_responsivity.into_base().is_finite() || cathode_responsivity.into_base() < 0.0 {
            return Err(DetectorError::InvalidParameter(
                "cathode_responsivity must be >= 0",
            ));
        }
        if dynode_stages == 0 || !stage_gain.is_finite() || stage_gain <= 1.0 {
            return Err(DetectorError::InvalidParameter(
                "PMT requires dynode_stages >= 1 and stage_gain > 1",
            ));
        }
        if !r_anode.into_base().is_finite() || r_anode.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("r_anode must be > 0"));
        }
        Ok(Self {
            cathode_responsivity,
            dynode_stages,
            stage_gain,
            dark_current_cathode,
            c_anode,
            r_anode,
            transit_time_spread,
            _marker: PhantomData,
        })
    }

    /// Total anode current gain `M = delta^N`.
    #[must_use]
    pub fn total_gain(&self) -> Dimensionless {
        Dimensionless::from_base(self.stage_gain.powi(self.dynode_stages as i32))
    }

    /// Poisson dynode-cascade excess noise factor `F = delta / (delta - 1)`
    /// (exact geometric sum `1 + 1/delta + 1/delta^2 + ... + 1/delta^N`).
    #[must_use]
    pub fn excess_noise_factor(&self) -> Dimensionless {
        let d = self.stage_gain;
        let f = (1.0 - d.powi(-(self.dynode_stages as i32) - 1)) / (1.0 - 1.0 / d);
        Dimensionless::from_base(f)
    }

    /// Anode output current for optical power `optical_power`.
    #[must_use]
    pub fn anode_current(&self, optical_power: Power) -> ElectricCurrent {
        let m = self.total_gain().into_base();
        let i_k = self.cathode_responsivity.into_base() * optical_power.into_base().max(0.0)
            + self.dark_current_cathode.into_base();
        ElectricCurrent::from_base(m * i_k)
    }

    /// Anode output current noise PSD: `2 q M^2 F I_k + 4 k_B T / R_a`.
    #[must_use]
    pub fn noise_current_psd(
        &self,
        optical_power: Power,
        temp: ThermodynamicTemperature,
    ) -> CurrentNoisePsd {
        let q = *ELEMENTARY_CHARGE.as_base();
        let kb = *BOLTZMANN_CONSTANT.as_base();
        let m = self.total_gain().into_base();
        let f = self.excess_noise_factor().into_base();
        let i_k = self.cathode_responsivity.into_base() * optical_power.into_base().max(0.0)
            + self.dark_current_cathode.into_base();
        let shot = 2.0 * q * m * m * f * i_k;
        let thermal = 4.0 * kb * temp.into_base() / self.r_anode.into_base();
        CurrentNoisePsd::from_base(shot + thermal)
    }

    /// Stamp PMT anode equivalent circuit (`I_anode || C_anode || R_anode`) between `[anode, gnd]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [anode, gnd]: [&str; 2],
        optical_power: Power,
    ) -> Result<(), NonlinearError> {
        let i_a = self.anode_current(optical_power);
        circuit.add_resistor(&format!("{name}_Ra"), [anode, gnd], self.r_anode)?;
        if self.c_anode.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Ca"), [anode, gnd], self.c_anode)?;
        }
        let expr = BehavioralExpr::parse(&format!("{:.17e}", i_a.into_base()))
            .map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Ia"), [anode, gnd], expr)
    }
}

// ---------------------------------------------------------------------------
// Direct-Conversion Radiation Detector (Si / Ge / CdTe / CZT) & Scintillator
// ---------------------------------------------------------------------------

/// Direct-conversion semiconductor radiation detector (`DirectSemiconductor` marker)
/// implementing ionization pair creation and Hecht / Ramo-Shockley charge collection.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DirectSemiconductorDetector {
    /// Mean ionization energy `W` per electron-hole pair (e.g. 3.6 eV in Si, 4.43 eV in CZT).
    pub w_pair: Energy,
    /// Active detector thickness `d`.
    pub thickness: Length,
    /// Applied detector reverse bias `V_bias`.
    pub bias_voltage: ElectricPotential,
    /// Electron mobility-lifetime product `mu_e * tau_e` (`m^2 / V`).
    pub mu_tau_e: MobilityLifetime,
    /// Hole mobility-lifetime product `mu_h * tau_h` (`m^2 / V`).
    pub mu_tau_h: MobilityLifetime,
    /// Bulk leakage current `I_leak`.
    pub leakage_current: ElectricCurrent,
    /// Detector capacitance `C_det`.
    pub c_det: Capacitance,
    /// Detector shunt resistance `R_det`.
    pub r_det: ElectricalImpedance,
    _marker: PhantomData<DirectSemiconductor>,
}

impl DirectSemiconductorDetector {
    /// Convert energy in electron-volts (eV) to typed `aequitas::Energy`.
    #[must_use]
    pub fn energy_from_ev(ev: f64) -> Energy {
        Energy::from_base(ev * (*ELEMENTARY_CHARGE.as_base()))
    }

    /// Silicon (Si) direct-conversion preset (`W = 3.6 eV`).
    #[must_use]
    pub fn silicon(
        thickness: Length,
        bias_voltage: ElectricPotential,
        c_det: Capacitance,
        leakage_current: ElectricCurrent,
    ) -> Self {
        Self {
            w_pair: Self::energy_from_ev(3.6),
            thickness,
            bias_voltage,
            mu_tau_e: MobilityLifetime::from_base(1.0e-4), // 1 cm^2/V
            mu_tau_h: MobilityLifetime::from_base(3.0e-5), // 0.3 cm^2/V
            leakage_current,
            c_det,
            r_det: ElectricalImpedance::from_base(1e10),
            _marker: PhantomData,
        }
    }

    /// High-purity Germanium (HPGe) preset (`W = 2.96 eV`).
    #[must_use]
    pub fn germanium(
        thickness: Length,
        bias_voltage: ElectricPotential,
        c_det: Capacitance,
        leakage_current: ElectricCurrent,
    ) -> Self {
        Self {
            w_pair: Self::energy_from_ev(2.96),
            thickness,
            bias_voltage,
            mu_tau_e: MobilityLifetime::from_base(1.0e-3),
            mu_tau_h: MobilityLifetime::from_base(1.0e-3),
            leakage_current,
            c_det,
            r_det: ElectricalImpedance::from_base(1e11),
            _marker: PhantomData,
        }
    }

    /// Cadmium Zinc Telluride (CZT) X-ray/gamma detector preset (`W = 4.43 eV`).
    #[must_use]
    pub fn czt(
        thickness: Length,
        bias_voltage: ElectricPotential,
        c_det: Capacitance,
        leakage_current: ElectricCurrent,
    ) -> Self {
        Self {
            w_pair: Self::energy_from_ev(4.43),
            thickness,
            bias_voltage,
            mu_tau_e: MobilityLifetime::from_base(1.0e-7), // 1e-3 cm^2/V
            mu_tau_h: MobilityLifetime::from_base(5.0e-9), // 5e-5 cm^2/V
            leakage_current,
            c_det,
            r_det: ElectricalImpedance::from_base(1e10),
            _marker: PhantomData,
        }
    }

    /// Total ionization charge `Q_0 = q * (E_dep / W)` created by a photon/particle of energy `e_dep`.
    #[must_use]
    pub fn deposited_charge(&self, e_dep: Energy) -> ElectricCharge {
        let n_pairs = e_dep.into_base().max(0.0) / self.w_pair.into_base();
        ElectricCharge::from_base(n_pairs * (*ELEMENTARY_CHARGE.as_base()))
    }

    /// Hecht / Ramo-Shockley charge collection efficiency `eta(x)` for an interaction at
    /// depth `x in [0, d]` measured from the cathode (electrons drift `d - x` to anode,
    /// holes drift `x` to cathode).
    pub fn hecht_cce(&self, depth: Length) -> Result<Dimensionless, DetectorError> {
        let d = self.thickness.into_base();
        let x = depth.into_base();
        let v = self.bias_voltage.into_base();
        if !d.is_finite() || d <= 0.0 || !v.is_finite() || v <= 0.0 {
            return Err(DetectorError::InvalidParameter(
                "thickness and bias_voltage must be > 0",
            ));
        }
        if !x.is_finite() || x < 0.0 || x > d {
            return Err(DetectorError::InvalidParameter(
                "interaction depth must lie in [0, thickness]",
            ));
        }
        nonnegative(
            self.mu_tau_e.into_base(),
            "invalid electron mobility-lifetime product",
        )?;
        nonnegative(
            self.mu_tau_h.into_base(),
            "invalid hole mobility-lifetime product",
        )?;
        let e_field = v / d;
        let lam_e = self.mu_tau_e.into_base() * e_field;
        let lam_h = self.mu_tau_h.into_base() * e_field;
        // Avoid cancellation for nearly complete charge collection (drift length >> d).
        let contribution = |distance: f64, lambda: f64| {
            if distance == 0.0 || lambda == 0.0 {
                return 0.0;
            }
            let u = distance / lambda;
            if u == 0.0 {
                distance / d
            } else {
                (distance / d) * (-(-u).exp_m1() / u)
            }
        };
        Ok(Dimensionless::from_base(
            contribution(d - x, lam_e) + contribution(x, lam_h),
        ))
    }

    /// Induced charge `Q_coll = Q_0 * eta(depth)` collected on the readout electrode.
    pub fn collected_charge(
        &self,
        e_dep: Energy,
        depth: Length,
    ) -> Result<ElectricCharge, DetectorError> {
        nonnegative(e_dep.into_base(), "invalid deposited energy")?;
        let eta = self.hecht_cce(depth)?.into_base();
        Ok(ElectricCharge::from_base(
            self.deposited_charge(e_dep).into_base() * eta,
        ))
    }

    /// Stamp detector bias leakage, shunt resistance, and capacitance between `[anode, cathode]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [anode, cathode]: [&str; 2],
    ) -> Result<(), NonlinearError> {
        circuit.add_resistor(&format!("{name}_Rdet"), [anode, cathode], self.r_det)?;
        if self.c_det.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Cdet"), [anode, cathode], self.c_det)?;
        }
        let expr = BehavioralExpr::parse(&format!("{:.17e}", self.leakage_current.into_base()))
            .map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Ileak"), [anode, cathode], expr)
    }
}

/// Bi-exponential scintillator light pulse model for driving a PMT or SiPM.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ScintillatorPulse {
    /// Scintillation rise time constant `tau_rise`.
    pub tau_rise: Time,
    /// Scintillation decay time constant `tau_decay > tau_rise`.
    pub tau_decay: Time,
    /// Light yield in emitted optical photons per MeV of deposited radiation energy.
    pub light_yield_photons_per_mev: f64,
    /// Peak emission wavelength `lambda`.
    pub emission_wavelength: Length,
}

impl ScintillatorPulse {
    /// Construct a validated bi-exponential scintillator pulse model.
    pub fn new(
        tau_rise: Time,
        tau_decay: Time,
        light_yield_photons_per_mev: f64,
        emission_wavelength: Length,
    ) -> Result<Self, DetectorError> {
        let tr = tau_rise.into_base();
        let td = tau_decay.into_base();
        if !tr.is_finite() || tr < 0.0 || !td.is_finite() || td <= tr {
            return Err(DetectorError::InvalidParameter(
                "scintillator requires 0 <= tau_rise < tau_decay",
            ));
        }
        if !light_yield_photons_per_mev.is_finite() || light_yield_photons_per_mev <= 0.0 {
            return Err(DetectorError::InvalidParameter("light_yield must be > 0"));
        }
        if !emission_wavelength.into_base().is_finite() || emission_wavelength.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter(
                "emission_wavelength must be > 0",
            ));
        }
        Ok(Self {
            tau_rise,
            tau_decay,
            light_yield_photons_per_mev,
            emission_wavelength,
        })
    }

    /// Zero-copy evaluation of emitted optical power `P(t)` for a gamma/X-ray deposition
    /// of energy `e_dep` at `t0`. The time integral of `P(t)` equals total emitted optical energy.
    pub fn optical_power_into(
        &self,
        times: &[Instant],
        t0: Instant,
        e_dep: Energy,
        out: &mut [Power],
    ) -> Result<(), DetectorError> {
        if times.len() != out.len() {
            return Err(DetectorError::LengthMismatch {
                input: times.len(),
                output: out.len(),
            });
        }
        let mev_j = 1.0e6 * (*ELEMENTARY_CHARGE.as_base());
        let n_photons = (nonnegative(e_dep.into_base(), "invalid deposited energy")? / mev_j)
            * self.light_yield_photons_per_mev;
        let e_ph = (*PLANCK_CONSTANT.as_base()) * (*SPEED_OF_LIGHT.as_base())
            / self.emission_wavelength.into_base();
        let e_light = n_photons * e_ph;
        let tr = self.tau_rise.into_base();
        let td = self.tau_decay.into_base();
        let norm = e_light / (td - tr);
        let t_start = t0.into_time().into_base();
        for (&t, dst) in times.iter().zip(out.iter_mut()) {
            let dt = t.into_time().into_base() - t_start;
            if dt < 0.0 {
                *dst = Power::from_base(0.0);
            } else {
                let shape = if tr > 0.0 {
                    (-dt / td).exp() * (-(-(dt / td) * ((td - tr) / tr)).exp_m1())
                } else {
                    (-dt / td).exp()
                };
                *dst = Power::from_base(norm * shape.max(0.0));
            }
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Readout Front Ends: Transimpedance Amplifier (TIA) & CSA + CR-RC^n Shaper
// ---------------------------------------------------------------------------

/// Transimpedance Amplifier (`Tia` marker) with feedback `R_f || C_f`, finite op-amp GBW,
/// noise-peaking PSD, Butterworth / phase-margin synthesis, NEP/`D*`, and MNA stamp.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TransimpedanceAmplifier {
    /// Feedback transimpedance resistor `R_f`.
    pub r_f: ElectricalImpedance,
    /// Feedback compensation capacitor `C_f`.
    pub c_f: Capacitance,
    /// Op-amp gain-bandwidth product `GBW`.
    pub gbw: Frequency,
    /// Op-amp open-loop DC gain `A_0`.
    pub dc_gain: f64,
    /// Op-amp input capacitance `C_in`.
    pub c_in: Capacitance,
    /// Op-amp input-referred voltage noise density `e_n`.
    pub e_n: VoltageAmplitudeSpectralDensity,
    /// Op-amp input-referred current noise density `i_n`.
    pub i_n: CurrentAmplitudeSpectralDensity,
    /// Operating temperature `T` for feedback resistor Johnson noise.
    pub temp: ThermodynamicTemperature,
    _marker: PhantomData<Tia>,
}

impl TransimpedanceAmplifier {
    /// Construct a validated TIA readout front end.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        r_f: ElectricalImpedance,
        c_f: Capacitance,
        gbw: Frequency,
        dc_gain: f64,
        c_in: Capacitance,
        e_n: VoltageAmplitudeSpectralDensity,
        i_n: CurrentAmplitudeSpectralDensity,
        temp: ThermodynamicTemperature,
    ) -> Result<Self, DetectorError> {
        nonnegative(c_in.into_base(), "invalid amplifier input capacitance")?;
        nonnegative(e_n.into_base(), "invalid voltage noise density")?;
        nonnegative(i_n.into_base(), "invalid current noise density")?;
        if !r_f.into_base().is_finite() || r_f.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("r_f must be > 0"));
        }
        if !c_f.into_base().is_finite() || c_f.into_base() < 0.0 {
            return Err(DetectorError::InvalidParameter("c_f must be >= 0"));
        }
        if !gbw.into_base().is_finite() || gbw.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("gbw must be > 0"));
        }
        if !dc_gain.is_finite() || dc_gain <= 1.0 {
            return Err(DetectorError::InvalidParameter("dc_gain must be > 1"));
        }
        if !temp.into_base().is_finite() || temp.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("temp must be > 0 K"));
        }
        Ok(Self {
            r_f,
            c_f,
            gbw,
            dc_gain,
            c_in,
            e_n,
            i_n,
            temp,
            _marker: PhantomData,
        })
    }

    /// Solve the same finite-DC-gain model as the AC transfer function.
    /// With x = ω_g R_f C_f, y = ω_g R_f (C_det + C_in), k = 1 + 1/A,
    /// the damping equation is (kx + 1 + y/A)² = 4 ζ² k (x + y).
    /// Returns the larger physical root, or an error for an unattainable target.
    pub fn try_synthesize_cf_for_damping(
        &self,
        c_det: Capacitance,
        damping: Dimensionless,
    ) -> Result<Capacitance, DetectorError> {
        let z = damping.into_base();
        let a = self.dc_gain;
        let scale = TAU * self.gbw.into_base() * self.r_f.into_base();
        let y = scale
            * (nonnegative(c_det.into_base(), "invalid detector capacitance")?
                + nonnegative(self.c_in.into_base(), "invalid input capacitance")?);
        if !(z.is_finite()
            && z > 0.0
            && scale.is_finite()
            && scale > 0.0
            && a.is_finite()
            && a > 1.0
            && y.is_finite())
        {
            return Err(DetectorError::InvalidParameter(
                "invalid TIA operating point",
            ));
        }
        let k = 1.0 + 1.0 / a;
        let p = 1.0 + y / a;
        let b = p - 2.0 * z * z;
        let radicand = z.mul_add(z, y - 1.0);
        let infeasible = DetectorError::InvalidParameter(
            "unattainable damping for nonnegative feedback capacitance",
        );
        if radicand < 0.0 {
            return Err(infeasible);
        }
        let root = 2.0 * z * radicand.sqrt();
        // Rationalize the difference near a zero feedback solution.
        let u = if b > 0.0 {
            (4.0 * z * z * k * y - p * p) / (b + root)
        } else {
            root - b
        };
        let cf = (u / k) / scale;
        if cf.is_finite() && cf >= 0.0 && (cf > 0.0 || y > 0.0) {
            Ok(Capacitance::from_base(cf))
        } else {
            Err(infeasible)
        }
    }

    /// Compatibility API. Invalid or infeasible targets return NaN.
    /// Prefer [Self::try_synthesize_cf_for_damping] for a checked result.
    #[must_use]
    pub fn synthesize_cf_for_damping(&self, c_det: Capacitance, zeta: f64) -> Capacitance {
        self.try_synthesize_cf_for_damping(c_det, Dimensionless::from_base(zeta))
            .unwrap_or_else(|_| Capacitance::from_base(f64::NAN))
    }

    /// Maximally flat Butterworth feedback capacitor, or NaN if infeasible.
    #[must_use]
    pub fn synthesize_cf_butterworth(&self, c_det: Capacitance) -> Capacitance {
        self.synthesize_cf_for_damping(c_det, std::f64::consts::FRAC_1_SQRT_2)
    }

    /// Exact closed-loop transimpedance `Z_t(j omega) = V_out / I_in` (ohms, complex)
    /// for a dominant-pole op-amp `A(s) = A_0 / (1 + s / w_p1)`.
    #[must_use]
    pub fn closed_loop_transimpedance(&self, c_det: Capacitance, freq: Frequency) -> Complex64 {
        let w = TAU * freq.into_base();
        let rf = self.r_f.into_base();
        let cf = self.c_f.into_base();
        let c_tot = c_det.into_base() + self.c_in.into_base() + cf;
        let w_gbw = TAU * self.gbw.into_base();
        let a0 = self.dc_gain;
        // A(jw) = A_0 / (1 + j w A_0 / w_gbw) -> 1/A(jw) = 1/A_0 + j w / w_gbw
        let inv_a = Complex64::new(1.0 / a0, w / w_gbw);
        // Z_t(jw) = -R_f / ((1 + j w R_f C_f) + (1/A(jw)) * (1 + j w R_f C_tot))
        let zf_den = Complex64::new(1.0, w * rf * cf);
        let ctot_term = Complex64::new(1.0, w * rf * c_tot);
        let denom = zf_den + inv_a * ctot_term;
        Complex64::new(-rf, 0.0) / denom
    }

    /// Closed-loop `-3 dB` bandwidth `f_cl` computed from the exact closed-loop response.
    #[must_use]
    pub fn closed_loop_bandwidth(&self, c_det: Capacitance) -> Frequency {
        let rf = self.r_f.into_base();
        let cf = self.c_f.into_base();
        let c_tot = c_det.into_base() + self.c_in.into_base() + cf;
        let w_gbw = TAU * self.gbw.into_base();
        let f_dc = self
            .closed_loop_transimpedance(c_det, Frequency::from_base(0.0))
            .norm();
        let target = f_dc * std::f64::consts::FRAC_1_SQRT_2;

        // Bracket using natural frequency estimate f_n = sqrt(GBW / (2 pi R_f C_tot))
        let f_est = (w_gbw / (rf * c_tot.max(1e-18))).sqrt() / TAU;
        let mut lo = 0.0;
        let mut hi = f_est.max(1.0);
        while self
            .closed_loop_transimpedance(c_det, Frequency::from_base(hi))
            .norm()
            > target
        {
            hi *= 2.0;
            if hi > 1e15 {
                break;
            }
        }
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let mag = self
                .closed_loop_transimpedance(c_det, Frequency::from_base(mid))
                .norm();
            if mag > target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Frequency::from_base(0.5 * (lo + hi))
    }

    /// Total input-referred current noise PSD including op-amp `e_n` noise peaking:
    /// `S_i_in(f) = S_i_det + i_n^2 + 4 k_B T / R_f + e_n^2 * (1/R_f^2 + (2 pi f (C_det + C_in + C_f))^2)`.
    #[must_use]
    pub fn input_noise_current_psd(
        &self,
        c_det: Capacitance,
        detector_noise: CurrentNoisePsd,
        freq: Frequency,
    ) -> CurrentNoisePsd {
        let kb = *BOLTZMANN_CONSTANT.as_base();
        let rf = self.r_f.into_base();
        let en = self.e_n.into_base();
        let in_ = self.i_n.into_base();
        let c_tot = c_det.into_base() + self.c_in.into_base() + self.c_f.into_base();
        let w = TAU * freq.into_base();
        let rf_thermal = 4.0 * kb * self.temp.into_base() / rf;
        let en_peaked = en * en * (1.0 / (rf * rf) + (w * c_tot) * (w * c_tot));
        CurrentNoisePsd::from_base(detector_noise.into_base() + in_ * in_ + rf_thermal + en_peaked)
    }

    /// Spot Noise Equivalent Power `NEP(f) = sqrt(S_i_in(f)) / R` (`W / sqrt(Hz)`).
    #[must_use]
    pub fn nep(
        &self,
        c_det: Capacitance,
        detector_noise: CurrentNoisePsd,
        responsivity: Responsivity,
        freq: Frequency,
    ) -> NoiseEquivalentPower {
        let si = self
            .input_noise_current_psd(c_det, detector_noise, freq)
            .into_base();
        NoiseEquivalentPower::from_base(si.sqrt() / responsivity.into_base())
    }

    /// Specific detectivity `D* = sqrt(A) / NEP` (`m * sqrt(Hz) / W`).
    #[must_use]
    pub fn specific_detectivity(
        &self,
        nep: NoiseEquivalentPower,
        active_area: Area,
    ) -> SpecificDetectivity {
        SpecificDetectivity::from_nep(active_area, nep)
    }

    /// Stamp the linear dominant-pole TIA between `[inp, out, gnd]` into a [`NonlinearCircuit`]
    /// for DC, AC small-signal, and transient simulation.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [inp, out, gnd]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        if self.c_in.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Cin"), [inp, gnd], self.c_in)?;
        }
        circuit.add_resistor(&format!("{name}_Rf"), [inp, out], self.r_f)?;
        if self.c_f.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Cf"), [inp, out], self.c_f)?;
        }

        // Dominant-pole inverting op-amp: V(out) = -A_0 / (1 + s / w_p1) * V(inp)
        let pole = format!("{name}_pole");
        let w_p1 = TAU * self.gbw.into_base() / self.dc_gain;
        let c_p = 1.0e-9;
        let r_p = 1.0 / (w_p1 * c_p);
        circuit.add_resistor(
            &format!("{name}_Rp"),
            [&pole, gnd],
            ElectricalImpedance::from_base(r_p),
        )?;
        circuit.add_capacitor(
            &format!("{name}_Cp"),
            [&pole, gnd],
            Capacitance::from_base(c_p),
        )?;

        let v_in = if gnd == "0" {
            format!("V({inp})")
        } else {
            format!("(V({inp}) - V({gnd}))")
        };
        let gm = self.dc_gain / r_p;
        // Current injected into pole node from gnd produces V(pole) = -A_0 * V(inp) at DC
        let drv = BehavioralExpr::parse(&format!("{gm:.17e} * {v_in}"))
            .map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Gm"), [&pole, gnd], drv)?;

        let v_pole = if gnd == "0" {
            format!("V({pole})")
        } else {
            format!("(V({pole}) - V({gnd}))")
        };
        let buf = BehavioralExpr::parse(&v_pole).map_err(NonlinearError::Source)?;
        circuit.behavioral_voltage(&format!("{name}_Bbuf"), [out, gnd], buf)
    }
}

/// Decomposed Equivalent Noise Charge (`ENC`) summary for a CSA + CR-RC^n shaper.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EncBreakdown {
    /// Series white voltage noise contribution (electrons RMS).
    pub series_white_e: f64,
    /// Series `1/f` flicker noise contribution (electrons RMS).
    pub flicker_e: f64,
    /// Parallel shot + feedback thermal current noise contribution (electrons RMS).
    pub parallel_e: f64,
    /// Total quadrature-summed ENC (electrons RMS).
    pub total_e: f64,
    /// Total ENC as typed `ElectricCharge`.
    pub total_charge: ElectricCharge,
}

/// Charge-Sensitive Amplifier (CSA) with CR-RC^n pulse shaper (`Csa<SHAPER_ORDER>` marker,
/// `SHAPER_ORDER >= 1`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ChargeSensitiveAmplifier<const SHAPER_ORDER: usize> {
    /// Integrating feedback capacitor `C_f`.
    pub c_f: Capacitance,
    /// Feedback reset resistor `R_f`.
    pub r_f: ElectricalImpedance,
    /// Preamplifier input capacitance `C_in`.
    pub c_in: Capacitance,
    /// Preamplifier series white voltage noise density `e_n`.
    pub e_n: VoltageAmplitudeSpectralDensity,
    /// Preamplifier `1/f` flicker voltage noise coefficient `A_f` (`V^2`, `S_v_1f(f) = A_f / f`).
    pub a_f_v2: f64,
    /// Total detector + preamp input leakage current `I_leak`.
    pub i_leak: ElectricCurrent,
    /// Operating temperature `T`.
    pub temp: ThermodynamicTemperature,
    _marker: PhantomData<Csa<SHAPER_ORDER>>,
}

fn factorial_f64(n: usize) -> f64 {
    let mut acc = 1.0;
    for k in 2..=n {
        acc *= k as f64;
    }
    acc
}

impl<const SHAPER_ORDER: usize> ChargeSensitiveAmplifier<SHAPER_ORDER> {
    /// Construct a validated CSA + CR-RC^n shaper (`SHAPER_ORDER >= 1`).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        c_f: Capacitance,
        r_f: ElectricalImpedance,
        c_in: Capacitance,
        e_n: VoltageAmplitudeSpectralDensity,
        a_f_v2: f64,
        i_leak: ElectricCurrent,
        temp: ThermodynamicTemperature,
    ) -> Result<Self, DetectorError> {
        if SHAPER_ORDER == 0 {
            return Err(DetectorError::InvalidParameter("SHAPER_ORDER must be >= 1"));
        }
        if !c_f.into_base().is_finite() || c_f.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("c_f must be > 0"));
        }
        if !r_f.into_base().is_finite() || r_f.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("r_f must be > 0"));
        }
        if !a_f_v2.is_finite() || a_f_v2 < 0.0 {
            return Err(DetectorError::InvalidParameter("a_f_v2 must be >= 0"));
        }
        if !temp.into_base().is_finite() || temp.into_base() <= 0.0 {
            return Err(DetectorError::InvalidParameter("temp must be > 0 K"));
        }
        Ok(Self {
            c_f,
            r_f,
            c_in,
            e_n,
            a_f_v2,
            i_leak,
            temp,
            _marker: PhantomData,
        })
    }

    /// Exact CR-RC^n shaper peaking time `t_peak = n * tau_s`.
    #[must_use]
    pub fn peaking_time(&self, tau_s: Time) -> Time {
        Time::from_base(SHAPER_ORDER as f64 * tau_s.into_base())
    }

    /// Exact CR-RC^n noise weighting indices `(F_v, F_f, F_i)` for one-sided PSDs:
    /// - `F_v`: series white voltage noise weight (divided by `tau_s`)
    /// - `F_f`: `1/f` flicker noise weight (independent of `tau_s`)
    /// - `F_i`: parallel current noise weight (multiplied by `tau_s`)
    ///
    /// For `n = 1` (CR-RC1): `F_v = F_i = e^2 / 4 ≈ 1.84726`, giving the classic
    /// Radeka `e^2 / 8` factor when paired with one-sided `S_v / 2` and `S_i / 2`.
    #[must_use]
    pub fn noise_indices() -> (f64, f64, f64) {
        let n = SHAPER_ORDER;
        let nf = factorial_f64(n);
        let a_peak = (n as f64 / E).powi(n as i32) / nf;
        let a_peak_sq = a_peak * a_peak;

        // int_0^inf h_n(t)^2 dt / tau_s = (2n)! / (2^(2n+1) (n!)^2)
        let int_h2 = factorial_f64(2 * n) / (2.0_f64.powi((2 * n + 1) as i32) * nf * nf);
        // int_0^inf (tau_s h_n'(t))^2 dt / tau_s = (2n-2)! * (2n) / (2^(2n+1) (n!)^2)
        let int_hp2 = factorial_f64(2 * n - 2) * (2.0 * n as f64)
            / (2.0_f64.powi((2 * n + 1) as i32) * nf * nf);

        let f_v = int_hp2 / a_peak_sq;
        let f_i = int_h2 / a_peak_sq;
        // Exact 1/f integral: int_0^inf (w tau) / (1 + (w tau)^2)^(n+1) d(w tau) = 1 / (2 n)
        // Divided by A_peak^2 (for one-sided S_v(f) = A_f / f -> d f / f = d(w tau)/(w tau)):
        // int_0^inf (1/f) * |H_V(f)|^2 df = int_0^inf (w tau)^2 / (1 + (w tau)^2)^(n+1) d(w tau)/(w tau) = 1 / (2 n)
        let f_f = (1.0 / (2.0 * n as f64)) / a_peak_sq;
        (f_v, f_f, f_i)
    }

    /// Parallel one-sided current noise PSD `S_i_par = 2 q I_leak + 4 k_B T / R_f`.
    #[must_use]
    pub fn parallel_noise_psd(&self) -> CurrentNoisePsd {
        let q = *ELEMENTARY_CHARGE.as_base();
        let kb = *BOLTZMANN_CONSTANT.as_base();
        let shot = 2.0 * q * self.i_leak.into_base().max(0.0);
        let thermal = 4.0 * kb * self.temp.into_base() / self.r_f.into_base();
        CurrentNoisePsd::from_base(shot + thermal)
    }

    /// Compute decomposed Equivalent Noise Charge (`ENC`) at shaping time `tau_s`
    /// for detector capacitance `c_det`.
    #[must_use]
    pub fn enc(&self, c_det: Capacitance, tau_s: Time) -> EncBreakdown {
        let q = *ELEMENTARY_CHARGE.as_base();
        let c_tot = c_det.into_base() + self.c_in.into_base() + self.c_f.into_base();
        let en = self.e_n.into_base();
        let si_par = self.parallel_noise_psd().into_base();
        let tau = tau_s.into_base();
        let (f_v, f_f, f_i) = Self::noise_indices();

        let q2_series = c_tot * c_tot * (0.5 * en * en) * (f_v / tau);
        let q2_flicker = c_tot * c_tot * self.a_f_v2 * f_f;
        let q2_parallel = (0.5 * si_par) * f_i * tau;
        let q_tot = (q2_series + q2_flicker + q2_parallel).sqrt();

        EncBreakdown {
            series_white_e: q2_series.sqrt() / q,
            flicker_e: q2_flicker.sqrt() / q,
            parallel_e: q2_parallel.sqrt() / q,
            total_e: q_tot / q,
            total_charge: ElectricCharge::from_base(q_tot),
        }
    }

    /// Analytical optimal shaping time `tau_opt = C_tot * sqrt((F_v * e_n^2) / (F_i * S_i_par))`
    /// minimizing total ENC.
    #[must_use]
    pub fn optimal_shaping_time(&self, c_det: Capacitance) -> Time {
        let c_tot = c_det.into_base() + self.c_in.into_base() + self.c_f.into_base();
        let en = self.e_n.into_base();
        let si_par = self.parallel_noise_psd().into_base();
        let (f_v, _, f_i) = Self::noise_indices();
        Time::from_base(c_tot * ((f_v * en * en) / (f_i * si_par)).sqrt())
    }

    /// Zero-copy evaluation of the CR-RC^n pulse-shaper step response:
    /// `h_n(t) = ((t - t0) / tau_s)^n / n! * exp(-(t - t0) / tau_s)` for `t >= t0`.
    pub fn shaper_response_into(
        &self,
        times: &[Instant],
        t0: Instant,
        tau_s: Time,
        out: &mut [Dimensionless],
    ) -> Result<(), DetectorError> {
        if times.len() != out.len() {
            return Err(DetectorError::LengthMismatch {
                input: times.len(),
                output: out.len(),
            });
        }
        let t_start = t0.into_time().into_base();
        let tau = tau_s.into_base();
        let nf = factorial_f64(SHAPER_ORDER);
        for (&t, dst) in times.iter().zip(out.iter_mut()) {
            let dt = t.into_time().into_base() - t_start;
            if dt < 0.0 {
                *dst = Dimensionless::from_base(0.0);
            } else {
                let u = dt / tau;
                *dst = Dimensionless::from_base(u.powi(SHAPER_ORDER as i32) / nf * (-u).exp());
            }
        }
        Ok(())
    }

    /// Approximate ballistic deficit fraction for finite detector charge-collection time
    /// `t_coll` relative to peaking time `t_peak = n * tau_s`:
    /// `deficit ≈ (1 / 24) * (t_coll / tau_s)^2 / n` (clamped to `[0, 1]`).
    #[must_use]
    pub fn ballistic_deficit(&self, t_collection: Time, tau_s: Time) -> Dimensionless {
        let r = t_collection.into_base().max(0.0) / tau_s.into_base();
        Dimensionless::from_base(((r * r) / (24.0 * SHAPER_ORDER as f64)).clamp(0.0, 1.0))
    }

    /// Poisson pulse pile-up probability `P_pileup = 1 - exp(-rate * dead_time)`.
    #[must_use]
    pub fn pileup_probability(&self, event_rate: Frequency, dead_time: Time) -> Dimensionless {
        let lam = event_rate.into_base().max(0.0) * dead_time.into_base().max(0.0);
        Dimensionless::from_base(-(-lam).exp_m1())
    }

    /// Stamp a buffered CR-RC^n shaper between `[inp, out, gnd]` into a [`NonlinearCircuit`]
    /// with time constant `tau_s`, so a unit step at `inp` produces the exact CR-RC^n pulse
    /// peaking at `t_peak = SHAPER_ORDER * tau_s`.
    pub fn stamp_shaper(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [inp, out, gnd]: [&str; 3],
        tau_s: Time,
    ) -> Result<(), NonlinearError> {
        let r_val = ElectricalImpedance::from_base(1_000.0);
        let c_val = Capacitance::from_base(tau_s.into_base() / 1_000.0);

        // Stage 0: CR high-pass differentiator (C in series, R to gnd)
        let cr_node = format!("{name}_cr");
        circuit.add_capacitor(&format!("{name}_Ccr"), [inp, &cr_node], c_val)?;
        circuit.add_resistor(&format!("{name}_Rcr"), [&cr_node, gnd], r_val)?;

        let mut prev_node = cr_node;
        for stage in 0..SHAPER_ORDER {
            let buf_node = format!("{name}_b{stage}");
            let v_prev = if gnd == "0" {
                format!("V({prev_node})")
            } else {
                format!("(V({prev_node}) - V({gnd}))")
            };
            let bexpr = BehavioralExpr::parse(&v_prev).map_err(NonlinearError::Source)?;
            circuit.behavioral_voltage(&format!("{name}_B{stage}"), [&buf_node, gnd], bexpr)?;

            let next_node = if stage + 1 == SHAPER_ORDER {
                out.to_string()
            } else {
                format!("{name}_rc{stage}")
            };
            circuit.add_resistor(&format!("{name}_R{stage}"), [&buf_node, &next_node], r_val)?;
            circuit.add_capacitor(&format!("{name}_C{stage}"), [&next_node, gnd], c_val)?;
            prev_node = next_node;
        }
        Ok(())
    }
}

/// Carrier mobility multiplied by trapping lifetime, in square metres per volt.
pub type MobilityLifetime = <Area as std::ops::Div<ElectricPotential>>::Output;

impl DirectSemiconductorDetector {
    /// Gaussian FWHM in deposited energy at a known depth. Independent Fano
    /// and electronics noise, with depth-corrected mean collection. Additional
    /// trapping variance, incomplete shaping and pile-up are excluded.
    pub fn energy_fwhm(
        &self,
        energy: Energy,
        depth: Length,
        fano: Dimensionless,
        enc: ElectricCharge,
    ) -> Result<Energy, DetectorError> {
        let deposited = nonnegative(energy.into_base(), "invalid deposited energy")?;
        let factor = nonnegative(fano.into_base(), "invalid Fano factor")?;
        let electrons =
            nonnegative(enc.into_base(), "invalid noise charge")? / *ELEMENTARY_CHARGE.as_base();
        let collection = self.hecht_cce(depth)?.into_base();
        let w = self.w_pair.into_base();
        if !(w.is_finite() && w > 0. && collection.is_finite() && collection > 0.) {
            return Err(DetectorError::InvalidParameter(
                "invalid ionization or collection",
            ));
        }
        let sigma = (factor * (deposited / w))
            .sqrt()
            .hypot(electrons / collection);
        let width = (8.0 * std::f64::consts::LN_2).sqrt() * w * sigma;
        Ok(Energy::from_base(nonnegative(
            width,
            "unrepresentable energy width",
        )?))
    }
}

impl TransimpedanceAmplifier {
    /// Integrate one-sided noise through the finite-gain transimpedance.
    /// Assumes white detector noise. Refine the grid to resolve narrow peaks.
    pub fn output_noise_rms(
        &self,
        c_det: Capacitance,
        noise: CurrentNoisePsd,
        grid: &[Frequency],
    ) -> Result<ElectricPotential, DetectorError> {
        nonnegative(c_det.into_base(), "invalid detector capacitance")?;
        nonnegative(noise.into_base(), "invalid detector PSD")?;
        let invalid =
            DetectorError::InvalidParameter("expected an increasing nonnegative frequency grid");
        if grid.len() < 2 {
            return Err(invalid);
        }
        let mut variance = 0.;
        let mut previous: Option<(f64, f64)> = None;
        for &freq in grid {
            let f = nonnegative(freq.into_base(), "invalid frequency")?;
            let density = self.input_noise_current_psd(c_det, noise, freq).into_base()
                * self.closed_loop_transimpedance(c_det, freq).norm_sqr();
            nonnegative(density, "invalid output PSD")?;
            if let Some((last, value)) = previous {
                if f <= last {
                    return Err(invalid);
                }
                variance += (f - last) * (0.5 * value + 0.5 * density);
            }
            previous = Some((f, density));
        }
        Ok(ElectricPotential::from_base(
            nonnegative(variance, "invalid output variance")?.sqrt(),
        ))
    }
}
