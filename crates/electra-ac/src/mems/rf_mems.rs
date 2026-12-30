//! RF MEMS models: BAW/FBAR/SAW/silicon timing acoustic resonators, ladder bandpass filters,
//! electrostatic RF MEMS switches, and digitally tunable MEMS capacitors (DTMC).
use crate::{
    Capacitance, Complex64, Dimensionless, ElectricPotential, ElectricalImpedance, Frequency,
    Inductance, Length, PortImpedance, Time,
    pdn::BankError,
    piezo::{BvdLoad, MotionalBranch},
    touchstone::{Touchstone2P, TouchstoneError},
};
use aequitas::systems::si::constants::VACUUM_PERMITTIVITY;
use aequitas::systems::si::quantities::{Area, SpringStiffness};
use std::error::Error;
use std::f64::consts::{PI, TAU};
use std::fmt;

const EPS0: f64 = *VACUUM_PERMITTIVITY.as_base();

/// Invalid RF MEMS parameter.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RfMemsError {
    /// Physical parameter is non-finite or out of range.
    InvalidParameter,
    /// Underlying BVD or bank error.
    Bank(BankError),
    /// Touchstone export error.
    Touchstone(TouchstoneError),
}

impl From<BankError> for RfMemsError {
    fn from(e: BankError) -> Self {
        Self::Bank(e)
    }
}

impl From<TouchstoneError> for RfMemsError {
    fn from(e: TouchstoneError) -> Self {
        Self::Touchstone(e)
    }
}

impl fmt::Display for RfMemsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter => f.write_str("RF MEMS parameters must be finite and valid"),
            Self::Bank(e) => e.fmt(f),
            Self::Touchstone(e) => e.fmt(f),
        }
    }
}

impl Error for RfMemsError {}

/// Acoustic resonator technology family.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AcousticResonatorKind {
    /// Bulk Acoustic Wave (SMR-BAW) resonator.
    Baw,
    /// Film Bulk Acoustic Resonator (membrane-isolated FBAR).
    Fbar,
    /// Surface Acoustic Wave (SAW) resonator.
    Saw,
    /// Silicon MEMS timing resonator.
    SiliconTiming,
}

/// Modified Butterworth–Van Dyke (mBVD) RF MEMS acoustic resonator.
#[derive(Clone, Copy, Debug)]
pub struct AcousticResonator {
    /// Resonator technology.
    pub kind: AcousticResonatorKind,
    /// Series resonant frequency `f_s`.
    pub series_frequency: Frequency,
    /// Parallel (anti-)resonant frequency `f_p > f_s`.
    pub parallel_frequency: Frequency,
    /// Static clamped capacitance `C_0`.
    pub clamped_capacitance: Capacitance,
    /// Motional quality factor `Q_m`.
    pub quality_factor: Dimensionless,
    /// Optional series electrode resistance `R_s` (`Ohm`).
    pub electrode_resistance: ElectricalImpedance,
}

impl AcousticResonator {
    /// Validate resonator parameters.
    pub fn new(self) -> Result<Self, RfMemsError> {
        let fs = self.series_frequency.into_base();
        let fp = self.parallel_frequency.into_base();
        let c0 = self.clamped_capacitance.into_base();
        let q = self.quality_factor.into_base();
        let rs = self.electrode_resistance.into_base();
        if !(fs.is_finite()
            && fs > 0.0
            && fp.is_finite()
            && fp > fs
            && c0.is_finite()
            && c0 > 0.0
            && q.is_finite()
            && q > 0.0
            && rs.is_finite()
            && rs >= 0.0)
        {
            return Err(RfMemsError::InvalidParameter);
        }
        Ok(self)
    }

    /// Effective electromechanical coupling coefficient `k_t^2 = (pi^2 / 4) * (f_p - f_s) / f_p`.
    #[must_use]
    pub fn effective_coupling_sq(&self) -> Dimensionless {
        let fs = self.series_frequency.into_base();
        let fp = self.parallel_frequency.into_base();
        Dimensionless::from_base((PI * PI / 4.0) * (fp - fs) / fp)
    }

    /// Acoustic resonator figure of merit `FoM = k_t^2 * Q_m`.
    #[must_use]
    pub fn figure_of_merit(&self) -> Dimensionless {
        Dimensionless::from_base(
            self.effective_coupling_sq().into_base() * self.quality_factor.into_base(),
        )
    }

    /// Convert to a single-mode [`BvdLoad<1>`] electrical port (reusing `electra-ac::piezo`).
    pub fn to_bvd(&self) -> Result<BvdLoad<1>, RfMemsError> {
        let fs = self.series_frequency.into_base();
        let fp = self.parallel_frequency.into_base();
        let c0 = self.clamped_capacitance.into_base();
        let cm = c0 * ((fp / fs).powi(2) - 1.0);
        let branch = MotionalBranch::resonant(
            Capacitance::from_base(cm),
            self.series_frequency,
            self.quality_factor.into_base(),
        )?;
        Ok(BvdLoad::with_modes(self.clamped_capacitance, [branch])?)
    }

    /// Complex electrical impedance `Z(f) = R_s + Z_bvd(f)`.
    pub fn impedance(
        &self,
        frequency: Frequency,
    ) -> Result<ElectricalImpedance<Complex64>, RfMemsError> {
        let bvd = self.to_bvd()?;
        match bvd.at(frequency)? {
            PortImpedance::Finite(z) => Ok(ElectricalImpedance::from_base(
                z.into_base() + Complex64::new(self.electrode_resistance.into_base(), 0.0),
            )),
            PortImpedance::Open => Ok(ElectricalImpedance::from_base(Complex64::new(1e15, 0.0))),
        }
    }
}

/// Symmetric series/shunt RF MEMS acoustic ladder filter (BAW / FBAR / SAW).
#[derive(Clone, Debug)]
pub struct LadderAcousticFilter {
    /// Series-arm resonator.
    pub series_resonator: AcousticResonator,
    /// Shunt-arm resonator (typically shifted down by ~`f_p - f_s`).
    pub shunt_resonator: AcousticResonator,
    /// Number of cascaded L-sections (series followed by shunt).
    pub stages: usize,
}

impl LadderAcousticFilter {
    /// Compute exact 2-port scattering matrix `(S_11, S_21, S_12, S_22)` at `frequency` via ABCD cascading.
    pub fn s_parameters(
        &self,
        frequency: Frequency,
        z0: ElectricalImpedance,
    ) -> Result<[Complex64; 4], RfMemsError> {
        let r0 = z0.into_base();
        if self.stages == 0 || !(r0.is_finite() && r0 > 0.0) {
            return Err(RfMemsError::InvalidParameter);
        }
        let zs = self.series_resonator.impedance(frequency)?.into_base();
        let zp = self.shunt_resonator.impedance(frequency)?.into_base();
        let yp = Complex64::new(1.0, 0.0) / zp;

        // One L-section: [1, zs; 0, 1] * [1, 0; yp, 1] = [1 + zs*yp, zs; yp, 1].
        let l_a = Complex64::new(1.0, 0.0) + zs * yp;
        let l_b = zs;
        let l_c = yp;
        let l_d = Complex64::new(1.0, 0.0);

        let (mut a, mut b, mut c, mut d) = (
            Complex64::new(1.0, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(1.0, 0.0),
        );
        for _ in 0..self.stages {
            let na = a * l_a + b * l_c;
            let nb = a * l_b + b * l_d;
            let nc = c * l_a + d * l_c;
            let nd = c * l_b + d * l_d;
            a = na;
            b = nb;
            c = nc;
            d = nd;
        }
        let denom = a + b / r0 + c * r0 + d;
        let s11 = (a + b / r0 - c * r0 - d) / denom;
        let s21 = Complex64::new(2.0, 0.0) / denom;
        let s12 = Complex64::new(2.0, 0.0) * (a * d - b * c) / denom;
        let s22 = (-a + b / r0 - c * r0 + d) / denom;
        Ok([s11, s21, s12, s22])
    }

    /// Export a sweep across `frequencies` as a [`Touchstone2P`].
    pub fn to_touchstone_2p(
        &self,
        frequencies: &[Frequency],
        z0: ElectricalImpedance,
    ) -> Result<Touchstone2P, RfMemsError> {
        let r0 = z0.into_base();
        if self.stages == 0 || !(r0.is_finite() && r0 > 0.0) {
            return Err(RfMemsError::InvalidParameter);
        }
        if frequencies.is_empty() {
            return Err(RfMemsError::Touchstone(TouchstoneError::Empty));
        }
        let mut prev: Option<f64> = None;
        for &f in frequencies {
            let f_hz = f.into_base();
            if !(f_hz.is_finite() && f_hz > 0.0) {
                return Err(RfMemsError::Touchstone(TouchstoneError::NegativeFrequency));
            }
            if prev.is_some_and(|p| f_hz <= p) {
                return Err(RfMemsError::Touchstone(
                    TouchstoneError::NonIncreasingFrequency,
                ));
            }
            prev = Some(f_hz);
        }
        let mut points = Vec::with_capacity(frequencies.len());
        for &f in frequencies {
            let [s11, s21, s12, s22] = self.s_parameters(f, z0)?;
            points.push((f, [[s11, s12], [s21, s22]]));
        }
        Ok(Touchstone2P {
            reference: z0,
            points,
        })
    }
}

/// RF MEMS switch topology.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RfMemsSwitchKind {
    /// Metal-to-metal DC contact ohmic series switch.
    OhmicSeries,
    /// Dielectric-coupled capacitive shunt switch.
    CapacitiveShunt,
}

/// Electrostatic RF MEMS switch electromechanical and RF scattering model.
#[derive(Clone, Copy, Debug)]
pub struct RfMemsSwitch {
    /// Series ohmic or shunt capacitive topology.
    pub kind: RfMemsSwitchKind,
    /// Actuation electrode area `A`.
    pub area: Area,
    /// Initial air gap `g_0`.
    pub air_gap: Length,
    /// Beam spring stiffness `k`.
    pub stiffness: SpringStiffness,
    /// Mechanical resonant frequency `f_0`.
    pub mechanical_resonance: Frequency,
    /// Contact resistance `R_on` (for ohmic) or down-state capacitance `C_down` (for capacitive).
    pub on_resistance: ElectricalImpedance,
    /// Up-state capacitance `C_up`.
    pub up_capacitance: Capacitance,
    /// Down-state capacitance `C_down`.
    pub down_capacitance: Capacitance,
}

impl RfMemsSwitch {
    /// Pull-in actuation voltage `V_pi = sqrt(8 k g_0^3 / (27 eps_0 A))`.
    #[must_use]
    pub fn pull_in_voltage(&self) -> ElectricPotential {
        let k = self.stiffness.into_base();
        let g = self.air_gap.into_base();
        let a = self.area.into_base();
        ElectricPotential::from_base((8.0 * k * g.powi(3) / (27.0 * EPS0 * a)).sqrt())
    }

    /// Approximate electrostatic pull-in switching time `t_s ≈ 3.67 V_pi / (V_drive * omega_0)`.
    #[must_use]
    pub fn switching_time(&self, drive_voltage: ElectricPotential) -> Time {
        let vpi = self.pull_in_voltage().into_base();
        let vs = drive_voltage.into_base().max(vpi);
        let w0 = TAU * self.mechanical_resonance.into_base();
        Time::from_base(3.67 * vpi / (vs * w0))
    }

    /// Compute 2-port `[S11, S21, S12, S22]` at `frequency` in the actuated (`closed = true`) or open state.
    #[must_use]
    pub fn s_parameters(
        &self,
        frequency: Frequency,
        z0: ElectricalImpedance,
        closed: bool,
    ) -> [Complex64; 4] {
        let r0 = z0.into_base();
        let w = TAU * frequency.into_base();
        match self.kind {
            RfMemsSwitchKind::OhmicSeries => {
                if !closed && w == 0.0 {
                    return [
                        Complex64::new(1.0, 0.0),
                        Complex64::new(0.0, 0.0),
                        Complex64::new(0.0, 0.0),
                        Complex64::new(1.0, 0.0),
                    ];
                }
                let zs = if closed {
                    Complex64::new(self.on_resistance.into_base(), 0.0)
                } else {
                    Complex64::new(0.0, -1.0 / (w * self.up_capacitance.into_base()))
                };
                let denom = zs + Complex64::new(2.0 * r0, 0.0);
                let s11 = zs / denom;
                let s21 = Complex64::new(2.0 * r0, 0.0) / denom;
                [s11, s21, s21, s11]
            }
            RfMemsSwitchKind::CapacitiveShunt => {
                let c = if closed {
                    self.down_capacitance.into_base()
                } else {
                    self.up_capacitance.into_base()
                };
                let yp = Complex64::new(0.0, w * c);
                let denom = Complex64::new(2.0, 0.0) + yp * r0;
                let s11 = -yp * r0 / denom;
                let s21 = Complex64::new(2.0, 0.0) / denom;
                [s11, s21, s21, s11]
            }
        }
    }
}

/// Digitally tunable MEMS capacitor (DTMC) bank.
#[derive(Clone, Copy, Debug)]
pub struct TunableMemsCapacitor {
    /// Minimum (unactuated) capacitance `C_min`.
    pub c_min: Capacitance,
    /// Maximum (all-actuated) capacitance `C_max`.
    pub c_max: Capacitance,
    /// Number of binary control bits.
    pub bits: u8,
    /// Series resistance `R_s`.
    pub series_resistance: ElectricalImpedance,
    /// Parasitic inductance `L_s`.
    pub series_inductance: Inductance,
}

impl TunableMemsCapacitor {
    /// Capacitance tuning ratio `C_max / C_min`.
    #[must_use]
    pub fn tuning_ratio(&self) -> Dimensionless {
        Dimensionless::from_base(self.c_max.into_base() / self.c_min.into_base())
    }

    /// Capacitance at digital control `code` (clamped to `0..=(1<<bits)-1`).
    #[must_use]
    pub fn capacitance_at(&self, code: u32) -> Capacitance {
        let max_code = ((1u64 << self.bits.min(30)) - 1) as f64;
        let frac = (code as f64 / max_code.max(1.0)).clamp(0.0, 1.0);
        Capacitance::from_base(
            self.c_min.into_base() + frac * (self.c_max.into_base() - self.c_min.into_base()),
        )
    }

    /// Quality factor `Q = 1 / (w C R_s)` at `code` and `frequency`.
    #[must_use]
    pub fn quality_factor(&self, code: u32, frequency: Frequency) -> Dimensionless {
        let w = TAU * frequency.into_base();
        let c = self.capacitance_at(code).into_base();
        Dimensionless::from_base(1.0 / (w * c * self.series_resistance.into_base()))
    }
}
