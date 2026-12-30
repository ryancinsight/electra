//! Inertial, motion, and acoustic MEMS models: accelerometers, Coriolis gyroscopes,
//! Lorentz magnetometers, IMUs, MEMS microphones, and MEMS micro-speakers.
use crate::{Capacitance, Dimensionless, ElectricCurrent, Frequency, Length, Power, Pressure};
use aequitas::systems::si::constants::BOLTZMANN_CONSTANT;
use aequitas::systems::si::quantities::{
    DampingCoefficient, MagneticFluxDensity, Mass, SpringStiffness, ThermodynamicTemperature,
    VolumetricFlowRate,
};
use std::error::Error;
use std::f64::consts::{PI, TAU};
use std::fmt;

const KB: f64 = *BOLTZMANN_CONSTANT.as_base();
const G_ACCEL: f64 = 9.806_65;

/// Clamp `x` from below by `lo` while propagating `NaN` instead of swallowing it.
#[inline]
fn floor_propagate_nan(x: f64, lo: f64) -> f64 {
    if x.is_nan() { f64::NAN } else { x.max(lo) }
}

/// Invalid inertial or acoustic MEMS parameter.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InertialMemsError {
    /// One or more physical parameters are non-finite or out of range.
    InvalidParameter,
}

impl fmt::Display for InertialMemsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("inertial/acoustic MEMS parameters must be finite and valid")
    }
}

impl Error for InertialMemsError {}

/// Sensing principle for a MEMS accelerometer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AccelerometerKind {
    /// Parallel-plate or comb-drive capacitive accelerometer.
    Capacitive,
    /// Piezoresistive Wheatstone-bridge accelerometer.
    Piezoresistive,
    /// Piezoelectric charge-mode accelerometer.
    Piezoelectric,
    /// Thermal-convective accelerometer (no moving proof mass).
    ThermalConvective,
}

/// Physical model of a single-axis MEMS accelerometer.
#[derive(Clone, Copy, Debug)]
pub struct MemsAccelerometer {
    /// Transduction principle.
    pub kind: AccelerometerKind,
    /// Suspended proof mass `m`.
    pub proof_mass: Mass,
    /// Suspension spring stiffness `k`.
    pub stiffness: SpringStiffness,
    /// Viscous damping coefficient `b`.
    pub damping: DampingCoefficient,
    /// Zero-acceleration nominal sensing capacitance `C_0` (for capacitive devices).
    pub nominal_capacitance: Capacitance,
    /// Nominal sensing gap `g_0` (for capacitive devices).
    pub gap: Length,
}

impl MemsAccelerometer {
    /// Validate accelerometer parameters.
    pub fn new(mut self) -> Result<Self, InertialMemsError> {
        let m = self.proof_mass.into_base();
        let k = self.stiffness.into_base();
        let b = self.damping.into_base();
        let c0 = self.nominal_capacitance.into_base();
        let g0 = self.gap.into_base();
        if !(m.is_finite()
            && m > 0.0
            && k.is_finite()
            && k > 0.0
            && b.is_finite()
            && b >= 0.0
            && c0.is_finite()
            && c0 >= 0.0
            && g0.is_finite()
            && g0 > 0.0)
        {
            return Err(InertialMemsError::InvalidParameter);
        }
        let _ = &mut self;
        Ok(self)
    }

    /// Undamped mechanical resonant frequency `f_0 = sqrt(k / m) / (2 pi)`.
    #[must_use]
    pub fn resonant_frequency(&self) -> Frequency {
        Frequency::from_base(
            (self.stiffness.into_base() / self.proof_mass.into_base()).sqrt() / TAU,
        )
    }

    /// Mechanical quality factor `Q = sqrt(k m) / b`.
    #[must_use]
    pub fn quality_factor(&self) -> Dimensionless {
        let b = self.damping.into_base();
        if b == 0.0 {
            Dimensionless::from_base(f64::INFINITY)
        } else {
            Dimensionless::from_base(
                (self.stiffness.into_base() * self.proof_mass.into_base()).sqrt() / b,
            )
        }
    }

    /// Quasi-static proof-mass displacement per `1 g` (`m/g`).
    #[must_use]
    pub fn displacement_per_g(&self) -> Length {
        Length::from_base(self.proof_mass.into_base() * G_ACCEL / self.stiffness.into_base())
    }

    /// Capacitive sensitivity `|dC / da| = C_0 * m / (k * g_0)` in `F/g` (for differential/single-ended).
    #[must_use]
    pub fn capacitance_sensitivity_f_per_g(&self) -> Capacitance {
        let dx = self.displacement_per_g().into_base();
        Capacitance::from_base(self.nominal_capacitance.into_base() * dx / self.gap.into_base())
    }

    /// Brownian thermal-mechanical noise-equivalent acceleration (TNEA) in `g / sqrt(Hz)`:
    /// `a_n = sqrt(4 k_B T b) / (m * g_0)`.
    #[must_use]
    pub fn brownian_noise_g_per_rt_hz(&self, temperature: ThermodynamicTemperature) -> f64 {
        let t = floor_propagate_nan(temperature.into_base(), 0.0);
        let b = self.damping.into_base();
        let m = self.proof_mass.into_base();
        (4.0 * KB * t * b).sqrt() / (m * G_ACCEL)
    }
}

/// Vibratory MEMS gyroscope architecture.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GyroscopeKind {
    /// Tuning-fork dual-mass gyroscope.
    TuningFork,
    /// Planar ring resonator gyroscope.
    Ring,
    /// 3D Hemispherical Resonator Gyroscope (HRG / CVG).
    HemisphericalResonator,
}

/// 2-DOF Coriolis Vibratory Gyroscope (CVG) model.
#[derive(Clone, Copy, Debug)]
pub struct CoriolisGyroscope {
    /// Vibratory topology.
    pub kind: GyroscopeKind,
    /// Effective sense-mode proof mass `m_s`.
    pub sense_mass: Mass,
    /// Drive-mode resonant frequency `f_d`.
    pub drive_frequency: Frequency,
    /// Sense-mode resonant frequency `f_s`.
    pub sense_frequency: Frequency,
    /// Sense-mode quality factor `Q_s`.
    pub sense_q: Dimensionless,
    /// Regulated drive-mode displacement amplitude `x_0`.
    pub drive_amplitude: Length,
    /// Bryan / angular-gain Coriolis coupling factor `A_g` (`1.0` for ideal tuning fork, `~0.4` for ring).
    pub angular_gain: Dimensionless,
}

impl CoriolisGyroscope {
    /// Validate gyroscope parameters.
    pub fn new(self) -> Result<Self, InertialMemsError> {
        let vals = [
            self.sense_mass.into_base(),
            self.drive_frequency.into_base(),
            self.sense_frequency.into_base(),
            self.sense_q.into_base(),
            self.drive_amplitude.into_base(),
            self.angular_gain.into_base(),
        ];
        if vals.iter().all(|v| v.is_finite() && *v > 0.0) {
            Ok(self)
        } else {
            Err(InertialMemsError::InvalidParameter)
        }
    }

    /// Frequency split `Delta_f = |f_s - f_d|` (zero for mode-matched operation).
    #[must_use]
    pub fn mode_split(&self) -> Frequency {
        Frequency::from_base(
            (self.sense_frequency.into_base() - self.drive_frequency.into_base()).abs(),
        )
    }

    /// Sense-mode displacement amplitude per `1 rad/s` of input angular rate (`m / (rad/s)`).
    /// Handles both mode-matched (`f_s == f_d`, boosted by `Q_s`) and mode-split regimes.
    #[must_use]
    pub fn scale_factor_m_per_rad_s(&self) -> f64 {
        let wd = TAU * self.drive_frequency.into_base();
        let ws = TAU * self.sense_frequency.into_base();
        let qs = self.sense_q.into_base();
        let x0 = self.drive_amplitude.into_base();
        let ag = self.angular_gain.into_base();
        let denom = (ws * ws - wd * wd).hypot(wd * ws / qs);
        (2.0 * ag * wd * x0) / denom
    }

    /// Brownian Angle Random Walk (ARW) in `deg / sqrt(hr)`:
    /// `Omega_n = sqrt(4 k_B T w_s / (m_s Q_s)) / (2 A_g w_d x_0)`.
    #[must_use]
    pub fn angle_random_walk_deg_per_rt_hr(&self, temperature: ThermodynamicTemperature) -> f64 {
        let t = floor_propagate_nan(temperature.into_base(), 0.0);
        let wd = TAU * self.drive_frequency.into_base();
        let ws = TAU * self.sense_frequency.into_base();
        let ms = self.sense_mass.into_base();
        let qs = self.sense_q.into_base();
        let x0 = self.drive_amplitude.into_base();
        let ag = self.angular_gain.into_base();
        let omega_n_rad_s_rt_hz = (4.0 * KB * t * ws / (ms * qs)).sqrt() / (2.0 * ag * wd * x0);
        // rad/(s*sqrt(Hz)) -> deg/sqrt(hr) multiplies by (180/pi) * 60.
        omega_n_rad_s_rt_hz * (180.0 / PI) * 60.0
    }
}

/// Resonant Lorentz-force MEMS magnetometer.
#[derive(Clone, Copy, Debug)]
pub struct LorentzMagnetometer {
    /// Resonant excitation AC current amplitude `I_drive`.
    pub drive_current: ElectricCurrent,
    /// Active conductor length exposed to magnetic field `L`.
    pub beam_length: Length,
    /// Mechanical spring stiffness `k`.
    pub stiffness: SpringStiffness,
    /// Viscous damping coefficient `b`.
    pub damping: DampingCoefficient,
    /// Mechanical quality factor `Q`.
    pub quality_factor: Dimensionless,
}

impl LorentzMagnetometer {
    /// Peak resonant beam deflection for magnetic flux density `b_field`.
    #[must_use]
    pub fn deflection_at(&self, b_field: MagneticFluxDensity) -> Length {
        let f_lorentz =
            self.drive_current.into_base() * self.beam_length.into_base() * b_field.into_base();
        Length::from_base(f_lorentz * self.quality_factor.into_base() / self.stiffness.into_base())
    }

    /// Brownian noise-equivalent magnetic field `B_n = sqrt(4 k_B T b) / (|I_drive * L|)` (`T / sqrt(Hz)`).
    #[must_use]
    pub fn thermal_noise_t_per_rt_hz(&self, temperature: ThermodynamicTemperature) -> f64 {
        let t = floor_propagate_nan(temperature.into_base(), 0.0);
        let il = floor_propagate_nan(
            (self.drive_current.into_base() * self.beam_length.into_base()).abs(),
            1e-30,
        );
        (4.0 * KB * t * self.damping.into_base()).sqrt() / il
    }
}

/// Aggregate 6-axis or 9-axis Inertial Measurement Unit (IMU) summary.
#[derive(Clone, Copy, Debug)]
pub struct ImuSummary {
    /// True for 9-axis (includes magnetometer), false for 6-axis.
    pub nine_axis: bool,
    /// Accelerometer noise floor (`g / sqrt(Hz)`).
    pub accel_noise_g_per_rt_hz: f64,
    /// Gyroscope angle random walk (`deg / sqrt(hr)`).
    pub gyro_arw_deg_per_rt_hr: f64,
    /// Optional magnetometer noise floor (`T / sqrt(Hz)`).
    pub mag_noise_t_per_rt_hz: Option<f64>,
    /// Total IMU power consumption.
    pub total_power: Power,
}

/// Capacitive or piezoelectric MEMS microphone specification.
#[derive(Clone, Copy, Debug)]
pub struct MemsMicrophone {
    /// Acoustic sensitivity in `V / Pa` at 1 kHz.
    pub sensitivity_v_per_pa: f64,
    /// Input-referred A-weighted noise floor in `Pa` RMS.
    pub noise_floor_pa: Pressure,
    /// Acoustic overload point (AOP, 10% THD) in `Pa` RMS.
    pub overload_pressure_pa: Pressure,
}

impl MemsMicrophone {
    /// Sensitivity in `dBV / Pa` (`20 log10(V/Pa)`).
    #[must_use]
    pub fn sensitivity_dbv(&self) -> f64 {
        20.0 * floor_propagate_nan(self.sensitivity_v_per_pa.abs(), 1e-30).log10()
    }

    /// Dynamic range / SNR relative to 94 dB SPL (`1 Pa` RMS) in dB.
    #[must_use]
    pub fn snr_db(&self) -> f64 {
        20.0 * (1.0 / floor_propagate_nan(self.noise_floor_pa.into_base(), 1e-30)).log10()
    }

    /// Acoustic overload point in dB SPL (re `20 uPa`).
    #[must_use]
    pub fn aop_db_spl(&self) -> f64 {
        20.0 * (floor_propagate_nan(self.overload_pressure_pa.into_base(), 1e-30) / 20e-6).log10()
    }
}

/// MEMS micro-speaker diaphragm SPL model.
#[derive(Clone, Copy, Debug)]
pub struct MemsMicroSpeaker {
    /// Effective piston area `A`.
    pub diaphragm_area_m2: f64,
    /// Peak displacement `x_pk`.
    pub peak_displacement: Length,
}

impl MemsMicroSpeaker {
    /// RMS volume velocity at frequency `f`.
    #[must_use]
    pub fn volume_velocity_rms(&self, frequency: Frequency) -> VolumetricFlowRate {
        let q = TAU
            * frequency.into_base()
            * self.diaphragm_area_m2
            * self.peak_displacement.into_base()
            * std::f64::consts::FRAC_1_SQRT_2;
        VolumetricFlowRate::from_base(q)
    }

    /// On-axis monopole SPL (dB SPL re 20 uPa) at distance `r` in air (`rho = 1.204 kg/m^3`).
    #[must_use]
    pub fn spl_db_at(&self, frequency: Frequency, distance: Length) -> f64 {
        let q = self.volume_velocity_rms(frequency).into_base();
        let r = floor_propagate_nan(distance.into_base(), 1e-6);
        let p_rms = 1.204 * frequency.into_base() * q / (2.0 * r);
        20.0 * (floor_propagate_nan(p_rms, 1e-30) / 20e-6).log10()
    }
}
