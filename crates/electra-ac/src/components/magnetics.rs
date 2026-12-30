//! Frequency-domain EMI and RF magnetic components: ferrite beads, common-mode chokes,
//! and RF baluns with `TouchstoneNP` multi-port S-parameter export.
use crate::{
    Angle, Capacitance, Complex64, Decibel, Dimensionless, ElectricCurrent, ElectricalImpedance,
    Frequency, Inductance, touchstone::TouchstoneNP,
};
use aequitas::systems::si::levels::PowerLevel;
use std::error::Error;
use std::f64::consts::TAU;
use std::fmt;

/// Invalid ferrite bead, common-mode choke, or RF balun parameter.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MagneticsError {
    /// One or more physical parameters are non-finite or out of range.
    InvalidParameter,
    /// Frequency or reference impedance is invalid.
    InvalidOperatingPoint,
}

impl fmt::Display for MagneticsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidParameter => "magnetic component parameters must be finite and valid",
            Self::InvalidOperatingPoint => "frequency and reference impedance must be positive",
        })
    }
}

impl Error for MagneticsError {}

/// Validate a Touchstone frequency grid: non-empty, finite, non-negative, strictly increasing.
fn validate_touchstone_grid(frequencies: &[Frequency]) -> Result<(), MagneticsError> {
    if frequencies.is_empty() {
        return Err(MagneticsError::InvalidOperatingPoint);
    }
    let mut prev: Option<f64> = None;
    for &freq in frequencies {
        let f = freq.into_base();
        if !(f.is_finite() && f >= 0.0) || prev.is_some_and(|p| f <= p) {
            return Err(MagneticsError::InvalidOperatingPoint);
        }
        prev = Some(f);
    }
    Ok(())
}

/// Multi-pole Snoek/Debye ferrite bead specification with DC-bias inductance rolloff.
///
/// Impedance: `Z(f) = (R_dc + sum_k (j w L_k(I_dc)) / (1 + j f / f_r,k)) || (1 / (j w C_p))`.
#[derive(Clone, Debug)]
pub struct FerriteBeadSpec {
    /// DC winding resistance `R_dc` (`>= 0`).
    pub r_dc: ElectricalImpedance,
    /// Parallel inter-turn parasitic capacitance `C_p` (`>= 0`).
    pub parasitic_c: Capacitance,
    /// Debye relaxation poles `(L_k, f_r,k)` (at least 1 pole).
    pub poles: Vec<(Inductance, Frequency)>,
    /// Characteristic DC saturation current `I_sat` (`> 0`): `L_k(I_dc) = L_k / (1 + (I_dc / I_sat)^2)`.
    pub saturation_current: ElectricCurrent,
}

/// Validated multi-pole ferrite bead model.
#[derive(Clone, Debug)]
pub struct FerriteBead(FerriteBeadSpec);

impl FerriteBead {
    /// Validate ferrite bead specification.
    pub fn new(spec: FerriteBeadSpec) -> Result<Self, MagneticsError> {
        let rdc = spec.r_dc.into_base();
        let cp = spec.parasitic_c.into_base();
        let isat = spec.saturation_current.into_base();
        if spec.poles.is_empty()
            || !(rdc.is_finite()
                && rdc >= 0.0
                && cp.is_finite()
                && cp >= 0.0
                && isat.is_finite()
                && isat > 0.0)
        {
            return Err(MagneticsError::InvalidParameter);
        }
        for &(l, f) in &spec.poles {
            if !(l.into_base().is_finite()
                && l.into_base() > 0.0
                && f.into_base().is_finite()
                && f.into_base() > 0.0)
            {
                return Err(MagneticsError::InvalidParameter);
            }
        }
        Ok(Self(spec))
    }

    /// Underlying specification.
    #[must_use]
    pub const fn spec(&self) -> &FerriteBeadSpec {
        &self.0
    }

    /// DC-bias derating factor `1 / (1 + (I_dc / I_sat)^2)`.
    #[must_use]
    pub fn dc_bias_factor(&self, i_dc: ElectricCurrent) -> Dimensionless {
        let r = i_dc.into_base() / self.0.saturation_current.into_base();
        Dimensionless::from_base(1.0 / (1.0 + r * r))
    }

    /// Complex impedance `Z(f, I_dc)` including resistive Snoek loss, inductive reactance, and `C_p`.
    pub fn impedance(
        &self,
        frequency: Frequency,
        i_dc: ElectricCurrent,
    ) -> Result<ElectricalImpedance<Complex64>, MagneticsError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f >= 0.0 && i_dc.into_base().is_finite()) {
            return Err(MagneticsError::InvalidOperatingPoint);
        }
        if f == 0.0 {
            return Ok(ElectricalImpedance::from_base(Complex64::new(
                self.0.r_dc.into_base(),
                0.0,
            )));
        }
        let omega = TAU * f;
        let derate = self.dc_bias_factor(i_dc).into_base();
        let mut z_core = Complex64::new(self.0.r_dc.into_base(), 0.0);
        for &(l_qty, fr_qty) in &self.0.poles {
            let l_eff = l_qty.into_base() * derate;
            let num = Complex64::new(0.0, omega * l_eff);
            let den = Complex64::new(1.0, f / fr_qty.into_base());
            z_core += num / den;
        }
        let cp = self.0.parasitic_c.into_base();
        let z = if cp > 0.0 {
            let y = Complex64::new(1.0, 0.0) / z_core + Complex64::new(0.0, omega * cp);
            Complex64::new(1.0, 0.0) / y
        } else {
            z_core
        };
        Ok(ElectricalImpedance::from_base(z))
    }
}

/// 4-port coupled common-mode choke specification.
///
/// Port numbering: `[W1_in, W1_out, W2_in, W2_out]` (pair 1 = ports 0/1, pair 2 = ports 2/3).
#[derive(Clone, Copy, Debug)]
pub struct ChokeSpec {
    /// Common-mode magnetizing inductance per winding `L_cm`.
    pub cm_inductance: Inductance,
    /// Leakage (differential-mode) inductance per winding `L_dm` (`<< L_cm`).
    pub leakage_inductance: Inductance,
    /// DC copper resistance per winding `R_dc`.
    pub r_dc: ElectricalImpedance,
    /// Common-mode core loss parallel resistance `R_core` (`f64::INFINITY` for lossless).
    pub r_core: ElectricalImpedance,
    /// Inter-winding parasitic capacitance `C_iw`.
    pub interwinding_c: Capacitance,
}

/// Validated 4-port common-mode choke.
#[derive(Clone, Copy, Debug)]
pub struct CommonModeChoke(ChokeSpec);

impl CommonModeChoke {
    /// Validate common-mode choke parameters.
    pub fn new(spec: ChokeSpec) -> Result<Self, MagneticsError> {
        let lcm = spec.cm_inductance.into_base();
        let ldm = spec.leakage_inductance.into_base();
        let rdc = spec.r_dc.into_base();
        let rcore = spec.r_core.into_base();
        let ciw = spec.interwinding_c.into_base();
        if !(lcm.is_finite()
            && lcm > 0.0
            && ldm.is_finite()
            && ldm >= 0.0
            && rdc.is_finite()
            && rdc >= 0.0
            && (rcore.is_finite() || rcore == f64::INFINITY)
            && rcore > 0.0
            && ciw.is_finite()
            && ciw >= 0.0)
        {
            return Err(MagneticsError::InvalidParameter);
        }
        Ok(Self(spec))
    }

    /// Underlying specification.
    #[must_use]
    pub const fn spec(&self) -> &ChokeSpec {
        &self.0
    }

    /// Series common-mode impedance seen across both windings in parallel (normalized per-winding).
    pub fn cm_impedance(
        &self,
        frequency: Frequency,
    ) -> Result<ElectricalImpedance<Complex64>, MagneticsError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f >= 0.0) {
            return Err(MagneticsError::InvalidOperatingPoint);
        }
        if f == 0.0 {
            return Ok(ElectricalImpedance::from_base(Complex64::new(
                self.0.r_dc.into_base(),
                0.0,
            )));
        }
        let w = TAU * f;
        let z_l = Complex64::new(0.0, w * self.0.cm_inductance.into_base());
        let rcore = self.0.r_core.into_base();
        let z_mag = if rcore.is_finite() {
            (z_l * rcore) / (z_l + Complex64::new(rcore, 0.0))
        } else {
            z_l
        };
        let z_leak = Complex64::new(0.0, w * self.0.leakage_inductance.into_base());
        Ok(ElectricalImpedance::from_base(
            Complex64::new(self.0.r_dc.into_base(), 0.0) + z_leak + z_mag,
        ))
    }

    /// Series differential-mode impedance per winding.
    pub fn dm_impedance(
        &self,
        frequency: Frequency,
    ) -> Result<ElectricalImpedance<Complex64>, MagneticsError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f >= 0.0) {
            return Err(MagneticsError::InvalidOperatingPoint);
        }
        let w = TAU * f;
        Ok(ElectricalImpedance::from_base(Complex64::new(
            self.0.r_dc.into_base(),
            w * self.0.leakage_inductance.into_base(),
        )))
    }

    /// Compute exact symmetric 4-port scattering matrix `S(f)` (ports `[W1_in, W1_out, W2_in, W2_out]`)
    /// and export as a passive, reciprocal [`TouchstoneNP`].
    pub fn to_touchstone_4p(
        &self,
        frequencies: &[Frequency],
        z0: ElectricalImpedance,
    ) -> Result<TouchstoneNP, MagneticsError> {
        let r0 = z0.into_base();
        if !(r0.is_finite() && r0 > 0.0) {
            return Err(MagneticsError::InvalidOperatingPoint);
        }
        validate_touchstone_grid(frequencies)?;
        let ciw = self.0.interwinding_c.into_base();
        let mut points = Vec::with_capacity(frequencies.len());
        for &freq in frequencies {
            let z_cm = self.cm_impedance(freq)?.into_base();
            let z_dm = self.dm_impedance(freq)?.into_base();
            // Common-mode sees no voltage across C_iw: symmetric series Z_cm.
            let s11_cm = z_cm / (z_cm + Complex64::new(2.0 * r0, 0.0));
            let s21_cm = Complex64::new(2.0 * r0, 0.0) / (z_cm + Complex64::new(2.0 * r0, 0.0));
            // Differential-mode sees symmetric Pi network: shunt Y_sh = j w C_iw at both ends
            // (since each 0.5*C_iw bridges +V_dm to -V_dm => 2 * (0.5*C_iw) = C_iw per port to virtual ground).
            let w = TAU * freq.into_base();
            let y_sh = Complex64::new(0.0, w * ciw);
            let a = Complex64::new(1.0, 0.0) + z_dm * y_sh;
            let b = z_dm;
            let c = y_sh * (Complex64::new(2.0, 0.0) + z_dm * y_sh);
            let denom = Complex64::new(2.0, 0.0) * a + b / r0 + c * r0;
            let s11_dm = (b / r0 - c * r0) / denom;
            let s21_dm = Complex64::new(2.0, 0.0) / denom;

            // Transform symmetric modal (CM/DM) S-parameters back to 4 single-ended ports:
            //   a = 0.5*(s_cm + s_dm), b = 0.5*(s_cm - s_dm)
            let s_ii = (s11_cm + s11_dm) * 0.5;
            let s_thru = (s21_cm + s21_dm) * 0.5;
            let s_near = (s11_cm - s11_dm) * 0.5;
            let s_far = (s21_cm - s21_dm) * 0.5;
            let s = vec![
                s_ii, s_thru, s_near, s_far, s_thru, s_ii, s_far, s_near, s_near, s_far, s_ii,
                s_thru, s_far, s_near, s_thru, s_ii,
            ];
            points.push((freq, s));
        }
        Ok(TouchstoneNP {
            ports: 4,
            references: vec![z0; 4],
            points,
        })
    }
}

/// RF balun transmission-line topology.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BalunTopology {
    /// 1:1 Guanella current balun (balanced Z = Z_unbal).
    Ratio1To1Guanella,
    /// 1:4 Ruthroff impedance-transforming balun (balanced Z = 4 * Z_unbal).
    Ratio1To4Ruthroff,
}

/// 3-port RF balun model with insertion loss, amplitude/phase imbalance, and CMRR.
///
/// Port 0: unbalanced port; Ports 1 & 2: differential balanced pair (`+`, `-`).
#[derive(Clone, Copy, Debug)]
pub struct RfBalun {
    /// Balun topology and impedance ratio.
    pub topology: BalunTopology,
    /// Insertion loss (`>= 0`, e.g. `PowerLevel::from_unit::<Decibel>(0.8)`).
    pub insertion_loss: PowerLevel,
    /// Amplitude imbalance between `+` and `-` balanced ports.
    pub amplitude_imbalance: PowerLevel,
    /// Phase deviation from ideal `180°` differential phasing.
    pub phase_imbalance: Angle,
}

impl RfBalun {
    /// Validate balun specification.
    pub fn new(
        topology: BalunTopology,
        insertion_loss: PowerLevel,
        amplitude_imbalance: PowerLevel,
        phase_imbalance: Angle,
    ) -> Result<Self, MagneticsError> {
        let il_db = insertion_loss.in_unit::<Decibel>();
        let amp_db = amplitude_imbalance.in_unit::<Decibel>();
        let phi_rad = phase_imbalance.into_base();
        if !(il_db.is_finite() && il_db >= 0.0 && amp_db.is_finite() && phi_rad.is_finite()) {
            return Err(MagneticsError::InvalidParameter);
        }
        Ok(Self {
            topology,
            insertion_loss,
            amplitude_imbalance,
            phase_imbalance,
        })
    }

    /// Ideal impedance transformation ratio (`1.0` for 1:1, `4.0` for 1:4).
    #[must_use]
    pub const fn impedance_ratio(&self) -> f64 {
        match self.topology {
            BalunTopology::Ratio1To1Guanella => 1.0,
            BalunTopology::Ratio1To4Ruthroff => 4.0,
        }
    }

    /// Balanced forward transmission phasors `(S_21, S_31)` normalized to power split `1/sqrt(2)`.
    #[must_use]
    pub fn balanced_transmission(&self) -> (Complex64, Complex64) {
        let il_lin = 10.0_f64.powf(-self.insertion_loss.in_unit::<Decibel>() / 20.0);
        let amp_half = 10.0_f64.powf(self.amplitude_imbalance.in_unit::<Decibel>() / 40.0);
        let s21_mag = std::f64::consts::FRAC_1_SQRT_2 * il_lin * amp_half;
        let s31_mag = std::f64::consts::FRAC_1_SQRT_2 * il_lin / amp_half;
        let phi_err = self.phase_imbalance.into_base();
        let s21 = Complex64::new(s21_mag, 0.0);
        let s31 = if phi_err == 0.0 {
            Complex64::new(-s31_mag, 0.0)
        } else {
            let ph3 = std::f64::consts::PI + phi_err;
            Complex64::new(s31_mag * ph3.cos(), s31_mag * ph3.sin())
        };
        (s21, s31)
    }

    /// Common-mode rejection ratio `CMRR = 20 log10(|S_21 - S_31| / |S_21 + S_31|)` in dB.
    #[must_use]
    pub fn cmrr_db(&self) -> f64 {
        let (s21, s31) = self.balanced_transmission();
        let diff = (s21 - s31).norm();
        let comm = (s21 + s31).norm();
        if comm <= 1e-18 {
            f64::INFINITY
        } else {
            20.0 * (diff / comm).log10()
        }
    }

    /// Export a 3-port [`TouchstoneNP`] (port 0 = unbalanced `z0`, ports 1/2 = balanced legs).
    pub fn to_touchstone_3p(
        &self,
        frequencies: &[Frequency],
        z0: ElectricalImpedance,
    ) -> Result<TouchstoneNP, MagneticsError> {
        let il_db = self.insertion_loss.in_unit::<Decibel>();
        let amp_db = self.amplitude_imbalance.in_unit::<Decibel>();
        let phi_rad = self.phase_imbalance.into_base();
        if !(il_db.is_finite() && il_db >= 0.0 && amp_db.is_finite() && phi_rad.is_finite()) {
            return Err(MagneticsError::InvalidParameter);
        }
        let r0 = z0.into_base();
        if !(r0.is_finite() && r0 > 0.0) {
            return Err(MagneticsError::InvalidOperatingPoint);
        }
        validate_touchstone_grid(frequencies)?;
        let (s21, s31) = self.balanced_transmission();
        // Clamp passive lossless coupling factor if amplitude imbalance pushes norm > 1.
        let p_out = s21.norm_sqr() + s31.norm_sqr();
        if !p_out.is_finite() {
            return Err(MagneticsError::InvalidParameter);
        }
        let scale = if p_out > 1.0 {
            p_out.sqrt().recip()
        } else {
            1.0
        };
        let (s21, s31) = (s21 * scale, s31 * scale);
        if !(s21.re.is_finite() && s21.im.is_finite() && s31.re.is_finite() && s31.im.is_finite()) {
            return Err(MagneticsError::InvalidParameter);
        }
        let zero = Complex64::new(0.0, 0.0);
        let z_bal = ElectricalImpedance::from_base(0.5 * r0 * self.impedance_ratio());
        let s_mat = vec![zero, s21, s31, s21, zero, zero, s31, zero, zero];
        let points = frequencies.iter().map(|&f| (f, s_mat.clone())).collect();
        Ok(TouchstoneNP {
            ports: 3,
            references: vec![z0, z_bal, z_bal],
            points,
        })
    }
}
