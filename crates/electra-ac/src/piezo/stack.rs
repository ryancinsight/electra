//! Multi-layer KLM / Mason acoustic stack for thickness-mode piezoelectric transducers.
//!
//! Extends [`Plate`] from bare semi-infinite faces to arbitrary stacks of front matching
//! layers, bond lines, lenses, and finite attenuating backing layers, with dielectric loss
//! (`tan δ`), exact transmit (`H_TX`), receive (`H_RX`), and two-way pulse-echo (`H_PE`)
//! transfer functions, and a vector-fitted one-port SPICE macromodel bridge for nonlinear
//! transient co-simulation in `electra-circuit`.
//!
//! All per-frequency evaluations on [`AcousticStack`] and [`AcousticStackView`] perform
//! zero heap allocations and use overflow-safe hyperbolic wave propagation so thick,
//! heavily attenuating backings remain numerically accurate at high frequencies.
//!
//! References:
//! - R. S. C. Cobbold, *Foundations of Biomedical Ultrasound* (2007), ch. 6.
//! - G. S. Kino, *Acoustic Waves: Devices, Imaging, and Analog Signal Processing* (1987), §1.4.
//! - C. S. Desilets, J. D. Fraser, and G. S. Kino, *IEEE Trans. Sonics Ultrason.* 25(3), 1978.

use super::{Faces, Plate, PlateError};
use crate::vector_fit::{RationalModel, VectorFitError, VectorFitOptions, fit_rational};
use crate::{
    Complex64, Decibel, Dimensionless, ElectricalImpedance, Frequency, Length, PortImpedance,
    PowerLevel, Time, pdn::BankError,
};
use aequitas::systems::si::quantities::{
    AcousticImpedance, ElectricPotentialPerPressure, PressurePerElectricPotential, Velocity,
};
pub use aequitas::systems::si::units::{Megarayl, Rayl};
use std::f64::consts::{LN_10, TAU};
use std::fmt::{self, Write as _};

/// Conversion factor from dB to Nepers: `ln(10) / 20`.
const DB_TO_NP: f64 = LN_10 / 20.0;

/// Errors returned when constructing or evaluating an acoustic transducer stack.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StackError {
    /// An acoustic layer has non-positive or non-finite thickness, impedance, or velocity,
    /// or invalid attenuation parameters.
    InvalidLayer,
    /// Dielectric loss tangent `tan δ` is negative or non-finite.
    InvalidDielectricLoss,
    /// Frequency is negative or non-finite.
    InvalidFrequency,
    /// Reference electrical impedance is not positive and finite.
    InvalidReference,
    /// Frequency sweep bounds or sample count are invalid.
    InvalidSweep,
    /// Underlying [`Plate`] validation or impedance evaluation error.
    Plate(PlateError),
    /// Vector fitting failed when building a transient macromodel.
    VectorFit(VectorFitError),
    /// Numerical overflow or non-finite intermediate value.
    DynamicRange,
}

impl From<PlateError> for StackError {
    fn from(err: PlateError) -> Self {
        Self::Plate(err)
    }
}

impl From<BankError> for StackError {
    fn from(err: BankError) -> Self {
        Self::Plate(PlateError::Port(err))
    }
}

impl From<VectorFitError> for StackError {
    fn from(err: VectorFitError) -> Self {
        Self::VectorFit(err)
    }
}

impl fmt::Display for StackError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidLayer => f.write_str(
                "acoustic layer geometry, impedance, velocity, and attenuation must be valid",
            ),
            Self::InvalidDielectricLoss => {
                f.write_str("dielectric loss tangent must be finite and nonnegative")
            }
            Self::InvalidFrequency => f.write_str("frequency must be finite and nonnegative"),
            Self::InvalidReference => {
                f.write_str("reference electrical impedance must be finite and positive")
            }
            Self::InvalidSweep => f.write_str(
                "frequency sweep requires positive finite bounds with start < stop and >= 2 steps",
            ),
            Self::Plate(err) => err.fmt(f),
            Self::VectorFit(err) => err.fmt(f),
            Self::DynamicRange => f.write_str("acoustic stack evaluation exceeded numeric range"),
        }
    }
}

impl std::error::Error for StackError {}

/// Power-law acoustic attenuation `α(f) = α_0 (f / f_ref)^y` in Nepers per meter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AcousticAttenuation {
    /// Attenuation coefficient in Np/m at `reference_frequency`.
    pub alpha_np_per_m: f64,
    /// Reference frequency `f_ref`.
    pub reference_frequency: Frequency,
    /// Frequency power-law exponent `y >= 0` (typically `1.0` for polymers/epoxies).
    pub exponent: f64,
}

impl Default for AcousticAttenuation {
    fn default() -> Self {
        Self::lossless()
    }
}

impl AcousticAttenuation {
    /// Zero acoustic attenuation.
    #[must_use]
    pub const fn lossless() -> Self {
        Self {
            alpha_np_per_m: 0.0,
            reference_frequency: Frequency::from_base(1e6),
            exponent: 1.0,
        }
    }

    /// Construct from Nepers per meter at a reference frequency and power-law exponent.
    pub fn from_np_per_m(
        alpha_np_per_m: f64,
        reference_frequency: Frequency,
        exponent: f64,
    ) -> Result<Self, StackError> {
        let f_ref = reference_frequency.into_base();
        if !(alpha_np_per_m.is_finite()
            && alpha_np_per_m >= 0.0
            && f_ref.is_finite()
            && f_ref > 0.0
            && exponent.is_finite()
            && exponent >= 0.0)
        {
            return Err(StackError::InvalidLayer);
        }
        Ok(Self {
            alpha_np_per_m,
            reference_frequency,
            exponent,
        })
    }

    /// Construct from the standard ultrasound unit `dB / (cm · MHz^y)`.
    pub fn from_db_per_cm_mhz(db_per_cm_mhz: f64, exponent: f64) -> Result<Self, StackError> {
        if !(db_per_cm_mhz.is_finite() && db_per_cm_mhz >= 0.0) {
            return Err(StackError::InvalidLayer);
        }
        // 1 dB/cm = 100 dB/m = 100 * ln(10)/20 Np/m.
        Self::from_np_per_m(
            db_per_cm_mhz * 100.0 * DB_TO_NP,
            Frequency::from_base(1e6),
            exponent,
        )
    }

    /// Evaluate attenuation `α(f)` in Np/m at `frequency`.
    #[must_use]
    pub fn at(self, frequency: Frequency) -> f64 {
        let f = frequency.into_base();
        if self.alpha_np_per_m == 0.0 || f <= 0.0 {
            return 0.0;
        }
        self.alpha_np_per_m * (f / self.reference_frequency.into_base()).powf(self.exponent)
    }
}

/// 2×2 acoustic ABCD transmission matrix relating specific pressure and particle velocity
/// `[p_in, u_in]^T = [[a, b], [c, d]] [p_out, u_out]^T`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AcousticAbcd {
    /// Pressure-to-pressure entry (dimensionless).
    pub a: Complex64,
    /// Velocity-to-pressure entry (Pa·s/m).
    pub b: Complex64,
    /// Pressure-to-velocity entry (m/(Pa·s)).
    pub c: Complex64,
    /// Velocity-to-velocity entry (dimensionless).
    pub d: Complex64,
}

impl AcousticAbcd {
    /// Identity 2×2 acoustic matrix.
    #[must_use]
    pub const fn identity() -> Self {
        let one = Complex64::new(1.0, 0.0);
        let zero = Complex64::new(0.0, 0.0);
        Self {
            a: one,
            b: zero,
            c: zero,
            d: one,
        }
    }

    /// Cascade two acoustic 2×2 matrices: `self * rhs`.
    #[must_use]
    pub fn cascade(self, rhs: Self) -> Self {
        Self {
            a: self.a * rhs.a + self.b * rhs.c,
            b: self.a * rhs.b + self.b * rhs.d,
            c: self.c * rhs.a + self.d * rhs.c,
            d: self.c * rhs.b + self.d * rhs.d,
        }
    }

    /// Determinant `a d - b c`, which equals `1` for any reciprocal passive acoustic stack.
    #[must_use]
    pub fn determinant(self) -> Complex64 {
        self.a * self.d - self.b * self.c
    }

    /// Input specific acoustic impedance when terminated in `load` (Pa·s/m).
    #[must_use]
    pub fn input_impedance(self, load: Complex64) -> Complex64 {
        (self.a * load + self.b) / (self.c * load + self.d)
    }

    /// Pressure transfer ratio `p_out / p_in` when terminated in `load` (Pa·s/m).
    #[must_use]
    pub fn pressure_transfer(self, load: Complex64) -> Complex64 {
        load / (self.a * load + self.b)
    }
}

/// Passive isotropic acoustic layer (matching layer, bond line, lens, or finite backing).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AcousticLayer {
    /// Layer thickness `d`.
    pub thickness: Length,
    /// Characteristic specific acoustic impedance `Z = ρ c` (Pa·s/m = Rayl).
    pub impedance: AcousticImpedance,
    /// Longitudinal sound speed `c`.
    pub velocity: Velocity,
    /// Frequency-dependent acoustic attenuation `α(f)`.
    pub attenuation: AcousticAttenuation,
}

impl AcousticLayer {
    /// Construct and validate a passive acoustic layer.
    pub fn new(
        thickness: Length,
        impedance: AcousticImpedance,
        velocity: Velocity,
        attenuation: AcousticAttenuation,
    ) -> Result<Self, StackError> {
        let vals = [
            thickness.into_base(),
            impedance.into_base(),
            velocity.into_base(),
        ];
        if !vals.iter().all(|v| v.is_finite() && *v > 0.0) {
            return Err(StackError::InvalidLayer);
        }
        let _ = AcousticAttenuation::from_np_per_m(
            attenuation.alpha_np_per_m,
            attenuation.reference_frequency,
            attenuation.exponent,
        )?;
        Ok(Self {
            thickness,
            impedance,
            velocity,
            attenuation,
        })
    }

    /// Construct a lossless acoustic layer.
    pub fn lossless(
        thickness: Length,
        impedance: AcousticImpedance,
        velocity: Velocity,
    ) -> Result<Self, StackError> {
        Self::new(
            thickness,
            impedance,
            velocity,
            AcousticAttenuation::lossless(),
        )
    }

    /// Construct a quarter-wave (`d = c / (4 f_0)`) matching layer at `center_frequency`.
    pub fn quarter_wave(
        impedance: AcousticImpedance,
        velocity: Velocity,
        center_frequency: Frequency,
        attenuation: AcousticAttenuation,
    ) -> Result<Self, StackError> {
        let f0 = center_frequency.into_base();
        if !(f0.is_finite() && f0 > 0.0) {
            return Err(StackError::InvalidFrequency);
        }
        let thickness = Length::from_base(velocity.into_base() / (4.0 * f0));
        Self::new(thickness, impedance, velocity, attenuation)
    }

    /// Complex propagation product `γ d = α(f) d + j ω d / c`.
    #[must_use]
    pub fn propagation(&self, frequency: Frequency) -> Complex64 {
        let d = self.thickness.into_base();
        let alpha = self.attenuation.at(frequency);
        let beta = crate::angular::angular(frequency).into_base() / self.velocity.into_base();
        Complex64::new(alpha * d, beta * d)
    }

    /// 2×2 acoustic ABCD matrix at `frequency`.
    ///
    /// For very thick lossy layers (`α d > 700`), prefer [`Self::transform_load`], which
    /// uses an overflow-safe decaying-exponential formulation.
    #[must_use]
    pub fn abcd(&self, frequency: Frequency) -> AcousticAbcd {
        let w = self.propagation(frequency);
        let ch = w.cosh();
        let sh = w.sinh();
        let z = Complex64::new(self.impedance.into_base(), 0.0);
        AcousticAbcd {
            a: ch,
            b: z * sh,
            c: sh / z,
            d: ch,
        }
    }

    /// Transform a terminating complex specific acoustic impedance `load` across this layer,
    /// returning `(z_in, p_out_over_p_in)` without hyperbolic overflow for arbitrarily large `α d`.
    #[must_use]
    pub fn transform_load(&self, frequency: Frequency, load: Complex64) -> (Complex64, Complex64) {
        let w = self.propagation(frequency);
        let zk = Complex64::new(self.impedance.into_base(), 0.0);
        let (sin_b, cos_b) = w.im.sin_cos();
        let e_neg_w = Complex64::new(cos_b, -sin_b) * (-w.re).exp();
        let e_neg_2w = e_neg_w * e_neg_w;

        let sum = load + zk;
        let diff = load - zk;
        let num = sum + diff * e_neg_2w;
        let den = sum - diff * e_neg_2w;
        let z_in = zk * (num / den);
        let p_ratio = (load * 2.0 * e_neg_w) / num;
        (z_in, p_ratio)
    }
}

/// Geometric-mean single quarter-wave matching impedance `sqrt(Z_p Z_m)`.
#[must_use]
pub fn quarter_wave_impedance(
    z_piezo: AcousticImpedance,
    z_medium: AcousticImpedance,
) -> AcousticImpedance {
    AcousticImpedance::from_base((z_piezo.into_base() * z_medium.into_base()).sqrt())
}

/// Desilets–Fraser–Kino optimal single matching layer impedance `(Z_p Z_m^2)^(1/3)`.
#[must_use]
pub fn desilets_single_matching(
    z_piezo: AcousticImpedance,
    z_medium: AcousticImpedance,
) -> AcousticImpedance {
    let zp = z_piezo.into_base();
    let zm = z_medium.into_base();
    AcousticImpedance::from_base((zp * zm * zm).cbrt())
}

/// Desilets–Fraser–Kino optimal double matching layer impedances (piezo side first):
/// `[(Z_p^4 Z_m^3)^(1/7), (Z_p Z_m^6)^(1/7)]`.
#[must_use]
pub fn desilets_double_matching(
    z_piezo: AcousticImpedance,
    z_medium: AcousticImpedance,
) -> [AcousticImpedance; 2] {
    let zp = z_piezo.into_base();
    let zm = z_medium.into_base();
    let z1 = zp.powf(4.0 / 7.0) * zm.powf(3.0 / 7.0);
    let z2 = zp.powf(1.0 / 7.0) * zm.powf(6.0 / 7.0);
    [
        AcousticImpedance::from_base(z1),
        AcousticImpedance::from_base(z2),
    ]
}

/// KLM binomial double matching layer impedances (piezo side first):
/// `[(Z_p^2 Z_m)^(1/3), (Z_p Z_m^2)^(1/3)]`.
#[must_use]
pub fn klm_double_matching(
    z_piezo: AcousticImpedance,
    z_medium: AcousticImpedance,
) -> [AcousticImpedance; 2] {
    let zp = z_piezo.into_base();
    let zm = z_medium.into_base();
    [
        AcousticImpedance::from_base((zp * zp * zm).cbrt()),
        AcousticImpedance::from_base((zp * zm * zm).cbrt()),
    ]
}

/// Single-frequency evaluation of a multi-layer KLM / Mason transducer stack.
#[derive(Clone, Copy, Debug)]
pub struct StackPoint {
    /// Evaluation frequency.
    pub frequency: Frequency,
    /// Electrical input impedance `Z_in(ω)` at the transducer electrodes.
    pub impedance: PortImpedance,
    /// Effective complex specific acoustic impedance seen at the piezo front face (Pa·s/m).
    pub front_load: AcousticImpedance<Complex64>,
    /// Effective complex specific acoustic impedance seen at the piezo back face (Pa·s/m).
    pub back_load: AcousticImpedance<Complex64>,
    /// Voltage-driven transmit transfer function `H_TX(ω) = P_front / V_in` (Pa/V).
    ///
    /// ```compile_fail
    /// use electra_ac::piezo::StackPoint;
    /// fn reversed(point: &mut StackPoint) {
    ///     point.tx_pressure_per_volt = point.rx_volt_per_pressure_oc;
    /// }
    /// ```
    pub tx_pressure_per_volt: PressurePerElectricPotential<Complex64>,
    /// Open-circuit receive sensitivity `H_RX,oc(ω) = V_oc / P_inc` (V/Pa) for an incident
    /// plane wave in the front medium.
    pub rx_volt_per_pressure_oc: ElectricPotentialPerPressure<Complex64>,
}

impl StackPoint {
    /// Generator-driven transmit transfer function `P_front / V_s` (Pa/V) behind a Thévenin
    /// source impedance `source_impedance` (Ω).
    #[must_use]
    pub fn tx_from_source(
        &self,
        source_impedance: ElectricalImpedance<Complex64>,
    ) -> PressurePerElectricPotential<Complex64> {
        let source_impedance = source_impedance.into_base();
        match self.impedance {
            PortImpedance::Finite(z) => {
                let zin = z.into_base();
                let denom = zin + source_impedance;
                if denom == Complex64::new(0.0, 0.0) {
                    PressurePerElectricPotential::from_base(Complex64::new(0.0, 0.0))
                } else {
                    self.tx_pressure_per_volt * Dimensionless::from_base(zin / denom)
                }
            }
            PortImpedance::Open => self.tx_pressure_per_volt,
        }
    }

    /// Loaded receive transfer function `V_out / P_inc` (V/Pa) across electrical receiver
    /// load `load_impedance` (Ω).
    #[must_use]
    pub fn rx_loaded(
        &self,
        load_impedance: ElectricalImpedance<Complex64>,
    ) -> ElectricPotentialPerPressure<Complex64> {
        let load_impedance = load_impedance.into_base();
        match self.impedance {
            PortImpedance::Finite(z) => {
                let zin = z.into_base();
                let denom = zin + load_impedance;
                if denom == Complex64::new(0.0, 0.0) {
                    ElectricPotentialPerPressure::from_base(Complex64::new(0.0, 0.0))
                } else {
                    self.rx_volt_per_pressure_oc * Dimensionless::from_base(load_impedance / denom)
                }
            }
            PortImpedance::Open => {
                ElectricPotentialPerPressure::from_base(Complex64::new(0.0, 0.0))
            }
        }
    }

    /// Two-way pulse-echo voltage transfer function `H_PE(ω) = V_rx / V_s` (dimensionless)
    /// for an ideal specular plane reflector in the front medium.
    #[must_use]
    pub fn pulse_echo(
        &self,
        source_impedance: ElectricalImpedance<Complex64>,
        load_impedance: ElectricalImpedance<Complex64>,
    ) -> Dimensionless<Complex64> {
        self.tx_from_source(source_impedance) * self.rx_loaded(load_impedance)
    }

    /// Two-way matched-port insertion loss `-20 log10 |2 H_PE(R_0, R_0)|` in a real
    /// reference system `reference` (e.g. 50 Ω). A lossless conjugate-matched transducer
    /// has 0 dB insertion loss.
    #[must_use]
    pub fn insertion_loss(&self, reference: ElectricalImpedance) -> PowerLevel {
        let r0 = ElectricalImpedance::from_base(Complex64::new(reference.into_base(), 0.0));
        let gain = 2.0 * self.pulse_echo(r0, r0).into_base().norm();
        if gain > 0.0 && gain.is_finite() {
            PowerLevel::from_unit::<Decibel>(-20.0 * gain.log10())
        } else {
            PowerLevel::from_unit::<Decibel>(f64::INFINITY)
        }
    }
}

/// Summary metrics extracted from a two-way pulse-echo frequency sweep.
#[derive(Clone, Copy, Debug)]
pub struct PulseEchoMetrics {
    /// Frequency of maximum `|H_PE(f)|`.
    pub peak_frequency: Frequency,
    /// Center frequency `(f_lower + f_upper) / 2` at the -6 dB points.
    pub center_frequency: Frequency,
    /// Lower -6 dB cutoff frequency.
    pub lower_6db: Frequency,
    /// Upper -6 dB cutoff frequency.
    pub upper_6db: Frequency,
    /// -6 dB fractional bandwidth `(f_upper - f_lower) / f_center`.
    pub fractional_bandwidth: Dimensionless,
    /// Minimum two-way insertion loss at `peak_frequency`.
    pub min_insertion_loss: PowerLevel,
    /// -20 dB impulse-response envelope ringdown duration, when resolvable from the sweep.
    pub ringdown_20db: Option<Time>,
}

/// Vector-fitted rational electrical admittance macromodel of an [`AcousticStack`] for
/// nonlinear time-domain co-simulation in `electra-circuit`.
#[derive(Clone, Debug)]
pub struct StackMacromodel {
    /// Rational fit to the one-port electrical admittance `Y_in(s) = I(s) / V(s)`.
    pub admittance: RationalModel,
    /// Whether `Re(Y_in(j ω)) >= -1e-9 |Y_in|` across the sampled passivity grid.
    pub is_passive: bool,
    /// Minimum real part `min Re(Y_in(j ω))` observed on the passivity grid (S).
    pub min_conductance: f64,
}

impl StackMacromodel {
    /// Evaluate the fitted electrical impedance `Z_in(j 2π f) = 1 / Y_in(j 2π f)`.
    #[must_use]
    pub fn impedance_at(&self, frequency: Frequency) -> Complex64 {
        let y = self.admittance.at(frequency);
        Complex64::new(1.0, 0.0) / y
    }

    /// Emit a two-terminal SPICE subcircuit `.subckt {name} p n` representing the
    /// one-port transducer admittance `I(p -> n) = Y_in(s) V(p, n)`.
    ///
    /// Directly parseable by `electra_circuit::parse_nonlinear` for transient co-simulation
    /// with pulsers, T/R switches, and matching networks.
    pub fn to_spice_subckt(&self, name: &str) -> Result<String, VectorFitError> {
        let tf_name = format!("{name}_y_tf");
        let tf_subckt = self.admittance.to_spice_subckt(&tf_name)?;
        let mut out = String::with_capacity(tf_subckt.len() + 160);
        out.push_str(&tf_subckt);
        if !out.ends_with('\n') {
            out.push('\n');
        }
        let _ = writeln!(out, ".subckt {name} p n");
        let _ = writeln!(out, "Xtf p y_out n {tf_name}");
        let _ = writeln!(out, "Gport p n y_out n 1");
        let _ = writeln!(out, ".ends {name}");
        Ok(out)
    }
}

/// Zero-copy borrowed view over an arbitrary-depth multi-layer acoustic stack.
#[derive(Clone, Copy, Debug)]
pub struct AcousticStackView<'a> {
    plate: &'a Plate,
    tan_delta: Dimensionless,
    front_layers: &'a [AcousticLayer],
    back_layers: &'a [AcousticLayer],
    faces: Faces,
}

impl<'a> AcousticStackView<'a> {
    /// Validate and construct a borrowed view of an acoustic stack.
    ///
    /// `front_layers` are ordered from the piezo front face (`[0]`) outward toward
    /// `faces.front`; `back_layers` are ordered from the piezo back face (`[0]`) outward
    /// toward `faces.back`.
    pub fn new(
        plate: &'a Plate,
        tan_delta: Dimensionless,
        front_layers: &'a [AcousticLayer],
        back_layers: &'a [AcousticLayer],
        faces: Faces,
    ) -> Result<Self, StackError> {
        let td = tan_delta.into_base();
        if !(td.is_finite() && td >= 0.0) {
            return Err(StackError::InvalidDielectricLoss);
        }
        let front_z = faces.front.into_base();
        let back_z = faces.back.into_base();
        if !(front_z.is_finite() && front_z >= 0.0 && back_z.is_finite() && back_z >= 0.0) {
            return Err(PlateError::Load.into());
        }
        Ok(Self {
            plate,
            tan_delta,
            front_layers,
            back_layers,
            faces,
        })
    }

    /// Underlying piezoelectric plate.
    #[must_use]
    pub const fn plate(&self) -> &'a Plate {
        self.plate
    }

    /// Dielectric loss tangent `tan δ`.
    #[must_use]
    pub const fn tan_delta(&self) -> Dimensionless {
        self.tan_delta
    }

    /// Front acoustic layers (piezo face first).
    #[must_use]
    pub const fn front_layers(&self) -> &'a [AcousticLayer] {
        self.front_layers
    }

    /// Back acoustic layers (piezo face first).
    #[must_use]
    pub const fn back_layers(&self) -> &'a [AcousticLayer] {
        self.back_layers
    }

    /// Terminating semi-infinite front and back acoustic media.
    #[must_use]
    pub const fn faces(&self) -> Faces {
        self.faces
    }

    /// Compute the effective complex specific acoustic load seen at the piezo front face
    /// and the pressure transfer ratio `p_front_medium / p_piezo_front`.
    pub fn front_load_and_transfer(
        &self,
        frequency: Frequency,
    ) -> Result<(AcousticImpedance<Complex64>, Dimensionless<Complex64>), StackError> {
        check_frequency(frequency)?;
        let mut z_load = Complex64::new(self.faces.front.into_base(), 0.0);
        let mut transfer = Complex64::new(1.0, 0.0);
        for layer in self.front_layers.iter().rev() {
            let (z_in, p_ratio) = layer.transform_load(frequency, z_load);
            z_load = z_in;
            transfer *= p_ratio;
        }
        Ok((
            AcousticImpedance::from_base(z_load),
            Dimensionless::from_base(transfer),
        ))
    }

    /// Compute the effective complex specific acoustic load seen at the piezo back face.
    pub fn back_load(
        &self,
        frequency: Frequency,
    ) -> Result<AcousticImpedance<Complex64>, StackError> {
        check_frequency(frequency)?;
        let mut z_load = Complex64::new(self.faces.back.into_base(), 0.0);
        for layer in self.back_layers.iter().rev() {
            let (z_in, _) = layer.transform_load(frequency, z_load);
            z_load = z_in;
        }
        Ok(AcousticImpedance::from_base(z_load))
    }

    /// Evaluate electrical input impedance, effective loads, and TX/RX transfer functions
    /// at `frequency` with zero heap allocation.
    pub fn at(&self, frequency: Frequency) -> Result<StackPoint, StackError> {
        let hz = check_frequency(frequency)?;
        let (front_load, front_transfer) = self.front_load_and_transfer(frequency)?;
        let back_load = self.back_load(frequency)?;
        if hz == 0.0 {
            return Ok(StackPoint {
                frequency,
                impedance: PortImpedance::Open,
                front_load,
                back_load,
                tx_pressure_per_volt: PressurePerElectricPotential::from_base(Complex64::new(
                    0.0, 0.0,
                )),
                rx_volt_per_pressure_oc: ElectricPotentialPerPressure::from_base(Complex64::new(
                    0.0, 0.0,
                )),
            });
        }

        let spec = self.plate.spec();
        let omega = crate::angular::angular(frequency).into_base();
        let real = |v: f64| Complex64::new(v, 0.0);
        let j = Complex64::new(0.0, 1.0);

        // Mechanical complex stiffness: c (1 + j / Q_m).
        let slope = Complex64::new(1.0, spec.quality.into_base().recip());
        let slope_mag = slope.re.hypot(slope.im);
        let root_re = (0.5 * (slope_mag + slope.re)).sqrt();
        let root = Complex64::new(root_re, slope.im / (2.0 * root_re));

        let theta = real(omega * (spec.thickness.into_base() / spec.velocity.into_base())) / root;

        // Overflow-safe half-angle trigonometric ratios (identical to Plate::impedance).
        let half = theta * 0.5;
        let th = half.im.tanh();
        let (sin_re, cos_re) = half.re.sin_cos();
        let sin_h = Complex64::new(sin_re, cos_re * th);
        let cos_h = Complex64::new(cos_re, -sin_re * th);

        let own = real(self.plate.acoustic_impedance().into_base()) * root;
        let z1 = front_load.into_base() / own;
        let z2 = back_load.into_base() / own;
        let k2 = real(spec.coupling.into_base().powi(2)) / slope;

        let up = j * (z1 + z2) * cos_h - sin_h * 2.0;
        let down = (z1 + z2) * (cos_h * cos_h - sin_h * sin_h)
            + j * (real(1.0) + z1 * z2) * sin_h * cos_h * 2.0;

        // Dielectric loss: C_0_tilde = C_0 (1 - j tan δ).
        let eps_loss = Complex64::new(1.0, -self.tan_delta.into_base());
        let susceptance = j * real(omega * self.plate.clamped().into_base()) * eps_loss;
        let z_in = (real(1.0) + j * k2 * (sin_h / half) * up / down) / susceptance;

        if !(z_in.re.is_finite() && z_in.im.is_finite()) {
            return Err(StackError::DynamicRange);
        }

        // Piezoelectric transmitting constant h = k v sqrt(rho / eps_tilde).
        let h_mag = spec.coupling.into_base()
            * spec.velocity.into_base()
            * (spec.density.into_base() / spec.permittivity.into_base()).sqrt();
        let eps_mag = eps_loss.re.hypot(eps_loss.im);
        let sqrt_eps_re = (0.5 * (eps_mag + eps_loss.re)).sqrt();
        let sqrt_eps = Complex64::new(sqrt_eps_re, eps_loss.im / (2.0 * sqrt_eps_re));
        let h = real(h_mag) / sqrt_eps;

        // Front-face pressure per ampere of terminal current:
        // p1 / I = (h / (A ω)) * (z1 * 2 sin(θ/2) (z2 cos(θ/2) + j sin(θ/2))) / down
        let area = spec.area.into_base();
        let p1_over_i =
            (h / real(area * omega)) * (z1 * sin_h * 2.0 * (z2 * cos_h + j * sin_h)) / down;
        let p_med_over_i = p1_over_i * front_transfer.into_base();
        let tx_pressure_per_volt = p_med_over_i / z_in;

        // Exact reciprocity for an incident plane wave in front medium Z_f:
        // H_RX,oc = V_oc / P_inc = (2 A / Z_f) * (p_med / I).
        let z_front_med = self.faces.front.into_base();
        let rx_volt_per_pressure_oc = if z_front_med > 0.0 {
            p_med_over_i * (2.0 * area / z_front_med)
        } else {
            Complex64::new(0.0, 0.0)
        };

        if !(tx_pressure_per_volt.re.is_finite()
            && tx_pressure_per_volt.im.is_finite()
            && rx_volt_per_pressure_oc.re.is_finite()
            && rx_volt_per_pressure_oc.im.is_finite())
        {
            return Err(StackError::DynamicRange);
        }

        Ok(StackPoint {
            frequency,
            impedance: PortImpedance::Finite(ElectricalImpedance::from_base(z_in)),
            front_load,
            back_load,
            tx_pressure_per_volt: PressurePerElectricPotential::from_base(tx_pressure_per_volt),
            rx_volt_per_pressure_oc: ElectricPotentialPerPressure::from_base(
                rx_volt_per_pressure_oc,
            ),
        })
    }

    /// Electrical input impedance at `frequency`.
    pub fn impedance(&self, frequency: Frequency) -> Result<PortImpedance, StackError> {
        Ok(self.at(frequency)?.impedance)
    }

    /// Fill `out` with a uniform-step pulse-echo frequency sweep `(f, H_PE(f))` without
    /// heap allocation. Returns the number of points written (`out.len()`).
    pub fn pulse_echo_sweep(
        &self,
        start: Frequency,
        stop: Frequency,
        source_impedance: ElectricalImpedance<Complex64>,
        load_impedance: ElectricalImpedance<Complex64>,
        out: &mut [(Frequency, Dimensionless<Complex64>)],
    ) -> Result<usize, StackError> {
        let f0 = start.into_base();
        let f1 = stop.into_base();
        if !(f0.is_finite() && f1.is_finite() && f0 > 0.0 && f1 > f0 && out.len() >= 2) {
            return Err(StackError::InvalidSweep);
        }
        let n = out.len();
        let df = (f1 - f0) / (n - 1) as f64;
        for (i, slot) in out.iter_mut().enumerate() {
            let f = Frequency::from_base(f0 + df * i as f64);
            let pt = self.at(f)?;
            *slot = (f, pt.pulse_echo(source_impedance, load_impedance));
        }
        Ok(n)
    }

    /// Compute two-way pulse-echo metrics (center frequency, -6 dB fractional bandwidth,
    /// minimum insertion loss, and -20 dB ringdown duration) over `[start, stop]` in a
    /// matched real `reference` system.
    pub fn pulse_echo_metrics(
        &self,
        start: Frequency,
        stop: Frequency,
        steps: usize,
        reference: ElectricalImpedance,
    ) -> Result<PulseEchoMetrics, StackError> {
        let r0 = reference.into_base();
        if !(r0.is_finite() && r0 > 0.0) {
            return Err(StackError::InvalidReference);
        }
        let f0 = start.into_base();
        let f1 = stop.into_base();
        if !(f0.is_finite() && f1.is_finite() && f0 > 0.0 && f1 > f0 && steps >= 8) {
            return Err(StackError::InvalidSweep);
        }

        let r0_c = ElectricalImpedance::from_base(Complex64::new(r0, 0.0));
        let mut sweep = vec![
            (
                Frequency::from_base(0.0),
                Dimensionless::from_base(Complex64::new(0.0, 0.0))
            );
            steps
        ];
        self.pulse_echo_sweep(start, stop, r0_c, r0_c, &mut sweep)?;

        let mut peak_idx = 0usize;
        let mut peak_mag = 0.0_f64;
        for (i, &(_, h)) in sweep.iter().enumerate() {
            let m = h.into_base().norm();
            if m > peak_mag {
                peak_mag = m;
                peak_idx = i;
            }
        }
        let peak_frequency = sweep[peak_idx].0;
        let min_insertion_loss = if peak_mag > 0.0 {
            PowerLevel::from_unit::<Decibel>(-20.0 * (2.0 * peak_mag).log10())
        } else {
            PowerLevel::from_unit::<Decibel>(f64::INFINITY)
        };

        let thresh = peak_mag * 10.0_f64.powf(-6.0 / 20.0);
        let mut lower_6db = sweep[0].0.into_base();
        for i in (0..peak_idx).rev() {
            let m_lo = sweep[i].1.into_base().norm();
            let m_hi = sweep[i + 1].1.into_base().norm();
            if m_lo <= thresh && m_hi >= thresh {
                let frac = if (m_hi - m_lo).abs() > 0.0 {
                    (thresh - m_lo) / (m_hi - m_lo)
                } else {
                    0.0
                };
                lower_6db = sweep[i].0.into_base()
                    + frac * (sweep[i + 1].0.into_base() - sweep[i].0.into_base());
                break;
            }
        }
        let mut upper_6db = sweep[steps - 1].0.into_base();
        for i in peak_idx..(steps - 1) {
            let m_lo = sweep[i].1.into_base().norm();
            let m_hi = sweep[i + 1].1.into_base().norm();
            if m_lo >= thresh && m_hi <= thresh {
                let frac = if (m_lo - m_hi).abs() > 0.0 {
                    (m_lo - thresh) / (m_lo - m_hi)
                } else {
                    0.0
                };
                upper_6db = sweep[i].0.into_base()
                    + frac * (sweep[i + 1].0.into_base() - sweep[i].0.into_base());
                break;
            }
        }

        let center = 0.5 * (lower_6db + upper_6db);
        let fbw = if center > 0.0 {
            (upper_6db - lower_6db) / center
        } else {
            0.0
        };

        let ringdown_20db = estimate_ringdown_20db(&sweep, peak_frequency);

        Ok(PulseEchoMetrics {
            peak_frequency,
            center_frequency: Frequency::from_base(center),
            lower_6db: Frequency::from_base(lower_6db),
            upper_6db: Frequency::from_base(upper_6db),
            fractional_bandwidth: Dimensionless::from_base(fbw),
            min_insertion_loss,
            ringdown_20db,
        })
    }

    /// Fit a rational one-port electrical admittance macromodel `Y_in(s) = 1 / Z_in(s)`
    /// over `[freq_min, freq_max]` using [`fit_rational`].
    pub fn fit_admittance_macromodel(
        &self,
        freq_min: Frequency,
        freq_max: Frequency,
        sample_count: usize,
        options: VectorFitOptions,
    ) -> Result<StackMacromodel, StackError> {
        let f0 = freq_min.into_base();
        let f1 = freq_max.into_base();
        if !(f0.is_finite() && f1.is_finite() && f0 > 0.0 && f1 > f0 && sample_count >= 4) {
            return Err(StackError::InvalidSweep);
        }
        let mut samples = Vec::with_capacity(sample_count);
        let df = (f1 - f0) / (sample_count - 1) as f64;
        for i in 0..sample_count {
            let f = Frequency::from_base(f0 + df * i as f64);
            let PortImpedance::Finite(z) = self.impedance(f)? else {
                return Err(StackError::DynamicRange);
            };
            let y = Complex64::new(1.0, 0.0) / z.into_base();
            samples.push((f, y));
        }
        let admittance = fit_rational(&samples, options)?;
        let mut min_conductance = f64::INFINITY;
        let mut is_passive = admittance.is_stable();
        for &(f, _) in &samples {
            let y = admittance.at(f);
            if y.re < min_conductance {
                min_conductance = y.re;
            }
            if y.re < -1e-9 * y.norm().max(1e-15) {
                is_passive = false;
            }
        }
        Ok(StackMacromodel {
            admittance,
            is_passive,
            min_conductance,
        })
    }
}

/// Const-generic, stack-allocated multi-layer KLM / Mason acoustic transducer stack.
///
/// `FRONT` is the number of front acoustic layers (matching layers, bond lines, lens)
/// ordered from the piezo front face outward to `faces.front`. `BACK` is the number of
/// back layers (finite backing, bond lines) ordered from the piezo back face outward to
/// `faces.back`.
#[derive(Clone, Copy, Debug)]
pub struct AcousticStack<const FRONT: usize, const BACK: usize> {
    plate: Plate,
    tan_delta: Dimensionless,
    front_layers: [AcousticLayer; FRONT],
    back_layers: [AcousticLayer; BACK],
    faces: Faces,
}

impl AcousticStack<0, 0> {
    /// Construct a bare piezoelectric plate between two semi-infinite media with zero
    /// dielectric loss, matching [`Plate::impedance`].
    pub fn bare(plate: Plate, faces: Faces) -> Result<Self, StackError> {
        Self::new(plate, Dimensionless::from_base(0.0), [], [], faces)
    }
}

impl<const FRONT: usize, const BACK: usize> AcousticStack<FRONT, BACK> {
    /// Construct and validate a multi-layer acoustic stack.
    pub fn new(
        plate: Plate,
        tan_delta: Dimensionless,
        front_layers: [AcousticLayer; FRONT],
        back_layers: [AcousticLayer; BACK],
        faces: Faces,
    ) -> Result<Self, StackError> {
        let _ = AcousticStackView::new(&plate, tan_delta, &front_layers, &back_layers, faces)?;
        Ok(Self {
            plate,
            tan_delta,
            front_layers,
            back_layers,
            faces,
        })
    }

    /// Return a copy of this stack with an updated dielectric loss tangent `tan δ`.
    pub fn with_dielectric_loss(mut self, tan_delta: Dimensionless) -> Result<Self, StackError> {
        let td = tan_delta.into_base();
        if !(td.is_finite() && td >= 0.0) {
            return Err(StackError::InvalidDielectricLoss);
        }
        self.tan_delta = tan_delta;
        Ok(self)
    }

    /// Borrow as a zero-copy [`AcousticStackView`].
    #[must_use]
    pub fn as_view(&self) -> AcousticStackView<'_> {
        AcousticStackView {
            plate: &self.plate,
            tan_delta: self.tan_delta,
            front_layers: &self.front_layers,
            back_layers: &self.back_layers,
            faces: self.faces,
        }
    }

    /// Underlying piezoelectric plate.
    #[must_use]
    pub const fn plate(&self) -> &Plate {
        &self.plate
    }

    /// Dielectric loss tangent `tan δ`.
    #[must_use]
    pub const fn tan_delta(&self) -> Dimensionless {
        self.tan_delta
    }

    /// Front acoustic layers (piezo face first).
    #[must_use]
    pub const fn front_layers(&self) -> &[AcousticLayer; FRONT] {
        &self.front_layers
    }

    /// Back acoustic layers (piezo face first).
    #[must_use]
    pub const fn back_layers(&self) -> &[AcousticLayer; BACK] {
        &self.back_layers
    }

    /// Terminating semi-infinite front and back acoustic media.
    #[must_use]
    pub const fn faces(&self) -> Faces {
        self.faces
    }

    /// Effective complex specific acoustic load at the piezo front face and pressure
    /// transfer ratio `p_front_medium / p_piezo_front`.
    pub fn front_load_and_transfer(
        &self,
        frequency: Frequency,
    ) -> Result<(AcousticImpedance<Complex64>, Dimensionless<Complex64>), StackError> {
        self.as_view().front_load_and_transfer(frequency)
    }

    /// Effective complex specific acoustic load at the piezo back face.
    pub fn back_load(
        &self,
        frequency: Frequency,
    ) -> Result<AcousticImpedance<Complex64>, StackError> {
        self.as_view().back_load(frequency)
    }

    /// Evaluate electrical impedance, effective loads, and TX/RX transfer functions at
    /// `frequency` with zero heap allocation.
    pub fn at(&self, frequency: Frequency) -> Result<StackPoint, StackError> {
        self.as_view().at(frequency)
    }

    /// Electrical input impedance at `frequency`.
    pub fn impedance(&self, frequency: Frequency) -> Result<PortImpedance, StackError> {
        self.as_view().impedance(frequency)
    }

    /// Fill `out` with a uniform-step pulse-echo frequency sweep without heap allocation.
    pub fn pulse_echo_sweep(
        &self,
        start: Frequency,
        stop: Frequency,
        source_impedance: ElectricalImpedance<Complex64>,
        load_impedance: ElectricalImpedance<Complex64>,
        out: &mut [(Frequency, Dimensionless<Complex64>)],
    ) -> Result<usize, StackError> {
        self.as_view()
            .pulse_echo_sweep(start, stop, source_impedance, load_impedance, out)
    }

    /// Compute two-way pulse-echo metrics over `[start, stop]`.
    pub fn pulse_echo_metrics(
        &self,
        start: Frequency,
        stop: Frequency,
        steps: usize,
        reference: ElectricalImpedance,
    ) -> Result<PulseEchoMetrics, StackError> {
        self.as_view()
            .pulse_echo_metrics(start, stop, steps, reference)
    }

    /// Fit a rational one-port electrical admittance macromodel for transient simulation.
    pub fn fit_admittance_macromodel(
        &self,
        freq_min: Frequency,
        freq_max: Frequency,
        sample_count: usize,
        options: VectorFitOptions,
    ) -> Result<StackMacromodel, StackError> {
        self.as_view()
            .fit_admittance_macromodel(freq_min, freq_max, sample_count, options)
    }
}

fn check_frequency(frequency: Frequency) -> Result<f64, StackError> {
    let hz = frequency.into_base();
    if hz.is_finite() && hz >= 0.0 {
        Ok(hz)
    } else {
        Err(StackError::InvalidFrequency)
    }
}

/// Estimate the -20 dB envelope ringdown duration of the two-way pulse-echo impulse
/// response from a uniform frequency sweep via direct analytic-signal synthesis.
fn estimate_ringdown_20db(
    sweep: &[(Frequency, Dimensionless<Complex64>)],
    peak_frequency: Frequency,
) -> Option<Time> {
    if sweep.len() < 8 {
        return None;
    }
    let f_peak = peak_frequency.into_base();
    if !(f_peak.is_finite() && f_peak > 0.0) {
        return None;
    }
    let df = sweep[1].0.into_base() - sweep[0].0.into_base();
    if !(df.is_finite() && df > 0.0) {
        return None;
    }
    let t_max = (0.5 / df).min(16.0 / f_peak);
    const TIME_SAMPLES: usize = 256;
    let dt = t_max / (TIME_SAMPLES - 1) as f64;
    let mut env = [0.0_f64; TIME_SAMPLES];
    let mut max_env = 0.0_f64;
    for (ti, slot) in env.iter_mut().enumerate() {
        let t = dt * ti as f64;
        let mut sum = Complex64::new(0.0, 0.0);
        for &(f, h) in sweep {
            let phase = TAU * f.into_base() * t;
            let (s, c) = phase.sin_cos();
            sum += h.into_base() * Complex64::new(c, s);
        }
        let mag = sum.norm();
        *slot = mag;
        if mag > max_env {
            max_env = mag;
        }
    }
    if max_env <= 0.0 {
        return None;
    }
    let thresh = 0.1 * max_env;
    let first = env.iter().position(|&e| e >= thresh)?;
    let last = env.iter().rposition(|&e| e >= thresh)?;
    if last >= first {
        Some(Time::from_base((last - first) as f64 * dt))
    } else {
        None
    }
}
