//! Impedance matching network synthesis, Bode–Fano bandwidth limits, cable
//! co-matching, and adaptive switched/varactor matching banks.
//!
//! Designed for strongly reactive, frequency-varying ultrasound transducer and
//! detector loads:
//! - Zero-sized topology markers ([`LMatch`], [`PiMatch`], [`TMatch`],
//!   [`SeriesInductor`], [`ShuntInductor`], [`Transformer`], [`MultiSection`]) and
//!   branch markers ([`LowPass`], [`HighPass`], [`BandPass`]).
//! - Stack-allocated, monomorphized [`MatchingNetwork`] with zero heap allocation
//!   in frequency evaluation.
//! - Analytical conjugate matching across all four Smith-chart quadrants with
//!   optional component loss (`Q_L`, `Q_C`).
//! - Exact Bode–Fano theoretical bandwidth bounds for parallel-RC and series-RLC loads.
//! - Cable + transducer co-matching via [`crate::interconnect::Line`] / [`crate::interconnect::CoaxCable`].
//! - Stack-allocated [`AdaptiveBank`] for switched-C/L or varactor-tuned matching
//!   with zero-allocation per-corner and minimax robust state selection.
//! - Direct export to [`crate::touchstone::Touchstone2P`] and SPICE `.subckt` for
//!   `electra-circuit` AC, transient, and tolerance verification.

use crate::interconnect::{CoaxCable, Line};
use crate::touchstone::Touchstone2P;
use crate::{
    Capacitance, Complex64, Decibel, Dimensionless, ElectricalImpedance, Frequency, Inductance,
    Length, PowerLevel,
};
use std::f64::consts::PI;
use std::fmt::{self, Write as _};
use std::marker::PhantomData;

/// Constrained matching, manufacturing qualification and causal adaptation.
pub mod control;

/// ZST marker for a 2-element L-section matching network.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LMatch;

/// ZST marker for a 3-element Pi-section matching network.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PiMatch;

/// ZST marker for a 3-element T-section matching network.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TMatch;

/// ZST marker for a single series tuning inductor.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SeriesInductor;

/// ZST marker for a single shunt tuning inductor.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ShuntInductor;

/// ZST marker for a transformer + reactive cancellation matching network.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Transformer;

/// ZST marker for a multi-section broadband matching ladder with `SECTIONS` L-sections.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MultiSection<const SECTIONS: usize>;

/// ZST marker for a low-pass matching branch (series inductance, shunt capacitance).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LowPass;

/// ZST marker for a high-pass matching branch (series capacitance, shunt inductance).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct HighPass;

/// ZST marker for a general / mixed / bandpass matching branch.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BandPass;

/// Component quality factors (`Q_L`, `Q_C`) evaluated at the design frequency.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ComponentQuality {
    /// Inductor quality factor `Q_L` (series resistance `ω_0 L / Q_L`). `None` means lossless.
    pub inductor_q: Option<Dimensionless>,
    /// Capacitor quality factor `Q_C` (shunt conductance `ω_0 C / Q_C`). `None` means lossless.
    pub capacitor_q: Option<Dimensionless>,
}

impl ComponentQuality {
    /// Ideal lossless reactive components.
    #[must_use]
    pub const fn lossless() -> Self {
        Self {
            inductor_q: None,
            capacitor_q: None,
        }
    }

    /// Finite inductor and capacitor quality factors.
    pub fn new(inductor_q: f64, capacitor_q: f64) -> Result<Self, MatchError> {
        if !(inductor_q.is_finite()
            && inductor_q > 0.0
            && capacitor_q.is_finite()
            && capacitor_q > 0.0)
        {
            return Err(MatchError::InvalidComponentQuality);
        }
        Ok(Self {
            inductor_q: Some(Dimensionless::from_base(inductor_q)),
            capacitor_q: Some(Dimensionless::from_base(capacitor_q)),
        })
    }

    fn validate(self) -> Result<(), MatchError> {
        if let Some(q) = self.inductor_q {
            let v = q.into_base();
            if !(v.is_finite() && v > 0.0) {
                return Err(MatchError::InvalidComponentQuality);
            }
        }
        if let Some(q) = self.capacitor_q {
            let v = q.into_base();
            if !(v.is_finite() && v > 0.0) {
                return Err(MatchError::InvalidComponentQuality);
            }
        }
        Ok(())
    }
}

/// Errors returned by matching network synthesis and evaluation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MatchError {
    /// Design frequency is not positive and finite.
    InvalidFrequency,
    /// Source or load impedance has non-positive real part or non-finite components.
    InvalidImpedance,
    /// Component quality factor is not positive and finite.
    InvalidComponentQuality,
    /// Requested L-section topology or filter branch lies in a Smith-chart forbidden region.
    ForbiddenRegion,
    /// Requested loaded Q for Pi/T matching is not strictly greater than the minimum Q.
    InsufficientQ {
        /// Minimum loaded Q required for the given source/load impedance ratio.
        minimum_q: f64,
    },
    /// Invalid load parameters (e.g. non-positive R, C, L, or bandwidth).
    InvalidParameters,
    /// Cable evaluation failed at the requested frequency.
    CableEvaluation,
    /// Adaptive bank has zero states or empty corner set.
    EmptyBank,
}

impl fmt::Display for MatchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidFrequency => f.write_str("frequency must be finite and positive"),
            Self::InvalidImpedance => {
                f.write_str("source and load impedances must be finite with positive real parts")
            }
            Self::InvalidComponentQuality => {
                f.write_str("component quality factors must be finite and positive")
            }
            Self::ForbiddenRegion => f.write_str(
                "no solution exists for the requested topology/branch at this impedance",
            ),
            Self::InsufficientQ { minimum_q } => write!(
                f,
                "requested Q must exceed the minimum required Q ({minimum_q:.4})"
            ),
            Self::InvalidParameters => f.write_str("invalid matching or Bode–Fano parameters"),
            Self::CableEvaluation => f.write_str("cable model could not be evaluated at frequency"),
            Self::EmptyBank => f.write_str("adaptive bank or corner slice must be non-empty"),
        }
    }
}

impl std::error::Error for MatchError {}

/// 2×2 electrical ABCD transmission matrix relating port voltages and currents:
/// `[V_1, I_1]^T = [[a, b], [c, d]] [V_2, I_2_out]^T`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ElectricalAbcd {
    /// Voltage-to-voltage entry (dimensionless).
    pub a: Complex64,
    /// Current-to-voltage entry (Ω).
    pub b: Complex64,
    /// Voltage-to-current entry (S).
    pub c: Complex64,
    /// Current-to-current entry (dimensionless).
    pub d: Complex64,
}

impl ElectricalAbcd {
    /// Identity 2×2 electrical ABCD matrix.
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

    /// Series impedance element `[[1, Z], [0, 1]]`.
    #[must_use]
    pub const fn series(z: Complex64) -> Self {
        Self {
            a: Complex64::new(1.0, 0.0),
            b: z,
            c: Complex64::new(0.0, 0.0),
            d: Complex64::new(1.0, 0.0),
        }
    }

    /// Shunt admittance element `[[1, 0], [Y, 1]]`.
    #[must_use]
    pub const fn shunt(y: Complex64) -> Self {
        Self {
            a: Complex64::new(1.0, 0.0),
            b: Complex64::new(0.0, 0.0),
            c: y,
            d: Complex64::new(1.0, 0.0),
        }
    }

    /// Ideal transformer with turns ratio `n = V_1 / V_2` (`Z_in = n^2 Z_L`).
    #[must_use]
    pub fn transformer(turns_ratio: f64) -> Self {
        Self {
            a: Complex64::new(turns_ratio, 0.0),
            b: Complex64::new(0.0, 0.0),
            c: Complex64::new(0.0, 0.0),
            d: Complex64::new(turns_ratio.recip(), 0.0),
        }
    }

    /// Cascade two electrical two-ports: `self * rhs`.
    #[must_use]
    pub fn cascade(self, rhs: Self) -> Self {
        Self {
            a: self.a * rhs.a + self.b * rhs.c,
            b: self.a * rhs.b + self.b * rhs.d,
            c: self.c * rhs.a + self.d * rhs.c,
            d: self.c * rhs.b + self.d * rhs.d,
        }
    }

    /// Determinant `a d - b c`, equal to `1` for any reciprocal network.
    #[must_use]
    pub fn determinant(self) -> Complex64 {
        self.a * self.d - self.b * self.c
    }

    /// Input impedance seen looking into port 1 when port 2 is terminated in `load` (Ω).
    #[must_use]
    pub fn input_impedance(self, load: Complex64) -> Complex64 {
        (self.a * load + self.b) / (self.c * load + self.d)
    }

    /// Convert to 2×2 S-parameters referenced to real port impedances `z0_src` and `z0_load`.
    #[must_use]
    pub fn to_s_parameters(
        self,
        z0_src: ElectricalImpedance,
        z0_load: ElectricalImpedance,
    ) -> [[Complex64; 2]; 2] {
        let r1 = z0_src.into_base();
        let r2 = z0_load.into_base();
        let sqrt_r1r2 = (r1 * r2).sqrt();
        let denom = self.a * r2 + self.b + self.c * (r1 * r2) + self.d * r1;
        let s11 = (self.a * r2 + self.b - self.c * (r1 * r2) - self.d * r1) / denom;
        let s12 = (self.determinant() * (2.0 * sqrt_r1r2)) / denom;
        let s21 = Complex64::new(2.0 * sqrt_r1r2, 0.0) / denom;
        let s22 = (-self.a * r2 + self.b - self.c * (r1 * r2) + self.d * r1) / denom;
        [[s11, s12], [s21, s22]]
    }

    /// Reconstruct ABCD from 2×2 S-parameters referenced to real port impedances `z0_src` and `z0_load`.
    #[must_use]
    pub fn from_s_parameters(
        s: [[Complex64; 2]; 2],
        z0_src: ElectricalImpedance,
        z0_load: ElectricalImpedance,
    ) -> Option<Self> {
        let r1 = z0_src.into_base();
        let r2 = z0_load.into_base();
        let s21 = s[1][0];
        if !(r1 > 0.0 && r2 > 0.0 && s21.norm() > 0.0) {
            return None;
        }
        let one = Complex64::new(1.0, 0.0);
        let two_s21 = s21 * 2.0;
        let prod = s[0][1] * s[1][0];
        let sqrt_ratio = (r1 / r2).sqrt();
        let sqrt_prod = (r1 * r2).sqrt();
        Some(Self {
            a: (((one + s[0][0]) * (one - s[1][1]) + prod) / two_s21) * sqrt_ratio,
            b: (((one + s[0][0]) * (one + s[1][1]) - prod) / two_s21) * sqrt_prod,
            c: (((one - s[0][0]) * (one - s[1][1]) - prod) / two_s21) / sqrt_prod,
            d: (((one - s[0][0]) * (one + s[1][1]) + prod) / two_s21) / sqrt_ratio,
        })
    }
}

/// One lumped element in a matching network.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MatchElement {
    /// Series inductor with optional finite `Q_L` specified at `ref_freq`.
    SeriesInductor {
        /// Inductance `L`.
        inductance: Inductance,
        /// Optional quality factor `Q_L` at `ref_freq`.
        quality: Option<Dimensionless>,
        /// Reference frequency for `quality`.
        ref_freq: Frequency,
    },
    /// Series capacitor with optional finite `Q_C` specified at `ref_freq`.
    SeriesCapacitor {
        /// Capacitance `C`.
        capacitance: Capacitance,
        /// Optional quality factor `Q_C` at `ref_freq`.
        quality: Option<Dimensionless>,
        /// Reference frequency for `quality`.
        ref_freq: Frequency,
    },
    /// Shunt inductor to ground with optional finite `Q_L` specified at `ref_freq`.
    ShuntInductor {
        /// Inductance `L`.
        inductance: Inductance,
        /// Optional quality factor `Q_L` at `ref_freq`.
        quality: Option<Dimensionless>,
        /// Reference frequency for `quality`.
        ref_freq: Frequency,
    },
    /// Shunt capacitor to ground with optional finite `Q_C` specified at `ref_freq`.
    ShuntCapacitor {
        /// Capacitance `C`.
        capacitance: Capacitance,
        /// Optional quality factor `Q_C` at `ref_freq`.
        quality: Option<Dimensionless>,
        /// Reference frequency for `quality`.
        ref_freq: Frequency,
    },
    /// Ideal transformer with turns ratio `n = V_1 / V_2` (`Z_in = n^2 Z_L`).
    IdealTransformer {
        /// Turns ratio `n > 0`.
        turns_ratio: f64,
    },
    /// Identity pass-through (zero impedance / zero admittance) used when a reactance
    /// cancels identically.
    Through,
}

impl MatchElement {
    // Validate once at bank construction, outside repeated corner reductions.
    fn validate(self) -> Result<(), MatchError> {
        let (value, quality, reference) = match self {
            Self::Through => return Ok(()),
            Self::IdealTransformer { turns_ratio } => (turns_ratio, None, None),
            Self::SeriesInductor {
                inductance,
                quality,
                ref_freq,
            }
            | Self::ShuntInductor {
                inductance,
                quality,
                ref_freq,
            } => (inductance.into_base(), quality, Some(ref_freq)),
            Self::SeriesCapacitor {
                capacitance,
                quality,
                ref_freq,
            }
            | Self::ShuntCapacitor {
                capacitance,
                quality,
                ref_freq,
            } => (capacitance.into_base(), quality, Some(ref_freq)),
        };
        if !value.is_finite() || value <= 0.0 {
            return Err(MatchError::InvalidParameters);
        }
        if let Some(q) = quality {
            if !q.into_base().is_finite() || q.into_base() <= 0.0 {
                return Err(MatchError::InvalidComponentQuality);
            }
            if let Some(f) = reference {
                check_freq(f)?;
            }
        }
        Ok(())
    }

    /// Evaluate the 2×2 electrical ABCD matrix of this element at `frequency`.
    #[must_use]
    pub fn abcd(self, frequency: Frequency) -> ElectricalAbcd {
        let omega = crate::angular::angular(frequency).into_base();
        match self {
            Self::SeriesInductor {
                inductance,
                quality,
                ref_freq,
            } => {
                let l = inductance.into_base();
                let r = quality.map_or(0.0, |q| {
                    crate::angular::angular(ref_freq).into_base() * l / q.into_base()
                });
                ElectricalAbcd::series(Complex64::new(r, omega * l))
            }
            Self::SeriesCapacitor {
                capacitance,
                quality,
                ref_freq,
            } => {
                let c = capacitance.into_base();
                let g = quality.map_or(0.0, |q| {
                    crate::angular::angular(ref_freq).into_base() * c / q.into_base()
                });
                let y = Complex64::new(g, omega * c);
                ElectricalAbcd::series(Complex64::new(1.0, 0.0) / y)
            }
            Self::ShuntInductor {
                inductance,
                quality,
                ref_freq,
            } => {
                let l = inductance.into_base();
                let r = quality.map_or(0.0, |q| {
                    crate::angular::angular(ref_freq).into_base() * l / q.into_base()
                });
                let z = Complex64::new(r, omega * l);
                ElectricalAbcd::shunt(Complex64::new(1.0, 0.0) / z)
            }
            Self::ShuntCapacitor {
                capacitance,
                quality,
                ref_freq,
            } => {
                let c = capacitance.into_base();
                let g = quality.map_or(0.0, |q| {
                    crate::angular::angular(ref_freq).into_base() * c / q.into_base()
                });
                ElectricalAbcd::shunt(Complex64::new(g, omega * c))
            }
            Self::IdealTransformer { turns_ratio } => ElectricalAbcd::transformer(turns_ratio),
            Self::Through => ElectricalAbcd::identity(),
        }
    }

    fn from_series_reactance(x: f64, f0: Frequency, q: ComponentQuality) -> Self {
        let w0 = crate::angular::angular(f0).into_base();
        if x == 0.0 {
            Self::Through
        } else if x > 0.0 {
            Self::SeriesInductor {
                inductance: Inductance::from_base(x / w0),
                quality: q.inductor_q,
                ref_freq: f0,
            }
        } else {
            Self::SeriesCapacitor {
                capacitance: Capacitance::from_base(-1.0 / (w0 * x)),
                quality: q.capacitor_q,
                ref_freq: f0,
            }
        }
    }

    fn from_shunt_susceptance(b: f64, f0: Frequency, q: ComponentQuality) -> Self {
        let w0 = crate::angular::angular(f0).into_base();
        if b == 0.0 {
            Self::Through
        } else if b > 0.0 {
            Self::ShuntCapacitor {
                capacitance: Capacitance::from_base(b / w0),
                quality: q.capacitor_q,
                ref_freq: f0,
            }
        } else {
            Self::ShuntInductor {
                inductance: Inductance::from_base(-1.0 / (w0 * b)),
                quality: q.inductor_q,
                ref_freq: f0,
            }
        }
    }
}

/// Single-frequency performance metrics of a matching network between `z_source` and `z_load`.
#[derive(Clone, Copy, Debug)]
pub struct MatchPoint {
    /// Evaluation frequency.
    pub frequency: Frequency,
    /// Input impedance seen at port 1 (Ω).
    pub input_impedance: Complex64,
    /// Power-wave reflection coefficient `Γ_in = (Z_in - Z_s*) / (Z_in + Z_s)`.
    pub reflection: Complex64,
    /// Return loss `-20 log10 |Γ_in|`.
    pub return_loss: PowerLevel,
    /// Transducer power gain `G_T = P_load / P_avail_src` (dimensionless, <= 1 for passive).
    pub transducer_power_gain: Dimensionless,
    /// Insertion loss `-10 log10 G_T`.
    pub insertion_loss: PowerLevel,
    /// Voltage standing wave ratio `(1 + |Γ|) / (1 - |Γ|)`.
    pub vswr: Dimensionless,
}

/// Stack-allocated, monomorphized matching network with ZST topology and branch markers.
///
/// Elements are ordered from source (port 1) to load (port 2). All frequency evaluations
/// perform zero heap allocations.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MatchingNetwork<Topology, Branch, const N: usize> {
    elements: [MatchElement; N],
    _topology: PhantomData<Topology>,
    _branch: PhantomData<Branch>,
}

impl<Topology, Branch, const N: usize> MatchingNetwork<Topology, Branch, N> {
    /// Construct from a fixed array of elements (source side first).
    #[must_use]
    pub const fn new(elements: [MatchElement; N]) -> Self {
        Self {
            elements,
            _topology: PhantomData,
            _branch: PhantomData,
        }
    }

    /// Borrow the fixed array of matching elements.
    #[must_use]
    pub const fn elements(&self) -> &[MatchElement; N] {
        &self.elements
    }

    /// Evaluate the cascaded 2×2 electrical ABCD matrix at `frequency` with zero heap allocation.
    #[must_use]
    pub fn abcd(&self, frequency: Frequency) -> ElectricalAbcd {
        let mut m = ElectricalAbcd::identity();
        for elem in self.elements {
            m = m.cascade(elem.abcd(frequency));
        }
        m
    }

    /// Input impedance seen at port 1 when port 2 is terminated in `z_load` (Ω).
    #[must_use]
    pub fn input_impedance(&self, frequency: Frequency, z_load: Complex64) -> Complex64 {
        self.abcd(frequency).input_impedance(z_load)
    }

    /// 2×2 S-parameters referenced to real port impedances `z0_src` and `z0_load`.
    #[must_use]
    pub fn s_parameters(
        &self,
        frequency: Frequency,
        z0_src: ElectricalImpedance,
        z0_load: ElectricalImpedance,
    ) -> [[Complex64; 2]; 2] {
        self.abcd(frequency).to_s_parameters(z0_src, z0_load)
    }

    /// Evaluate reflection, return loss, transducer power gain, insertion loss, and VSWR
    /// between arbitrary complex source `z_source` and load `z_load` with zero heap allocation.
    #[must_use]
    pub fn evaluate(
        &self,
        frequency: Frequency,
        z_source: Complex64,
        z_load: Complex64,
    ) -> MatchPoint {
        let m = self.abcd(frequency);
        let z_in = m.input_impedance(z_load);
        let gamma = (z_in - z_source.conj()) / (z_in + z_source);
        let gmag = gamma.norm();
        // The logarithm maps a perfect match to +inf, leaving NaN distinguishable.
        let rl = PowerLevel::from_unit::<Decibel>(-20.0 * gmag.log10());
        let denom = m.a * z_load + m.b + m.c * z_source * z_load + m.d * z_source;
        let gt = (4.0 * z_source.re * z_load.re) / denom.norm_sqr();
        let il = PowerLevel::from_unit::<Decibel>(-10.0 * gt.log10());
        let vswr = if gmag < 1.0 {
            (1.0 + gmag) / (1.0 - gmag)
        } else {
            f64::INFINITY
        };
        MatchPoint {
            frequency,
            input_impedance: z_in,
            reflection: gamma,
            return_loss: rl,
            transducer_power_gain: Dimensionless::from_base(gt),
            insertion_loss: il,
            vswr: Dimensionless::from_base(vswr),
        }
    }

    /// Convert to a 2-port [`Touchstone2P`] over `frequencies` referenced to `reference`.
    pub fn to_touchstone(
        &self,
        frequencies: &[Frequency],
        reference: ElectricalImpedance,
    ) -> Result<Touchstone2P, MatchError> {
        let r0 = reference.into_base();
        if !(r0.is_finite() && r0 > 0.0) {
            return Err(MatchError::InvalidImpedance);
        }
        let mut points = Vec::with_capacity(frequencies.len());
        for &f in frequencies {
            check_freq(f)?;
            let s = self.s_parameters(f, reference, reference);
            points.push((f, s));
        }
        Ok(Touchstone2P { reference, points })
    }

    /// Emit a 3-terminal SPICE subcircuit `.subckt {name} in out gnd` directly parseable
    /// by `electra_circuit::parse_nonlinear` for AC, transient, and tolerance verification.
    #[must_use]
    pub fn to_spice_subckt(&self, name: &str) -> String {
        let mut out = format!(".subckt {name} in out gnd\n");
        let mut cur = String::from("in");
        let mut node_idx = 0usize;
        let last_non_through = self
            .elements
            .iter()
            .rposition(|e| !matches!(e, MatchElement::Through));

        for (i, &elem) in self.elements.iter().enumerate() {
            let is_last_series_target = Some(i) == last_non_through;
            match elem {
                MatchElement::Through => {}
                MatchElement::SeriesInductor {
                    inductance,
                    quality,
                    ref_freq,
                } => {
                    let l = inductance.into_base();
                    let next = if is_last_series_target {
                        String::from("out")
                    } else {
                        node_idx += 1;
                        format!("n{node_idx}")
                    };
                    if let Some(q) = quality {
                        let r = crate::angular::angular(ref_freq).into_base() * l / q.into_base();
                        node_idx += 1;
                        let mid = format!("n{node_idx}");
                        let _ = writeln!(out, "R{i} {cur} {mid} {r:e}");
                        let _ = writeln!(out, "L{i} {mid} {next} {l:e}");
                    } else {
                        let _ = writeln!(out, "L{i} {cur} {next} {l:e}");
                    }
                    cur = next;
                }
                MatchElement::SeriesCapacitor {
                    capacitance,
                    quality,
                    ref_freq,
                } => {
                    let c = capacitance.into_base();
                    let next = if is_last_series_target {
                        String::from("out")
                    } else {
                        node_idx += 1;
                        format!("n{node_idx}")
                    };
                    let _ = writeln!(out, "C{i} {cur} {next} {c:e}");
                    if let Some(q) = quality {
                        let r = q.into_base() / (crate::angular::angular(ref_freq).into_base() * c);
                        let _ = writeln!(out, "R{i} {cur} {next} {r:e}");
                    }
                    cur = next;
                }
                MatchElement::ShuntInductor {
                    inductance,
                    quality,
                    ref_freq,
                } => {
                    let l = inductance.into_base();
                    if let Some(q) = quality {
                        let r = crate::angular::angular(ref_freq).into_base() * l / q.into_base();
                        node_idx += 1;
                        let mid = format!("n{node_idx}");
                        let _ = writeln!(out, "R{i} {cur} {mid} {r:e}");
                        let _ = writeln!(out, "L{i} {mid} gnd {l:e}");
                    } else {
                        let _ = writeln!(out, "L{i} {cur} gnd {l:e}");
                    }
                }
                MatchElement::ShuntCapacitor {
                    capacitance,
                    quality,
                    ref_freq,
                } => {
                    let c = capacitance.into_base();
                    let _ = writeln!(out, "C{i} {cur} gnd {c:e}");
                    if let Some(q) = quality {
                        let r = q.into_base() / (crate::angular::angular(ref_freq).into_base() * c);
                        let _ = writeln!(out, "R{i} {cur} gnd {r:e}");
                    }
                }
                MatchElement::IdealTransformer { turns_ratio } => {
                    let next = if is_last_series_target {
                        String::from("out")
                    } else {
                        node_idx += 1;
                        format!("n{node_idx}")
                    };
                    // Ideal transformer V(cur,gnd) = n * V(next,gnd), I_in = I_out / n.
                    let _ = writeln!(out, "Vxf{i} {cur} xf{i} 0");
                    let _ = writeln!(out, "Exf{i} xf{i} gnd {next} gnd {turns_ratio:e}");
                    let _ = writeln!(out, "Fxf{i} gnd {next} Vxf{i} {turns_ratio:e}");
                    cur = next;
                }
            }
        }
        if cur != "out" {
            let _ = writeln!(out, "Vshort {cur} out 0");
        }
        let _ = writeln!(out, ".ends {name}");
        out
    }
}

/// Which side of an L-section carries the shunt element.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LPlacement {
    /// Series element on the source side, shunt element on the load side.
    ShuntLoad,
    /// Shunt element on the source side, series element on the load side.
    ShuntSource,
}

/// Stack-allocated collection of all valid analytical L-section conjugate match solutions
/// (up to 4 across both placements and both sign branches).
#[derive(Clone, Copy, Debug)]
pub struct LSolutions {
    networks: [Option<(LPlacement, MatchingNetwork<LMatch, BandPass, 2>)>; 4],
    count: usize,
}

impl LSolutions {
    /// Number of valid L-section solutions found (1..=4).
    #[must_use]
    pub const fn len(&self) -> usize {
        self.count
    }

    /// Whether no solutions were found.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.count == 0
    }

    /// Iterate over all valid `(LPlacement, MatchingNetwork)` solutions without allocation.
    pub fn iter(
        &self,
    ) -> impl Iterator<Item = (LPlacement, MatchingNetwork<LMatch, BandPass, 2>)> + '_ {
        self.networks.iter().take(self.count).flatten().copied()
    }
}

/// Synthesize all valid analytical L-section conjugate matches between `z_source` and
/// `z_load` at `f0`. Covers all four Smith-chart quadrants.
pub fn synthesize_l_all(
    z_source: Complex64,
    z_load: Complex64,
    f0: Frequency,
    quality: ComponentQuality,
) -> Result<LSolutions, MatchError> {
    check_freq(f0)?;
    check_z(z_source)?;
    check_z(z_load)?;
    quality.validate()?;

    let mut out = LSolutions {
        networks: [None; 4],
        count: 0,
    };

    // Normalize by the series resistance before comparing feasibility. Both
    // placements use q² = Rp / Rs - 1, independent of the impedance scale.
    for (placement, shunt, series) in [
        (LPlacement::ShuntLoad, z_load, z_source),
        (LPlacement::ShuntSource, z_source, z_load),
    ] {
        let x_over_r = shunt.im / shunt.re;
        let rp = shunt.im.mul_add(x_over_r, shunt.re);
        let q2 = rp / series.re - 1.0;
        if !q2.is_finite() || q2 < -8.0 * f64::EPSILON {
            continue;
        }
        let q = q2.max(0.0).sqrt();
        for signed_q in [q, -q].into_iter().take(if q == 0.0 { 1 } else { 2 }) {
            let x = signed_q.mul_add(series.re, -series.im);
            let b = (signed_q + x_over_r) / rp;
            let make = |quality| {
                let ser = MatchElement::from_series_reactance(x, f0, quality);
                let sh = MatchElement::from_shunt_susceptance(b, f0, quality);
                MatchingNetwork::new(match placement {
                    LPlacement::ShuntLoad => [ser, sh],
                    LPlacement::ShuntSource => [sh, ser],
                })
            };
            // Verify the lossless design before adding finite component loss.
            let residual = make(ComponentQuality::lossless())
                .evaluate(f0, z_source, z_load)
                .reflection
                .norm();
            if residual.is_finite() && residual <= 1e-9 {
                out.networks[out.count] = Some((placement, make(quality)));
                out.count += 1;
            }
        }
    }

    if out.count == 0 {
        return Err(MatchError::ForbiddenRegion);
    }
    Ok(out)
}

/// Synthesize L-section conjugate matches restricted to a specific [`LPlacement`].
///
/// Returns [`MatchError::ForbiddenRegion`] when the requested placement lies inside its
/// Smith-chart forbidden circle (`R_Lp < R_s` for `ShuntLoad`, `R_sp < R_L` for `ShuntSource`).
pub fn synthesize_l_placement(
    z_source: Complex64,
    z_load: Complex64,
    f0: Frequency,
    placement: LPlacement,
    quality: ComponentQuality,
) -> Result<LSolutions, MatchError> {
    let all = synthesize_l_all(z_source, z_load, f0, quality)?;
    let mut out = LSolutions {
        networks: [None; 4],
        count: 0,
    };
    for (p, net) in all.iter() {
        if p == placement {
            out.networks[out.count] = Some((p, net));
            out.count += 1;
        }
    }
    if out.count == 0 {
        Err(MatchError::ForbiddenRegion)
    } else {
        Ok(out)
    }
}

/// Synthesize a low-pass L-section (series inductor + shunt capacitor) matching `z_source`
/// to `z_load` at `f0`. Returns [`MatchError::ForbiddenRegion`] if no pure low-pass L-section exists.
pub fn synthesize_l_lowpass(
    z_source: Complex64,
    z_load: Complex64,
    f0: Frequency,
    quality: ComponentQuality,
) -> Result<MatchingNetwork<LMatch, LowPass, 2>, MatchError> {
    let all = synthesize_l_all(z_source, z_load, f0, quality)?;
    for (_, net) in all.iter() {
        let elems = *net.elements();
        let is_lp = elems.iter().all(|e| {
            matches!(
                e,
                MatchElement::SeriesInductor { .. }
                    | MatchElement::ShuntCapacitor { .. }
                    | MatchElement::Through
            )
        });
        if is_lp {
            return Ok(MatchingNetwork::new(elems));
        }
    }
    Err(MatchError::ForbiddenRegion)
}

/// Synthesize a high-pass L-section (series capacitor + shunt inductor) matching `z_source`
/// to `z_load` at `f0`. Returns [`MatchError::ForbiddenRegion`] if no pure high-pass L-section exists.
pub fn synthesize_l_highpass(
    z_source: Complex64,
    z_load: Complex64,
    f0: Frequency,
    quality: ComponentQuality,
) -> Result<MatchingNetwork<LMatch, HighPass, 2>, MatchError> {
    let all = synthesize_l_all(z_source, z_load, f0, quality)?;
    for (_, net) in all.iter() {
        let elems = *net.elements();
        let is_hp = elems.iter().all(|e| {
            matches!(
                e,
                MatchElement::SeriesCapacitor { .. }
                    | MatchElement::ShuntInductor { .. }
                    | MatchElement::Through
            )
        });
        if is_hp {
            return Ok(MatchingNetwork::new(elems));
        }
    }
    Err(MatchError::ForbiddenRegion)
}

/// Synthesize a low-pass Pi-section (shunt C - series L - shunt C) with specified loaded `q`
/// matching `z_source` to `z_load` at `f0`.
pub fn synthesize_pi_lowpass(
    z_source: Complex64,
    z_load: Complex64,
    f0: Frequency,
    q: Dimensionless,
    quality: ComponentQuality,
) -> Result<MatchingNetwork<PiMatch, LowPass, 3>, MatchError> {
    let elems = synthesize_pi_elements(z_source, z_load, f0, q, 1.0, quality)?;
    Ok(MatchingNetwork::new(elems))
}

/// Synthesize a high-pass Pi-section (shunt L - series C - shunt L) with specified loaded `q`
/// matching `z_source` to `z_load` at `f0`.
pub fn synthesize_pi_highpass(
    z_source: Complex64,
    z_load: Complex64,
    f0: Frequency,
    q: Dimensionless,
    quality: ComponentQuality,
) -> Result<MatchingNetwork<PiMatch, HighPass, 3>, MatchError> {
    let elems = synthesize_pi_elements(z_source, z_load, f0, q, -1.0, quality)?;
    Ok(MatchingNetwork::new(elems))
}

fn synthesize_pi_elements(
    z_source: Complex64,
    z_load: Complex64,
    f0: Frequency,
    q: Dimensionless,
    branch_sign: f64,
    quality: ComponentQuality,
) -> Result<[MatchElement; 3], MatchError> {
    check_freq(f0)?;
    check_z(z_source)?;
    check_z(z_load)?;
    quality.validate()?;

    let y_s = Complex64::new(1.0, 0.0) / z_source;
    let y_l = Complex64::new(1.0, 0.0) / z_load;
    let r_sp = 1.0 / y_s.re;
    let r_lp = 1.0 / y_l.re;
    let r_max = r_sp.max(r_lp);
    let r_min = r_sp.min(r_lp);
    let q_min = (r_max / r_min - 1.0).max(0.0).sqrt();
    let q_val = q.into_base();
    if !(q_val.is_finite() && q_val > q_min) {
        return Err(MatchError::InsufficientQ { minimum_q: q_min });
    }

    // Virtual resistance R_v < min(R_sp, R_lp).
    let r_v = r_max / (1.0 + q_val * q_val);
    let q_src = (r_sp / r_v - 1.0).max(0.0).sqrt();
    let q_load = (r_lp / r_v - 1.0).max(0.0).sqrt();

    // Source half: shunt B_sh1 on source + series X_ser1 to virtual R_v.
    let b_sh1 = branch_sign * q_src / r_sp - y_s.im;
    let x_ser1 = branch_sign * q_src * r_v;

    // Load half: series X_ser2 from virtual R_v + shunt B_sh2 on load.
    let b_sh2 = branch_sign * q_load / r_lp - y_l.im;
    let x_ser2 = branch_sign * q_load * r_v;

    let x_mid = x_ser1 + x_ser2;
    Ok([
        MatchElement::from_shunt_susceptance(b_sh1, f0, quality),
        MatchElement::from_series_reactance(x_mid, f0, quality),
        MatchElement::from_shunt_susceptance(b_sh2, f0, quality),
    ])
}

/// Synthesize a low-pass T-section (series L - shunt C - series L) with specified loaded `q`
/// matching `z_source` to `z_load` at `f0`.
pub fn synthesize_t_lowpass(
    z_source: Complex64,
    z_load: Complex64,
    f0: Frequency,
    q: Dimensionless,
    quality: ComponentQuality,
) -> Result<MatchingNetwork<TMatch, LowPass, 3>, MatchError> {
    let elems = synthesize_t_elements(z_source, z_load, f0, q, 1.0, quality)?;
    Ok(MatchingNetwork::new(elems))
}

/// Synthesize a high-pass T-section (series C - shunt L - series C) with specified loaded `q`
/// matching `z_source` to `z_load` at `f0`.
pub fn synthesize_t_highpass(
    z_source: Complex64,
    z_load: Complex64,
    f0: Frequency,
    q: Dimensionless,
    quality: ComponentQuality,
) -> Result<MatchingNetwork<TMatch, HighPass, 3>, MatchError> {
    let elems = synthesize_t_elements(z_source, z_load, f0, q, -1.0, quality)?;
    Ok(MatchingNetwork::new(elems))
}

fn synthesize_t_elements(
    z_source: Complex64,
    z_load: Complex64,
    f0: Frequency,
    q: Dimensionless,
    branch_sign: f64,
    quality: ComponentQuality,
) -> Result<[MatchElement; 3], MatchError> {
    check_freq(f0)?;
    check_z(z_source)?;
    check_z(z_load)?;
    quality.validate()?;

    let r_s = z_source.re;
    let r_l = z_load.re;
    let r_max = r_s.max(r_l);
    let r_min = r_s.min(r_l);
    let q_min = (r_max / r_min - 1.0).max(0.0).sqrt();
    let q_val = q.into_base();
    if !(q_val.is_finite() && q_val > q_min) {
        return Err(MatchError::InsufficientQ { minimum_q: q_min });
    }

    // Virtual resistance R_v > max(R_s, R_L).
    let r_v = r_min * (1.0 + q_val * q_val);
    let q_src = (r_v / r_s - 1.0).max(0.0).sqrt();
    let q_load = (r_v / r_l - 1.0).max(0.0).sqrt();

    let x_ser1 = branch_sign * q_src * r_s - z_source.im;
    let b_sh1 = branch_sign * q_src / r_v;

    let x_ser2 = branch_sign * q_load * r_l - z_load.im;
    let b_sh2 = branch_sign * q_load / r_v;

    let b_mid = b_sh1 + b_sh2;
    Ok([
        MatchElement::from_series_reactance(x_ser1, f0, quality),
        MatchElement::from_shunt_susceptance(b_mid, f0, quality),
        MatchElement::from_series_reactance(x_ser2, f0, quality),
    ])
}

/// Synthesize a single series tuning inductor `L = 1 / (ω_0^2 C_0)` that resonates out
/// a capacitive transducer load `C_0` at `f0`.
pub fn synthesize_series_inductor(
    c0: Capacitance,
    f0: Frequency,
    quality: ComponentQuality,
) -> Result<MatchingNetwork<SeriesInductor, LowPass, 1>, MatchError> {
    check_freq(f0)?;
    quality.validate()?;
    let c = c0.into_base();
    if !(c.is_finite() && c > 0.0) {
        return Err(MatchError::InvalidParameters);
    }
    let w0 = crate::angular::angular(f0).into_base();
    let l = 1.0 / (w0 * w0 * c);
    Ok(MatchingNetwork::new([MatchElement::SeriesInductor {
        inductance: Inductance::from_base(l),
        quality: quality.inductor_q,
        ref_freq: f0,
    }]))
}

/// Synthesize a single shunt tuning inductor `L = 1 / (ω_0^2 C_0)` that resonates out
/// a parallel capacitive transducer load `C_0` at `f0`.
pub fn synthesize_shunt_inductor(
    c0: Capacitance,
    f0: Frequency,
    quality: ComponentQuality,
) -> Result<MatchingNetwork<ShuntInductor, HighPass, 1>, MatchError> {
    check_freq(f0)?;
    quality.validate()?;
    let c = c0.into_base();
    if !(c.is_finite() && c > 0.0) {
        return Err(MatchError::InvalidParameters);
    }
    let w0 = crate::angular::angular(f0).into_base();
    let l = 1.0 / (w0 * w0 * c);
    Ok(MatchingNetwork::new([MatchElement::ShuntInductor {
        inductance: Inductance::from_base(l),
        quality: quality.inductor_q,
        ref_freq: f0,
    }]))
}

/// Synthesize a transformer + series reactive cancellation network matching real `r_source`
/// to arbitrary complex `z_load` at `f0`: `n = sqrt(R_s / R_L)` and `X_ser = -X_L`.
pub fn synthesize_transformer(
    r_source: ElectricalImpedance,
    z_load: Complex64,
    f0: Frequency,
    quality: ComponentQuality,
) -> Result<MatchingNetwork<Transformer, BandPass, 2>, MatchError> {
    check_freq(f0)?;
    check_z(z_load)?;
    quality.validate()?;
    let rs = r_source.into_base();
    if !(rs.is_finite() && rs > 0.0) {
        return Err(MatchError::InvalidImpedance);
    }
    let n = (rs / z_load.re).sqrt();
    let cancel = MatchElement::from_series_reactance(-z_load.im, f0, quality);
    Ok(MatchingNetwork::new([
        MatchElement::IdealTransformer { turns_ratio: n },
        cancel,
    ]))
}

/// Synthesize a broadband geometric multi-section low-pass ladder of `SECTIONS` L-sections
/// (`ELEMENTS = 2 * SECTIONS`) stepping through equal-Q intermediate resistances
/// `R_k = R_s (R_L / R_s)^(k / SECTIONS)` between real `r_source` and `r_load`.
///
/// The equal-Q geometric progression minimizes per-section loaded Q and maximizes
/// fractional bandwidth for a fixed number of sections.
pub fn synthesize_multi_section_lowpass<const SECTIONS: usize, const ELEMENTS: usize>(
    r_source: ElectricalImpedance,
    r_load: ElectricalImpedance,
    f0: Frequency,
    quality: ComponentQuality,
) -> Result<MatchingNetwork<MultiSection<SECTIONS>, LowPass, ELEMENTS>, MatchError> {
    const {
        assert!(
            SECTIONS >= 1 && ELEMENTS == 2 * SECTIONS,
            "ELEMENTS must equal 2 * SECTIONS with SECTIONS >= 1"
        );
    }
    check_freq(f0)?;
    quality.validate()?;
    let rs = r_source.into_base();
    let rl = r_load.into_base();
    if !(rs.is_finite() && rs > 0.0 && rl.is_finite() && rl > 0.0) {
        return Err(MatchError::InvalidImpedance);
    }

    let mut elems = [MatchElement::Through; ELEMENTS];
    let ratio = rl / rs;
    for k in 0..SECTIONS {
        let r_left = rs * ratio.powf(k as f64 / SECTIONS as f64);
        let r_right = rs * ratio.powf((k + 1) as f64 / SECTIONS as f64);
        let sec = synthesize_l_lowpass(
            Complex64::new(r_left, 0.0),
            Complex64::new(r_right, 0.0),
            f0,
            quality,
        )?;
        let [e0, e1] = *sec.elements();
        elems[2 * k] = e0;
        elems[2 * k + 1] = e1;
    }
    Ok(MatchingNetwork::new(elems))
}

/// Theoretical Bode–Fano broadband matching limit for a reactive load.
#[derive(Clone, Copy, Debug)]
pub struct BodeFanoBound {
    /// Integral limit `∫_0^∞ ln(1 / |Γ(ω)|) dω` in rad/s.
    pub integral_limit_rad_per_s: f64,
    /// Minimum achievable reflection magnitude `|Γ_min|` over the requested passband.
    pub min_reflection: Dimensionless,
    /// Maximum achievable uniform return loss `-20 log10 |Γ_min|` over the requested passband.
    pub max_return_loss: PowerLevel,
}

impl BodeFanoBound {
    /// Maximum achievable rectangular passband bandwidth `Δf_max` for a target uniform
    /// return loss `target_return_loss` (e.g. 10 dB or 20 dB).
    pub fn max_bandwidth(&self, target_return_loss: PowerLevel) -> Result<Frequency, MatchError> {
        let ln_inv_gamma = target_return_loss.into_natural_log() * 0.5;
        let bandwidth = self.integral_limit_rad_per_s / (2.0 * PI) / ln_inv_gamma;
        if bandwidth.is_finite() && bandwidth > 0.0 && ln_inv_gamma > 0.0 {
            Ok(Frequency::from_base(bandwidth))
        } else {
            Err(MatchError::InvalidParameters)
        }
    }

    fn from_integral(integral: f64, df: f64) -> Result<Self, MatchError> {
        let exponent = integral / (2.0 * PI) / df;
        if !exponent.is_finite() || exponent <= 0.0 {
            return Err(MatchError::InvalidParameters);
        }
        // Keep the log-domain answer independent of linear underflow.
        let max_return_loss =
            crate::AmplitudeLevel::from_unit::<crate::Neper>(exponent).square_law_power();
        if !max_return_loss.into_natural_log().is_finite() {
            return Err(MatchError::InvalidParameters);
        }
        Ok(Self {
            integral_limit_rad_per_s: integral,
            min_reflection: Dimensionless::from_base((-exponent).exp()),
            max_return_loss,
        })
    }
}

/// Compute the Bode–Fano matching bound for a parallel-RC load (`R || C`, e.g. transducer
/// clamped capacitance `C_0` with radiation resistance `R`) over bandwidth `bandwidth`:
/// `∫ ln(1/|Γ|) dω <= π / (R C)`.
pub fn bode_fano_parallel_rc(
    resistance: ElectricalImpedance,
    capacitance: Capacitance,
    bandwidth: Frequency,
) -> Result<BodeFanoBound, MatchError> {
    let r = resistance.into_base();
    let c = capacitance.into_base();
    let df = bandwidth.into_base();
    if !(r.is_finite() && r > 0.0 && c.is_finite() && c > 0.0 && df.is_finite() && df > 0.0) {
        return Err(MatchError::InvalidParameters);
    }
    let integral = PI / (r * c);
    BodeFanoBound::from_integral(integral, df)
}

/// Compute the Bode–Fano matching bound for a series-RLC load (e.g. a BVD motional branch
/// with resistance `R` and inductance `L`) over bandwidth `bandwidth`:
/// `∫ ln(1/|Γ|) dω <= π R / L`.
pub fn bode_fano_series_rlc(
    resistance: ElectricalImpedance,
    inductance: Inductance,
    bandwidth: Frequency,
) -> Result<BodeFanoBound, MatchError> {
    let r = resistance.into_base();
    let l = inductance.into_base();
    let df = bandwidth.into_base();
    if !(r.is_finite() && r > 0.0 && l.is_finite() && l > 0.0 && df.is_finite() && df > 0.0) {
        return Err(MatchError::InvalidParameters);
    }
    let integral = PI * r / l;
    BodeFanoBound::from_integral(integral, df)
}

/// Transform a transducer load impedance `z_load` through a [`Line`] at `frequency`
/// using the line's exact two-port S-parameters, returning the cable-input impedance
/// ready for co-matching synthesis.
pub fn line_transformed_impedance(
    line: &Line,
    frequency: Frequency,
    z_load: Complex64,
) -> Result<Complex64, MatchError> {
    check_freq(frequency)?;
    check_z(z_load)?;
    let r0 = ElectricalImpedance::from_base(50.0);
    let two_port = line.at(frequency, r0).ok_or(MatchError::CableEvaluation)?;
    let r0_c = Complex64::new(50.0, 0.0);
    let gamma_l = (z_load - r0_c) / (z_load + r0_c);
    let gamma_in = two_port
        .terminated(gamma_l)
        .ok_or(MatchError::CableEvaluation)?;
    let one = Complex64::new(1.0, 0.0);
    let z_in = r0_c * ((one + gamma_in) / (one - gamma_in));
    if z_in.re.is_finite() && z_in.im.is_finite() {
        Ok(z_in)
    } else {
        Err(MatchError::CableEvaluation)
    }
}

/// Transform a transducer load impedance `z_load` through a [`CoaxCable`] of `length`
/// at `frequency`, returning the cable-input impedance for co-matching synthesis.
pub fn coax_transformed_impedance(
    cable: &CoaxCable,
    length: Length,
    frequency: Frequency,
    z_load: Complex64,
) -> Result<Complex64, MatchError> {
    check_freq(frequency)?;
    check_z(z_load)?;
    let r0 = ElectricalImpedance::from_base(50.0);
    let two_port = cable
        .at(length, frequency, r0)
        .ok_or(MatchError::CableEvaluation)?;
    let r0_c = Complex64::new(50.0, 0.0);
    let gamma_l = (z_load - r0_c) / (z_load + r0_c);
    let gamma_in = two_port
        .terminated(gamma_l)
        .ok_or(MatchError::CableEvaluation)?;
    let one = Complex64::new(1.0, 0.0);
    let z_in = r0_c * ((one + gamma_in) / (one - gamma_in));
    if z_in.re.is_finite() && z_in.im.is_finite() {
        Ok(z_in)
    } else {
        Err(MatchError::CableEvaluation)
    }
}

/// Selected state and performance of an [`AdaptiveBank`].
#[derive(Clone, Copy, Debug)]
pub struct AdaptiveSelection {
    /// Index of the selected bank state in `0..STATES`.
    pub state_index: usize,
    /// Worst-case (or single-corner) reflection magnitude `|Γ_in|`.
    pub worst_reflection: Dimensionless,
    /// Worst-case return loss `-20 log10 |Γ_in|`.
    pub worst_return_loss: PowerLevel,
    /// Worst-case transducer power gain `G_T`.
    pub min_transducer_gain: Dimensionless,
}

/// Stack-allocated adaptive matching bank (switched capacitor/inductor states or varactor
/// bias points) holding `STATES` candidate [`MatchingNetwork`] states.
///
/// State selection across operating corners performs zero heap allocations.
#[derive(Clone, Copy, Debug)]
pub struct AdaptiveBank<Topology, Branch, const N: usize, const STATES: usize> {
    states: [MatchingNetwork<Topology, Branch, N>; STATES],
}

impl<Topology, Branch, const N: usize, const STATES: usize>
    AdaptiveBank<Topology, Branch, N, STATES>
{
    /// Construct an adaptive bank from `STATES` candidate networks.
    pub fn new(states: [MatchingNetwork<Topology, Branch, N>; STATES]) -> Result<Self, MatchError> {
        if STATES == 0 {
            return Err(MatchError::EmptyBank);
        }
        for state in &states {
            for element in state.elements() {
                element.validate()?;
            }
        }
        Ok(Self { states })
    }

    /// Borrow all bank states.
    #[must_use]
    pub const fn states(&self) -> &[MatchingNetwork<Topology, Branch, N>; STATES] {
        &self.states
    }

    /// Minimize reflection for one valid passive operating point.
    pub fn select_best(
        &self,
        frequency: Frequency,
        z_source: Complex64,
        z_load: Complex64,
    ) -> Result<AdaptiveSelection, MatchError> {
        self.select_robust(&[(frequency, z_source, z_load)])
    }

    /// Minimize worst-case reflection, rejecting invalid measurements before
    /// ranking. A state must evaluate successfully at every corner to qualify.
    pub fn select_robust(
        &self,
        corners: &[(Frequency, Complex64, Complex64)],
    ) -> Result<AdaptiveSelection, MatchError> {
        if corners.is_empty() {
            return Err(MatchError::EmptyBank);
        }
        for &(f, zs, zl) in corners {
            check_freq(f)?;
            check_z(zs)?;
            check_z(zl)?;
        }
        let mut best = None;
        'state: for (idx, net) in self.states.iter().enumerate() {
            let mut worst = 0.0_f64;
            let mut gain = f64::INFINITY;
            for &(f, zs, zl) in corners {
                let pt = net.evaluate(f, zs, zl);
                if !pt.valid_passive() {
                    continue 'state;
                }
                worst = worst.max(pt.reflection.norm());
                gain = gain.min(pt.transducer_power_gain.into_base());
            }
            if best
                .as_ref()
                .is_none_or(|p: &AdaptiveSelection| worst < p.worst_reflection.into_base())
            {
                best = Some(AdaptiveSelection {
                    state_index: idx,
                    worst_reflection: Dimensionless::from_base(worst),
                    worst_return_loss: PowerLevel::from_unit::<Decibel>(-20.0 * worst.log10()),
                    min_transducer_gain: Dimensionless::from_base(gain),
                });
            }
        }
        best.ok_or(MatchError::InvalidParameters)
    }
}

impl MatchPoint {
    fn valid_passive(&self) -> bool {
        let gain = self.transducer_power_gain.into_base();
        let gamma = self.reflection.norm();
        self.input_impedance.re.is_finite()
            && self.input_impedance.re >= 0.0
            && self.input_impedance.im.is_finite()
            && gamma.is_finite()
            && gain.is_finite()
            && gain >= 0.0
            && gamma * gamma + gain <= 1.0 + 1e-10
    }
}

/// Build an adaptive switched-capacitor / varactor L-section bank with a fixed series
/// inductor and `STATES` linearly spaced shunt capacitor values in `[c_min, c_max]`.
pub fn varactor_l_bank<const STATES: usize>(
    series_inductance: Inductance,
    c_min: Capacitance,
    c_max: Capacitance,
    f0: Frequency,
    quality: ComponentQuality,
) -> Result<AdaptiveBank<LMatch, LowPass, 2, STATES>, MatchError> {
    check_freq(f0)?;
    quality.validate()?;
    let l = series_inductance.into_base();
    let c0 = c_min.into_base();
    let c1 = c_max.into_base();
    if !(STATES >= 1
        && l.is_finite()
        && l > 0.0
        && c0.is_finite()
        && c0 > 0.0
        && c1.is_finite()
        && c1 >= c0)
    {
        return Err(MatchError::InvalidParameters);
    }
    let dummy = MatchingNetwork::new([MatchElement::Through, MatchElement::Through]);
    let mut states = [dummy; STATES];
    for (i, slot) in states.iter_mut().enumerate() {
        let frac = if STATES > 1 {
            i as f64 / (STATES - 1) as f64
        } else {
            0.0
        };
        let c = c0 + frac * (c1 - c0);
        *slot = MatchingNetwork::new([
            MatchElement::SeriesInductor {
                inductance: series_inductance,
                quality: quality.inductor_q,
                ref_freq: f0,
            },
            MatchElement::ShuntCapacitor {
                capacitance: Capacitance::from_base(c),
                quality: quality.capacitor_q,
                ref_freq: f0,
            },
        ]);
    }
    AdaptiveBank::new(states)
}

fn check_freq(f: Frequency) -> Result<f64, MatchError> {
    let hz = f.into_base();
    if hz.is_finite() && hz > 0.0 {
        Ok(hz)
    } else {
        Err(MatchError::InvalidFrequency)
    }
}

fn check_z(z: Complex64) -> Result<(), MatchError> {
    if z.re.is_finite() && z.im.is_finite() && z.re > 0.0 {
        Ok(())
    } else {
        Err(MatchError::InvalidImpedance)
    }
}
