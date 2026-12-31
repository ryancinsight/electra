//! Piezoelectric plate or bar that vibrates through its thickness.
//!
//! The one-dimensional equations of a poled layer between two acoustic loads
//! give an exact electrical impedance (the Mason or KLM model). With the
//! thickness `t`, the sound speed `v` at constant charge, the coupling `k` and the
//! clamped capacitance `C0 = eps A / t` it is
//!
//! ```text
//! Z = [1 + j k^2/theta (j (z1 + z2) sin theta - 2 (1 - cos theta))
//!          / ((z1 + z2) cos theta + j (1 + z1 z2) sin theta)] / (j w C0)
//! ```
//!
//! with `theta = w t / v` and the loads `z1`, `z2` relative to the plate. The
//! free, lossless plate is a Butterworth–Van Dyke circuit with infinitely many
//! modes. [`Plate::bvd`] returns the first of them in closed form, with the
//! radiation into the loads as motional resistance.
//!
//! One set of constants covers one shape. A plate much wider than thick uses
//! `k_t`, the stiffened thickness speed and the clamped permittivity. A tall
//! thin pillar uses `k_33` and the speed of the length mode. An element about as
//! wide as thick couples both and needs a measured or finite-element impedance.
//!
//! References: R. S. C. Cobbold, *Foundations of Biomedical Ultrasound* (2007),
//! chapter 6; G. S. Kino, *Acoustic Waves* (1987), section 1.4.
use super::{BvdLoad, MotionalBranch};
use crate::{
    Capacitance, Complex64, Dimensionless, ElectricalImpedance, Frequency, Length, Permittivity,
    PortImpedance, pdn::BankError,
};
use aequitas::systems::si::quantities::{
    AcousticImpedance, Area, MassDensity, PressurePerElectricCurrent, Velocity,
};
use std::f64::consts::FRAC_PI_2;

/// Geometry and material of a [`Plate`].
#[derive(Clone, Copy, Debug)]
pub struct PlateSpec {
    /// Electrode area.
    pub area: Area,
    /// Distance between the electrodes.
    pub thickness: Length,
    /// Mass density.
    pub density: MassDensity,
    /// Sound speed along the thickness at constant charge (stiffened).
    pub velocity: Velocity,
    /// Permittivity along the thickness at constant strain.
    pub permittivity: Permittivity,
    /// Electromechanical coupling factor of the mode, between zero and one.
    pub coupling: Dimensionless,
    /// Mechanical quality factor of the material: the stiffness at constant charge
    /// is `c (1 + j / quality)`.
    pub quality: Dimensionless,
}

/// Invalid plate, load or frequency.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlateError {
    /// A dimension or material constant is not positive and finite.
    Material,
    /// The coupling factor is not strictly between zero and one.
    Coupling,
    /// An acoustic load is negative or not finite.
    Load,
    /// The impedance of the resulting circuit is out of range.
    Port(BankError),
}
impl From<BankError> for PlateError {
    fn from(error: BankError) -> Self {
        Self::Port(error)
    }
}
impl std::fmt::Display for PlateError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Material => "plate dimensions and constants must be finite and positive",
            Self::Coupling => "coupling factor must lie between zero and one",
            Self::Load => "acoustic load must be finite and nonnegative",
            Self::Port(error) => return error.fmt(f),
        })
    }
}
impl std::error::Error for PlateError {}

/// Acoustic impedances of the media on both faces. The default is a free plate.
#[derive(Clone, Copy, Debug, Default)]
pub struct Faces {
    /// Medium that receives the useful wave.
    pub front: AcousticImpedance,
    /// Backing.
    pub back: AcousticImpedance,
}
impl Faces {
    fn check(self) -> Result<[f64; 2], PlateError> {
        let z = [self.front.into_base(), self.back.into_base()];
        if z.iter().all(|z| z.is_finite() && *z >= 0.) {
            Ok(z)
        } else {
            Err(PlateError::Load)
        }
    }
}

/// One mode of a plate between its loads.
#[derive(Clone, Copy, Debug)]
pub struct PlateMode {
    /// Motional branch. Its resistance holds the radiation and the material loss.
    pub branch: MotionalBranch,
    /// Part of the motional power that enters the front medium.
    pub front_share: Dimensionless,
    /// Pressure amplitude at the front face per ampere of motional current.
    pub front_pressure: PressurePerElectricCurrent,
}

/// Piezoelectric layer with one-dimensional thickness vibration.
///
/// ```
/// use electra_ac::{Dimensionless, Frequency, Length, Permittivity, PortImpedance};
/// use electra_ac::piezo::{Faces, Plate, PlateSpec};
/// use aequitas::systems::si::quantities::{AcousticImpedance, Area, MassDensity, Velocity};
/// let plate = Plate::new(PlateSpec {
///     area: Area::from_base(1e-4),
///     thickness: Length::from_base(1e-3),
///     density: MassDensity::from_base(7750.),
///     velocity: Velocity::from_base(4350.),
///     permittivity: Permittivity::from_base(7.35e-9),
///     coupling: Dimensionless::from_base(0.49),
///     quality: Dimensionless::from_base(75.),
/// })?;
/// let water = Faces { front: AcousticImpedance::from_base(1.48e6), ..Faces::default() };
/// let element = plate.bvd::<2>(water)?;
/// let f = plate.series_resonance(0);
/// let (PortImpedance::Finite(exact), PortImpedance::Finite(circuit)) =
///     (plate.impedance(f, water)?, element.at(f)?) else { panic!() };
/// let miss = exact.into_base() - circuit.into_base();
/// assert!(miss.re.hypot(miss.im) < 0.02 * circuit.into_base().re);
/// # Ok::<(), electra_ac::piezo::PlateError>(())
/// ```
#[derive(Clone, Copy, Debug)]
pub struct Plate(PlateSpec);

impl Plate {
    /// Check the geometry and material.
    pub fn new(spec: PlateSpec) -> Result<Self, PlateError> {
        let values = [
            spec.area.into_base(),
            spec.thickness.into_base(),
            spec.density.into_base(),
            spec.velocity.into_base(),
            spec.permittivity.into_base(),
            spec.quality.into_base(),
        ];
        if !values.iter().all(|v| v.is_finite() && *v > 0.) {
            return Err(PlateError::Material);
        }
        let k = spec.coupling.into_base();
        if !(k > 0. && k < 1.) {
            return Err(PlateError::Coupling);
        }
        Ok(Self(spec))
    }

    /// Geometry and material.
    pub fn spec(&self) -> &PlateSpec {
        &self.0
    }

    /// Clamped capacitance `eps A / t`.
    pub fn clamped(&self) -> Capacitance {
        (self.0.permittivity * self.0.area) / self.0.thickness
    }

    /// Characteristic acoustic impedance of the material.
    pub fn acoustic_impedance(&self) -> AcousticImpedance {
        AcousticImpedance::from_base(self.0.density.into_base() * self.0.velocity.into_base())
    }

    /// Lowest parallel resonance of the free plate, `v / (2 t)`.
    pub fn parallel_resonance(&self) -> Frequency {
        (self.0.velocity / self.0.thickness) * 0.5
    }

    /// Series resonance of mode `index` of the free plate. The modes are the odd
    /// harmonics, so index 1 lies near three times the lowest one.
    pub fn series_resonance(&self, index: u32) -> Frequency {
        self.parallel_resonance() * (self.phase(index) / FRAC_PI_2)
    }

    /// Half the phase across the plate at a series resonance: `tan X = X / k^2`.
    fn phase(&self, index: u32) -> f64 {
        let k2 = self.0.coupling.into_base().powi(2);
        // X = n pi/2 - y with n odd: tan y = k^2 / X on (0, pi/2).
        let top = (2. * f64::from(index) + 1.) * FRAC_PI_2;
        let (mut low, mut high) = (0., FRAC_PI_2);
        for _ in 0..64 {
            let y = 0.5 * (low + high);
            if (top - y) * y.sin() < k2 * y.cos() {
                low = y;
            } else {
                high = y;
            }
        }
        top - 0.5 * (low + high)
    }

    /// Exact electrical impedance between the acoustic loads, with the material
    /// loss as a complex stiffness. It covers every mode and any load.
    pub fn impedance(
        &self,
        frequency: Frequency,
        faces: Faces,
    ) -> Result<PortImpedance, PlateError> {
        let loads = faces.check()?;
        let hz = frequency.into_base();
        if !(hz.is_finite() && hz >= 0.) {
            return Err(BankError::Frequency.into());
        }
        if hz == 0. {
            return Ok(PortImpedance::Open);
        }
        let real = |v: f64| Complex64::new(v, 0.);
        let j = Complex64::new(0., 1.);
        // Stiffness c (1 + j/Q): the speed takes its root, k^2 its inverse.
        let slope = Complex64::new(1., self.0.quality.into_base().recip());
        let size = slope.re.hypot(slope.im);
        let root = Complex64::new(
            (0.5 * (size + slope.re)).sqrt(),
            slope.im / (2. * (size + slope.re)).sqrt(),
        );
        let theta = real(
            crate::angular::angular(frequency).into_base()
                * (self.0.thickness.into_base() / self.0.velocity.into_base()),
        ) / root;
        // Half angles keep 1 - cos(theta) at low frequency. Dividing both sin(half) and
        // cos(half) by cosh(half.im) cancels identically from the homogeneous degree-2
        // ratio `sin * up / down`, avoiding cosh/sinh overflow at high lossy overtones.
        let half = theta * 0.5;
        let th = half.im.tanh();
        let (sin_re, cos_re) = half.re.sin_cos();
        let sin = Complex64::new(sin_re, cos_re * th);
        let cos = Complex64::new(cos_re, -sin_re * th);
        let own = real(self.acoustic_impedance().into_base()) * root;
        let [z1, z2] = loads.map(|z| real(z) / own);
        let k2 = real(self.0.coupling.into_base().powi(2)) / slope;
        let up = j * (z1 + z2) * cos - sin * 2.;
        let down = (z1 + z2) * (cos * cos - sin * sin) + j * (real(1.) + z1 * z2) * sin * cos * 2.;
        let susceptance =
            j * real(crate::angular::angular(frequency).into_base() * self.clamped().into_base());
        let z = (real(1.) + j * k2 * (sin / half) * up / down) / susceptance;
        if z.re.is_finite() && z.im.is_finite() {
            Ok(PortImpedance::Finite(ElectricalImpedance::from_base(z)))
        } else {
            Err(BankError::DynamicRange.into())
        }
    }

    /// Mode `index` with the loads as a small disturbance of the free plate.
    ///
    /// The resonance and compliance are those of the free plate. The quality
    /// factor is the energy of the mode over the power that leaves through each
    /// face, plus the material loss. This holds while the loads are much softer
    /// than the plate, such as water or tissue on ceramic. Check a heavy backing
    /// against [`Self::impedance`].
    pub fn mode(&self, index: u32, faces: Faces) -> Result<PlateMode, PlateError> {
        let loads = faces.check()?;
        let x = self.phase(index);
        let k2 = self.0.coupling.into_base().powi(2);
        let own = self.acoustic_impedance().into_base();
        let c = 2. * k2 * self.clamped().into_base() / (x * x - k2 * (1. - k2));
        // Loss of one face over the kinetic energy: Z sin^2 X / (X Zp (1 - s)).
        let s = (2. * x).sin() / (2. * x);
        let [front, back] = loads.map(|z| z * x.sin().powi(2) / (x * own * (1. - s)));
        // The strain energy at constant charge, which carries the material loss, is
        // larger than the energy of the mode by what the shorted electrodes give back.
        let material = (1. + s) / (1. - s) / self.0.quality.into_base();
        let loss = front + back + material;
        let branch = MotionalBranch::resonant(
            Capacitance::from_base(c),
            self.series_resonance(index),
            loss.recip(),
        )?;
        let share = front / loss;
        // Both powers agree: I^2 R share = p^2 A / Z.
        let radiated = branch.resistance.into_base() * share;
        let pressure = (radiated * loads[0] / self.0.area.into_base()).sqrt();
        Ok(PlateMode {
            branch,
            front_share: Dimensionless::from_base(share),
            front_pressure: PressurePerElectricCurrent::from_base(pressure),
        })
    }

    /// Butterworth–Van Dyke element with the first `MODES` modes, see [`Self::mode`].
    ///
    /// The higher modes stay below resonance and act as capacitance, so their
    /// compliances join the clamped capacitance. The low-frequency capacitance is
    /// then exactly `C0 / (1 - k^2)`.
    pub fn bvd<const MODES: usize>(&self, faces: Faces) -> Result<BvdLoad<MODES>, PlateError> {
        let mut modes = [MotionalBranch::default(); MODES];
        let k2 = self.0.coupling.into_base().powi(2);
        let mut rest = self.clamped().into_base() / (1. - k2);
        for (slot, index) in modes.iter_mut().zip(0..) {
            *slot = self.mode(index, faces)?.branch;
            rest -= slot.capacitance.into_base();
        }
        Ok(BvdLoad::with_modes(Capacitance::from_base(rest), modes)?)
    }
}
