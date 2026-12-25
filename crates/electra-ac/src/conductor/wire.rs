use super::{ConductorError, ImpedancePerLength, Metal, TransverseImpedance, diffusion};
use crate::{Complex64, Frequency, Length};
use aequitas::systems::si::constants::VACUUM_PERMEABILITY;
use core::f64::consts::{PI, TAU};

/// Straight solid wire of circular cross section.
///
/// ```
/// use electra_ac::{Frequency, Length, conductor::{Metal, RoundWire}};
/// use aequitas::systems::si::quantities::ElectricalConductivity;
/// let copper = Metal::new(ElectricalConductivity::from_base(5.8e7))?;
/// let wire = RoundWire::new(Length::from_base(0.5e-3), copper)?;
/// let dc = wire.impedance(Frequency::from_base(0.))?.into_base().re;
/// let rf = wire.impedance(Frequency::from_base(1e6))?.into_base().re;
/// // At 1 MHz the current flows in a layer 66 um deep.
/// assert!((rf / dc - 4.045).abs() < 1e-3);
/// # Ok::<(), electra_ac::conductor::ConductorError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RoundWire {
    radius: Length,
    metal: Metal,
}

impl RoundWire {
    /// Wire with a finite positive radius.
    pub fn new(radius: Length, metal: Metal) -> Result<Self, ConductorError> {
        let a = radius.into_base();
        if !(a.is_finite() && a > 0.) {
            return Err(ConductorError::Radius);
        }
        Ok(Self { radius, metal })
    }

    /// Radius of the metal.
    pub fn radius(self) -> Length {
        self.radius
    }

    /// Wire material.
    pub fn metal(self) -> Metal {
        self.metal
    }

    /// Rise of the internal impedance above the DC resistance, relative to it.
    fn rise(self, frequency: Frequency) -> Result<Complex64, ConductorError> {
        let depth = self.radius.into_base() / self.metal.skin_depth(frequency)?.into_base();
        if depth.is_finite() {
            Ok(diffusion::rise(depth))
        } else {
            Err(ConductorError::DynamicRange)
        }
    }

    /// Internal impedance per length: resistance and reactance of the field inside
    /// the wire, for a current that returns symmetrically or far away. At DC it is
    /// the resistance alone.
    pub fn impedance(
        self,
        frequency: Frequency,
    ) -> Result<ImpedancePerLength<Complex64>, ConductorError> {
        let z = self.internal(self.rise(frequency)?);
        finite(z).map(ImpedancePerLength::from_base)
    }

    /// Internal impedance in ohm/m from its relative rise above DC.
    pub(crate) fn internal(self, rise: Complex64) -> Complex64 {
        let a = self.radius.into_base();
        (rise + 1.) * (PI * a * a * self.metal.conductivity.into_base()).recip()
    }

    /// Series impedance per length that the wire adds to the winding or line whose
    /// uniform magnetic field crosses it at a right angle, times `(I / H)^2`.
    ///
    /// With an RMS field `H`, the real part times `H^2` is the eddy-current loss per
    /// length. The imaginary part is the change of reactance, negative where the
    /// eddy currents expel the field. The wire lies in a nonmagnetic medium.
    pub fn transverse(
        self,
        frequency: Frequency,
    ) -> Result<TransverseImpedance<Complex64>, ConductorError> {
        let mu0 = VACUUM_PERMEABILITY.into_base();
        let dipole = self.dipole(frequency)?;
        let a = self.radius.into_base();
        let scale = TAU * frequency.into_base() * mu0 * TAU * a * a;
        finite(Complex64::new(-dipole.im, dipole.re) * scale).map(TransverseImpedance::from_base)
    }

    /// Magnetic moment of the wire over twice its area and the transverse field.
    pub(crate) fn dipole(self, frequency: Frequency) -> Result<Complex64, ConductorError> {
        let relative = self.metal.permeability.into_base() / VACUUM_PERMEABILITY.into_base();
        Ok(-response(self.rise(frequency)?, 1., relative))
    }
}

/// Part of a field of angular order `n` that a round wire expels,
/// `(t - n (mu - 1)) / (t + n (mu + 1))` with `t = 2 tail` from
/// [`tails`](diffusion::tails) and the relative permeability `mu`. It tends to one at
/// great depth, where the split form keeps the small difference that carries the loss.
pub(crate) fn response(tail: Complex64, n: f64, relative: f64) -> Complex64 {
    let t = tail * 2.;
    let sum = t + n * (relative + 1.);
    if t.re > n * (relative + 1.) {
        -(Complex64::from(2. * n * relative) / sum) + 1.
    } else {
        (t - n * (relative - 1.)) / sum
    }
}

pub(super) fn finite(z: Complex64) -> Result<Complex64, ConductorError> {
    if z.is_finite() {
        Ok(z)
    } else {
        Err(ConductorError::DynamicRange)
    }
}
