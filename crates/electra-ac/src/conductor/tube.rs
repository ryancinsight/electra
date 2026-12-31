use super::{ConductorError, ImpedancePerLength, Metal, diffusion, wire::finite};
use crate::{Complex64, Frequency, Length};
use core::f64::consts::PI;

/// Straight tubular conductor, such as the solid shield of a coaxial line.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tube {
    inner: Length,
    wall: Length,
    metal: Metal,
}

impl Tube {
    /// Tube with a positive inner radius and wall thickness.
    pub fn new(inner: Length, wall: Length, metal: Metal) -> Result<Self, ConductorError> {
        if [inner, wall]
            .iter()
            .any(|r| !r.as_base().is_finite() || r.into_base() <= 0.)
        {
            return Err(ConductorError::Radius);
        }
        Ok(Self { inner, wall, metal })
    }

    /// Radius of the bore.
    pub fn inner(self) -> Length {
        self.inner
    }

    /// Wall thickness.
    pub fn wall(self) -> Length {
        self.wall
    }

    /// Internal impedance per length for a current that returns inside the bore, as
    /// in the outer conductor of a coaxial line.
    pub fn inner_impedance(
        self,
        frequency: Frequency,
    ) -> Result<ImpedancePerLength<Complex64>, ConductorError> {
        self.impedance(frequency, false)
    }

    /// Internal impedance per length for a current that returns outside the tube, as
    /// in a hollow wire.
    pub fn outer_impedance(
        self,
        frequency: Frequency,
    ) -> Result<ImpedancePerLength<Complex64>, ConductorError> {
        self.impedance(frequency, true)
    }

    /// `u / (2 pi sigma g)` at the surface that faces the return current.
    fn impedance(
        self,
        frequency: Frequency,
        outside: bool,
    ) -> Result<ImpedancePerLength<Complex64>, ConductorError> {
        let depth = self.metal.skin_depth(frequency)?.into_base();
        let (b, w) = (self.inner.into_base(), self.wall.into_base());
        let z = if frequency.into_base() == 0. {
            let sigma = self.metal.conductivity.into_base();
            Complex64::from((PI * sigma * w * (2. * b + w)).recip())
        } else {
            let (bore, wall) = (b / depth, w / depth);
            if !bore.is_finite() || !wall.is_finite() {
                return Err(ConductorError::DynamicRange);
            }
            let (u, g_over_r, r_ref) = diffusion::march(bore, wall, outside);
            // sigma delta^2 = 1 / (pi f mu), and g = g_over_r * r_ref.
            (u / g_over_r)
                * (0.5 * self.metal.permeability.into_base() * (frequency.into_base() / r_ref))
        };
        finite(z).map(ImpedancePerLength::from_base)
    }
}
