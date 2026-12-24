use super::{Winding, WindingError, finite, lengths};
use crate::{
    Complex64, ElectricalImpedance, Frequency, Length,
    conductor::{ConductorError, Metal, diffusion},
};
use aequitas::systems::si::constants::VACUUM_PERMEABILITY;
use std::f64::consts::TAU;

/// Geometry of a [`FoilWinding`].
#[derive(Clone, Copy, Debug)]
pub struct FoilSpec {
    /// Number of layers, each one turn of foil.
    pub layers: u32,
    /// Mean length of one turn.
    pub turn_length: Length,
    /// Breadth of the foil and of the window.
    pub breadth: Length,
    /// Thickness of the metal.
    pub thickness: Length,
    /// Distance between the centres of neighbouring layers.
    pub layer_pitch: Length,
}

/// Series-connected foils over the full breadth of the window.
///
/// Layer `m` lies between the fields `(m - 1) I / b` and `m I / b`. With
/// `x = (1 + j) t / delta` its impedance is
/// `R [x coth x + 2 m (m - 1) x tanh(x/2)]`, where `R` is its DC resistance.
#[derive(Clone, Copy, Debug)]
pub struct FoilWinding {
    metal: Metal,
    thickness: f64,
    /// DC resistance of one layer.
    layer: f64,
    layers: f64,
    /// Inductance of the space between the foils.
    space: f64,
}

impl FoilWinding {
    /// Check the geometry and prepare the values that do not depend on frequency.
    /// The metal must be nonmagnetic, because foils carry the field of the window.
    pub fn new(metal: Metal, spec: FoilSpec) -> Result<Self, WindingError> {
        let [length, breadth, thickness, pitch] = lengths([
            spec.turn_length,
            spec.breadth,
            spec.thickness,
            spec.layer_pitch,
        ])?;
        if spec.layers == 0 {
            return Err(WindingError::Layout);
        }
        if pitch < thickness {
            return Err(WindingError::Overlap);
        }
        let layers = f64::from(spec.layers);
        let mu0 = VACUUM_PERMEABILITY.into_base();
        Ok(Self {
            metal,
            thickness,
            layer: length / (metal.conductivity().into_base() * thickness * breadth),
            layers,
            // Sum of m^2 over the gaps, the last one counted by half.
            space: mu0 * length / breadth
                * (pitch - thickness)
                * layers
                * (layers * layers / 3. + 1. / 6.),
        })
    }
}

impl Winding for FoilWinding {
    fn impedance(
        &self,
        frequency: Frequency,
    ) -> Result<ElectricalImpedance<Complex64>, WindingError> {
        let depth = self.thickness / self.metal.skin_depth(frequency)?.into_base();
        if !depth.is_finite() {
            return Err(ConductorError::DynamicRange.into());
        }
        let [own, crossed] = diffusion::slab(depth);
        // Sum of 2 m (m - 1) over the layers.
        let weight = self.layers * (self.layers * self.layers - 1.) * (2. / 3.);
        let z = (own * self.layers + crossed * weight) * self.layer;
        let reactance = TAU * frequency.into_base() * self.space;
        finite(Complex64::new(z.re, z.im + reactance))
    }
}
