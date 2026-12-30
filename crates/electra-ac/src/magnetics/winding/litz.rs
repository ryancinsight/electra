use super::{Winding, WindingError, finite, lengths};
use crate::{Complex64, ElectricalImpedance, Frequency, Length, conductor::RoundWire};
use aequitas::systems::si::constants::VACUUM_PERMEABILITY;
use std::f64::consts::PI;

/// Arrangement of a [`LitzWinding`].
#[derive(Clone, Copy, Debug)]
pub struct LitzSpec {
    /// Strands in one turn.
    pub strands: u32,
    /// Turns of the winding.
    pub turns: u32,
    /// Mean length of a strand in one turn, with the lay of the twist.
    pub turn_length: Length,
    /// Breadth of the window along the layers.
    pub breadth: Length,
    /// Height of the winding across the layers.
    pub height: Length,
}

/// Series-connected turns of fully transposed thin strands.
///
/// The strands fill the winding area evenly and each carries the same current. The
/// field rises linearly over the height, and every strand sees the local field of a
/// regular array: `H / (1 - f m)` for the fill factor `f` and the relative dipole
/// `m` of a strand. Against the exact solution for twelve layers of strands with
/// fill factors up to 0.65, the resistance is within 0.3 % for a square and 3 % for a
/// staggered array while a strand is thinner than three skin depths. Without the
/// local field it would be up to 43 % too high.
///
/// Loss from incomplete transposition and from the round shape of a bundle in a
/// loosely filled window is outside this model.
#[derive(Clone, Copy, Debug)]
pub struct LitzWinding {
    strand: RoundWire,
    /// Total length of the turns.
    length: f64,
    strands: f64,
    fill: f64,
    /// Mean square of the field for one ampere, in 1/m^2.
    field: f64,
    /// Inductance of the winding area without eddy currents.
    space: f64,
}

impl LitzWinding {
    /// Check the arrangement and prepare the values that do not depend on frequency.
    pub fn new(strand: RoundWire, spec: LitzSpec) -> Result<Self, WindingError> {
        let [turn, breadth, height] = lengths([spec.turn_length, spec.breadth, spec.height])?;
        if spec.strands == 0 || spec.turns == 0 {
            return Err(WindingError::Layout);
        }
        let (strands, turns) = (f64::from(spec.strands), f64::from(spec.turns));
        let a = strand.radius().into_base();
        let fill = strands * turns * PI * (a / breadth) * (a / height);
        if !fill.is_finite() {
            return Err(WindingError::Layout);
        }
        // Densest packing of equal circles, pi / sqrt(12).
        if fill >= 0.9069 {
            return Err(WindingError::Overlap);
        }
        let (length, field) = (turn * turns, (turns / breadth).powi(2) / 3.);
        let space = VACUUM_PERMEABILITY.into_base() * field * breadth * height * turn;
        if !(length.is_finite() && field.is_finite() && space.is_finite()) {
            return Err(WindingError::Layout);
        }
        Ok(Self {
            strand,
            length,
            strands,
            fill,
            field,
            space,
        })
    }
}

impl Winding for LitzWinding {
    fn impedance(
        &self,
        frequency: Frequency,
    ) -> Result<ElectricalImpedance<Complex64>, WindingError> {
        let own = self.strand.impedance(frequency)?.into_base() / self.strands;
        let local = Complex64::from(1.) - self.strand.dipole(frequency)? * self.fill;
        let crossed = self.strand.transverse(frequency)?.into_base() / local;
        let z = (own + crossed * (self.field * self.strands)) * self.length;
        let reactance = crate::angular::angular(frequency).into_base() * self.space;
        finite(Complex64::new(z.re, z.im + reactance))
    }
}
