use super::{Winding, WindingError, finite, lattice::Lattice, lengths};
use crate::{
    Complex64, ElectricalImpedance, Frequency, Length,
    conductor::{ConductorError, RoundWire, diffusion},
};
use aequitas::systems::si::constants::VACUUM_PERMEABILITY;
use std::f64::consts::TAU;

/// Arrangement of the turns of a [`WireWinding`].
#[derive(Clone, Copy, Debug)]
pub struct WireLayers {
    /// Number of layers from the side without field.
    pub layers: u32,
    /// Turns in each layer. They fill the breadth of the window.
    pub turns_per_layer: u32,
    /// Mean length of one turn.
    pub turn_length: Length,
    /// Distance between the centres of neighbouring turns, the window breadth
    /// divided by the turns per layer.
    pub turn_pitch: Length,
    /// Distance between the centre lines of neighbouring layers.
    pub layer_pitch: Length,
    /// Every second layer lies in the grooves of the one below.
    pub staggered: bool,
}

/// Series-connected round wires in regular layers.
///
/// Skin effect, proximity effect and the distortion of the field by neighbouring
/// turns are solved together with `ORDERS` multipoles per wire. The default of eight
/// gives the resistance within 2e-8 while the wire is thinner than four skin depths.
/// At thirty skin depths the error is 1e-4 for a pitch of 1.1 wire diameters and 1e-3
/// for 1.05.
///
/// For one to ten layers with pitches of 1.05 to 2 diameters and up to 16 skin depths,
/// the usual closed forms miss this solution by up to 51 % (each layer as a foil) and
/// 122 % (each wire in an undistorted field).
///
/// ```
/// use electra_ac::{Frequency, Length, conductor::{Metal, RoundWire}};
/// use electra_ac::magnetics::winding::{Winding, WireLayers, WireWinding};
/// use aequitas::systems::si::quantities::ElectricalConductivity;
/// let mm = |v: f64| Length::from_base(v * 1e-3);
/// let copper = Metal::new(ElectricalConductivity::from_base(5.8e7))?;
/// // Three layers of twenty turns of 0.5 mm wire.
/// let winding = WireWinding::new(RoundWire::new(mm(0.25), copper)?, WireLayers {
///     layers: 3, turns_per_layer: 20, turn_length: mm(50.), turn_pitch: mm(0.56),
///     layer_pitch: mm(0.6), staggered: false })?;
/// let at = |hz| winding.impedance(Frequency::from_base(hz)).map(|z| z.into_base());
/// let ratio = at(200e3)?.re / at(0.)?.re;
/// assert!((ratio - 17.154).abs() < 0.001);
/// # Ok::<(), electra_ac::magnetics::winding::WindingError>(())
/// ```
#[derive(Clone, Debug)]
pub struct WireWinding<const ORDERS: usize = 8> {
    wire: RoundWire,
    lattice: Lattice<ORDERS>,
    /// Total wire length and the length of all wires of one layer.
    wire_length: f64,
    layer_length: f64,
}

impl WireWinding {
    /// Check the arrangement and prepare the field sums between the wires.
    pub fn new(wire: RoundWire, layout: WireLayers) -> Result<Self, WindingError> {
        Self::with_orders(wire, layout)
    }
}

impl<const ORDERS: usize> WireWinding<ORDERS> {
    /// A winding with another number of multipoles per wire, for convergence checks
    /// or wires that nearly touch.
    pub fn with_orders(wire: RoundWire, layout: WireLayers) -> Result<Self, WindingError> {
        let [length, s, h] = lengths([layout.turn_length, layout.turn_pitch, layout.layer_pitch])?;
        if layout.layers == 0 || layout.turns_per_layer == 0 || ORDERS == 0 {
            return Err(WindingError::Layout);
        }
        let a = wire.radius().into_base();
        let (s, h) = (s / a, h / a);
        // Neighbours in the row, in the next layer and in the one after it.
        let next = if layout.staggered {
            h.hypot(0.5 * s)
        } else {
            h
        };
        if !(s > 2. && next > 2. && 2. * h > 2.) {
            return Err(WindingError::Overlap);
        }
        let turns = f64::from(layout.turns_per_layer);
        Ok(Self {
            wire,
            lattice: Lattice::new(layout.layers as usize, s, h, layout.staggered),
            wire_length: length * turns * f64::from(layout.layers),
            layer_length: length * turns,
        })
    }
}

impl<const ORDERS: usize> Winding for WireWinding<ORDERS> {
    fn impedance(
        &self,
        frequency: Frequency,
    ) -> Result<ElectricalImpedance<Complex64>, WindingError> {
        let metal = self.wire.metal();
        let depth = self.wire.radius().into_base() / metal.skin_depth(frequency)?.into_base();
        if !depth.is_finite() {
            return Err(ConductorError::DynamicRange.into());
        }
        let mu0 = VACUUM_PERMEABILITY.into_base();
        let excess = metal.permeability().into_base() / mu0 - 1.;
        let tails = diffusion::tails::<ORDERS>(depth);
        let response = std::array::from_fn(|i| {
            let (n, t) = ((i + 1) as f64, tails[i] * 2.);
            (t - n * excess) / (t + n * (excess + 2.))
        });
        let space = self.lattice.space(&response)?;
        let own = self.wire.internal(tails[0]) * self.wire_length;
        let scale = TAU * frequency.into_base() * mu0 * self.layer_length;
        finite(own + Complex64::new(-space.im, space.re) * scale)
    }
}
