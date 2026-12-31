use super::{Winding, WindingError, finite, lattice::Lattice, lengths};
use crate::{
    Complex64, ElectricalImpedance, Frequency, Length,
    conductor::{self, ConductorError, RoundWire, diffusion},
};
use aequitas::systems::si::constants::VACUUM_PERMEABILITY;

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
/// turns are solved together with `ORDERS` multipoles per wire. The table gives the
/// largest error of the resistance with the default of eight for one, three and ten
/// layers, regular and staggered, against forty. Pitches are in wire diameters and equal
/// in both directions, `d` is the wire diameter and `delta` the skin depth.
///
/// | Pitch | Copper, `d/delta` to 4 | to 30 | to 300 | Permeability 20 or 1000, to 300 |
/// | ---: | ---: | ---: | ---: | ---: |
/// | 1.5 | 1e-10 | 4e-8 | 7e-8 | 3e-8 |
/// | 1.25 | 6e-9 | 3e-6 | 1e-5 | 4e-6 |
/// | 1.1 | 1e-7 | 3e-4 | 1e-3 | 5e-4 |
/// | 1.05 | 3e-7 | 1e-3 | 1e-2 | 6e-3 |
/// | 1.02 | 5e-7 | 5e-3 | 6e-2 | 5e-2 |
///
/// Wires that nearly touch need more orders, magnetic ones above all. Compare with
/// [`Self::with_orders`] there.
///
/// For one to ten layers with pitches of 1.05 to 2 diameters and up to 16 skin depths,
/// the usual closed forms miss this solution by up to 60 % (each layer as a foil) and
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
        if !s.is_finite() || !h.is_finite() {
            return Err(ConductorError::DynamicRange.into());
        }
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
        let wire_length = length * turns * f64::from(layout.layers);
        let layer_length = length * turns;
        if !wire_length.is_finite() || !layer_length.is_finite() {
            return Err(ConductorError::DynamicRange.into());
        }
        let lattice = Lattice::new(layout.layers as usize, s, h, layout.staggered);
        if !lattice.is_finite() {
            return Err(ConductorError::DynamicRange.into());
        }
        Ok(Self {
            wire,
            lattice,
            wire_length,
            layer_length,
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
        let relative = metal.permeability().into_base() / mu0;
        let tails = diffusion::tails::<ORDERS>(depth);
        let response =
            std::array::from_fn(|i| conductor::response(tails[i], (i + 1) as f64, relative));
        let space = self.lattice.space(&response)?;
        let own = self.wire.internal(tails[0]) * self.wire_length;
        let scale = crate::angular::angular(frequency).into_base() * mu0 * self.layer_length;
        finite(own + Complex64::new(-space.im, space.re) * scale)
    }
}
