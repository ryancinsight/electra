//! Semiconductor models at one operating temperature: currents, conductances and charges.
//!
//! | Part | Ideal | With the effects of a real part |
//! | --- | --- | --- |
//! | Junction | [`JunctionDiode`] | [`DiodeModel`]: series resistance, depletion and diffusion charge |
//! | Turn-off of a diode | | [`Recovery`]: lifetime and diffusion of the stored charge |
//! | Bipolar transistor | [`Npn`] | [`Bipolar`]: Gummel–Poon, NPN and PNP |
//!
//! Each model returns the derivatives of its currents, for a Newton iteration or a
//! small-signal circuit. Parameters have the meaning of the SPICE model cards.
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE};
mod bipolar;
mod charge;
mod diode;
mod model;
mod nmos;
mod npn;
mod recovery;
mod root;
mod temperature;
pub use aequitas::systems::si::quantities::{ElectricCharge, ThermodynamicTemperature};
pub use bipolar::{Bipolar, BipolarCharge, BipolarPoint, BipolarSpec};
pub use charge::{ChargePoint, Depletion, DepletionSpec};
pub use diode::{DiodePoint, JunctionDiode};
pub use model::DiodeModel;
pub use nmos::{LongChannelNmos, NmosPoint};
pub use npn::{Npn, NpnPoint};
pub use recovery::{CurrentSlope, Recovery, TurnOff};
pub use temperature::SaturationLaw;

/// Which carriers conduct.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Polarity {
    /// NPN transistor or N-channel MOSFET.
    #[default]
    N,
    /// PNP transistor or P-channel MOSFET. It behaves as the N type with every voltage
    /// and current reversed, and takes the parameters of that N type.
    P,
}

impl Polarity {
    fn sign(self) -> f64 {
        match self {
            Self::N => 1.,
            Self::P => -1.,
        }
    }
}

/// Thermal voltage kT/q.
fn thermal_voltage(kelvin: f64) -> f64 {
    kelvin * (BOLTZMANN_CONSTANT.into_base() / ELEMENTARY_CHARGE.into_base())
}

fn positive(value: f64) -> bool {
    value.is_finite() && value > 0.
}

fn not_negative(value: f64) -> bool {
    value.is_finite() && value >= 0.
}

/// `1 + x` and its slope, continued without a corner by a branch that stays positive below
/// one half. The width of a depletion layer and similar sums must not reach zero.
fn positive_sum(x: f64) -> (f64, f64) {
    if x >= -0.5 {
        (1. + x, 1.)
    } else {
        (-0.25 / x, 0.25 / (x * x))
    }
}
