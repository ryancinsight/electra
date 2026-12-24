//! Semiconductor models at one operating temperature: currents, conductances and charges.
//!
//! | Part | Ideal | With the effects of a real part |
//! | --- | --- | --- |
//! | Junction | [`JunctionDiode`] | [`DiodeModel`]: series resistance, depletion and diffusion charge |
//! | Turn-off of a diode | | [`Recovery`]: lifetime and diffusion of the stored charge |
//!
//! Each model returns the derivatives of its currents, for a Newton iteration or a
//! small-signal circuit. Parameters have the meaning of the SPICE model cards.
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE};
mod charge;
mod diode;
mod model;
mod nmos;
mod npn;
mod recovery;
mod root;
mod temperature;
pub use aequitas::systems::si::quantities::{ElectricCharge, ThermodynamicTemperature};
pub use charge::{ChargePoint, Depletion, DepletionSpec};
pub use diode::{DiodePoint, JunctionDiode};
pub use model::DiodeModel;
pub use nmos::{LongChannelNmos, NmosPoint};
pub use npn::{Npn, NpnPoint};
pub use recovery::{CurrentSlope, Recovery, TurnOff};
pub use temperature::SaturationLaw;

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
