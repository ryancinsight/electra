//! Static semiconductor branch models for operating-point linearization.
mod diode;
pub use aequitas::systems::si::quantities::ThermodynamicTemperature;
pub use diode::{DiodePoint, JunctionDiode};
mod nmos;
mod npn;
mod temperature;
pub use nmos::{LongChannelNmos, NmosPoint};
pub use npn::{Npn, NpnPoint};
pub use temperature::SaturationLaw;
