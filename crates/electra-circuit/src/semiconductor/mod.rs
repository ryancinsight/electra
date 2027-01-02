//! Semiconductor models at one operating temperature: currents, conductances and charges.
//!
//! | Part | Ideal | With the effects of a real part |
//! | --- | --- | --- |
//! | Junction | [`JunctionDiode`], also with breakdown | [`DiodeModel`]: series resistance, depletion and diffusion charge |
//! | Turn-off of a diode | | [`Recovery`]: lifetime and diffusion of the stored charge |
//! | Bipolar transistor | [`Npn`] | [`Bipolar`]: Gummel–Poon, NPN and PNP |
//! | Lateral MOSFET | [`LongChannelNmos`] | [`Mosfet`]: body effect, channel-length modulation, both signs of Vds |
//! | Power MOSFET | | [`PowerMosfet`]: weak inversion, body diode, charges and gate charge |
//!
//! Each model returns the derivatives of its currents, for a Newton iteration or a
//! small-signal circuit. Parameters have the meaning of the SPICE model cards.
mod analysis_context;
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE};
use aequitas::systems::si::quantities::TemperatureDifference;
pub use analysis_context::{AnalysisGuard, AnalysisKind, current_analysis};
use std::ops::Div;
mod bipolar;
mod bipolar_hybrid;
mod bsim3;
mod bsimcmg;
mod channel;
mod charge;
mod compact;
mod diode;
mod dual;
mod ekv;
mod fet_families;
mod hicum;
mod model;
mod mosfet;
mod nmos;
mod npn;
mod power;
mod psp103;
mod recovery;
mod root;
mod temperature;
mod vbic;
pub use aequitas::systems::si::quantities::{ElectricCharge, ThermodynamicTemperature};
pub use bipolar::{Bipolar, BipolarCharge, BipolarPoint, BipolarSpec};
pub use bipolar_hybrid::{
    AvalancheBipolar, DarlingtonPair, HbtTechnology, Phototransistor, SchottkyBipolar, SziklaiPair,
    Ujt, build_hbt, hbt_spec,
};
pub use bsim3::{Bsim3, Bsim3MobMod, Bsim3Spec};
pub use bsimcmg::{BsimCmg, BsimCmgGeomod, BsimCmgSpec};
pub use charge::{ChargePoint, Depletion, DepletionSpec};
pub use compact::{
    CompactAdapter, CompactCharge, CompactLoad, CompactModel, CompactModelPlugin,
    CompactNoiseSource, DynCompactCharge, DynCompactLoad, PluginNoiseSource,
};
pub use diode::{DiodePoint, JunctionDiode};
pub use ekv::{CryoCmosParams, EkvMosfet, EkvPoint, EkvSpec};
pub use fet_families::{
    CascodeGan, DualGateMosfet, Fefet, FetPoint, FloatingGateMosfet, GrapheneFet, Hemt, HemtSpec,
    HemtTechnology, Igbt, IgbtArchitecture, IgbtSpec, IsfetBioFet, Jfet, JfetKind, JfetSpec,
    MosfetArchitecture, SingleElectronTransistor, Tfet, ThinFilmFet,
};
pub use hicum::{HicumL2, HicumL2Spec};
pub use model::DiodeModel;
pub use mosfet::{Mosfet, MosfetPoint, MosfetSpec};
pub use nmos::{LongChannelNmos, NmosPoint};
pub use npn::{Npn, NpnPoint};
pub(crate) use power::Channel;
pub use power::{PowerMosfet, PowerMosfetCharge, PowerMosfetPoint, PowerMosfetSpec};
pub use psp103::{Psp103, Psp103Builder, Psp103CmcParams, Psp103Point, Psp103Spec};
pub use recovery::{CurrentSlope, Recovery, TurnOff};
pub use temperature::SaturationLaw;
pub use vbic::{Vbic, VbicSpec};

use crate::{Dimensionless, ElectricConductance, ElectricPotential};

/// Relative change per volt, as of a channel current with the drain voltage.
pub type PerVolt = <Dimensionless as Div<ElectricPotential>>::Output;
/// Gain factor of a MOSFET in ampere per square volt.
pub type ChannelGain = <ElectricConductance as Div<ElectricPotential>>::Output;
/// Drift of a voltage with temperature.
pub type VoltPerKelvin = <ElectricPotential as Div<TemperatureDifference>>::Output;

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
