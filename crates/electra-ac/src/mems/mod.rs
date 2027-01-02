//! Electromechanical MEMS, CMUT, and PMUT port models and mutual-radiation array ports.
//!
//! - [`cmut`]: Nonlinear/linearized CMUT cell with pull-in, spring softening, collapse mode,
//!   compressible squeeze-film damping, Mason electrical impedance, and BVD conversion.
//! - [`pmut`]: 2D clamped circular/square unimorph and bimorph PMUT membranes with residual
//!   in-plane stress, partial electrode coverage, Lamb fluid loading, and BVD conversion.
//! - [`mod@array`]: `N x N` mutual-radiation acoustic array port matrix (`Y_elec`, `Z_rad`, `S` /
//!   `TouchstoneNP`) for multi-element transducer front ends.
//! - [`plate_array`]: many clamped plates on a few channels in a fluid, with the coupling, the
//!   damping and the added mass computed from the layers.

pub mod array;
pub mod cmut;
pub mod inertial;
pub mod optical_env;
pub mod plate_array;
pub mod pmut;
pub mod rf_mems;
mod special;

pub use array::{AcousticMedium, ArrayElement, ArrayError, ArrayPortMatrix, TransducerArray};
pub use cmut::{
    CmutCell, CmutError, CmutOperatingPoint, CmutRegime, CmutSpec, SqueezeFilmGas,
    SqueezeFilmResponse,
};
pub use inertial::{
    AccelerometerKind, CoriolisGyroscope, GyroscopeKind, ImuSummary, InertialMemsError,
    LorentzMagnetometer, MemsAccelerometer, MemsMicroSpeaker, MemsMicrophone,
};
pub use optical_env::{
    FabryPerotMems, MemsPressureSensor, MicroHotplate, MicroTeg, MicrofluidicActuator,
    PressureMode, ScanningMicromirror, TorsionalDamping, TorsionalStiffness, VibrationHarvester,
};
pub use plate_array::{PlateArray, PlateMode, PlatePlace, PlateResponse};
pub use pmut::{
    BimorphWiring, PiezoLayerSpec, PmutError, PmutFluidLoad, PmutGeometry, PmutLayer, PmutMembrane,
    PmutModalSummary,
};
pub use rf_mems::{
    AcousticResonator, AcousticResonatorKind, LadderAcousticFilter, RfMemsError, RfMemsSwitch,
    RfMemsSwitchKind, TunableMemsCapacitor,
};

use crate::{
    Capacitance, Dimensionless, ElectricPotential, Frequency, Length, Permittivity, Power,
};
use aequitas::systems::si::quantities::Area;

/// Clamped, parallel-plate capacitance for absolute permittivity and the
/// effective electrode overlap. Assumes a uniform field and positive spacing.
#[inline]
#[must_use]
pub fn parallel_plate_capacitance(
    permittivity: Permittivity,
    area: Area,
    spacing: Length,
) -> Capacitance {
    permittivity * area / spacing
}

/// Cycle-averaged dielectric heating of a sinusoidally driven capacitor.
/// The voltage is zero-to-peak. Using peak-to-peak or RMS here would
/// multiply the power by four or one half respectively.
#[inline]
#[must_use]
pub fn dielectric_loss_power(
    frequency: Frequency,
    capacitance: Capacitance,
    peak_voltage: ElectricPotential,
    loss_tangent: Dimensionless,
) -> Power {
    (frequency * std::f64::consts::PI) * capacitance * peak_voltage * peak_voltage * loss_tangent
}
