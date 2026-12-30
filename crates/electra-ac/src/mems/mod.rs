//! Electromechanical MEMS, CMUT, and PMUT port models and mutual-radiation array ports.
//!
//! - [`cmut`]: Nonlinear/linearized CMUT cell with pull-in, spring softening, collapse mode,
//!   compressible squeeze-film damping, Mason electrical impedance, and BVD conversion.
//! - [`pmut`]: 2D clamped circular/square unimorph and bimorph PMUT membranes with residual
//!   in-plane stress, partial electrode coverage, Lamb fluid loading, and BVD conversion.
//! - [`mod@array`]: `N x N` mutual-radiation acoustic array port matrix (`Y_elec`, `Z_rad`, `S` /
//!   `TouchstoneNP`) for multi-element transducer front ends.

pub mod array;
pub mod cmut;
pub mod inertial;
pub mod optical_env;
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
pub use pmut::{
    BimorphWiring, PiezoLayerSpec, PmutError, PmutFluidLoad, PmutGeometry, PmutLayer, PmutMembrane,
    PmutModalSummary,
};
pub use rf_mems::{
    AcousticResonator, AcousticResonatorKind, LadderAcousticFilter, RfMemsError, RfMemsSwitch,
    RfMemsSwitchKind, TunableMemsCapacitor,
};
