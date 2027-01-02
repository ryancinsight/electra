//! Piezoelectric device models: the Butterworth–Van Dyke electrical port, the
//! thickness-mode plate and multi-layer KLM/Mason acoustic stack, the bimorph
//! bender, and the large-deflection tapered bimorph beam.

pub mod beam;
mod bender;
pub mod burst;
mod bvd;
mod plate;
pub mod stack;

pub use bender::{Bender, BenderError, BenderMode, BenderSpec, ForceFactor, TipMass, Wiring};
pub use bvd::{
    BvdLoad, ElectromechanicalBvd, ElectromechanicalFrequencyPoint, MechanicalMode, MotionalBranch,
    bvd_anti_resonance, bvd_series_resonance,
};
pub use plate::{Faces, Plate, PlateError, PlateMode, PlateSpec};
pub use stack::{
    AcousticAbcd, AcousticAttenuation, AcousticLayer, AcousticStack, AcousticStackView,
    PulseEchoMetrics, StackError, StackMacromodel, StackPoint, desilets_double_matching,
    desilets_single_matching, klm_double_matching, quarter_wave_impedance,
};
