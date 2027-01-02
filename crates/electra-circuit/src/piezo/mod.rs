//! Reduced-order modal piezoelectric transducer models (`#164`) and array-level
//! electromechanical assemblies (`#165`) with pure-data acoustic load channels.
//!
//! Boundary of responsibility (Atlas SSOT):
//! - Electra owns the electrical drive binding, shared modal ROM table (`ModalTable`),
//!   per-element modal ODE integration, terminal current / Norton companion readback, and
//!   array-level assembly (`ModalPiezoArray`) with added-fluid-mass stability handling.
//! - 3D acoustic wave propagation (FDTD / BEM / k-space) belongs in `kwavers` and couples
//!   into Electra strictly through the pure-data [`AcousticLoadChannel`] trait.

mod array;
mod modal;
mod waveform;
pub use waveform::{SampledDriveView, WaveformBoundary};

pub use array::{
    AcousticLoadChannel, ArrayStepSnapshot, ArrayStepSummary, ArrayStepWorkspace, CouplingConfig,
    CouplingStrategy, ElementAcceleration, ElementDrive, ElementModalForce, ExplicitStaggered,
    ImplicitAitken, ModalPiezoArray, RadiationImpedanceChannel, UnloadedChannel,
};
pub use modal::{
    FixedModalElement, FixedModalState, FixedModalStepOutput, ModalElement, ModalError,
    ModalModeEntry, ModalNortonCompanion, ModalStepOutput, ModalTable, ModalTransducerState,
};
