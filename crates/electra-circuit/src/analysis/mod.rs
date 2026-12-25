//! Electrical analyses and projection of network results to named probes.
mod dc;
mod excitation;
mod operating_point;
pub(crate) mod sweep;
pub(crate) mod tran;
pub use operating_point::DcResult;
pub use sweep::{DcSample, DcSweep, LinearSweep, SourceValue, SweepError, SweepRange};
pub use tran::{TranError, TranSample, TranSpec, Transient};

pub(crate) mod mna;
