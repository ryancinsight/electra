//! Headless AC analysis of RC ladders, thermal noise, capacitor banks, coupled windings,
//! lines with skin effect and dielectric loss, and piezoelectric ports.
//!
//! ```
//! use electra_ac::{Capacitance, ElectricConductance, ElectricalImpedance, Frequency, RcLadder, Stage};
//!
//! let cells = [Stage::new(ElectricalImpedance::from_base(1000.), Capacitance::from_base(1e-6),
//!                         ElectricConductance::default())?];
//! let filter = RcLadder::new(&cells)?;
//! let point = filter.at(Frequency::from_base(1000. / std::f64::consts::TAU))?;
//! assert!((point.magnitude().into_base() - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-14);
//! # Ok::<(), electra_ac::AcError>(())
//! ```
mod angular;
pub mod components;
pub mod conductor;
pub mod dielectric;
mod error;
pub mod eye;
pub mod ibis;
pub mod interconnect;
mod ladder;
pub mod magnetics;
pub mod matching;
pub mod mems;
pub mod nodal;
pub mod pdn;
pub mod piezo;
mod port;
pub mod quantum;
mod response;
mod summation;
mod sweep;
pub mod touchstone;
pub mod vector_fit;
pub use summation::PhasorSum;

pub use aequitas::Quantity;
pub use aequitas::systems::si::levels::{AmplitudeLevel, Decibel, Neper, PowerLevel};
pub use aequitas::systems::si::quantities::{
    Angle, AngularFrequency, BeamFlexuralRigidity, Capacitance, Dimensionless, ElasticModulus,
    ElectricConductance, ElectricCurrent, ElectricDipoleMoment, ElectricFieldStrength,
    ElectricPotential, ElectricalImpedance, Energy, Force, Frequency, Inductance, Length,
    LengthPerElectricPotential, MagneticPermeability, Permittivity, Power, Pressure,
    ReciprocalTemperature, TemperatureDifference, ThermodynamicTemperature, Time, Torque,
};
pub use aequitas::systems::si::units::Millimeter;
pub use error::AcError;
pub use eunomia::Complex64;
pub use ladder::{RcLadder, Stage, noise};
pub use port::PortImpedance;
pub use response::AcPoint;
pub use sweep::LogSweep;
