//! Real frequency-domain passive, supercapacitor, and magnetic components.
//!
//! - [`capacitor`]: Full electrostatic/electrolytic capacitor technology taxonomy with DC-bias
//!   derating, temperature drift, Arrhenius ESR/lifetime, and [`crate::pdn::CapacitorBranch`] integration,
//!   plus Zubieta–Bonert multi-branch [`Supercapacitor`] models (EDLC, pseudocapacitor, hybrids).
//! - [`magnetics`]: Multi-pole Snoek/Debye [`FerriteBead`], 4-port [`CommonModeChoke`], and
//!   3-port [`RfBalun`] with `TouchstoneNP` export.

pub mod capacitor;
pub mod magnetics;

pub use capacitor::{
    CapacitorError, CapacitorSpec, CapacitorTechnology, RealCapacitor, Supercapacitor,
    SupercapacitorKind, SupercapacitorSpec, ThermalResistance,
};
pub use magnetics::{
    BalunTopology, ChokeSpec, CommonModeChoke, FerriteBead, FerriteBeadSpec, MagneticsError,
    RfBalun,
};
