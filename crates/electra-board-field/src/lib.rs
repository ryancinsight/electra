//! Assemble typed rail and power-delivery-network models from routed board geometry.
pub mod ampacity;
pub mod audit;
pub mod dielectric;
pub mod hv_spacing;
pub mod ipc2152;
pub mod pdn;
pub mod pdn_budget;
pub mod pipeline;
mod planar;
pub mod rail;
pub mod si_emi;
pub mod stackup_consumers;
pub mod superconducting;
pub mod thermal;
pub mod trace;
pub mod validate;
pub mod verify;
