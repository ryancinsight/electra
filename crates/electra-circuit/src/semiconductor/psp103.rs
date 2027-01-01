//! Native reduced surface-potential MOSFET. Uses PSP 103.6 classical bulk potential,
//! body conditioning and high-field correction factors with Electra's SI constants.
//! The endpoint charge-sheet law, channel-length modulation, partition and noise
//! models are native approximations. See docs/osdi-evaluation.md for the tested
//! domain and the differences from the complete Verilog-A reference.
//!
//! The external lead resistances `RD`, `RS`, `RG`, `RB` opened as linear resistors onto
//!   internal nodes inside [`crate::nonlinear::NonlinearCircuit`].
//!
//! Reference: G. Gildenblat et al., "PSP: An Advanced Surface-Potential-Based MOSFET Model for
//! Circuit Simulation," *IEEE Trans. Electron Devices* 53(9):1979–1993 (2006), and Si2 CMC PSP
//! 103.6 Technical Manual.

use super::compact::{
    CompactCharge, CompactLoad, CompactModel, CompactModelPlugin, CompactNoiseSource,
    DynCompactCharge, DynCompactLoad, PluginNoiseSource,
};
use super::dual::Dual;
use super::{
    ChannelGain, PerVolt, Polarity, ThermodynamicTemperature, VoltPerKelvin, not_negative,
    positive, thermal_voltage,
};
use crate::{
    Capacitance, Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential,
    ElectricalImpedance,
};
use aequitas::systems::si::constants::{
    BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE, VACUUM_PERMITTIVITY,
};
use aequitas::systems::si::quantities::Length;

const K_B: f64 = *BOLTZMANN_CONSTANT.as_base();
const Q_E: f64 = *ELEMENTARY_CHARGE.as_base();
const EPS_0: f64 = *VACUUM_PERMITTIVITY.as_base();
/// Silicon relative permittivity `ε_Si ≈ 11.8 ε_0`.
const EPS_SI: f64 = 11.8 * EPS_0;
/// Silicon dioxide relative permittivity `ε_ox ≈ 3.9 ε_0`.
const EPS_OX: f64 = 3.9 * EPS_0;

/// Minimal stack-allocated 3-variable forward-mode dual number `(val, [d/dVgs, d/dVds, d/dVbs])`
/// giving exact machine-precision analytical Jacobians across every PSP 103 bias region.
type Dual3 = Dual<3>;

mod builder;
mod compact;
mod parameters;
mod saturation;
mod setup;
mod surface;
#[cfg(test)]
mod tests;
mod transport;

pub use builder::Psp103Builder;
pub use parameters::{Psp103CmcParams, Psp103Spec};
use surface::*;

/// Evaluated PSP 103 operating point in physical SI quantities.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Psp103Point {
    /// Drain-to-source current `I_D` (`A`).
    pub drain_current: ElectricCurrent,
    /// Gate transconductance `g_m = dI_D / dV_G` (`S`).
    pub transconductance: ElectricConductance,
    /// Drain-source output conductance `g_ds = dI_D / dV_D` (`S`).
    pub output_conductance: ElectricConductance,
    /// Bulk transconductance `g_mb = dI_D / dV_B` (`S`).
    pub bulk_transconductance: ElectricConductance,
    /// Source-end transport surface potential `ψ_s` (`V`).
    pub surface_potential_source: ElectricPotential,
    /// Drain-end transport surface potential `ψ_d` (`V`).
    pub surface_potential_drain: ElectricPotential,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Psp103Raw {
    pub id: f64,
    pub gm: f64,
    pub gds: f64,
    pub gmb: f64,
    pub psi_s: f64,
    pub psi_d: f64,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Psp103Charges {
    pub q_g: f64,
    pub q_d: f64,
    pub q_s: f64,
    /// `[d/dVgs, d/dVds, d/dVbs]` for each charge.
    pub dq_g: [f64; 3],
    pub dq_d: [f64; 3],
    pub dq_s: [f64; 3],
}

#[derive(Clone, Copy, Debug)]
struct Psp103Aux {
    longitudinal: f64,
    qis: f64,
    qid: f64,
    qbm: f64,
    alpha_m: f64,
    g_mob: f64,
    g_vsat: f64,
    g_clm: f64,
    asymmetry: f64,
}

const PSP103_PLUGIN_PATHS: [[usize; 2]; 3] = [[0, 2], [3, 2], [3, 0]];
const PSP103_PLUGIN_JUNCTIONS: [[usize; 2]; 2] = [[3, 2], [3, 0]];
const PSP103_PLUGIN_STORES: [[usize; 2]; 3] = [[0, 3], [1, 3], [2, 3]];

/// Reduced PSP 103.6 surface-potential MOSFET model at a fixed operating temperature `T`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Psp103 {
    sign: f64,
    phi_t: f64,
    phi_b: f64,
    vfb: f64,
    g_body: f64,
    beta: f64,
    tox: f64,
    theta_mu: f64,
    mue_override: Option<f64>,
    themu: f64,
    etamu: f64,
    cs: f64,
    xcor: f64,
    theta_sat: f64,
    thesatb: f64,
    thesatg: f64,
    alp: f64,
    vp: f64,
    cf: f64,
    cox_tot: f64,
    cgov: f64,
    cfr: f64,
    cgbov: f64,
    rd: f64,
    rs: f64,
    rg: f64,
    rb: f64,
    nfa: f64,
    nfb: f64,
    nfc: f64,
    ef: f64,
    vth_est: f64,
}
