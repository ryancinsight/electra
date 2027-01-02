//! DC bias and transfer curves of circuits with diodes and transistors.
//!
//! [`NonlinearCircuit`] takes a parsed deck of linear parts and connects semiconductor
//! models to its nodes. Newton's method solves the currents and voltages together, on the
//! same normalized equations and with the same checks as the linear solvers. Where it does
//! not converge at once, the nodes first move towards the solution in steps, as if each had
//! a capacitor, and at last the sources rise from zero.
//!
//! ```
//! use electra_circuit::nonlinear::NonlinearCircuit;
//! use electra_circuit::semiconductor::{Bipolar, BipolarSpec, ThermodynamicTemperature};
//! use electra_circuit::{ElectricCurrent, parse};
//!
//! let deck = "VCC supply 0 12\nR1 supply base 82k\nR2 base 0 15k\nRC supply out 3.3k\nRE lead 0 470";
//! let spec = BipolarSpec { saturation: ElectricCurrent::from_base(1e-14), ..Default::default() };
//! let model = Bipolar::new(&spec, ThermodynamicTemperature::from_base(300.15)).unwrap();
//! let mut stage = NonlinearCircuit::new(parse(deck)?);
//! stage.bipolar("Q1", ["out", "base", "lead"], &model)?;
//! let point = stage.operating_point(Default::default())?;
//! let collector = point.device("Q1").unwrap()[0];
//! assert!((1.9e-3..2.4e-3).contains(&collector.into_base()));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
mod ac;
mod circuit;
mod control;
mod device;
mod error;
mod hb;
mod ideal;
mod loop_gain;
mod noise;
mod nport;
pub mod pnoise;
mod ports;
mod pz;
mod solve;
mod sp;
mod sweep;
mod tf_sens_disto;
mod tline;
mod tran;
mod varied;

use super::{MnaError, MnaOptions, MnaPoint};
use crate::{Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential};
pub use ac::{AcExcitation, SmallSignal, SmallSignalPoint};
pub use circuit::NonlinearCircuit;
pub use control::{Comparator, Control, Controller, Outputs};
pub use error::NonlinearError;
pub use hb::{
    HarmonicBalancePoint, HarmonicBalanceSpec, HbExcitation, TwoToneHbPoint, TwoToneHbSpec,
};
pub use ideal::Ideal;
pub(crate) use loop_gain::compute_stability_margins_with_unwrapped_phase;
pub use loop_gain::{
    LoopGainPoint, LoopInjectionMethod, LoopMarginLimits, LoopProbeSpec, StabilityMargins,
    compute_stability_margins,
};
pub use noise::{
    AddedNoise, FlickerNoise, InputNoise, NoiseGenerator, NoisePoint, NoiseSpec, NoiseSummary,
};
pub use nport::{TouchstoneDcPolicy, TouchstoneNPortSpec};
pub use pnoise::{
    IsfPhaseNoiseSpec, PeriodicNoiseOrbit, PhaseNoisePoint, PhaseNoiseResult, PnoiseError,
    PnoisePoint, isf_phase_noise, leeson_phase_noise, solve_pnoise_conversion_matrix,
};
pub use pz::{DcGain, PoleZeroResult, PoleZeroSpec};
pub use sp::{RfPort, SParameterPoint, SParameterResult};
pub use sweep::{NonlinearSample, NonlinearSweep};
pub use tf_sens_disto::{
    AcSensitivityEntry, AcSensitivityPoint, DcSensitivityEntry, DcSensitivityResult, DistoPoint,
    DistoSpec, SensitivityResult, SensitivitySpec, SmallSignalOutput, TransferFunction,
    TransferFunctionResult, TransferFunctionSpec,
};
pub use tline::{
    CapacitancePerLength, ConductancePerLength, InductancePerLength, LosslessLineSpec,
    LossyLineSpec, ResistancePerLength, TransmissionLine,
};
pub use tran::{InitialConditions, ShootingResult, ShootingSpec, TranState};
pub(crate) use varied::{Output, Slope, Varied};

/// Tolerances and limits of Newton's method.
#[derive(Clone, Copy, Debug)]
pub struct NewtonOptions {
    /// Allowed current imbalance at each node.
    pub current_absolute: ElectricCurrent,
    /// Allowed error of each ideal voltage source.
    pub voltage_absolute: ElectricPotential,
    /// Further allowance relative to the currents at the node or to the source voltage.
    pub relative: Dimensionless,
    /// Conductance beside each junction, 1 pS by default as GMIN in SPICE. It keeps a node
    /// between two blocking junctions defined, and its current counts as one of the device.
    pub leakage: ElectricConductance,
    /// Largest number of linear solutions for one point.
    pub max_iterations: usize,
}

impl Default for NewtonOptions {
    fn default() -> Self {
        let linear = MnaOptions::default();
        Self {
            current_absolute: linear.current_absolute,
            voltage_absolute: linear.voltage_absolute,
            relative: linear.relative,
            leakage: ElectricConductance::from_base(1e-12),
            max_iterations: 2000,
        }
    }
}

/// Allowed error of each step of a transient analysis.
///
/// It applies to every node voltage and to the currents of inductors and voltage sources. The errors of many steps add up,
/// so the result can be off by more, mostly in circuits that ring for long.
/// [`NewtonOptions`] limits the residual of the equations at each instant instead.
#[derive(Clone, Copy, Debug)]
pub struct TransientAccuracy {
    /// Error over the largest size that the voltage or current has had so far, at least 1e-10.
    pub relative: Dimensionless,
    /// Further allowance for each voltage, at least 1 pV.
    pub voltage_absolute: ElectricPotential,
    /// Further allowance for each current, at least 1 fA.
    pub current_absolute: ElectricCurrent,
}

/// Checked solution of a nonlinear circuit.
#[derive(Debug)]
pub struct NonlinearPoint<'a> {
    /// Voltages of all nodes and currents of the linear parts. A transistor with lead
    /// resistances adds nodes and resistors under its own name, such as `Q1#base`.
    /// The iterations are those of Newton's method.
    pub linear: MnaPoint<'a>,
    names: &'a crate::names::Names,
    ends: &'a [usize],
    currents: Vec<ElectricCurrent>,
}

impl<'a> NonlinearPoint<'a> {
    /// Name of each device and the currents into its terminals, in the order in which it
    /// was connected.
    pub fn devices(&self) -> impl Iterator<Item = (&'a str, &[ElectricCurrent])> {
        let ranges = self.ends.windows(2).map(|w| &self.currents[w[0]..w[1]]);
        self.names.iter().zip(ranges)
    }

    /// Currents into the terminals of one device.
    #[must_use]
    pub fn device(&self, name: &str) -> Option<&[ElectricCurrent]> {
        self.devices()
            .find(|(label, _)| label.eq_ignore_ascii_case(name))
            .map(|(_, currents)| currents)
    }

    /// Voltage of a node to the reference.
    #[must_use]
    pub fn voltage(&self, node: &str) -> Option<ElectricPotential> {
        let volts = self.linear.probes.volts.iter();
        volts
            .filter(|(label, _)| label.eq_ignore_ascii_case(node))
            .map(|(_, v)| *v)
            .next()
    }
}
