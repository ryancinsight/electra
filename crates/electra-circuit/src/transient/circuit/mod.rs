//! Switched circuits assembled from their parts.
//!
//! [`SwitchedNetlist`] collects resistors, capacitors, inductors with mutual
//! coupling, capacitors and inductors that follow a [`StorageCurve`], sources, switches, current-limited switches, diodes and
//! piezoelectric elements. [`SwitchedNetlist::prepare`] checks the connections
//! and picks the independent capacitor voltages and inductor currents as the
//! state. [`SwitchedCircuit::phase`] then derives `dx/dt = A x + b` for one
//! conduction pattern, so no state matrix is written by hand. Every voltage and
//! current is available as a typed [`Output`] of the state.
//!
//! [`SwitchedCircuit::advance`] follows the circuit through the events that it
//! decides itself: a diode that starts or stops, a switch that enters or leaves
//! its current limit. Between events the solution is exact, so there is no time
//! step. [`SwitchedCircuit::periodic`] solves for the periodic state of a gate
//! pattern by Newton's method through those events, and [`Run::timed`] for the
//! durations of the pattern as well. [`qualify`] then asks what the
//! circuit does when a gate, a driver or a part is not as wanted.
//!
//! ```
//! use electra_circuit::{ElectricCurrent, ElectricPotential, ElectricalImpedance};
//! use electra_circuit::transient::{Capacitance, Inductance, Time};
//! use electra_circuit::transient::circuit::{GROUND, SwitchedNetlist};
//!
//! // Buck converter: 12 V, 100 kHz, 25 % duty, diode freewheeling.
//! let (ohm, volt) = (ElectricalImpedance::from_base, ElectricPotential::from_base);
//! let mut net = SwitchedNetlist::new();
//! let (bus, swing, out) = (net.node(), net.node(), net.node());
//! let supply = net.voltage(bus, GROUND, volt(12.))?;
//! let high = net.switch(bus, swing, ohm(0.05))?;
//! let _free = net.diode(GROUND, swing, volt(0.4), ohm(0.05))?;
//! let coil = net.inductor(swing, out, Inductance::from_base(100e-6))?;
//! let _bulk = net.capacitor(out, GROUND, Capacitance::from_base(100e-6))?;
//! let load = net.resistor(out, GROUND, ohm(3.))?;
//!
//! let circuit = net.prepare::<2>()?;
//! let on = circuit.gates(&[high]);
//! let pattern = [(on, Time::from_base(2.5e-6)), (circuit.gates(&[]), Time::from_base(7.5e-6))];
//! let orbit = circuit.periodic(&pattern, circuit.rest())?;
//! let delivered = -orbit.energy(supply)?.into_base();
//! let used = orbit.energy(load)?.into_base();
//! assert!(used > 0.85 * delivered && used < delivered);
//! # let _ = (coil, ElectricCurrent::from_base(0.));
//! # Ok::<(), electra_circuit::transient::circuit::CircuitError>(())
//! ```
mod curve;
pub(super) mod dense;
mod netlist;
mod orbit;
mod phase;
pub mod qualify;
mod run;
mod times;

use super::ModeError;
pub use curve::{CapacitanceCurve, CurvePoint, InductanceCurve, StorageCurve};
pub use netlist::{
    Capacitor, CircuitState, CurrentSource, Diode, Element, GROUND, Inductor, Node, Piezo,
    Resistor, Switch, SwitchedCircuit, SwitchedNetlist, VoltageSource,
};
pub use orbit::Orbit;
pub use phase::{CurrentOutput, Output, Phase, VoltageOutput};
pub use run::{Conduction, Interval, Level, Run, SwitchState};
use std::fmt;
pub use times::{Aim, Search, TimedOrbit};

/// A part that cannot be connected, or a circuit without a solution.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CircuitError {
    /// A component value is outside its physical range or not finite.
    Component,
    /// A coupling factor is not between minus one and one, or a set of coupling
    /// factors has no positive stored energy.
    Coupling,
    /// A part has both ends on one node, or a node that is not in this netlist.
    Connection,
    /// The requested number of states does not match the circuit.
    States {
        /// Independent capacitor voltages plus inductor currents of the circuit.
        needed: usize,
    },
    /// Voltage sources form a loop.
    VoltageLoop,
    /// A node has no resolvable path to the reference in this conduction pattern.
    Floating,
    /// An inductor current has no path left after a switch opened, or a constant
    /// current has none at all. A real switch arcs or avalanches here; add its
    /// capacitance, a diode or a snubber.
    InterruptedCurrent,
    /// The capacitor or inductor is fixed by the others, or a state value is not finite.
    State,
    /// No consistent set of conducting diodes and limited switches was found.
    Conduction,
    /// The number of events in one interval passed the limit.
    Events,
    /// The periodic state did not settle.
    Periodic,
    /// The unknown durations, their shares and the aims do not fit each other, or a
    /// number is not finite.
    Aims,
    /// No durations were found that meet every aim in a periodic state.
    Times,
    /// The exact propagation of one phase failed.
    Mode(ModeError),
}

impl From<ModeError> for CircuitError {
    fn from(error: ModeError) -> Self {
        Self::Mode(error)
    }
}
impl fmt::Display for CircuitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Component => "component value must be finite and in its physical range",
            Self::Coupling => "coupling must leave a positive stored energy",
            Self::Connection => "part must join two different nodes of this netlist",
            Self::States { needed } => {
                return write!(f, "circuit has {needed} independent states");
            }
            Self::VoltageLoop => "voltage sources form a loop",
            Self::Floating => "a node has no resolvable path to the reference",
            Self::InterruptedCurrent => "an inductor or source current has no path",
            Self::State => "state value is not finite or not independent",
            Self::Conduction => "no consistent conduction pattern",
            Self::Events => "too many events in one interval",
            Self::Periodic => "periodic state did not settle",
            Self::Aims => "aims do not fit the unknown durations",
            Self::Times => "no switching times meet the aims",
            Self::Mode(error) => return error.fmt(f),
        })
    }
}
impl std::error::Error for CircuitError {}
