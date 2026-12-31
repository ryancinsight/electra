//! Checks for what a nominal run of a switched circuit does not show.
//!
//! A simulation with the wanted gate times proves that the circuit works with these
//! times. It does not say what happens when a driver is late, a pulse is missing or a
//! part is beyond its rating, because nobody asked. The checks here ask:
//!
//! - [`SwitchedNetlist::shorts`] lists the smallest sets of switches that together join
//!   two supply levels. It reads the connections and needs no times.
//! - [`SwitchedNetlist::stranded`] lists the ends of a coil whose current has no path in
//!   a gate state, with the voltage that the current then makes.
//! - [`Timeline::tight`] compares the gaps of a gate pattern with the errors of a real
//!   [`GateDriver`], and [`Timeline::brief`] its pulses with the shortest that the
//!   driver passes.
//! - [`Campaign`] runs single faults: an edge early or late, a pulse lost, a gate that
//!   stays on, a shorted transistor, a shorted or broken load, a driver without supply, a
//!   stop at any instant. It returns the largest voltage and current of every [`Device`]
//!   beside its [`Rating`].
//! - [`SwitchedCircuit::closings`] gives the voltage against which each switch closes, and
//!   how much it changes if the edge or the ring of the node moves a little.
//! - [`WindingSense::reading`] gives what a winding with a leaking integrator sees of a periodic
//!   coil current.
//! - [`CurrentSense::error`] turns the offset, the wires and the delay of a real current reading
//!   into an error in ampere at the slope of the circuit.
//! - [`Correction::largest_part`] tells which part of a computed correction a controller may
//!   apply before it swings.
//! - [`SwitchedCircuit::references`] follows the reference of a control interface and tells
//!   whether a command reaches it.
//! - [`SwitchedNetlist::unrated`] names the switches and diodes that no rating covers,
//!   so that a part without a check is seen.
//!
//! ```
//! use electra_circuit::transient::{Inductance, Time, circuit::{GROUND, SwitchedNetlist}};
//! use electra_circuit::transient::circuit::qualify::{GateDriver, Timeline, Window, Wiring};
//! use electra_circuit::{ElectricPotential, ElectricalImpedance};
//!
//! let (volt, ohm) = (ElectricPotential::from_base, ElectricalImpedance::from_base);
//! let mut net = SwitchedNetlist::new();
//! let (bus, swing, out) = (net.node(), net.node(), net.node());
//! net.voltage(bus, GROUND, volt(48.))?;
//! let high = net.switch(bus, swing, ohm(0.01))?;
//! let low = net.switch(swing, GROUND, ohm(0.01))?;
//! net.inductor(swing, out, Inductance::from_base(10e-6))?;
//!
//! let shorts = net.shorts(&Wiring::default());
//! assert_eq!(shorts[0].closed, [high, low]);
//!
//! // A gap of 2 ns does not survive a driver whose outputs differ by 3.4 ns.
//! let ns = |t: f64| Time::from_base(t * 1e-9);
//! let window = |switch, on, off| Window { switch, on: ns(on), off: ns(off) };
//! let gates = Timeline::periodic(&[window(high, 0., 400.), window(low, 402., 990.)], ns(1000.), 2)?;
//! let driver = GateDriver { mismatch: ns(3.4), pulse: ns(4.) };
//! let tight = gates.tight(&shorts, &driver);
//! assert!((tight[0].gap.into_base() - 2e-9).abs() < 1e-18);
//! # Ok::<(), electra_circuit::transient::circuit::CircuitError>(())
//! ```
mod campaign;
mod closing;
mod command;
mod feedback;
mod hazard;
mod sense;
mod stress;
mod switching_time;
mod timeline;
mod winding;

pub use campaign::{Campaign, Case, Check, Fault, Permit, Protection, Report, Stop, Trip, Worst};
pub use closing::{Closing, Drift};
pub use command::{CommandLink, Reference, Refused};
pub use feedback::{Correction, DiscreteLoopAudit, NoisePropagation, OptimalDamping, RobustMargin};
pub use hazard::{Short, Stranded, Wiring};
pub use sense::{CurrentSense, SenseError};
pub use stress::{Device, Rating, Stress, Transistor, TransistorSpec, Watch};
pub use switching_time::{
    DeadTimeBudget, DelayCorners, DriverTiming, LeadTimeBudget, SlewRate, SwitchChargeSpec,
    SwitchingTimes, ZvsTransitionResult, ZvsTransitionSpec,
};
pub use timeline::{
    AsymmetricGap, Edge, EdgeCompensation, EdgeWindowShift, Gap, GateDriver, Timeline, Window,
};
pub use winding::WindingSense;

#[cfg(doc)]
use super::{SwitchedCircuit, SwitchedNetlist};
