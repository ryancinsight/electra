//! Event-driven simulation of digital circuits.
//!
//! - [`Logic`]: nets with four [levels](Level), gates, flip-flops, latches, clocks and stimuli.
//! - [`Block`]: control logic written in Rust, such as the state machine of a pulse-width modulator.
//! - [`Simulation`]: runs them event by event, keeps the waves, and reports violated setup and hold
//!   times.
//!
//! [`Mixed`] runs them together with a circuit of `electra-circuit`.
//!
//! Time has steps of one femtosecond, so that equal delays add up to equal times and every run of a
//! circuit gives the same result. Nothing is computed between events.
//!
//! ```
//! use aequitas::systems::si::quantities::Time;
//! use electra_logic::{Delay, Edge, Gate, Instant, Level, Logic, Simulation};
//! let ns = |x: f64| Time::from_base(x * 1e-9);
//! let mut logic = Logic::new();
//! let (clock, late, pulse) = (logic.net("clock"), logic.net("late"), logic.net("pulse"));
//! logic.clock("source", clock, ns(100.), ns(50.), ns(0.))?;
//! logic.gate("delay", Gate::Not, &[clock], late, Delay::both(ns(7.)))?;
//! logic.gate("and", Gate::And, &[clock, late], pulse, Delay::both(ns(1.)))?;
//! let mut simulation = Simulation::new(logic);
//! simulation.advance(Instant::new(ns(250.)).unwrap())?;
//! // Each rising edge of the clock gives a pulse as long as the delay.
//! let rises: Vec<Instant> = simulation.edges(pulse, Edge::Rise).collect();
//! let falls: Vec<Instant> = simulation.edges(pulse, Edge::Fall).collect();
//! assert_eq!(rises, [ns(101.), ns(201.)].map(|t| Instant::new(t).unwrap()));
//! assert_eq!(falls.last(), Some(&Instant::new(ns(208.)).unwrap()));
//! # Ok::<(), electra_logic::LogicError>(())
//! ```
mod block;
mod error;
mod level;
mod mixed;
mod netlist;
mod simulation;
mod ticks;
mod wave;

pub use block::{Block, Drive};
pub use error::LogicError;
pub use horae::time::Instant;
pub use level::{Gate, Level};
pub use mixed::{Driver, Mixed, MixedRun};
pub use netlist::{Delay, FlipFlop, Latch, Logic, Net};
pub use simulation::{Check, Simulation, Violation};
pub use wave::Edge;
