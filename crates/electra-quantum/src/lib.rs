//! Quantum gate circuits.
//!
//! - [`GateCircuit`]: gates on qubits, their dependencies, depth and [schedule](GateCircuit::schedule).
//! - [`Pure`]: state without noise, of up to 30 qubits.
//! - [`Mixed`]: state with noise, of up to 13 qubits, from relaxation and dephasing times.
//!
//! Qubit `k` is bit `k` of the index of a state, so that index 1 has qubit 0 in state one.
//!
//! `electra-ac` and `electra-circuit` model the hardware: resonators, Josephson junctions and the
//! lifetimes of their modes. These lifetimes are what [`Relaxation`] takes.
//!
//! ```
//! use electra_quantum::{Gate, GateCircuit, Pure};
//! let mut circuit = GateCircuit::new(3)?;
//! circuit.add(Gate::H, &[0])?.add(Gate::Cx, &[0, 1])?.add(Gate::Cx, &[1, 2])?;
//! let state = Pure::zero(3)?.after(&circuit)?;
//! assert!((state.probability(0b000) - 0.5).abs() < 1e-15);
//! assert!((state.probability(0b111) - 0.5).abs() < 1e-15);
//! assert_eq!(circuit.depth(), 3);
//! # Ok::<(), electra_quantum::QuantumError>(())
//! ```
mod circuit;
mod error;
mod gate;
mod kernel;
mod state;

pub use circuit::{GateCircuit, GateTimes, Operation, Scheduled};
pub use error::QuantumError;
pub use gate::Gate;
pub use state::{Mixed, Pauli, Pure, Relaxation};
