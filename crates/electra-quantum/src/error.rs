use std::fmt;

/// Why a circuit or a state is refused.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum QuantumError {
    /// This number of qubits is zero or more than the kind of state can hold.
    Size(usize),
    /// A gate has the wrong number of qubits, one of them twice, or one that is not there.
    Qubits(Vec<usize>),
    /// The circuit and the state have different numbers of qubits.
    Mismatch {
        /// Qubits of the circuit.
        circuit: usize,
        /// Qubits of the state.
        state: usize,
    },
    /// An angle or a matrix is not finite, or the matrix is not unitary.
    Gate,
    /// Relaxation times need to be positive, with the dephasing time at most twice the
    /// relaxation time.
    Relaxation,
    /// A time of a gate is negative or not finite.
    Time,
}

impl fmt::Display for QuantumError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Size(n) => write!(f, "a state of {n} qubits is not possible here"),
            Self::Qubits(qubits) => write!(f, "qubits {qubits:?} do not fit the gate or circuit"),
            Self::Mismatch { circuit, state } => {
                write!(f, "the circuit has {circuit} qubits and the state {state}")
            }
            Self::Gate => write!(f, "a gate must be finite and unitary"),
            Self::Relaxation => write!(f, "times must be positive, and T2 at most twice T1"),
            Self::Time => write!(f, "the time of a gate must be finite and not negative"),
        }
    }
}

impl std::error::Error for QuantumError {}
