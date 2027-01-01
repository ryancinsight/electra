//! States of qubits without and with noise.
use crate::kernel::apply;
use crate::{Gate, GateCircuit, GateTimes, QuantumError};
use aequitas::systems::si::quantities::Time;
use eunomia::Complex64;

const ZERO: Complex64 = Complex64::new(0., 0.);
const ONE: Complex64 = Complex64::new(1., 0.);

/// Axis of a measurement.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pauli {
    /// The x axis.
    X,
    /// The y axis.
    Y,
    /// The z axis, along which zero is +1 and one is −1.
    Z,
}

impl Pauli {
    fn gate(self) -> Gate {
        match self {
            Self::X => Gate::X,
            Self::Y => Gate::Y,
            Self::Z => Gate::Z,
        }
    }
}

/// State of qubits without noise.
#[derive(Clone, Debug)]
pub struct Pure {
    qubits: usize,
    amplitudes: Vec<Complex64>,
}

/// Lifetimes of a qubit.
#[derive(Clone, Copy, Debug)]
pub struct Relaxation {
    /// Time in which the excess of one over zero falls to 1/e (T1).
    pub energy: Time,
    /// Time in which the phase falls to 1/e (T2), at most twice the other one.
    pub phase: Time,
}

/// Density matrix of qubits, for states with noise.
#[derive(Clone, Debug)]
pub struct Mixed {
    qubits: usize,
    /// Matrix as one vector. The row is in the upper bits of the index.
    entries: Vec<Complex64>,
}

fn size(qubits: usize, most: usize) -> Result<usize, QuantumError> {
    if qubits == 0 || qubits > most {
        return Err(QuantumError::Size(qubits));
    }
    Ok(1 << qubits)
}

fn fits(circuit: &GateCircuit, state: usize) -> Result<(), QuantumError> {
    let circuit = circuit.qubits();
    if circuit == state {
        Ok(())
    } else {
        Err(QuantumError::Mismatch { circuit, state })
    }
}

/// Check the qubits of a product of axes.
fn product(axes: &[(usize, Pauli)], qubits: usize) -> Result<(), QuantumError> {
    let places: Vec<usize> = axes.iter().map(|axis| axis.0).collect();
    let twice = (1..places.len()).any(|k| places[..k].contains(&places[k]));
    if twice || places.iter().any(|q| *q >= qubits) {
        return Err(QuantumError::Qubits(places));
    }
    Ok(())
}

impl Pure {
    /// Most qubits that a state can have. It then takes 16 GiB.
    pub const MOST: usize = 30;

    /// All qubits at zero.
    ///
    /// # Errors
    ///
    /// [`QuantumError::Size`] for none or more than [`Self::MOST`].
    pub fn zero(qubits: usize) -> Result<Self, QuantumError> {
        let mut amplitudes = vec![ZERO; size(qubits, Self::MOST)?];
        amplitudes[0] = ONE;
        Ok(Self { qubits, amplitudes })
    }

    /// The state after a circuit.
    ///
    /// # Errors
    ///
    /// [`QuantumError::Mismatch`] for another number of qubits.
    pub fn after(mut self, circuit: &GateCircuit) -> Result<Self, QuantumError> {
        fits(circuit, self.qubits)?;
        for operation in circuit.operations() {
            apply(
                &mut self.amplitudes,
                &operation.gate.matrix(),
                &operation.qubits,
            );
        }
        Ok(self)
    }

    /// Amplitudes by the index of the state.
    #[must_use]
    pub fn amplitudes(&self) -> &[Complex64] {
        &self.amplitudes
    }

    /// Probability to read this state, with qubit `k` in bit `k`. It is zero beyond the last one.
    #[must_use]
    pub fn probability(&self, state: usize) -> f64 {
        self.amplitudes.get(state).map_or(0., |a| a.norm_sqr())
    }

    /// Mean of the product of readings along axes, one for each qubit named.
    ///
    /// # Errors
    ///
    /// [`QuantumError::Qubits`] for a qubit that is not there or named twice.
    pub fn mean(&self, axes: &[(usize, Pauli)]) -> Result<f64, QuantumError> {
        product(axes, self.qubits)?;
        let mut turned = self.amplitudes.clone();
        for (qubit, axis) in axes {
            apply(&mut turned, &axis.gate().matrix(), &[*qubit]);
        }
        let products = self.amplitudes.iter().zip(&turned);
        Ok(products.map(|(a, b)| a.re * b.re + a.im * b.im).sum())
    }
}

impl Relaxation {
    fn valid(&self) -> bool {
        let [energy, phase] = [self.energy, self.phase].map(Time::into_base);
        // A hair for a dephasing time that was computed as twice the other one.
        energy > 0. && phase > 0. && phase <= 2. * energy * (1. + 1e-12)
    }

    /// Change of the four entries of one qubit in a time, by rows. Bit 0 is the column.
    fn channel(&self, time: f64) -> [Complex64; 16] {
        let lost = -(-time / self.energy.into_base()).exp_m1();
        let kept = (-time / self.phase.into_base()).exp();
        let mut matrix = [ZERO; 16];
        matrix[0] = ONE;
        matrix[3] = Complex64::new(lost, 0.);
        matrix[5] = Complex64::new(kept, 0.);
        matrix[10] = Complex64::new(kept, 0.);
        matrix[15] = Complex64::new(1. - lost, 0.);
        matrix
    }
}

impl Mixed {
    /// Most qubits that a state can have. It then takes 1 GiB.
    pub const MOST: usize = 13;

    /// All qubits at zero.
    ///
    /// # Errors
    ///
    /// [`QuantumError::Size`] for none or more than [`Self::MOST`].
    pub fn zero(qubits: usize) -> Result<Self, QuantumError> {
        let states = size(qubits, Self::MOST)?;
        let mut entries = vec![ZERO; states * states];
        entries[0] = ONE;
        Ok(Self { qubits, entries })
    }

    fn act(&mut self, gate: &Gate, qubits: &[usize]) {
        let matrix = gate.matrix();
        let rows: Vec<usize> = qubits.iter().map(|q| q + self.qubits).collect();
        apply(&mut self.entries, &matrix, &rows);
        let conjugate: Vec<Complex64> = matrix.iter().map(|m| m.conj()).collect();
        apply(&mut self.entries, &conjugate, qubits);
    }

    fn wait(&mut self, qubit: usize, time: f64, relaxation: &Relaxation) {
        if time > 0. {
            let bits = [qubit, qubit + self.qubits];
            apply(&mut self.entries, &relaxation.channel(time), &bits);
        }
    }

    /// The state after a circuit without noise.
    ///
    /// # Errors
    ///
    /// [`QuantumError::Mismatch`] for another number of qubits.
    pub fn after(mut self, circuit: &GateCircuit) -> Result<Self, QuantumError> {
        fits(circuit, self.qubits)?;
        for operation in circuit.operations() {
            self.act(&operation.gate, &operation.qubits);
        }
        Ok(self)
    }

    /// The state at the end of a schedule in which each qubit relaxes toward zero all the time.
    ///
    /// The change of a gate is put at its end, after the relaxation of its duration. Errors of
    /// the gates themselves are not in this model. `relaxation` has an entry for each qubit.
    ///
    /// # Errors
    ///
    /// [`QuantumError`] for lifetimes or gate times that are not possible or do not fit.
    pub fn relaxing(
        mut self,
        circuit: &GateCircuit,
        times: &GateTimes,
        relaxation: &[Relaxation],
    ) -> Result<Self, QuantumError> {
        fits(circuit, self.qubits)?;
        if relaxation.len() != self.qubits || !relaxation.iter().all(Relaxation::valid) {
            return Err(QuantumError::Relaxation);
        }
        let schedule = circuit.schedule(times)?;
        let mut reached = vec![0.; self.qubits];
        for (operation, span) in circuit.operations().iter().zip(&schedule.spans) {
            let end = span[1].into_base();
            for &qubit in &operation.qubits {
                self.wait(qubit, end - reached[qubit], &relaxation[qubit]);
                reached[qubit] = end;
            }
            self.act(&operation.gate, &operation.qubits);
        }
        let total = schedule.total.into_base();
        for qubit in 0..self.qubits {
            self.wait(qubit, total - reached[qubit], &relaxation[qubit]);
        }
        Ok(self)
    }

    /// Probability to read this state, with qubit `k` in bit `k`. It is zero beyond the last one.
    #[must_use]
    pub fn probability(&self, state: usize) -> f64 {
        let states = 1 << self.qubits;
        if state >= states {
            return 0.;
        }
        self.entries[state * states + state].re
    }

    /// Mean of the product of readings along axes, one for each qubit named.
    ///
    /// # Errors
    ///
    /// [`QuantumError::Qubits`] for a qubit that is not there or named twice.
    pub fn mean(&self, axes: &[(usize, Pauli)]) -> Result<f64, QuantumError> {
        product(axes, self.qubits)?;
        let mut turned = self.entries.clone();
        for (qubit, axis) in axes {
            apply(&mut turned, &axis.gate().matrix(), &[*qubit + self.qubits]);
        }
        let states = 1 << self.qubits;
        Ok((0..states).map(|k| turned[k * states + k].re).sum())
    }

    /// Probability to find `pure` in a measurement that has it as one of its results. It is one if
    /// both states are the same.
    ///
    /// # Errors
    ///
    /// [`QuantumError::Mismatch`] for another number of qubits.
    pub fn fidelity(&self, pure: &Pure) -> Result<f64, QuantumError> {
        if pure.qubits != self.qubits {
            return Err(QuantumError::Mismatch {
                circuit: pure.qubits,
                state: self.qubits,
            });
        }
        let states = 1 << self.qubits;
        let rows = self.entries.chunks_exact(states).zip(&pure.amplitudes);
        Ok(rows
            .map(|(row, a)| {
                let sum = row
                    .iter()
                    .zip(&pure.amplitudes)
                    .fold(ZERO, |sum, (x, b)| sum + *x * *b);
                (a.conj() * sum).re
            })
            .sum())
    }
}
