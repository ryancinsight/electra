//! Sequence of gates and what depends on what.
use crate::{Gate, QuantumError};
use aequitas::systems::si::quantities::Time;

/// Gate on its qubits.
#[derive(Clone, Debug, PartialEq)]
pub struct Operation {
    /// The gate.
    pub gate: Gate,
    /// Qubits in the order of the gate.
    pub qubits: Vec<usize>,
}

/// Gates on a number of qubits, in order.
#[derive(Clone, Debug, PartialEq)]
pub struct GateCircuit {
    qubits: usize,
    operations: Vec<Operation>,
}

/// Duration of gates by the number of their qubits.
#[derive(Clone, Copy, Debug)]
pub struct GateTimes {
    /// Gate on one qubit.
    pub one: Time,
    /// Gate on two qubits.
    pub two: Time,
    /// Gate on three qubits.
    pub three: Time,
}

impl GateTimes {
    fn of(&self, gate: &Gate) -> f64 {
        match gate.qubits() {
            1 => self.one,
            2 => self.two,
            _ => self.three,
        }
        .into_base()
    }
}

/// Start and end of each gate if each starts as soon as its qubits are free.
#[derive(Clone, Debug)]
pub struct Scheduled {
    /// Start and end of the operations, in their order.
    pub spans: Vec<[Time; 2]>,
    /// End of the last one.
    pub total: Time,
}

impl GateCircuit {
    /// Circuit without gates.
    ///
    /// # Errors
    ///
    /// [`QuantumError::Size`] for no qubits or more than a million.
    pub fn new(qubits: usize) -> Result<Self, QuantumError> {
        if qubits == 0 || qubits > 1_000_000 {
            return Err(QuantumError::Size(qubits));
        }
        Ok(Self {
            qubits,
            operations: Vec::new(),
        })
    }

    /// Add a gate after the others.
    ///
    /// # Errors
    ///
    /// [`QuantumError::Qubits`] or [`QuantumError::Gate`].
    pub fn add(&mut self, gate: Gate, qubits: &[usize]) -> Result<&mut Self, QuantumError> {
        let twice = (1..qubits.len()).any(|k| qubits[..k].contains(&qubits[k]));
        if twice || qubits.len() != gate.qubits() || qubits.iter().any(|q| *q >= self.qubits) {
            return Err(QuantumError::Qubits(qubits.to_vec()));
        }
        if !gate.valid() {
            return Err(QuantumError::Gate);
        }
        self.operations.push(Operation {
            gate,
            qubits: qubits.to_vec(),
        });
        Ok(self)
    }

    /// Number of qubits.
    #[must_use]
    pub fn qubits(&self) -> usize {
        self.qubits
    }

    /// The gates in order.
    #[must_use]
    pub fn operations(&self) -> &[Operation] {
        &self.operations
    }

    /// For each gate those right before it on its qubits.
    fn before(&self) -> Vec<Vec<usize>> {
        let mut last = vec![None; self.qubits];
        let mut all = Vec::with_capacity(self.operations.len());
        for (at, operation) in self.operations.iter().enumerate() {
            let mut before: Vec<usize> = operation
                .qubits
                .iter()
                .filter_map(|q| last[*q].replace(at))
                .collect();
            before.sort_unstable();
            before.dedup();
            all.push(before);
        }
        all
    }

    /// What depends on what: a pair of each gate and the next one on each of its qubits, by place.
    /// Every order that keeps the first of each pair before the second gives the same result. The
    /// pairs are the edges of a graph without loops, such as `electra_graph::Digraph` takes.
    #[must_use]
    pub fn dependencies(&self) -> Vec<(usize, usize)> {
        let gates = self.before().into_iter().enumerate();
        gates
            .flat_map(|(at, before)| before.into_iter().map(move |before| (before, at)))
            .collect()
    }

    /// Gates that can act at the same time, each in the first layer that is possible.
    #[must_use]
    pub fn layers(&self) -> Vec<Vec<usize>> {
        let mut layer_of = Vec::with_capacity(self.operations.len());
        let mut layers: Vec<Vec<usize>> = Vec::new();
        for (at, before) in self.before().iter().enumerate() {
            let layer = before.iter().map(|b| layer_of[*b] + 1).max().unwrap_or(0);
            layer_of.push(layer);
            if layer == layers.len() {
                layers.push(Vec::new());
            }
            layers[layer].push(at);
        }
        layers
    }

    /// Number of layers.
    #[must_use]
    pub fn depth(&self) -> usize {
        self.layers().len()
    }

    /// Times of the gates if each starts as soon as its qubits are free.
    ///
    /// # Errors
    ///
    /// [`QuantumError::Time`] for a duration that is negative or not finite.
    pub fn schedule(&self, times: &GateTimes) -> Result<Scheduled, QuantumError> {
        let all = [times.one, times.two, times.three].map(Time::into_base);
        if !all.iter().all(|t| t.is_finite() && *t >= 0.) {
            return Err(QuantumError::Time);
        }
        let mut free = vec![0_f64; self.qubits];
        let mut spans = Vec::with_capacity(self.operations.len());
        for operation in &self.operations {
            let start = operation.qubits.iter().map(|q| free[*q]).fold(0., f64::max);
            let end = start + times.of(&operation.gate);
            operation.qubits.iter().for_each(|q| free[*q] = end);
            spans.push([start, end].map(Time::from_base));
        }
        Ok(Scheduled {
            spans,
            total: Time::from_base(free.into_iter().fold(0., f64::max)),
        })
    }
}
