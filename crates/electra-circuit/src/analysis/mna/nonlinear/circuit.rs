//! Connection of devices to the nodes of a linear circuit.
use super::device::Model;
use super::solve::Session;
use super::{NewtonOptions, NonlinearError, NonlinearPoint, SmallSignal, tran};
use crate::names::Names;
use crate::semiconductor::{Bipolar, DiodeModel, Mosfet, PowerMosfet};
use crate::{
    Circuit, ElectricalImpedance, Element, Part, Resistor, TranError, TranSpec, Transient,
};
use std::collections::{HashMap, HashSet};

/// A device with the node of each terminal.
pub(super) struct Placed<'m, M, const N: usize> {
    pub nodes: [usize; N],
    pub model: &'m M,
    /// First of its terminals in the list of all device currents.
    pub at: usize,
}

/// Linear circuit with semiconductor devices.
///
/// The devices borrow their models, so many of them can share one. Terminals connect to
/// the nodes of the deck by name, without regard to ASCII case; a name that the deck does
/// not have makes a new node.
pub struct NonlinearCircuit<'m> {
    pub(super) circuit: Circuit,
    nodes: HashMap<String, usize>,
    /// Names of all parts and devices.
    labels: HashSet<String>,
    pub(super) names: Names,
    /// End of the terminals of each device, after a leading zero.
    pub(super) ends: Vec<usize>,
    pub(super) diodes: Vec<Placed<'m, DiodeModel, 2>>,
    pub(super) bipolars: Vec<Placed<'m, Bipolar, 4>>,
    pub(super) mosfets: Vec<Placed<'m, Mosfet, 4>>,
    pub(super) power_mosfets: Vec<Placed<'m, PowerMosfet, 3>>,
}

impl<'m> NonlinearCircuit<'m> {
    /// Start from the linear parts of a circuit.
    #[must_use]
    pub fn new(circuit: Circuit) -> Self {
        let nodes = circuit.names.iter().enumerate();
        let labels = circuit.part_names.iter();
        Self {
            labels: labels.map(str::to_ascii_lowercase).collect(),
            nodes: nodes.map(|(at, n)| (n.to_ascii_lowercase(), at)).collect(),
            circuit,
            names: Names::default(),
            ends: vec![0],
            diodes: Vec::new(),
            bipolars: Vec::new(),
            mosfets: Vec::new(),
            power_mosfets: Vec::new(),
        }
    }

    /// The linear parts, with those that devices have added.
    pub(crate) fn linear(&self) -> &Circuit {
        &self.circuit
    }

    fn node(&mut self, name: &str) -> usize {
        let fresh = self.circuit.names.len();
        let node = *self.nodes.entry(name.to_ascii_lowercase()).or_insert(fresh);
        if node == fresh {
            self.circuit.names.push("", name);
        }
        node
    }

    /// Reserve a name and return the position of the first terminal current.
    fn name(&mut self, name: &str, terminals: usize) -> Result<usize, NonlinearError> {
        if !self.labels.insert(name.to_ascii_lowercase()) {
            return Err(NonlinearError::DuplicateName(name.to_owned()));
        }
        self.names.push("", name);
        let at = self.ends[self.ends.len() - 1];
        self.ends.push(at + terminals);
        Ok(at)
    }

    /// Node behind a lead resistance, or the outer node without one.
    fn lead(&mut self, name: &str, part: &str, outer: usize, r: ElectricalImpedance) -> usize {
        if r == ElectricalImpedance::default() {
            return outer;
        }
        let inner = self.circuit.names.len();
        self.circuit.names.push(name, part);
        let branch = self.circuit.branches.len();
        self.circuit.branches.push(Resistor {
            from: outer,
            to: inner,
            conductance: r.reciprocal(),
        });
        self.circuit.part_names.push(name, part);
        self.circuit.parts.push(Part {
            positive: outer,
            negative: inner,
            element: Element::Resistor { branch },
            waveform: None,
        });
        inner
    }

    /// Connect a diode from anode to cathode.
    pub fn diode(
        &mut self,
        name: &str,
        [anode, cathode]: [&str; 2],
        model: &'m DiodeModel,
    ) -> Result<(), NonlinearError> {
        let at = self.name(name, 2)?;
        let nodes = [self.node(anode), self.node(cathode)];
        self.diodes.push(Placed { nodes, model, at });
        Ok(())
    }

    /// Connect a bipolar transistor by collector, base and emitter. Each of its lead
    /// resistances that is not zero makes an inner node.
    pub fn bipolar(
        &mut self,
        name: &str,
        [collector, base, emitter]: [&str; 3],
        model: &'m Bipolar,
    ) -> Result<(), NonlinearError> {
        let at = self.name(name, 3)?;
        let outer = [self.node(collector), self.node(base), self.node(emitter)];
        let collector = self.lead(name, "#collector", outer[0], model.collector_resistance());
        let emitter = self.lead(name, "#emitter", outer[2], model.emitter_resistance());
        let inner = if model.base_resistance() == ElectricalImpedance::default() {
            outer[1]
        } else {
            let inner = self.circuit.names.len();
            self.circuit.names.push(name, "#base");
            inner
        };
        let nodes = [collector, outer[1], inner, emitter];
        self.bipolars.push(Placed { nodes, model, at });
        Ok(())
    }

    /// Connect a level 1 MOSFET by drain, gate, source and bulk.
    pub fn mosfet(
        &mut self,
        name: &str,
        [drain, gate, source, bulk]: [&str; 4],
        model: &'m Mosfet,
    ) -> Result<(), NonlinearError> {
        let at = self.name(name, 4)?;
        let (drain, gate) = (self.node(drain), self.node(gate));
        let (source, bulk) = (self.node(source), self.node(bulk));
        let nodes = [drain, gate, bulk, source];
        self.mosfets.push(Placed { nodes, model, at });
        Ok(())
    }

    /// Connect a power MOSFET by drain, gate and source.
    pub fn power_mosfet(
        &mut self,
        name: &str,
        [drain, gate, source]: [&str; 3],
        model: &'m PowerMosfet,
    ) -> Result<(), NonlinearError> {
        let at = self.name(name, 3)?;
        let nodes = [self.node(drain), self.node(gate), self.node(source)];
        self.power_mosfets.push(Placed { nodes, model, at });
        Ok(())
    }

    /// Pairs of nodes that a device can connect for direct current.
    pub(super) fn paths(&self) -> Vec<[usize; 2]> {
        fn of<'a, M: Model<N>, const N: usize>(
            devices: &'a [Placed<'_, M, N>],
        ) -> impl Iterator<Item = [usize; 2]> + 'a {
            let pairs = |d: &'a Placed<'_, M, N>| M::PATHS.iter().map(|p| p.map(|k| d.nodes[k]));
            devices.iter().flat_map(pairs)
        }
        of(&self.diodes)
            .chain(of(&self.bipolars))
            .chain(of(&self.mosfets))
            .chain(of(&self.power_mosfets))
            .collect()
    }

    /// Solve the DC bias with every source at its value in the deck.
    ///
    /// A circuit with several solutions, such as a flip-flop, gives the one that the
    /// iteration reaches from rest. That one can be the unstable state between the others.
    pub fn operating_point(
        &self,
        options: NewtonOptions,
    ) -> Result<NonlinearPoint<'_>, NonlinearError> {
        let mut session = Session::new(self, options, None)?;
        session.run(None)?;
        Ok(session.point)
    }

    /// Linearize the circuit at its DC operating point for small-signal AC frequency analysis.
    pub fn small_signal(
        &self,
        options: NewtonOptions,
    ) -> Result<SmallSignal<'_, 'm>, NonlinearError> {
        SmallSignal::new(self, options)
    }

    /// Run a transient simulation using the deck's `.tran` or `.control tran` directive.
    pub fn transient(&self, options: NewtonOptions) -> Result<Transient, NonlinearError> {
        let spec = self
            .circuit
            .tran
            .ok_or(NonlinearError::Transient(TranError::MissingDirective))?;
        tran::run(self, spec, options)
    }

    /// Run a transient simulation with an explicit [`TranSpec`].
    pub fn transient_with(
        &self,
        spec: TranSpec,
        options: NewtonOptions,
    ) -> Result<Transient, NonlinearError> {
        tran::run(self, spec, options)
    }
}
