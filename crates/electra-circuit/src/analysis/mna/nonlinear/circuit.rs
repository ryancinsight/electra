//! Connection of devices to the nodes of a linear circuit.
use super::device::Model;
use super::solve::Session;
use super::{
    HarmonicBalancePoint, HarmonicBalanceSpec, InitialConditions, NewtonOptions, NonlinearError,
    NonlinearPoint, ShootingResult, ShootingSpec, SmallSignal, TransientAccuracy, TwoToneHbPoint,
    TwoToneHbSpec, hb, tran,
};
use crate::names::Names;
use crate::netlist::behavioral::BehavioralExpr;
use crate::semiconductor::{Bipolar, Channel, DiodeModel, Mosfet, PowerMosfet};
use crate::{
    Circuit, Dimensionless, ElectricPotential, ElectricalImpedance, Element, Part, Resistor,
    TranError, TranSpec, Transient, device::Controlled,
};
use std::collections::{HashMap, HashSet};

/// A device with the node of each terminal.
#[derive(Clone, Copy)]
pub(super) struct Placed<M, const N: usize> {
    pub nodes: [usize; N],
    pub model: M,
    /// First of its terminals in the list of all device currents.
    pub at: usize,
}

impl<M, const N: usize> Placed<M, N> {
    /// Nodes of pairs of terminals.
    fn ends(&self, pairs: &'static [[usize; 2]]) -> impl Iterator<Item = [usize; 2]> {
        pairs.iter().map(|pair| pair.map(|k| self.nodes[k]))
    }
}

/// A placed behavioral current source `I(plus -> minus) = expr(V(controls))`.
#[derive(Clone)]
pub(super) struct PlacedBehavioral {
    pub plus: usize,
    pub minus: usize,
    pub controls: Vec<usize>,
    pub expr: BehavioralExpr,
    pub at: usize,
}

/// Linear parts and devices, with `D` as the model of a diode and `P` as that of a power
/// MOSFET.
pub(super) struct Network<'m, D, P> {
    pub circuit: Circuit,
    pub names: Names,
    /// End of the terminals of each device, after a leading zero.
    pub ends: Vec<usize>,
    pub diodes: Vec<Placed<D, 2>>,
    pub bipolars: Vec<Placed<&'m Bipolar, 4>>,
    pub mosfets: Vec<Placed<&'m Mosfet, 4>>,
    pub power_mosfets: Vec<Placed<P, 3>>,
    pub behaviorals: Vec<PlacedBehavioral>,
}

/// Network whose models solve their series resistances themselves. This is the quickest way
/// to the direct currents.
pub(super) type Closed<'m> = Network<'m, &'m DiodeModel, &'m PowerMosfet>;

/// Network with a node behind each series resistance that lies before a charge.
pub(super) type Open<'m> = Network<'m, DiodeModel, Channel>;

impl<D, P> Network<'_, D, P> {
    /// Whether there are no devices.
    pub fn is_linear(&self) -> bool {
        self.diodes.is_empty()
            && self.bipolars.is_empty()
            && self.mosfets.is_empty()
            && self.power_mosfets.is_empty()
            && self.behaviorals.is_empty()
    }

    /// Node behind a lead resistance, or the outer node without one.
    fn lead(&mut self, name: &str, part: &str, outer: usize, r: ElectricalImpedance) -> usize {
        if r == ElectricalImpedance::default() {
            return outer;
        }
        let inner = self.circuit.names.push(name, part);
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
}

impl<D: Model<2>, P: Model<3>> Network<'_, D, P> {
    /// Pairs of nodes that a device can connect for direct current.
    pub fn paths(&self) -> Vec<[usize; 2]> {
        fn of<M: Model<N>, const N: usize>(
            devices: &[Placed<M, N>],
        ) -> impl Iterator<Item = [usize; 2]> {
            devices.iter().flat_map(|device| device.ends(M::PATHS))
        }
        of(&self.diodes)
            .chain(of(&self.bipolars))
            .chain(of(&self.mosfets))
            .chain(of(&self.power_mosfets))
            .chain(self.behaviorals.iter().map(|b| [b.plus, b.minus]))
            .collect()
    }

    /// Nodes at both ends of every charge in a device, by kind of device.
    pub fn stores(&self) -> impl Iterator<Item = [usize; 2]> {
        fn of<M: Model<N>, const N: usize>(
            devices: &[Placed<M, N>],
        ) -> impl Iterator<Item = [usize; 2]> {
            devices.iter().flat_map(|device| device.ends(M::STORES))
        }
        of(&self.diodes)
            .chain(of(&self.bipolars))
            .chain(of(&self.mosfets))
            .chain(of(&self.power_mosfets))
    }
}

impl<'m> Closed<'m> {
    /// The same network for analyses that store charge, and the potentials of its nodes for
    /// those of this one. The nodes and parts of this network come first and keep their
    /// places. Returns `None` for potentials outside the range of a model.
    pub fn open(&self, volts: &[f64]) -> Option<(Open<'m>, Vec<f64>)> {
        let mut open = Network {
            circuit: Circuit {
                names: self.circuit.names.clone(),
                part_names: self.circuit.part_names.clone(),
                ..self.circuit.values()
            },
            names: Names::default(),
            ends: vec![0],
            diodes: Vec::with_capacity(self.diodes.len() + self.power_mosfets.len()),
            bipolars: self.bipolars.clone(),
            mosfets: self.mosfets.clone(),
            power_mosfets: Vec::with_capacity(self.power_mosfets.len()),
            behaviorals: self.behaviorals.clone(),
        };
        let mut volts = volts.to_vec();
        for d in &self.diodes {
            open.charged_diode(d.nodes, d.model, &mut volts)?;
        }
        for p in &self.power_mosfets {
            let [drain, gate, source] = p.nodes;
            let across = |a: usize, b: usize| ElectricPotential::from_base(volts[a] - volts[b]);
            let point = p.model.at(across(gate, source), across(drain, source))?;
            let [vgs, vds] = point.channel.map(|v| v.into_base());
            let inner_source = open.lead("", "", source, p.model.source_resistance());
            if inner_source != source {
                volts.push(volts[gate] - vgs);
            }
            let inner_drain = open.lead("", "", drain, p.model.drain_resistance());
            if inner_drain != drain {
                volts.push(volts[inner_source] + vds);
            }
            let model = *p.model.channel();
            open.power_mosfets.push(Placed {
                nodes: [inner_drain, gate, inner_source],
                model,
                at: 0,
            });
            let body = if model.sign() > 0. {
                [source, drain]
            } else {
                [drain, source]
            };
            open.charged_diode(body, p.model.body(), &mut volts)?;
        }
        Some((open, volts))
    }
}

impl Open<'_> {
    fn charged_diode(
        &mut self,
        [anode, cathode]: [usize; 2],
        model: &DiodeModel,
        volts: &mut Vec<f64>,
    ) -> Option<()> {
        let (nodes, model) = if model.stores() {
            let inner = self.lead("", "", anode, model.series());
            if inner != anode {
                let across = model.across(volts[anode] - volts[cathode])?;
                volts.push(volts[cathode] + across);
            }
            ([inner, cathode], model.junction())
        } else {
            ([anode, cathode], model.clone())
        };
        self.diodes.push(Placed {
            nodes,
            model,
            at: 0,
        });
        Some(())
    }
}

/// Linear circuit with semiconductor devices.
///
/// The devices borrow their models, so many of them can share one. Terminals connect to
/// the nodes of the deck by name, without regard to ASCII case; a name that the deck does
/// not have makes a new node.
pub struct NonlinearCircuit<'m> {
    pub(super) net: Closed<'m>,
    nodes: HashMap<String, usize>,
    /// Names of all parts and devices.
    labels: HashSet<String>,
}

impl<'m> NonlinearCircuit<'m> {
    /// Start from the linear parts of a circuit.
    #[must_use]
    pub fn new(circuit: Circuit) -> Self {
        let nodes = circuit.names.iter().enumerate();
        let labels = circuit.part_names.iter();
        Self {
            labels: labels.map(str::to_ascii_lowercase).collect(),
            nodes: nodes
                .map(|(at, n)| (n.to_ascii_lowercase(), at))
                .chain([("gnd".into(), 0)])
                .collect(),
            net: Network {
                circuit,
                names: Names::default(),
                ends: vec![0],
                diodes: Vec::new(),
                bipolars: Vec::new(),
                mosfets: Vec::new(),
                power_mosfets: Vec::new(),
                behaviorals: Vec::new(),
            },
        }
    }

    /// The linear parts, with those that devices have added.
    pub(crate) fn linear(&self) -> &Circuit {
        &self.net.circuit
    }

    fn node(&mut self, name: &str) -> usize {
        let fresh = self.net.circuit.names.len();
        let node = *self.nodes.entry(name.to_ascii_lowercase()).or_insert(fresh);
        if node == fresh {
            self.net.circuit.names.push("", name);
        }
        node
    }

    /// Reserve a name and return the position of the first terminal current.
    fn name(&mut self, name: &str, terminals: usize) -> Result<usize, NonlinearError> {
        if !self.labels.insert(name.to_ascii_lowercase()) {
            return Err(NonlinearError::DuplicateName(name.to_owned()));
        }
        self.net.names.push("", name);
        let at = self.net.ends[self.net.ends.len() - 1];
        self.net.ends.push(at + terminals);
        Ok(at)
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
        self.net.diodes.push(Placed { nodes, model, at });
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
        let collector = self
            .net
            .lead(name, "#collector", outer[0], model.collector_resistance());
        let emitter = self
            .net
            .lead(name, "#emitter", outer[2], model.emitter_resistance());
        let inner = if model.base_resistance() == ElectricalImpedance::default() {
            outer[1]
        } else {
            let inner = self.net.circuit.names.len();
            self.net.circuit.names.push(name, "#base");
            inner
        };
        let nodes = [collector, outer[1], inner, emitter];
        self.net.bipolars.push(Placed { nodes, model, at });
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
        self.net.mosfets.push(Placed { nodes, model, at });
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
        self.net.power_mosfets.push(Placed { nodes, model, at });
        Ok(())
    }

    /// Connect a behavioral current source `I(plus -> minus) = expr(V(...))`.
    pub fn behavioral_current(
        &mut self,
        name: &str,
        [plus, minus]: [&str; 2],
        expr: BehavioralExpr,
    ) -> Result<(), NonlinearError> {
        let at = self.name(name, 2)?;
        let plus = self.node(plus);
        let minus = self.node(minus);
        let controls = expr.node_names().iter().map(|n| self.node(n)).collect();
        self.net.behaviorals.push(PlacedBehavioral {
            plus,
            minus,
            controls,
            expr,
            at,
        });
        Ok(())
    }

    /// Connect a behavioral voltage source `V(plus, minus) = expr(V(...))`.
    ///
    /// Implemented via an internal auxiliary node `{name}#aux` with a `1 Ω` shunt resistor
    /// driven by the behavioral expression and buffered to `[plus, minus]` through a unity-gain
    /// linear VCVS, keeping the exact Jacobian across DC, AC, transient, and harmonic balance.
    pub fn behavioral_voltage(
        &mut self,
        name: &str,
        [plus, minus]: [&str; 2],
        expr: BehavioralExpr,
    ) -> Result<(), NonlinearError> {
        let at = self.name(name, 2)?;
        let plus = self.node(plus);
        let minus = self.node(minus);
        let controls: Vec<usize> = expr.node_names().iter().map(|n| self.node(n)).collect();
        let aux = self.net.circuit.names.push(name, "#aux");
        let branch = self.net.circuit.branches.len();
        self.net.circuit.branches.push(Resistor {
            from: aux,
            to: 0,
            conductance: crate::ElectricConductance::from_base(1.),
        });
        self.net.circuit.part_names.push(name, "#load");
        self.net.circuit.parts.push(Part {
            positive: aux,
            negative: 0,
            element: Element::Resistor { branch },
            waveform: None,
        });
        let ctrl_idx = self.net.circuit.controlled.len();
        self.net.circuit.controlled.push(Controlled::VoltageGain(
            [aux, 0],
            Dimensionless::from_base(1.),
        ));
        self.net.circuit.part_names.push(name, "#buf");
        self.net.circuit.parts.push(Part {
            positive: plus,
            negative: minus,
            element: Element::Controlled(ctrl_idx),
            waveform: None,
        });
        // Current flowing 0 -> aux injects +expr(v) into aux, so V(aux) = expr(v).
        self.net.behaviorals.push(PlacedBehavioral {
            plus: 0,
            minus: aux,
            controls,
            expr,
            at,
        });
        Ok(())
    }

    /// Solve the DC bias with every source at its value in the deck.
    ///
    /// A circuit with several solutions, such as a flip-flop, gives the one that the
    /// iteration reaches from rest. That one can be the unstable state between the others.
    pub fn operating_point(
        &self,
        options: NewtonOptions,
    ) -> Result<NonlinearPoint<'_>, NonlinearError> {
        let mut session = Session::new(&self.net, options, None)?;
        session.run(None)?;
        Ok(session.point)
    }

    /// Linearize the circuit at its DC operating point, for its response to small signals.
    pub fn small_signal(
        &self,
        options: NewtonOptions,
    ) -> Result<SmallSignal<'_, 'm>, NonlinearError> {
        SmallSignal::new(self, options)
    }

    /// Run the transient analysis of the `.tran` card with the default accuracy.
    pub fn transient(&self, options: NewtonOptions) -> Result<Transient, NonlinearError> {
        let missing = NonlinearError::Transient(TranError::MissingDirective);
        self.transient_with(self.net.circuit.tran.ok_or(missing)?, options)
    }

    /// Run a transient analysis with the default accuracy.
    pub fn transient_with(
        &self,
        spec: TranSpec,
        options: NewtonOptions,
    ) -> Result<Transient, NonlinearError> {
        self.transient_within(spec, options, TransientAccuracy::default())
    }

    /// Run a transient analysis that keeps the error of each step within `accuracy`.
    ///
    /// It starts from the operating point with the sources at their values for time zero.
    /// Steps end at every output and at every corner of a source. They are at most as long as
    /// the print step or the maximum step of `spec`, which [`Transient::step`] returns, and
    /// shorter where the accuracy or Newton's method asks for it. At a jump of a source the
    /// output is the one after it, up to 3e-4 of a print step later.
    ///
    /// `max_iterations` counts for the start and for each stage of a step.
    pub fn transient_within(
        &self,
        spec: TranSpec,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<Transient, NonlinearError> {
        tran::run(self, spec, options, accuracy)
    }

    /// Run a transient analysis starting from explicit `.ic` node voltages and inductor currents.
    pub fn transient_with_ic(
        &self,
        spec: TranSpec,
        ic: &InitialConditions,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<Transient, NonlinearError> {
        tran::run_with_ic(self, spec, ic, options, accuracy)
    }

    /// Solve periodic steady-state (PSS) via Shooting-Newton with Floquet stability multipliers.
    pub fn shooting_pss(
        &self,
        spec: &ShootingSpec,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<ShootingResult, NonlinearError> {
        tran::pss::run(self, spec, options, accuracy)
    }

    /// Solve single-tone multi-harmonic balance (periodic steady-state and THD).
    pub fn harmonic_balance(
        &self,
        spec: &HarmonicBalanceSpec,
        options: NewtonOptions,
    ) -> Result<HarmonicBalancePoint, NonlinearError> {
        hb::run(self, spec, options)
    }

    /// Solve two-tone intermodulation harmonic balance (`IM3`, `IIP3`, `OIP3`).
    pub fn two_tone_harmonic_balance(
        &self,
        spec: &TwoToneHbSpec,
        options: NewtonOptions,
    ) -> Result<TwoToneHbPoint, NonlinearError> {
        hb::run_two_tone(self, spec, options)
    }
}
