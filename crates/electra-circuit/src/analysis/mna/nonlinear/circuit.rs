//! Connection of devices to the nodes of a linear circuit.
use super::device::Model;
use super::nport::{PlacedNPort, TouchstoneNPortSpec, stamp_nport_wave_block};
use super::solve::Session;
use super::tline::{PlacedLine, TransmissionLine};
use super::{
    HarmonicBalancePoint, HarmonicBalanceSpec, InitialConditions, NewtonOptions, NonlinearError,
    NonlinearPoint, ShootingResult, ShootingSpec, SmallSignal, TranState, TransientAccuracy,
    TwoToneHbPoint, TwoToneHbSpec, hb, tran,
};
use crate::names::Names;
use crate::netlist::behavioral::BehavioralExpr;
use crate::semiconductor::{
    Bipolar, Channel, CompactModelPlugin, DiodeModel, EkvMosfet, Mosfet, PowerMosfet, Psp103,
};
use crate::{
    Capacitance, Circuit, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    Element, Inductance, PackedTransient, Part, Resistor, TranError, TranSignal, TranSpec,
    Transient, device::Controlled,
};
use std::collections::{HashMap, HashSet};
use std::panic::AssertUnwindSafe;
use std::sync::Arc;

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

/// A placed behavioral source (`I(plus -> minus) = expr(V(controls))`, or the internal
/// auxiliary current source backing a behavioral voltage source whose output branch is
/// `buffer_part`).
#[derive(Clone)]
pub(super) struct PlacedBehavioral {
    pub plus: usize,
    pub minus: usize,
    pub controls: Vec<usize>,
    pub expr: BehavioralExpr,
    pub at: usize,
    /// Part index of the unity-gain `{name}#buf` VCVS when backing `behavioral_voltage`.
    pub buffer_part: Option<usize>,
}

/// A placed dynamically-sized [`CompactModelPlugin`] instance with its circuit node mapping.
pub(super) struct PlacedPlugin {
    /// Device instance name (preserved across [`Closed::open`], which clears `open.names`).
    pub name: String,
    /// Circuit node index for each model node `0..model.total_nodes()` (outer/lead-opened
    /// terminals first, then internal collapsible nodes, then ground `0` if
    /// [`CompactModelPlugin::uses_ground_reference`] is `true`).
    pub nodes: Vec<usize>,
    /// Number of caller-visible external terminals (`model.num_terminals()`).
    pub external_terminals: usize,
    /// Shared compact model plugin implementation.
    pub model: AssertUnwindSafe<Arc<dyn CompactModelPlugin>>,
    /// First of its external terminals in the list of all device currents.
    pub at: usize,
}

impl Clone for PlacedPlugin {
    fn clone(&self) -> Self {
        Self {
            name: self.name.clone(),
            nodes: self.nodes.clone(),
            external_terminals: self.external_terminals,
            model: AssertUnwindSafe(Arc::clone(&self.model.0)),
            at: self.at,
        }
    }
}

impl PlacedPlugin {
    /// Each node inside the device and the one that it has the voltage of without a current.
    ///
    /// A model does not say which of its paths are leads. They are what conducts best without a
    /// voltage, so each inner node goes with the strongest conductance that leads to the
    /// terminals. A junction or the channel of an enhancement device hardly conducts then. A channel
    /// that conducts better than its leads without a voltage would be taken for one.
    pub fn inner(&self) -> Option<Vec<[usize; 2]>> {
        let total = self.nodes.len();
        let count = self.model.internal_nodes().len();
        let inside = self.external_terminals..self.external_terminals + count;
        let load = self.model.load(&vec![0.; total])?;
        let conductance = |[a, b]: [usize; 2]| {
            let [there, back] = [[a, b], [b, a]].map(|[r, c]| -load.jacobian[r * total + c]);
            there.min(back)
        };
        let mut reached: Vec<bool> = (0..total).map(|k| !inside.contains(&k)).collect();
        let mut leads = Vec::with_capacity(count);
        loop {
            let open = self.model.paths().iter().copied();
            let open = open.filter(|&[a, b]| reached[a] != reached[b]);
            let best = open.max_by(|a, b| conductance(*a).total_cmp(&conductance(*b)));
            let Some([a, b]) = best else {
                return Some(leads);
            };
            let [to, from] = if reached[a] { [b, a] } else { [a, b] };
            reached[to] = true;
            leads.push([self.nodes[to], self.nodes[from]]);
        }
    }
}

/// Linear parts and devices, with `D` as the model of a diode and `P` as that of a power
/// MOSFET.
pub(super) struct Network<'m, D, P> {
    pub circuit: Circuit,
    /// Each node behind a series resistance of a device and the one before it. Those inside a
    /// plugin are in [`PlacedPlugin::inner`]. Empty in the networks that are made from that of the
    /// circuit for a solution: [`Closed::open`] only adds parts that are such leads.
    pub inner: Vec<[usize; 2]>,
    pub names: Names,
    /// End of the terminals of each device, after a leading zero.
    pub ends: Vec<usize>,
    pub diodes: Vec<Placed<D, 2>>,
    /// Name of each diode with zero series resistance (`RS = 0`), aligned 1-to-1 with `diodes`.
    pub ideal_diode_names: Vec<Option<String>>,
    pub bipolars: Vec<Placed<&'m Bipolar, 4>>,
    pub mosfets: Vec<Placed<&'m Mosfet, 4>>,
    pub ekv_mosfets: Vec<Placed<&'m EkvMosfet, 4>>,
    pub psp103_mosfets: Vec<Placed<&'m Psp103, 4>>,
    pub power_mosfets: Vec<Placed<P, 3>>,
    pub plugins: Vec<PlacedPlugin>,
    pub behaviorals: Vec<PlacedBehavioral>,
    pub(crate) tlines: Vec<PlacedLine>,
    pub(crate) nports: Vec<PlacedNPort>,
}

/// Network whose models solve their series resistances themselves. This is the quickest way
/// to the direct currents.
pub(super) type Closed<'m> = Network<'m, &'m DiodeModel, &'m PowerMosfet>;

/// Network with a node behind each series resistance that lies before a charge.
pub(super) type Open<'m> = Network<'m, DiodeModel, Channel>;

impl<D: Clone, P: Clone> Network<'_, D, P> {
    /// The same devices with other linear parts at the same nodes.
    pub fn with_circuit(&self, circuit: Circuit) -> Self {
        Self {
            circuit,
            inner: Vec::new(),
            names: self.names.clone(),
            ends: self.ends.clone(),
            diodes: self.diodes.clone(),
            ideal_diode_names: self.ideal_diode_names.clone(),
            bipolars: self.bipolars.clone(),
            mosfets: self.mosfets.clone(),
            ekv_mosfets: self.ekv_mosfets.clone(),
            psp103_mosfets: self.psp103_mosfets.clone(),
            power_mosfets: self.power_mosfets.clone(),
            plugins: self.plugins.clone(),
            behaviorals: self.behaviorals.clone(),
            tlines: self.tlines.clone(),
            nports: self.nports.clone(),
        }
    }
}

impl<D, P> Network<'_, D, P> {
    /// Whether there are no devices.
    pub fn is_linear(&self) -> bool {
        self.diodes.is_empty()
            && self.bipolars.is_empty()
            && self.mosfets.is_empty()
            && self.ekv_mosfets.is_empty()
            && self.psp103_mosfets.is_empty()
            && self.power_mosfets.is_empty()
            && self.plugins.is_empty()
            && self.behaviorals.is_empty()
            && self.tlines.is_empty()
            && self.nports.is_empty()
    }

    /// A [`lead`](Self::lead) of a device that is being placed, which goes into `inner` too.
    fn placed_lead(
        &mut self,
        name: &str,
        part: &str,
        outer: usize,
        r: ElectricalImpedance,
    ) -> usize {
        let inner = self.lead(name, part, outer, r);
        if inner != outer {
            self.inner.push([inner, outer]);
        }
        inner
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
        let sources = self.behaviorals.iter().map(|b| [b.plus, b.minus]);
        self.device_paths()
            .chain(sources)
            .chain(self.line_paths())
            .collect()
    }

    /// Give the pairs of nodes that devices hold together, by a path or a charge. The current of a
    /// behavioral source does not hold its nodes.
    pub fn joined(&self, join: &mut dyn FnMut([usize; 2])) {
        let pairs = self.device_paths().chain(self.stores());
        pairs.chain(self.line_paths()).for_each(&mut *join);
        for plugin in &self.plugins {
            for pair in plugin.nodes.windows(2) {
                join([pair[0], pair[1]]);
            }
        }
    }

    fn device_paths(&self) -> impl Iterator<Item = [usize; 2]> {
        fn of<M: Model<N>, const N: usize>(
            devices: &[Placed<M, N>],
        ) -> impl Iterator<Item = [usize; 2]> {
            devices.iter().flat_map(|device| device.ends(M::PATHS))
        }
        of(&self.diodes)
            .chain(of(&self.bipolars))
            .chain(of(&self.mosfets))
            .chain(of(&self.ekv_mosfets))
            .chain(of(&self.psp103_mosfets))
            .chain(of(&self.power_mosfets))
            .chain(self.plugins.iter().flat_map(|p| {
                p.model
                    .paths()
                    .iter()
                    .map(move |&[a, b]| [p.nodes[a], p.nodes[b]])
            }))
    }

    /// The same for lines and n-ports.
    fn line_paths(&self) -> impl Iterator<Item = [usize; 2]> {
        let lines = self.tlines.iter().flat_map(|t| {
            let [a, b, c, d] = t.nodes;
            [[a, b], [c, d], [a, c]]
        });
        lines.chain(self.nports.iter().flat_map(|np| {
            let aux_paths = np.aux_nodes.iter().map(|&w| [w, 0]);
            let port_paths = np.ports.iter().copied();
            let first_p = np.ports.first().map_or(0, |p| p[0]);
            let inter_port = np.ports.iter().skip(1).map(move |p| [first_p, p[0]]);
            aux_paths.chain(port_paths).chain(inter_port)
        }))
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
            .chain(of(&self.ekv_mosfets))
            .chain(of(&self.psp103_mosfets))
            .chain(of(&self.power_mosfets))
            .chain(self.plugins.iter().flat_map(|p| {
                p.model
                    .stores()
                    .iter()
                    .map(move |&[a, b]| [p.nodes[a], p.nodes[b]])
            }))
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
            inner: Vec::new(),
            names: Names::default(),
            ends: vec![0],
            diodes: Vec::with_capacity(self.diodes.len() + self.power_mosfets.len()),
            ideal_diode_names: Vec::with_capacity(self.diodes.len() + self.power_mosfets.len()),
            bipolars: self.bipolars.clone(),
            mosfets: self.mosfets.clone(),
            ekv_mosfets: self.ekv_mosfets.clone(),
            psp103_mosfets: self.psp103_mosfets.clone(),
            power_mosfets: Vec::with_capacity(self.power_mosfets.len()),
            plugins: self.plugins.clone(),
            behaviorals: self.behaviorals.clone(),
            tlines: self.tlines.clone(),
            nports: self.nports.clone(),
        };
        let mut volts = volts.to_vec();
        for (d, ideal_name) in self.diodes.iter().zip(&self.ideal_diode_names) {
            open.charged_diode(d.nodes, d.model, ideal_name.clone(), &mut volts)?;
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
            let body_ideal_name = (p.model.body().series().into_base() == 0.).then(|| {
                let idx = self.ends.partition_point(|&e| e <= p.at) - 1;
                format!("{}#body", self.names.get(idx))
            });
            open.charged_diode(body, p.model.body(), body_ideal_name, &mut volts)?;
        }
        Some((open, volts))
    }
}

impl Open<'_> {
    fn charged_diode(
        &mut self,
        [anode, cathode]: [usize; 2],
        model: &DiodeModel,
        ideal_name: Option<String>,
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
        self.ideal_diode_names.push(ideal_name);
        Some(())
    }
}

/// Replace all transmission-line DC placeholder parts in `circuit` with 0 A no-op current
/// sources so AC and transient solvers can stamp their own exact frequency/time-domain models
/// without shifting part indices. Any floating-return DC isolation nodes are tied to ground
/// through a 1 Ω dummy conductance so the matrix remains nonsingular.
pub(crate) fn strip_tline_dc_placeholders(circuit: &mut Circuit, tlines: &[PlacedLine]) {
    if tlines.is_empty() {
        return;
    }
    let mut stripped = vec![false; circuit.parts.len()];
    for line in tlines {
        for &idx in &line.dc_parts {
            if idx < stripped.len() {
                stripped[idx] = true;
            }
        }
    }
    // Remap branch-sense indices of any surviving F/H controlled sources before removing
    // voltage-output placeholder parts.
    let mut moved = Vec::new();
    let mut kept = 0usize;
    for (idx, part) in circuit.parts.iter().enumerate() {
        if circuit.voltage_output(part) {
            moved.push(kept);
            kept += usize::from(!stripped[idx]);
        }
    }
    for (idx, part) in circuit.parts.iter().enumerate() {
        if !stripped[idx]
            && let Element::Controlled(law_idx) = part.element
        {
            match &mut circuit.controlled[law_idx] {
                Controlled::CurrentGain(sense, _) | Controlled::Transresistance(sense, _) => {
                    *sense = moved[*sense];
                }
                _ => {}
            }
        }
    }
    for (idx, &is_dc) in stripped.iter().enumerate() {
        if is_dc {
            match circuit.parts[idx].element {
                Element::Resistor { branch } => {
                    circuit.branches[branch].conductance = crate::ElectricConductance::default();
                }
                Element::Controlled(law_idx) => {
                    circuit.controlled[law_idx] =
                        Controlled::Transconductance([0, 0], crate::ElectricConductance::default());
                }
                _ => {}
            }
            circuit.parts[idx].element = Element::Current {
                amperes: ElectricCurrent::default(),
            };
        }
    }
    // Tie stripped floating-return isolation nodes to ground so they have nonzero pivots.
    for line in tlines {
        for &iso in &line.dc_iso_nodes {
            let branch = circuit.branches.len();
            circuit.branches.push(Resistor {
                from: iso,
                to: 0,
                conductance: crate::ElectricConductance::from_base(1.0),
            });
            circuit.part_names.push("", "");
            circuit.parts.push(Part {
                positive: iso,
                negative: 0,
                element: Element::Resistor { branch },
                waveform: None,
            });
        }
    }
}

/// Replace all Touchstone N-port DC wave-variable placeholder parts in `circuit` with 0 A
/// no-ops and tie their auxiliary wave nodes to ground through 1 Ω dummies so [`SmallSignal`]
/// can stamp exact tabulated frequency-domain scattering equations without shifting part indices.
pub(crate) fn strip_nport_dc_placeholders(circuit: &mut Circuit, nports: &[PlacedNPort]) {
    if nports.is_empty() {
        return;
    }
    for np in nports {
        for &idx in &np.dc_parts {
            if idx < circuit.parts.len() {
                if let Element::Controlled(law_idx) = circuit.parts[idx].element {
                    circuit.controlled[law_idx] =
                        Controlled::Transconductance([0, 0], crate::ElectricConductance::default());
                }
                circuit.parts[idx].element = Element::Current {
                    amperes: ElectricCurrent::default(),
                };
            }
        }
        for &aux in &np.aux_nodes {
            let branch = circuit.branches.len();
            circuit.branches.push(Resistor {
                from: aux,
                to: 0,
                conductance: crate::ElectricConductance::from_base(1.0),
            });
            circuit.part_names.push("", "");
            circuit.parts.push(Part {
                positive: aux,
                negative: 0,
                element: Element::Resistor { branch },
                waveform: None,
            });
        }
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
                inner: Vec::new(),
                names: Names::default(),
                ends: vec![0],
                diodes: Vec::new(),
                ideal_diode_names: Vec::new(),
                bipolars: Vec::new(),
                mosfets: Vec::new(),
                ekv_mosfets: Vec::new(),
                psp103_mosfets: Vec::new(),
                power_mosfets: Vec::new(),
                plugins: Vec::new(),
                behaviorals: Vec::new(),
                tlines: Vec::new(),
                nports: Vec::new(),
            },
        }
    }

    /// The linear parts, with those that devices have added.
    pub(crate) fn linear(&self) -> &Circuit {
        &self.net.circuit
    }

    /// Build a copy with `[factor, offset]` applied to each listed part index.
    ///
    /// Scales resistors (`R * factor`), capacitors (`C * factor`), inductors (`L * factor`),
    /// independent sources (`value * factor + offset`, including any attached waveform), and
    /// controlled-source gains (`gain * factor`).
    pub(crate) fn with_scaled_parts(&self, changes: &[(usize, [f64; 2])]) -> Self {
        let mut circuit = Circuit {
            title: self.net.circuit.title.clone(),
            names: self.net.circuit.names.clone(),
            part_names: self.net.circuit.part_names.clone(),
            tran: self.net.circuit.tran,
            measures: self.net.circuit.measures.clone(),
            waveforms: self.net.circuit.waveforms.clone(),
            ..self.net.circuit.values()
        };
        for &(part, [factor, offset]) in changes {
            let waveform = circuit.parts[part].waveform;
            match &mut circuit.parts[part].element {
                Element::Resistor { branch } => {
                    circuit.branches[*branch].conductance =
                        self.net.circuit.branches[*branch].conductance / factor;
                }
                Element::Capacitor { farads } => {
                    *farads = Capacitance::from_base(farads.into_base() * factor);
                }
                Element::Inductor { henries } => {
                    *henries = Inductance::from_base(henries.into_base() * factor);
                }
                Element::Voltage { volts } => {
                    *volts = *volts * factor + ElectricPotential::from_base(offset);
                    if let Some(w) = waveform {
                        circuit.waveforms[w] = self.net.circuit.waveforms[w].scaled(factor, offset);
                    }
                }
                Element::Current { amperes } => {
                    *amperes = *amperes * factor + ElectricCurrent::from_base(offset);
                    if let Some(w) = waveform {
                        circuit.waveforms[w] = self.net.circuit.waveforms[w].scaled(factor, offset);
                    }
                }
                Element::Controlled(law) => {
                    circuit.controlled[*law] = self.net.circuit.controlled[*law].scaled(factor);
                }
            }
        }
        Self {
            net: Network {
                circuit,
                inner: self.net.inner.clone(),
                names: self.net.names.clone(),
                ends: self.net.ends.clone(),
                diodes: self.net.diodes.clone(),
                ideal_diode_names: self.net.ideal_diode_names.clone(),
                bipolars: self.net.bipolars.clone(),
                mosfets: self.net.mosfets.clone(),
                ekv_mosfets: self.net.ekv_mosfets.clone(),
                psp103_mosfets: self.net.psp103_mosfets.clone(),
                power_mosfets: self.net.power_mosfets.clone(),
                plugins: self.net.plugins.clone(),
                behaviorals: self.net.behaviorals.clone(),
                tlines: self.net.tlines.clone(),
                nports: self.net.nports.clone(),
            },
            nodes: self.nodes.clone(),
            labels: self.labels.clone(),
        }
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
        self.net
            .ideal_diode_names
            .push((model.series().into_base() == 0.).then(|| name.to_owned()));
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
        let collector =
            self.net
                .placed_lead(name, "#collector", outer[0], model.collector_resistance());
        let emitter = self
            .net
            .placed_lead(name, "#emitter", outer[2], model.emitter_resistance());
        let inner = if model.base_resistance() == ElectricalImpedance::default() {
            outer[1]
        } else {
            let inner = self.net.circuit.names.push(name, "#base");
            self.net.inner.push([inner, outer[1]]);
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

    /// Connect an EKV 2.6 / Cryo-CMOS MOSFET by drain, gate, source and bulk.
    pub fn ekv_mosfet(
        &mut self,
        name: &str,
        [drain, gate, source, bulk]: [&str; 4],
        model: &'m EkvMosfet,
    ) -> Result<(), NonlinearError> {
        let at = self.name(name, 4)?;
        let (drain, gate) = (self.node(drain), self.node(gate));
        let (source, bulk) = (self.node(source), self.node(bulk));
        let nodes = [drain, gate, bulk, source];
        self.net.ekv_mosfets.push(Placed { nodes, model, at });
        Ok(())
    }

    /// Connect a CMC PSP 103 surface-potential MOSFET by drain, gate, source, and bulk.
    /// Any non-zero lead resistances (`RD`, `RG`, `RS`, `RB`) are opened as linear resistors
    /// onto internal nodes `[d_in, g_in, b_in, s_in]`.
    pub fn psp103_mosfet(
        &mut self,
        name: &str,
        [drain, gate, source, bulk]: [&str; 4],
        model: &'m Psp103,
    ) -> Result<(), NonlinearError> {
        let at = self.name(name, 4)?;
        let outer = [
            self.node(drain),
            self.node(gate),
            self.node(source),
            self.node(bulk),
        ];
        let d_in = self
            .net
            .placed_lead(name, "#drain", outer[0], model.drain_resistance());
        let g_in = self
            .net
            .placed_lead(name, "#gate", outer[1], model.gate_resistance());
        let s_in = self
            .net
            .placed_lead(name, "#source", outer[2], model.source_resistance());
        let b_in = self
            .net
            .placed_lead(name, "#bulk", outer[3], model.bulk_resistance());
        let nodes = [d_in, g_in, b_in, s_in];
        self.net.psp103_mosfets.push(Placed { nodes, model, at });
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

    /// Connect a pluggable pure-Rust compact device model ([`CompactModelPlugin`]) to `terminals`
    /// in SPICE/OSDI caller pin order (e.g., `[D, G, S, B]` for 4-terminal MOSFETs or
    /// `[C, B, E, S, T]` for 5-terminal electro-thermal BJTs).
    ///
    /// Constant isothermal resistances returned by [`CompactModelPlugin::lead_resistances`] are
    /// opened as linear series resistors between the outer terminal and an internal lead node;
    /// internal collapsible nodes from [`CompactModelPlugin::internal_nodes`] are allocated on the
    /// circuit automatically, and ground (`0`) is appended as the final reference node when
    /// [`CompactModelPlugin::uses_ground_reference`] is `true`.
    pub fn compact_model(
        &mut self,
        name: &str,
        terminals: &[&str],
        model: Arc<dyn CompactModelPlugin>,
    ) -> Result<(), NonlinearError> {
        let num_ext = model.num_terminals();
        let total = model.total_nodes();
        if terminals.len() != num_ext {
            return Err(NonlinearError::Source(format!(
                "{name}: compact model '{}' expects {num_ext} terminals, got {}",
                model.model_name(),
                terminals.len()
            )));
        }
        if num_ext == 0 || total < 2 {
            return Err(NonlinearError::Source(format!(
                "{name}: compact model '{}' must declare at least 1 terminal and 2 total nodes",
                model.model_name()
            )));
        }
        let leads = model.lead_resistances();
        for &(term, _, r) in &leads {
            let ohms = r.into_base();
            if term >= num_ext || !ohms.is_finite() || ohms < 0.0 {
                return Err(NonlinearError::Source(format!(
                    "{name}: compact model '{}' returned invalid lead resistance on terminal {term}",
                    model.model_name()
                )));
            }
        }
        for (kind, pairs) in [
            ("paths", model.paths()),
            ("junctions", model.junctions()),
            ("stores", model.stores()),
        ] {
            if pairs.iter().any(|&[a, b]| a >= total || b >= total) {
                return Err(NonlinearError::Source(format!(
                    "{name}: compact model '{}' has out-of-bounds node index in {kind} (total_nodes={total})",
                    model.model_name()
                )));
            }
        }
        if model.start().len() != total {
            return Err(NonlinearError::Source(format!(
                "{name}: compact model '{}' start() length {} != total_nodes {total}",
                model.model_name(),
                model.start().len()
            )));
        }

        let at = self.name(name, num_ext)?;
        let mut nodes: Vec<usize> = Vec::with_capacity(total);
        for &term in terminals {
            nodes.push(self.node(term));
        }
        for (term, suffix, r) in leads {
            if r.into_base() > 0.0 {
                let tag = if suffix.starts_with('#') {
                    suffix.to_owned()
                } else {
                    format!("#{suffix}")
                };
                nodes[term] = self.net.placed_lead(name, &tag, nodes[term], r);
            }
        }
        for &suffix in model.internal_nodes() {
            let tag = if suffix.starts_with('#') {
                suffix.to_owned()
            } else {
                format!("#{suffix}")
            };
            let inner = self.net.circuit.names.push(name, &tag);
            nodes.push(inner);
        }
        if model.uses_ground_reference() {
            nodes.push(0);
        }
        debug_assert_eq!(nodes.len(), total);
        self.net.plugins.push(PlacedPlugin {
            name: name.to_owned(),
            nodes,
            external_terminals: num_ext,
            model: AssertUnwindSafe(model),
            at,
        });
        Ok(())
    }

    /// Resolve `V(...)` node controls and synthesize hidden unity-gain CCVS (`1 Ω`) sense nodes
    /// for any `I(Vname)` branch-current operands so exact Jacobians work across DC, AC, transient,
    /// harmonic balance, noise, and pole-zero analyses.
    fn resolve_behavioral_controls(
        &mut self,
        name: &str,
        expr: &BehavioralExpr,
    ) -> Result<Vec<usize>, NonlinearError> {
        let mut controls: Vec<usize> = expr.node_names().iter().map(|n| self.node(n)).collect();
        for (k, src_name) in expr.current_names().iter().enumerate() {
            let circuit = &mut self.net.circuit;
            let inductor = circuit.parts.iter().enumerate().position(|(at, part)| {
                matches!(part.element, Element::Inductor { .. })
                    && circuit.part_names.get(at).eq_ignore_ascii_case(src_name)
            });
            let sense = format!("{src_name}#sense");
            let present = |name: &str| name.eq_ignore_ascii_case(&sense);
            if let Some(at) = inductor
                && !circuit.part_names.iter().any(present)
            {
                let (names, parts) = (&mut circuit.names, &mut circuit.parts);
                crate::netlist::sense(names, &mut circuit.part_names, parts, at);
            }
            let buf_alias = format!("{src_name}#buf");
            let mut slot = 0usize;
            let mut found_slot = None;
            for (part_name, part) in self
                .net
                .circuit
                .part_names
                .iter()
                .zip(&self.net.circuit.parts)
            {
                if self.net.circuit.voltage_output(part) {
                    let is_voltage_source = !matches!(part.element, Element::Inductor { .. });
                    if is_voltage_source
                        && (part_name.eq_ignore_ascii_case(src_name)
                            || part_name.eq_ignore_ascii_case(&sense)
                            || part_name.eq_ignore_ascii_case(&buf_alias))
                    {
                        found_slot = Some(slot);
                        break;
                    }
                    slot += 1;
                }
            }
            let sense_slot = found_slot.ok_or_else(|| {
                NonlinearError::Source(format!(
                    "{name}: I({src_name}) must name a voltage source (V, E, H, or behavioral voltage source) or an inductor"
                ))
            })?;
            let sense_node = self.net.circuit.names.push(name, &format!("#isense{k}"));
            let ctrl_idx = self.net.circuit.controlled.len();
            self.net
                .circuit
                .controlled
                .push(Controlled::Transresistance(
                    sense_slot,
                    ElectricalImpedance::from_base(1.0),
                ));
            self.net.circuit.part_names.push(name, &format!("#h{k}"));
            self.net.circuit.parts.push(Part {
                positive: sense_node,
                negative: 0,
                element: Element::Controlled(ctrl_idx),
                waveform: None,
            });
            self.net.circuit.constraints = crate::constraints::Constraints::General;
            controls.push(sense_node);
        }
        Ok(controls)
    }

    /// Connect a behavioral current source `I(plus -> minus) = expr(V(...), I(...), time)`.
    pub fn behavioral_current(
        &mut self,
        name: &str,
        [plus, minus]: [&str; 2],
        expr: BehavioralExpr,
    ) -> Result<(), NonlinearError> {
        let at = self.name(name, 2)?;
        let plus = self.node(plus);
        let minus = self.node(minus);
        let controls = self.resolve_behavioral_controls(name, &expr)?;
        self.net.behaviorals.push(PlacedBehavioral {
            plus,
            minus,
            controls,
            expr,
            at,
            buffer_part: None,
        });
        Ok(())
    }

    /// Reserve the auxiliary node, shunt load, and unity-gain `{name}#buf` VCVS for a behavioral
    /// voltage source without resolving its control expression yet (enables forward- and
    /// self-referenced `I(Bname)` across behavioral sources).
    pub(crate) fn reserve_behavioral_voltage(
        &mut self,
        name: &str,
        [plus, minus]: [&str; 2],
    ) -> Result<(usize, usize, usize), NonlinearError> {
        let at = self.name(name, 2)?;
        let plus = self.node(plus);
        let minus = self.node(minus);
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
        let buffer_part = self.net.circuit.parts.len();
        self.net.circuit.parts.push(Part {
            positive: plus,
            negative: minus,
            element: Element::Controlled(ctrl_idx),
            waveform: None,
        });
        self.net.circuit.constraints = crate::constraints::Constraints::General;
        Ok((at, aux, buffer_part))
    }

    /// Complete a previously reserved behavioral voltage source once all voltage-source branches
    /// exist in the circuit.
    pub(crate) fn finish_behavioral_voltage(
        &mut self,
        name: &str,
        (at, aux, buffer_part): (usize, usize, usize),
        expr: BehavioralExpr,
    ) -> Result<(), NonlinearError> {
        let controls = self.resolve_behavioral_controls(name, &expr)?;
        // Current flowing 0 -> aux injects +expr(v) into aux, so V(aux) = expr(v).
        self.net.behaviorals.push(PlacedBehavioral {
            plus: 0,
            minus: aux,
            controls,
            expr,
            at,
            buffer_part: Some(buffer_part),
        });
        Ok(())
    }

    /// Connect a behavioral voltage source `V(plus, minus) = expr(V(...), I(...), time)`.
    ///
    /// Implemented via an internal auxiliary node `{name}#aux` with a `1 Ω` shunt resistor
    /// driven by the behavioral expression and buffered to `[plus, minus]` through a unity-gain
    /// linear VCVS, keeping the exact Jacobian across DC, AC, transient, and harmonic balance.
    pub fn behavioral_voltage(
        &mut self,
        name: &str,
        nodes: [&str; 2],
        expr: BehavioralExpr,
    ) -> Result<(), NonlinearError> {
        let handle = self.reserve_behavioral_voltage(name, nodes)?;
        self.finish_behavioral_voltage(name, handle, expr)
    }

    /// Connect a two-port distributed transmission line (`T` lossless or `O`/`LTRA` lossy)
    /// between port 1 `[n1p, n1n]` and port 2 `[n2p, n2n]`.
    pub fn transmission_line(
        &mut self,
        name: &str,
        [n1p, n1n, n2p, n2n]: [&str; 4],
        spec: TransmissionLine,
    ) -> Result<(), NonlinearError> {
        self.reserve_part(name)?;
        let nodes = [
            self.node(n1p),
            self.node(n1n),
            self.node(n2p),
            self.node(n2n),
        ];
        let [p1, m1, p2, m2] = nodes;
        let (r_series, g_shunt) = spec.dc_pi();
        let mut dc_parts = Vec::new();
        let mut dc_iso_nodes = Vec::new();

        // Optional DC shunt conductances at both ports (nonzero when lossy G > 0).
        if g_shunt.is_finite() && g_shunt > 0.0 {
            for (tag, a, b) in [("#dc_g1", p1, m1), ("#dc_g2", p2, m2)] {
                let branch = self.net.circuit.branches.len();
                self.net.circuit.branches.push(Resistor {
                    from: a,
                    to: b,
                    conductance: crate::ElectricConductance::from_base(g_shunt),
                });
                self.net.circuit.part_names.push(name, tag);
                dc_parts.push(self.net.circuit.parts.len());
                self.net.circuit.parts.push(Part {
                    positive: a,
                    negative: b,
                    element: Element::Resistor { branch },
                    waveform: None,
                });
            }
        }

        // Exact DC through-path between port 1 and port 2.
        // When `r_series` is non-finite (or its reciprocal underflows to 0), ports 1 and 2 are
        // completely DC-isolated and no series element is stamped.
        let g_series = if r_series.is_finite() && r_series > 0.0 {
            1.0 / r_series
        } else {
            0.0
        };
        let (dc_series_part, dc_series_is_voltage) =
            if !r_series.is_finite() || (r_series > 0.0 && g_series == 0.0) {
                (None, false)
            } else if m1 == m2 {
                if r_series > 0.0 {
                    let branch = self.net.circuit.branches.len();
                    self.net.circuit.branches.push(Resistor {
                        from: p1,
                        to: p2,
                        conductance: crate::ElectricConductance::from_base(g_series),
                    });
                    self.net.circuit.part_names.push(name, "#dc_r");
                    let idx = self.net.circuit.parts.len();
                    dc_parts.push(idx);
                    self.net.circuit.parts.push(Part {
                        positive: p1,
                        negative: p2,
                        element: Element::Resistor { branch },
                        waveform: None,
                    });
                    (Some(idx), false)
                } else {
                    self.net.circuit.part_names.push(name, "#dc_short");
                    let idx = self.net.circuit.parts.len();
                    dc_parts.push(idx);
                    self.net.circuit.parts.push(Part {
                        positive: p1,
                        negative: p2,
                        element: Element::Voltage {
                            volts: ElectricPotential::default(),
                        },
                        waveform: None,
                    });
                    (Some(idx), true)
                }
            } else {
                // Floating return: isolated 1:1 DC transformer (E_iso + V_sense + optional R_series + F_iso)
                // enforces V(p1, m1) - V(p2, m2) = r_series * I_thru and I1_thru = -I2_thru.
                let iso1 = self.net.circuit.names.push(name, "#dc_iso1");
                dc_iso_nodes.push(iso1);
                let e_ctrl = self.net.circuit.controlled.len();
                self.net.circuit.controlled.push(Controlled::VoltageGain(
                    [p1, m1],
                    Dimensionless::from_base(1.0),
                ));
                self.net.circuit.part_names.push(name, "#dc_e");
                dc_parts.push(self.net.circuit.parts.len());
                self.net.circuit.parts.push(Part {
                    positive: iso1,
                    negative: m2,
                    element: Element::Controlled(e_ctrl),
                    waveform: None,
                });

                // Count existing voltage-defined branches BEFORE adding V_sense so F_iso targets V_sense.
                let sense_branch = self
                    .net
                    .circuit
                    .parts
                    .iter()
                    .filter(|p| self.net.circuit.voltage_output(p))
                    .count();
                let vsense_neg = if r_series > 0.0 {
                    let iso2 = self.net.circuit.names.push(name, "#dc_iso2");
                    dc_iso_nodes.push(iso2);
                    iso2
                } else {
                    p2
                };
                self.net.circuit.part_names.push(name, "#dc_vs");
                let vsense_part = self.net.circuit.parts.len();
                dc_parts.push(vsense_part);
                self.net.circuit.parts.push(Part {
                    positive: iso1,
                    negative: vsense_neg,
                    element: Element::Voltage {
                        volts: ElectricPotential::default(),
                    },
                    waveform: None,
                });

                if r_series > 0.0 {
                    let branch = self.net.circuit.branches.len();
                    self.net.circuit.branches.push(Resistor {
                        from: vsense_neg,
                        to: p2,
                        conductance: crate::ElectricConductance::from_base(g_series),
                    });
                    self.net.circuit.part_names.push(name, "#dc_r");
                    dc_parts.push(self.net.circuit.parts.len());
                    self.net.circuit.parts.push(Part {
                        positive: vsense_neg,
                        negative: p2,
                        element: Element::Resistor { branch },
                        waveform: None,
                    });
                }

                let f_ctrl = self.net.circuit.controlled.len();
                self.net.circuit.controlled.push(Controlled::CurrentGain(
                    sense_branch,
                    Dimensionless::from_base(1.0),
                ));
                self.net.circuit.part_names.push(name, "#dc_f");
                dc_parts.push(self.net.circuit.parts.len());
                self.net.circuit.parts.push(Part {
                    positive: p1,
                    negative: m1,
                    element: Element::Controlled(f_ctrl),
                    waveform: None,
                });
                (Some(vsense_part), true)
            };

        self.net.tlines.push(PlacedLine {
            name: name.to_owned(),
            nodes,
            spec,
            dc_parts,
            dc_iso_nodes,
            dc_series_part,
            dc_series_is_voltage,
            dc_series_r: r_series,
            dc_shunt_g: g_shunt,
        });
        Ok(())
    }

    /// Connect a measured passive Touchstone N-port (`S`-parameter) element across
    /// `ports = [(p1+, p1-), ..., (pN+, pN-)]`.
    ///
    /// Fails closed if `ports.len() != spec.ports()` or if the DC operating point requires
    /// forbidden out-of-band DC extrapolation (see [`super::TouchstoneDcPolicy`]).
    pub fn touchstone_nport(
        &mut self,
        name: &str,
        ports: &[(&str, &str)],
        spec: TouchstoneNPortSpec,
    ) -> Result<(), NonlinearError> {
        if ports.len() != spec.ports() {
            return Err(NonlinearError::Source(format!(
                "{name}: Touchstone element expects {} port(s), got {}",
                spec.ports(),
                ports.len()
            )));
        }
        let dc_s = spec.dc_s_matrix()?;
        self.reserve_part(name)?;
        let port_nodes: Vec<[usize; 2]> = ports
            .iter()
            .map(|&(p, m)| [self.node(p), self.node(m)])
            .collect();
        let slots = stamp_nport_wave_block(
            &mut self.net.circuit,
            name,
            &port_nodes,
            spec.references(),
            &dc_s,
        );
        self.net.nports.push(PlacedNPort {
            name: name.to_owned(),
            ports: port_nodes,
            spec,
            aux_nodes: slots.aux_nodes,
            dc_parts: slots.dc_parts,
            u_controls: slots.u_controls,
            v_controls: slots.v_controls,
            hist_parts: slots.hist_parts,
        });
        Ok(())
    }

    /// Reserve a linear part name without adding a nonlinear device current slot.
    fn reserve_part(&mut self, name: &str) -> Result<(), NonlinearError> {
        if !self.labels.insert(name.to_ascii_lowercase()) {
            return Err(NonlinearError::DuplicateName(name.to_owned()));
        }
        self.net.circuit.constraints = crate::constraints::Constraints::General;
        Ok(())
    }

    /// Stamp a linear resistor between `a` and `b`.
    pub(crate) fn add_resistor(
        &mut self,
        name: &str,
        [a, b]: [&str; 2],
        resistance: ElectricalImpedance,
    ) -> Result<(), NonlinearError> {
        self.reserve_part(name)?;
        let from = self.node(a);
        let to = self.node(b);
        let branch = self.net.circuit.branches.len();
        self.net.circuit.branches.push(Resistor {
            from,
            to,
            conductance: resistance.reciprocal(),
        });
        self.net.circuit.part_names.push("", name);
        self.net.circuit.parts.push(Part {
            positive: from,
            negative: to,
            element: Element::Resistor { branch },
            waveform: None,
        });
        Ok(())
    }

    /// Stamp a linear capacitor between `a` and `b`.
    pub(crate) fn add_capacitor(
        &mut self,
        name: &str,
        [a, b]: [&str; 2],
        farads: crate::Capacitance,
    ) -> Result<(), NonlinearError> {
        self.reserve_part(name)?;
        let positive = self.node(a);
        let negative = self.node(b);
        self.net.circuit.part_names.push("", name);
        self.net.circuit.parts.push(Part {
            positive,
            negative,
            element: Element::Capacitor { farads },
            waveform: None,
        });
        Ok(())
    }

    /// Couple two inductors by their names with the factor `k`, `M = k sqrt(L1 L2)`. A positive
    /// factor gives equal polarity at the first node of each.
    ///
    /// The pairs can come in any order. Each analysis refuses factors that would let the
    /// windings of a core give energy without end.
    pub fn couple_inductors(
        &mut self,
        name: &str,
        first: &str,
        second: &str,
        k: Dimensionless,
    ) -> Result<(), NonlinearError> {
        let refuse = |reason: String| Err(NonlinearError::Source(format!("{name}: {reason}")));
        let Some(factor) = crate::coupling::Factor::new(k) else {
            return refuse("a coupling factor must lie from -1 to 1".into());
        };
        let circuit = &self.net.circuit;
        let find = |label: &str| {
            let names = circuit.part_names.iter().zip(&circuit.parts);
            let mut inductors = names.enumerate().filter(|(_, (known, part))| {
                matches!(part.element, Element::Inductor { .. })
                    && known.eq_ignore_ascii_case(label)
            });
            inductors.next().map(|(at, _)| at)
        };
        let [Some(a), Some(b)] = [find(first), find(second)] else {
            return refuse(format!("no inductors {first} and {second} to couple"));
        };
        let parts = [a.min(b), a.max(b)];
        let mut cards = circuit.coupling_cards.iter();
        if cards.any(|(known, _)| known.eq_ignore_ascii_case(name)) {
            return refuse("another coupling has this name".into());
        }
        if a == b || circuit.couplings.iter().any(|known| known.parts == parts) {
            return refuse(format!(
                "{first} and {second} are the same or already coupled"
            ));
        }
        self.reserve_part(name)?;
        let circuit = &mut self.net.circuit;
        circuit
            .couplings
            .push(crate::coupling::Coupling { parts, factor });
        let end = circuit.couplings.len();
        let known = circuit.coupling_cards.iter().cloned();
        circuit.coupling_cards = known.chain([(name.into(), end)]).collect();
        Ok(())
    }

    /// Stamp a linear inductor between `a` and `b`.
    pub(crate) fn add_inductor(
        &mut self,
        name: &str,
        [a, b]: [&str; 2],
        henries: crate::Inductance,
    ) -> Result<(), NonlinearError> {
        self.reserve_part(name)?;
        let positive = self.node(a);
        let negative = self.node(b);
        self.net.circuit.part_names.push("", name);
        self.net.circuit.parts.push(Part {
            positive,
            negative,
            element: Element::Inductor { henries },
            waveform: None,
        });
        Ok(())
    }

    /// Stamp an independent DC voltage source between `plus` and `minus`, returning its
    /// voltage-branch index (for current-controlled dependent sources such as CCCS).
    pub(crate) fn add_voltage_source(
        &mut self,
        name: &str,
        [plus, minus]: [&str; 2],
        volts: ElectricPotential,
    ) -> Result<usize, NonlinearError> {
        self.reserve_part(name)?;
        let positive = self.node(plus);
        let negative = self.node(minus);
        let branch_idx = self
            .net
            .circuit
            .parts
            .iter()
            .filter(|p| self.net.circuit.voltage_output(p))
            .count();
        self.net.circuit.part_names.push("", name);
        self.net.circuit.parts.push(Part {
            positive,
            negative,
            element: Element::Voltage { volts },
            waveform: None,
        });
        Ok(branch_idx)
    }

    /// Stamp a linear voltage-controlled voltage source `V(out_p, out_n) = gain * V(ctrl_p, ctrl_n)`.
    pub(crate) fn add_vcvs(
        &mut self,
        name: &str,
        [out_p, out_n]: [&str; 2],
        [ctrl_p, ctrl_n]: [&str; 2],
        gain: Dimensionless,
    ) -> Result<(), NonlinearError> {
        self.reserve_part(name)?;
        let positive = self.node(out_p);
        let negative = self.node(out_n);
        let cp = self.node(ctrl_p);
        let cn = self.node(ctrl_n);
        let idx = self.net.circuit.controlled.len();
        self.net
            .circuit
            .controlled
            .push(Controlled::VoltageGain([cp, cn], gain));
        self.net.circuit.part_names.push("", name);
        self.net.circuit.parts.push(Part {
            positive,
            negative,
            element: Element::Controlled(idx),
            waveform: None,
        });
        self.net.circuit.constraints = crate::constraints::Constraints::General;
        Ok(())
    }

    /// Stamp a linear voltage-controlled current source `I(out_p -> out_n) = g * V(ctrl_p, ctrl_n)`.
    pub(crate) fn add_vccs(
        &mut self,
        name: &str,
        [out_p, out_n]: [&str; 2],
        [ctrl_p, ctrl_n]: [&str; 2],
        conductance: crate::ElectricConductance,
    ) -> Result<(), NonlinearError> {
        self.reserve_part(name)?;
        let positive = self.node(out_p);
        let negative = self.node(out_n);
        let cp = self.node(ctrl_p);
        let cn = self.node(ctrl_n);
        let idx = self.net.circuit.controlled.len();
        self.net
            .circuit
            .controlled
            .push(Controlled::Transconductance([cp, cn], conductance));
        self.net.circuit.part_names.push("", name);
        self.net.circuit.parts.push(Part {
            positive,
            negative,
            element: Element::Controlled(idx),
            waveform: None,
        });
        Ok(())
    }

    /// Stamp a linear current-controlled current source `I(out_p -> out_n) = gain * I(sense_part)`.
    pub(crate) fn add_cccs(
        &mut self,
        name: &str,
        [out_p, out_n]: [&str; 2],
        sense_part: usize,
        gain: Dimensionless,
    ) -> Result<(), NonlinearError> {
        self.reserve_part(name)?;
        let positive = self.node(out_p);
        let negative = self.node(out_n);
        let idx = self.net.circuit.controlled.len();
        self.net
            .circuit
            .controlled
            .push(Controlled::CurrentGain(sense_part, gain));
        self.net.circuit.part_names.push("", name);
        self.net.circuit.parts.push(Part {
            positive,
            negative,
            element: Element::Controlled(idx),
            waveform: None,
        });
        Ok(())
    }

    /// Stamp a linear current-controlled voltage source `V(out_p, out_n) = r * I(sense_part)`.
    pub(crate) fn add_ccvs(
        &mut self,
        name: &str,
        [out_p, out_n]: [&str; 2],
        sense_part: usize,
        transresistance: ElectricalImpedance,
    ) -> Result<(), NonlinearError> {
        self.reserve_part(name)?;
        let positive = self.node(out_p);
        let negative = self.node(out_n);
        let idx = self.net.circuit.controlled.len();
        self.net
            .circuit
            .controlled
            .push(Controlled::Transresistance(sense_part, transresistance));
        self.net.circuit.part_names.push("", name);
        self.net.circuit.parts.push(Part {
            positive,
            negative,
            element: Element::Controlled(idx),
            waveform: None,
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

    /// Run a transient analysis like [`transient_within`](Self::transient_within) that keeps only
    /// the given signals in its samples. A long run of a large circuit then needs far less memory.
    /// Measurements on other signals of the result fail.
    ///
    /// # Errors
    ///
    /// [`NonlinearError::Source`] for a signal that the circuit does not have, besides the errors
    /// of the run.
    pub fn transient_watching(
        &self,
        spec: TranSpec,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
        signals: &[TranSignal],
    ) -> Result<Transient, NonlinearError> {
        self.known(signals)?;
        let signals: Vec<&TranSignal> = signals.iter().collect();
        tran::run_watching(self, spec, options, accuracy, &signals)
    }

    /// As [`Self::transient`], with contiguous output buffers.
    pub fn transient_packed(
        &self,
        options: NewtonOptions,
    ) -> Result<PackedTransient, NonlinearError> {
        let missing = NonlinearError::Transient(TranError::MissingDirective);
        self.transient_packed_within(
            self.net.circuit.tran.ok_or(missing)?,
            options,
            TransientAccuracy::default(),
        )
    }

    /// As [`Self::transient_within`], with borrowed output rows.
    pub fn transient_packed_within(
        &self,
        spec: TranSpec,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<PackedTransient, NonlinearError> {
        tran::run(self, spec, options, accuracy)
    }

    /// As [`Self::transient_watching`], including its signal validation and order.
    /// An empty selection records only report times.
    pub fn transient_packed_watching(
        &self,
        spec: TranSpec,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
        signals: &[TranSignal],
    ) -> Result<PackedTransient, NonlinearError> {
        self.known(signals)?;
        let signals: Vec<_> = signals.iter().collect();
        self.transient_for(spec, options, accuracy, &signals)
    }

    /// As [`Self::transient_with_ic`], with borrowed output rows.
    pub fn transient_packed_with_ic(
        &self,
        spec: TranSpec,
        ic: &InitialConditions,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<PackedTransient, NonlinearError> {
        tran::run_with_ic(self, spec, ic, options, accuracy, None, None)
    }

    /// Refuse signals that the circuit does not have.
    fn known(&self, signals: &[TranSignal]) -> Result<(), NonlinearError> {
        let circuit = &self.net.circuit;
        let node = |name: &str| {
            let known = circuit.names.iter().any(|n| n.eq_ignore_ascii_case(name));
            known || name.eq_ignore_ascii_case("gnd")
        };
        for signal in signals {
            let known = match signal {
                TranSignal::Voltage(a) => node(a),
                TranSignal::VoltageDiff(a, b) => node(a) && node(b),
                TranSignal::Current(part) => {
                    let parts = circuit.part_names.iter().zip(&circuit.parts);
                    parts
                        .filter(|(_, p)| circuit.voltage_output(p))
                        .any(|(name, _)| name.eq_ignore_ascii_case(part))
                }
            };
            if !known {
                let name = signal.display_name();
                return Err(NonlinearError::Source(format!("no signal {name} to watch")));
            }
        }
        Ok(())
    }

    /// Run for measurements on these signals. They report a signal that is not there themselves.
    pub(crate) fn transient_for(
        &self,
        spec: TranSpec,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
        signals: &[&TranSignal],
    ) -> Result<PackedTransient, NonlinearError> {
        tran::run_watching(self, spec, options, accuracy, signals)
    }

    /// Run a transient analysis starting from explicit `.ic` node voltages and inductor currents.
    pub fn transient_with_ic(
        &self,
        spec: TranSpec,
        ic: &InitialConditions,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<Transient, NonlinearError> {
        tran::run_with_ic(self, spec, ic, options, accuracy, None, None)
    }

    /// Run a transient analysis in which a [`Controller`](super::Controller) reads comparators and
    /// drives voltage sources.
    ///
    /// The run starts from the operating point, or from `ic` if it is not empty. The controller is
    /// called at time zero, at its own events, and where a comparator changes. The run finds that
    /// instant by repeating the step with a shorter length, so that the signal is past the level
    /// by no more than `accuracy` allows. Where a source jumps, the change comes up to 1e-8 of the
    /// longest step later, or later still if short steps have no solution, as with a resistance of
    /// some nano-ohms between inductors. A pulse is missed if it begins and ends within a step
    /// that meets the accuracy without it.
    ///
    /// # Errors
    ///
    /// [`NonlinearError::Source`] for a signal or source that the circuit does not have, for a
    /// source with a waveform, and for what the controller refuses, besides the errors of the run.
    pub fn transient_controlled(
        &self,
        spec: TranSpec,
        ic: &InitialConditions,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
        control: super::Control<'_>,
    ) -> Result<Transient, NonlinearError> {
        if let Some(signals) = control.signals {
            self.known(signals)?;
        }
        tran::run_controlled(self, spec, ic, options, accuracy, control)
    }

    /// Run a transient analysis that another one can go on from.
    ///
    /// Without a state the run starts at the operating point, and with one where the run that gave it
    /// ended. Between two runs the values of the sources and parts may change, for example when a
    /// controller moves the times of the next period, but not the nodes and parts themselves. Every
    /// run starts at t = 0 of its sources. A source with another value then makes a step there:
    /// charges and fluxes stay, and the first sample shows the state before the step. A part
    /// with another value keeps its voltage, or its current if it is an inductor.
    ///
    /// Transmission lines and measured networks keep a history that a state does not hold; circuits
    /// with them are refused.
    pub fn transient_from(
        &self,
        state: Option<&TranState>,
        spec: TranSpec,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<(Transient, TranState), NonlinearError> {
        tran::run_on(self, spec, state, options, accuracy)
    }

    /// Solve periodic steady-state (PSS) via Shooting-Newton with Floquet stability multipliers.
    pub fn shooting_pss(
        &self,
        spec: &ShootingSpec,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<ShootingResult, NonlinearError> {
        self.shooting_pss_with_ic(spec, &InitialConditions::default(), options, accuracy)
    }

    /// Like [`shooting_pss`](Self::shooting_pss), from a state where inductors have the currents of
    /// `ic`. In loops of inductors and voltage sources they decide which periodic state is found,
    /// because such a loop keeps its flux. Voltages in `ic` are not used.
    pub fn shooting_pss_with_ic(
        &self,
        spec: &ShootingSpec,
        ic: &InitialConditions,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<ShootingResult, NonlinearError> {
        tran::pss::run(self, spec, ic, options, accuracy)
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constraints::Constraints;
    use crate::parse;

    #[test]
    fn r7_6_reserve_behavioral_voltage_switches_constraints_to_general() {
        let base = parse("V1 in 0 5\nR1 in 0 1k\nR2 out 0 1k\n").unwrap();
        assert!(matches!(base.constraints, Constraints::Grounded { .. }));
        let mut net = NonlinearCircuit::new(base);
        net.reserve_behavioral_voltage("B1", ["out", "0"]).unwrap();
        assert!(matches!(net.linear().constraints, Constraints::General));
    }
}
