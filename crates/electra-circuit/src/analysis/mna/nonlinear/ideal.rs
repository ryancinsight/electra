//! Inputs of a circuit that a real one does not have.
//!
//! A run shows only what the circuit contains. Without a driver, a wire and a supply that are
//! circuits themselves, it has no late edge, no crosstalk and no sag, and gives no hint that
//! these were left out.
use super::circuit::{Closed, NonlinearCircuit, Placed};
use super::device::Model;
use crate::{Circuit, Element, device::Controlled};
use std::collections::{BTreeMap, BTreeSet, HashSet};

/// Part of a circuit that stands for more than it models.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Ideal {
    /// A source that changes with time controls these devices with no impedance in between, so
    /// that nothing in the circuit can delay or disturb their switching.
    Timing {
        /// Source, or the first of several in a row.
        source: String,
        /// Devices and controlled sources that it controls.
        devices: Vec<String>,
    },
    /// Signals that switch devices, but nothing in the circuit leads from any of them to the
    /// control of another signal: they cannot disturb it, nor be disturbed.
    Alone {
        /// The sources of the signals.
        sources: Vec<String>,
    },
    /// A source feeds these devices with no impedance in between, so that their currents cannot
    /// move its voltage.
    Supply {
        /// The source.
        source: String,
        /// The devices.
        devices: Vec<String>,
    },
}

/// Nodes that ideal sources hold at voltages to each other, as a forest.
struct Held {
    /// For each node the next one towards its root, and the part in between.
    next: Vec<Option<(usize, usize)>>,
    root: Vec<usize>,
    depth: Vec<usize>,
    /// For each part that holds a voltage the part that gives it its course over time.
    moves: BTreeMap<usize, Option<usize>>,
}

impl Held {
    /// Parts between two nodes, from the second one on, if they are held to each other.
    fn between(&self, a: usize, b: usize) -> Option<Vec<usize>> {
        if self.root[a] != self.root[b] {
            return None;
        }
        let (mut a, mut b) = (a, b);
        let (mut behind, mut before) = (Vec::new(), Vec::new());
        while a != b {
            let (node, parts) = if self.depth[a] > self.depth[b] {
                (&mut a, &mut behind)
            } else {
                (&mut b, &mut before)
            };
            let (next, part) = self.next[*node].expect("a node above its root");
            parts.push(part);
            *node = next;
        }
        before.extend(behind.into_iter().rev());
        Some(before)
    }

    /// First source between two nodes that changes with time, seen from the second one.
    fn moving(&self, a: usize, b: usize) -> Option<usize> {
        let parts = self.between(a, b)?;
        parts.iter().find_map(|part| self.moves[part])
    }

    /// Signal that holds a control to the node that it refers to, or to the reference where that
    /// node moves by itself, as over a resistor in the source of a transistor.
    fn drives(&self, node: usize, beside: usize) -> Option<usize> {
        match self.between(node, beside) {
            Some(_) => self.moving(node, beside),
            None => self.signal(node),
        }
    }

    /// Signal at a node that is held to the reference.
    fn signal(&self, node: usize) -> Option<usize> {
        self.moving(node, 0)
    }
}

/// Ways on which a voltage or current at one node changes that at another one.
#[derive(Default)]
struct Ways {
    from: Vec<usize>,
    to: Vec<usize>,
}

impl Ways {
    fn both(&mut self, nodes: &[usize]) {
        for pair in nodes.windows(2) {
            self.from.extend([pair[0], pair[1]]);
            self.to.extend([pair[1], pair[0]]);
        }
    }

    fn one(&mut self, inputs: &[usize], outputs: &[usize]) {
        for input in inputs {
            self.from.extend(outputs.iter().map(|_| *input));
            self.to.extend(outputs);
        }
    }
}

impl NonlinearCircuit<'_> {
    /// Timing signals and supplies without the circuit that would give them.
    ///
    /// The list tells what a run of this circuit cannot show, and is empty for a circuit with
    /// drivers, coupled wires and supplies that have an impedance.
    #[must_use]
    pub fn ideals(&self) -> Vec<Ideal> {
        self.net.ideals()
    }
}

/// Control of a device: the node, the one that it refers to, and the device.
type Control = (usize, usize, String);

impl Closed<'_> {
    fn ideals(&self) -> Vec<Ideal> {
        let circuit = &self.circuit;
        // What stands for a line or a measured network at rest is no part of the circuit.
        let of_lines = self.tlines.iter().flat_map(|line| &line.dc_parts);
        let of_ports = self.nports.iter().flat_map(|ports| &ports.dc_parts);
        let apart: HashSet<usize> = of_lines.chain(of_ports).copied().collect();
        let held = self.held(&apart);
        let controls = self.controls(&held);
        let name = |part: usize| {
            circuit
                .part_names
                .get(part)
                .trim_end_matches("#buf")
                .to_owned()
        };
        let mut timing = BTreeMap::<usize, Vec<String>>::new();
        for (node, reference, device) in &controls {
            if let Some(source) = held.drives(*node, *reference) {
                let devices = timing.entry(source).or_default();
                if devices.last() != Some(device) {
                    devices.push(device.clone());
                }
            }
        }
        let mut supplies = BTreeMap::<usize, Vec<String>>::new();
        for (node, device) in self.feeds() {
            let parts = held.between(node, 0).unwrap_or_default();
            // A source of no voltage only measures a current.
            let gives = |part: &&usize| match circuit.parts[**part].element {
                Element::Voltage { volts } => {
                    volts.into_base() != 0. || held.moves[*part].is_some()
                }
                Element::Controlled(_) => true,
                _ => false,
            };
            if let Some(source) = parts.iter().rev().find(gives) {
                let devices = supplies.entry(*source).or_default();
                if devices.last() != Some(&device) {
                    devices.push(device);
                }
            }
        }
        let alone = self.alone(&held, &controls, &apart);
        let mut ideals: Vec<Ideal> = Vec::new();
        ideals.extend(timing.into_iter().map(|(source, devices)| Ideal::Timing {
            source: name(source),
            devices,
        }));
        if !alone.is_empty() {
            ideals.push(Ideal::Alone {
                sources: alone.into_iter().map(name).collect(),
            });
        }
        ideals.extend(supplies.into_iter().map(|(source, devices)| Ideal::Supply {
            source: name(source),
            devices,
        }));
        ideals
    }

    fn held(&self, apart: &HashSet<usize>) -> Held {
        let circuit = &self.circuit;
        let count = circuit.names.len();
        let mut held = Held {
            next: vec![None; count],
            root: (0..count).collect(),
            depth: vec![0; count],
            moves: BTreeMap::new(),
        };
        let mut waiting = Vec::new();
        for (at, part) in circuit.parts.iter().enumerate() {
            if apart.contains(&at) {
                continue;
            }
            match part.element {
                Element::Voltage { .. } => {
                    held.moves.insert(at, part.waveform.map(|_| at));
                }
                // A resistance that a model puts between a terminal and the device.
                Element::Resistor { .. } if inner(circuit, at) => {
                    held.moves.insert(at, None);
                }
                Element::Controlled(law) => {
                    if let Controlled::VoltageGain(inputs, _) = circuit.controlled[law] {
                        waiting.push((at, inputs));
                    }
                }
                _ => (),
            }
        }
        let expressions: BTreeMap<usize, _> = self
            .behaviorals
            .iter()
            .filter_map(|source| Some((source.buffer_part?, source)))
            .collect();
        loop {
            held.grow(circuit);
            // The voltage of a controlled source is ideal if its inputs are.
            let before = waiting.len();
            let mut found = Vec::new();
            waiting.retain(|(at, inputs)| {
                let moves = match expressions.get(at) {
                    Some(source) => {
                        let fixed = source.controls.iter().all(|node| held.root[*node] == 0);
                        let moves = source.controls.iter().find_map(|node| held.signal(*node));
                        fixed.then(|| source.expr.uses_time().then_some(*at).or(moves))
                    }
                    None => held
                        .between(inputs[0], inputs[1])
                        .map(|parts| parts.iter().find_map(|part| held.moves[part])),
                };
                found.extend(moves.map(|moves| (*at, moves)));
                moves.is_none()
            });
            if waiting.len() == before {
                return held;
            }
            held.moves.extend(found);
        }
    }

    fn device(&self, at: usize) -> String {
        let place = self.ends.partition_point(|&end| end <= at) - 1;
        self.names.get(place).to_owned()
    }

    fn controls(&self, held: &Held) -> Vec<Control> {
        fn of<'a, M, const N: usize>(
            devices: &'a [Placed<M, N>],
        ) -> impl Iterator<Item = (usize, usize, usize)> + 'a {
            let ends = |device: &Placed<M, N>| (device.nodes[1], device.nodes[N - 1], device.at);
            devices.iter().map(ends)
        }
        let plugins = self
            .plugins
            .iter()
            .filter(|model| model.external_terminals >= 3)
            .map(|model| (model.nodes[1], model.nodes[2], model.at));
        let transistors = of(&self.bipolars)
            .chain(of(&self.mosfets))
            .chain(of(&self.ekv_mosfets))
            .chain(of(&self.psp103_mosfets))
            .chain(of(&self.power_mosfets))
            .chain(plugins);
        let mut all: Vec<Control> = transistors
            .map(|(node, reference, at)| (node, reference, self.device(at)))
            .collect();
        for source in &self.behaviorals {
            // The voltage across a switch itself is no control of it.
            let outputs = [source.plus, source.minus];
            for &node in source
                .controls
                .iter()
                .filter(|node| !outputs.contains(node))
            {
                // A control that floats refers to another node of the expression.
                let others = source.controls.iter().filter(|other| **other != node);
                let beside = others
                    .copied()
                    .find(|other| held.root[*other] == held.root[node]);
                let reference = if held.root[node] == 0 { None } else { beside };
                all.push((node, reference.unwrap_or(0), self.device(source.at)));
            }
        }
        for (at, part) in self.circuit.parts.iter().enumerate() {
            if let Element::Controlled(law) = part.element
                && let Controlled::Transconductance([a, b], _) = self.circuit.controlled[law]
            {
                all.push((a, b, self.circuit.part_names.get(at).to_owned()));
            }
        }
        all
    }

    /// Nodes that carry the current of a transistor, a switch or a diode, with its name.
    fn feeds(&self) -> Vec<(usize, String)> {
        fn of<'a, M, const N: usize>(
            devices: &'a [Placed<M, N>],
        ) -> impl Iterator<Item = (usize, usize)> + 'a {
            let ends =
                |device: &'a Placed<M, N>| [0, N - 1].map(|end| (device.nodes[end], device.at));
            devices.iter().flat_map(ends)
        }
        let switches = self.behaviorals.iter().filter(|b| b.buffer_part.is_none());
        let plugins = self.plugins.iter();
        let all = of(&self.diodes)
            .chain(of(&self.bipolars))
            .chain(of(&self.mosfets))
            .chain(of(&self.ekv_mosfets))
            .chain(of(&self.psp103_mosfets))
            .chain(of(&self.power_mosfets))
            .chain(switches.flat_map(|b| [(b.plus, b.at), (b.minus, b.at)]))
            .chain(plugins.flat_map(|model| {
                [0, if model.external_terminals >= 3 { 2 } else { 1 }]
                    .map(|end| (model.nodes[end], model.at))
            }));
        all.filter(|(node, _)| *node != 0)
            .map(|(node, at)| (node, self.device(at)))
            .collect()
    }

    /// All ways on which one node changes another.
    fn ways(&self, apart: &HashSet<usize>) -> Ways {
        fn of<M: Model<N>, const N: usize>(devices: &[Placed<M, N>], ways: &mut Ways) {
            for device in devices {
                for [a, b] in M::PATHS.iter().chain(M::STORES) {
                    ways.both(&[device.nodes[*a], device.nodes[*b]]);
                }
                ways.one(&[device.nodes[1]], &[device.nodes[0], device.nodes[N - 1]]);
            }
        }
        let circuit = &self.circuit;
        let mut ways = Ways::default();
        let senses: Vec<usize> = (0..circuit.parts.len())
            .filter(|at| circuit.voltage_output(&circuit.parts[*at]))
            .collect();
        for (at, part) in circuit.parts.iter().enumerate() {
            let label = circuit.part_names.get(at);
            if apart.contains(&at) || label.ends_with("#load") {
                continue;
            }
            let ends = [part.positive, part.negative];
            if !matches!(part.element, Element::Current { .. }) {
                ways.both(&ends);
            }
            if let Element::Controlled(law) = part.element {
                match circuit.controlled[law] {
                    Controlled::VoltageGain(inputs, _)
                    | Controlled::Transconductance(inputs, _) => {
                        ways.one(&inputs, &ends);
                    }
                    Controlled::CurrentGain(sense, _) | Controlled::Transresistance(sense, _) => {
                        let sensed = &circuit.parts[senses[sense]];
                        ways.one(&[sensed.positive, sensed.negative], &ends);
                    }
                }
            }
        }
        for (parts, _) in circuit.mutuals() {
            let wound = parts.map(|part| &circuit.parts[part]);
            ways.both(&[wound[0].positive, wound[0].negative]);
            ways.both(&[wound[0].negative, wound[1].positive, wound[1].negative]);
            ways.both(&[wound[0].positive, wound[1].positive]);
            ways.both(&[wound[0].positive, wound[1].negative]);
            ways.both(&[wound[0].negative, wound[1].negative]);
        }
        of(&self.diodes, &mut ways);
        of(&self.bipolars, &mut ways);
        of(&self.mosfets, &mut ways);
        of(&self.ekv_mosfets, &mut ways);
        of(&self.psp103_mosfets, &mut ways);
        of(&self.power_mosfets, &mut ways);
        for model in &self.plugins {
            for [a, b] in model.model.paths().iter().chain(model.model.stores()) {
                ways.both(&[model.nodes[*a], model.nodes[*b]]);
            }
            if model.external_terminals >= 3 {
                ways.one(&[model.nodes[1]], &[model.nodes[0], model.nodes[2]]);
            }
        }
        for source in &self.behaviorals {
            let ends = match source.buffer_part {
                Some(part) => [circuit.parts[part].positive, circuit.parts[part].negative],
                None => [source.plus, source.minus],
            };
            ways.both(&ends);
            ways.one(&source.controls, &ends);
        }
        for line in &self.tlines {
            let [a, b, c, d] = line.nodes;
            for ends in [[a, b], [a, c], [a, d], [b, c], [b, d], [c, d]] {
                ways.both(&ends);
            }
        }
        for ports in &self.nports {
            let first = ports.ports.first().map_or(0, |port| port[0]);
            for end in ports.ports.iter().flatten() {
                ways.both(&[first, *end]);
            }
        }
        ways
    }

    /// Sources of signals that reach a control and that no way joins to another signal.
    fn alone(&self, held: &Held, controls: &[Control], apart: &HashSet<usize>) -> Vec<usize> {
        let circuit = &self.circuit;
        let count = circuit.names.len();
        let ways = self.ways(apart);
        // A way ends at nodes that are held to the reference. Each list holds the other ends.
        let free = |node: usize| held.root[node] != 0;
        let lists = |from: &[usize], to: &[usize]| {
            let mut lists: Vec<Vec<usize>> = vec![Vec::new(); count];
            for (from, to) in from.iter().zip(to) {
                if free(*from) && free(*to) {
                    lists[*from].push(*to);
                }
            }
            lists
        };
        // Nodes from which a way leads to a control.
        let back = lists(&ways.to, &ways.from);
        let ends = controls
            .iter()
            .filter(|(node, reference, _)| held.between(*node, *reference).is_none());
        let mut open: Vec<usize> = ends
            .flat_map(|(a, b, _)| [*a, *b])
            .filter(|node| free(*node))
            .collect();
        let mut leads = vec![false; count];
        while let Some(node) = open.pop() {
            if !std::mem::replace(&mut leads[node], true) {
                open.extend(&back[node]);
            }
        }
        // Signals start at the nodes beside those that their sources hold, and spread from there.
        // Two that meet on the way to a control share it.
        let mut signals: BTreeSet<usize> = controls
            .iter()
            .filter_map(|(node, reference, _)| held.drives(*node, *reference))
            .collect();
        let mut open: Vec<(usize, usize)> = Vec::new();
        for (from, to) in ways.from.iter().zip(&ways.to) {
            if !free(*from) && free(*to) && leads[*to] && *from != 0 {
                open.extend(held.signal(*from).map(|signal| (*to, signal)));
            }
        }
        for (part, moves) in &held.moves {
            let ends = [circuit.parts[*part].positive, circuit.parts[*part].negative];
            for node in ends.into_iter().filter(|node| free(*node) && leads[*node]) {
                open.extend(moves.map(|signal| (node, signal)));
            }
        }
        let forward = lists(&ways.from, &ways.to);
        let mut first: Vec<Option<usize>> = vec![None; count];
        let mut shared = BTreeSet::new();
        while let Some((node, signal)) = open.pop() {
            signals.insert(signal);
            match first[node] {
                Some(other) if other == signal => (),
                Some(other) => shared.extend([other, signal]),
                None => {
                    first[node] = Some(signal);
                    let next = forward[node].iter().filter(|next| leads[**next]);
                    open.extend(next.map(|next| (*next, signal)));
                }
            }
        }
        // One signal has no other to disturb it.
        if signals.len() < 2 {
            return Vec::new();
        }
        signals.difference(&shared).copied().collect()
    }
}

/// Whether a resistor belongs to a device and not to the circuit around it.
fn inner(circuit: &Circuit, part: usize) -> bool {
    let name = circuit.part_names.get(part);
    name.contains('#') && !name.ends_with("#load")
}

impl Held {
    /// Build the forest again from all parts that hold a voltage, with the reference first.
    fn grow(&mut self, circuit: &Circuit) {
        let count = circuit.names.len();
        let mut beside: Vec<Vec<(usize, usize)>> = vec![Vec::new(); count];
        for part in self.moves.keys() {
            let [a, b] = [circuit.parts[*part].positive, circuit.parts[*part].negative];
            beside[a].push((b, *part));
            beside[b].push((a, *part));
        }
        let mut known = vec![false; count];
        for root in 0..count {
            if known[root] {
                continue;
            }
            known[root] = true;
            (self.next[root], self.root[root], self.depth[root]) = (None, root, 0);
            let mut open = vec![root];
            while let Some(node) = open.pop() {
                for (other, part) in &beside[node] {
                    if !std::mem::replace(&mut known[*other], true) {
                        self.next[*other] = Some((node, *part));
                        self.root[*other] = root;
                        self.depth[*other] = self.depth[node] + 1;
                        open.push(*other);
                    }
                }
            }
        }
    }
}
