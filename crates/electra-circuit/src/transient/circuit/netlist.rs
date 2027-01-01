//! Typed parts, connection checks and the choice of states.
use super::{CapacitanceCurve, CircuitError, InductanceCurve, curve::Law, dense};
use crate::coupling::Factor;
use crate::{
    Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{
        Capacitance, Inductance,
        switched::{Metric, dot},
    },
};
use aequitas::systems::si::quantities::Energy;
use electra_ac::piezo::BvdLoad;
use std::sync::Arc;

/// A connection point of a [`SwitchedNetlist`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Node(pub(super) usize);
/// The reference node, at zero volts.
pub const GROUND: Node = Node(0);

macro_rules! parts {
    ($($(#[$doc:meta])* $name:ident),*) => {
        $($(#[$doc])* #[derive(Clone, Copy, Debug, PartialEq, Eq)] pub struct $name(pub(super) usize);
        impl From<$name> for Element { fn from(part: $name) -> Self { Self::$name(part) } })*
        /// Any part whose current and energy can be read.
        #[derive(Clone, Copy, Debug, PartialEq, Eq)]
        pub enum Element { $($(#[$doc])* $name($name)),* }
    };
}
parts!(
    /// A resistor.
    Resistor,
    /// A capacitor.
    Capacitor,
    /// An inductor or one winding of a transformer.
    Inductor,
    /// An ideal voltage source.
    VoltageSource,
    /// An ideal current source.
    CurrentSource,
    /// A gated switch.
    Switch,
    /// A diode.
    Diode
);

/// Parts of a piezoelectric element placed by [`SwitchedNetlist::piezo`].
#[derive(Clone, Copy, Debug)]
pub struct Piezo<const MODES: usize> {
    /// Clamped capacitance.
    pub clamped: Capacitor,
    /// Motional inductor of each mode. Its current is proportional to the
    /// velocity of the mode.
    pub motion: [Inductor; MODES],
    /// Motional resistor of each mode, absent for a lossless mode. It takes the
    /// radiated and the lost power of the mode.
    pub loss: [Option<Resistor>; MODES],
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Link<T> {
    pub(super) ends: [usize; 2],
    pub(super) value: T,
}
#[derive(Clone, Copy, Debug)]
pub(super) struct SwitchModel {
    pub(super) on: ElectricalImpedance,
    pub(super) limit: Option<ElectricCurrent>,
}
#[derive(Clone, Copy, Debug)]
pub(super) struct DiodeModel {
    pub(super) drop: ElectricPotential,
    pub(super) on: ElectricalImpedance,
}

/// Capacitor or inductor whose value follows a curve.
#[derive(Clone, Debug)]
pub(super) struct Curved {
    pub(super) part: Storage,
    pub(super) law: Law,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Storage {
    Capacitor(usize),
    Inductor(usize),
}

/// Parts of a switched circuit in construction order.
#[derive(Clone, Debug, Default)]
pub struct SwitchedNetlist {
    /// Nodes besides the reference.
    pub(super) nodes: usize,
    pub(super) resistors: Vec<Link<ElectricConductance>>,
    pub(super) capacitors: Vec<Link<Capacitance>>,
    pub(super) inductors: Vec<Link<Inductance>>,
    couplings: Vec<(usize, usize, Factor)>,
    pub(super) voltages: Vec<Link<ElectricPotential>>,
    pub(super) currents: Vec<Link<ElectricCurrent>>,
    pub(super) switches: Vec<Link<SwitchModel>>,
    pub(super) diodes: Vec<Link<DiodeModel>>,
    /// Their capacitor or inductor holds the smallest value of the curve.
    pub(super) curved: Vec<Curved>,
}

fn positive(value: f64) -> Result<(), CircuitError> {
    // The reciprocal is used too.
    if value.is_finite() && value > 0. && value.recip().is_finite() {
        Ok(())
    } else {
        Err(CircuitError::Component)
    }
}
fn finite(value: f64) -> Result<(), CircuitError> {
    if value.is_finite() {
        Ok(())
    } else {
        Err(CircuitError::Component)
    }
}
fn push<T>(list: &mut Vec<Link<T>>, ends: [usize; 2], value: T) -> usize {
    list.push(Link { ends, value });
    list.len() - 1
}

impl SwitchedNetlist {
    /// An empty circuit with only the reference node.
    pub fn new() -> Self {
        Self::default()
    }

    /// Add a node.
    pub fn node(&mut self) -> Node {
        self.nodes += 1;
        Node(self.nodes)
    }

    fn ends(&self, from: Node, to: Node) -> Result<[usize; 2], CircuitError> {
        if from == to || from.0 > self.nodes || to.0 > self.nodes {
            return Err(CircuitError::Connection);
        }
        Ok([from.0, to.0])
    }

    /// Join two nodes with a positive resistance.
    pub fn resistor(
        &mut self,
        from: Node,
        to: Node,
        resistance: ElectricalImpedance,
    ) -> Result<Resistor, CircuitError> {
        let ends = self.ends(from, to)?;
        positive(resistance.into_base())?;
        let g = ElectricConductance::from_base(resistance.into_base().recip());
        Ok(Resistor(push(&mut self.resistors, ends, g)))
    }

    /// Join two nodes with a positive capacitance.
    pub fn capacitor(
        &mut self,
        from: Node,
        to: Node,
        capacitance: Capacitance,
    ) -> Result<Capacitor, CircuitError> {
        let ends = self.ends(from, to)?;
        positive(capacitance.into_base())?;
        Ok(Capacitor(push(&mut self.capacitors, ends, capacitance)))
    }

    /// Join two nodes with a capacitor whose value depends on its own voltage, such
    /// as the output capacitance of a transistor or a junction. The solution stays
    /// exact for the pieces of the curve.
    pub fn nonlinear_capacitor(
        &mut self,
        from: Node,
        to: Node,
        curve: &CapacitanceCurve,
    ) -> Result<Capacitor, CircuitError> {
        let least = Capacitance::from_base(curve.law.least());
        let part = self.capacitor(from, to, least)?;
        self.curve(Storage::Capacitor(part.0), &curve.law);
        Ok(part)
    }

    /// Join two nodes with an inductor whose value depends on its own current, such
    /// as a core that saturates. It cannot be coupled.
    pub fn nonlinear_inductor(
        &mut self,
        from: Node,
        to: Node,
        curve: &InductanceCurve,
    ) -> Result<Inductor, CircuitError> {
        let least = Inductance::from_base(curve.law.least());
        let part = self.inductor(from, to, least)?;
        self.curve(Storage::Inductor(part.0), &curve.law);
        Ok(part)
    }

    /// Keep a law. One piece is the linear part itself.
    fn curve(&mut self, part: Storage, law: &Law) {
        if law.len() > 1 {
            let law = law.clone();
            self.curved.push(Curved { part, law });
        }
    }

    /// Join two nodes with a positive inductance.
    pub fn inductor(
        &mut self,
        from: Node,
        to: Node,
        inductance: Inductance,
    ) -> Result<Inductor, CircuitError> {
        let ends = self.ends(from, to)?;
        positive(inductance.into_base())?;
        Ok(Inductor(push(&mut self.inductors, ends, inductance)))
    }

    /// Couple two inductors with the factor `k`, `M = k sqrt(L1 L2)`. A positive
    /// factor gives equal polarity at the first node of each. The factors must
    /// leave the windings some leakage; [`Self::prepare`] checks the whole set.
    /// An inductor with a curve returns [`CircuitError::Coupling`].
    pub fn couple(
        &mut self,
        first: Inductor,
        second: Inductor,
        k: Dimensionless,
    ) -> Result<(), CircuitError> {
        let count = self.inductors.len();
        if first == second || first.0 >= count || second.0 >= count {
            return Err(CircuitError::Connection);
        }
        let k = Factor::new(k).ok_or(CircuitError::Coupling)?;
        let curved = |coil: Inductor| {
            let part = Storage::Inductor(coil.0);
            self.curved.iter().any(|c| c.part == part)
        };
        if !k.has_leakage() || curved(first) || curved(second) {
            return Err(CircuitError::Coupling);
        }
        self.couplings.push((first.0, second.0, k));
        Ok(())
    }

    /// Hold `from` at `voltage` above `to`.
    pub fn voltage(
        &mut self,
        from: Node,
        to: Node,
        voltage: ElectricPotential,
    ) -> Result<VoltageSource, CircuitError> {
        let ends = self.ends(from, to)?;
        finite(voltage.into_base())?;
        Ok(VoltageSource(push(&mut self.voltages, ends, voltage)))
    }

    /// Drive `current` through the source from `from` to `to`.
    pub fn current(
        &mut self,
        from: Node,
        to: Node,
        current: ElectricCurrent,
    ) -> Result<CurrentSource, CircuitError> {
        let ends = self.ends(from, to)?;
        finite(current.into_base())?;
        Ok(CurrentSource(push(&mut self.currents, ends, current)))
    }

    /// Switch that is open or has the positive resistance `on`. It carries
    /// current both ways. Add its output capacitance as a capacitor.
    pub fn switch(
        &mut self,
        from: Node,
        to: Node,
        on: ElectricalImpedance,
    ) -> Result<Switch, CircuitError> {
        self.any_switch(from, to, SwitchModel { on, limit: None })
    }

    /// Switch that saturates: it has the resistance `on` up to the current
    /// `limit` in either direction and carries that current beyond, as an
    /// integrated pulser output does.
    pub fn limited_switch(
        &mut self,
        from: Node,
        to: Node,
        on: ElectricalImpedance,
        limit: ElectricCurrent,
    ) -> Result<Switch, CircuitError> {
        positive(limit.into_base())?;
        self.any_switch(
            from,
            to,
            SwitchModel {
                on,
                limit: Some(limit),
            },
        )
    }

    fn any_switch(
        &mut self,
        from: Node,
        to: Node,
        model: SwitchModel,
    ) -> Result<Switch, CircuitError> {
        let ends = self.ends(from, to)?;
        positive(model.on.into_base())?;
        Ok(Switch(push(&mut self.switches, ends, model)))
    }

    /// Diode that blocks below the nonnegative forward voltage `drop` and has the
    /// positive series resistance `on` above it. It has no reverse recovery.
    pub fn diode(
        &mut self,
        anode: Node,
        cathode: Node,
        drop: ElectricPotential,
        on: ElectricalImpedance,
    ) -> Result<Diode, CircuitError> {
        let ends = self.ends(anode, cathode)?;
        positive(on.into_base())?;
        if !(drop.into_base() >= 0. && drop.into_base().is_finite()) {
            return Err(CircuitError::Component);
        }
        Ok(Diode(push(&mut self.diodes, ends, DiodeModel { drop, on })))
    }

    /// Place a Butterworth–Van Dyke element. It adds `2 * MODES + 1` states.
    pub fn piezo<const MODES: usize>(
        &mut self,
        from: Node,
        to: Node,
        load: &BvdLoad<MODES>,
    ) -> Result<Piezo<MODES>, CircuitError> {
        let clamped = self.capacitor(from, to, load.clamped())?;
        let mut motion = [Inductor(0); MODES];
        let mut loss = [None; MODES];
        for (k, mode) in load.modes().iter().enumerate() {
            let inner = self.node();
            motion[k] = self.inductor(from, inner, mode.inductance)?;
            let plate = if mode.resistance.into_base() > 0. {
                let plate = self.node();
                loss[k] = Some(self.resistor(inner, plate, mode.resistance)?);
                plate
            } else {
                inner
            };
            self.capacitor(plate, to, mode.capacitance)?;
        }
        Ok(Piezo {
            clamped,
            motion,
            loss,
        })
    }

    /// Choose the states and check the parts that no switch can change.
    ///
    /// The states are the voltages of the capacitors that close no loop of
    /// capacitors and voltage sources, in construction order, then every inductor
    /// current. `STATES` must match; [`CircuitError::States`] gives the count
    /// otherwise.
    pub fn prepare<const STATES: usize>(self) -> Result<SwitchedCircuit<STATES>, CircuitError> {
        let mut groups = Groups::new(self.nodes + 1);
        if !self.voltages.iter().all(|v| groups.join(v.ends)) {
            return Err(CircuitError::VoltageLoop);
        }
        let tree: Vec<usize> = (0..self.capacitors.len())
            .filter(|&k| groups.join(self.capacitors[k].ends))
            .collect();
        let (c, l) = (tree.len(), self.inductors.len());
        if c + l != STATES {
            return Err(CircuitError::States { needed: c + l });
        }
        let paths = paths(&self, &tree);
        // Charge matrix of the independent capacitors: each capacitor adds its
        // value on the tree path that spans it.
        let mut store = [[0.; STATES]; STATES];
        for (cap, path) in self.capacitors.iter().zip(&paths) {
            spread(&mut store, cap.value.into_base(), &path.weight);
        }
        for (k, coil) in self.inductors.iter().enumerate() {
            store[c + k][c + k] = coil.value.into_base();
        }
        for &(i, j, k) in &self.couplings {
            let mutual = k
                .mutual(self.inductors[i].value, self.inductors[j].value)
                .into_base();
            store[c + i][c + j] += mutual;
            store[c + j][c + i] += mutual;
        }
        let flat: Vec<f64> = (0..l * l).map(|n| store[c + n / l][c + n % l]).collect();
        if !dense::positive_definite(&flat, l) {
            return Err(CircuitError::Coupling);
        }
        let curves = self
            .curved
            .iter()
            .map(|curved| {
                let least = curved.law.least();
                let (weight, offset) = match curved.part {
                    Storage::Capacitor(k) => (paths[k].weight, paths[k].offset),
                    Storage::Inductor(k) => {
                        let own = |i| if i == c + k { 1. } else { 0. };
                        (std::array::from_fn(own), 0.)
                    }
                };
                Axis {
                    weight,
                    offset,
                    least,
                }
            })
            .collect();
        let least = Arc::new(Stored::new(store, c)?);
        Ok(SwitchedCircuit {
            parts: self,
            tree,
            paths,
            curves,
            least,
        })
    }
}

/// Add a part of the given value whose voltage or current is `weight . x`.
fn spread<const N: usize>(store: &mut [[f64; N]; N], value: f64, weight: &[f64; N]) {
    for (line, a) in store.iter_mut().zip(weight) {
        for (total, b) in line.iter_mut().zip(weight) {
            *total += value * a * b;
        }
    }
}

/// Voltage of a capacitor as `weight . x + offset`, through the independent
/// capacitors and the voltage sources that join its ends.
#[derive(Clone, Debug)]
pub(super) struct Path<const N: usize> {
    pub(super) weight: [f64; N],
    pub(super) offset: f64,
    /// Voltage sources on the way with their sign.
    pub(super) sources: Vec<(usize, f64)>,
}

/// Paths of all capacitors.
fn paths<const N: usize>(net: &SwitchedNetlist, tree: &[usize]) -> Vec<Path<N>> {
    let sources = net.voltages.len();
    let joints: Vec<[usize; 2]> = net
        .voltages
        .iter()
        .map(|v| v.ends)
        .chain(tree.iter().map(|&k| net.capacitors[k].ends))
        .collect();
    // Every node as a signed sum of the joints from the first node of its group.
    let mut level: Vec<Option<Vec<f64>>> = vec![None; net.nodes + 1];
    for first in 0..=net.nodes {
        if level[first].is_some() {
            continue;
        }
        level[first] = Some(vec![0.; joints.len()]);
        let mut changed = true;
        while changed {
            changed = false;
            for (joint, &[a, b]) in joints.iter().enumerate() {
                for (known, new, sign) in [(b, a, 1.), (a, b, -1.)] {
                    if let (Some(v), None) = (&level[known], &level[new]) {
                        let mut v = v.clone();
                        v[joint] += sign;
                        level[new] = Some(v);
                        changed = true;
                    }
                }
            }
        }
    }
    let across = |[a, b]: [usize; 2], joint: usize| {
        let at = |n: usize| level[n].as_ref().map_or(0., |v| v[joint]);
        at(a) - at(b)
    };
    net.capacitors
        .iter()
        .map(|cap| {
            let sources: Vec<(usize, f64)> = (0..sources)
                .map(|k| (k, across(cap.ends, k)))
                .filter(|&(_, sign)| sign != 0.)
                .collect();
            Path {
                weight: std::array::from_fn(|i| {
                    let joint = net.voltages.len() + i;
                    if joint < joints.len() {
                        across(cap.ends, joint)
                    } else {
                        0.
                    }
                }),
                offset: sources
                    .iter()
                    .map(|&(k, sign)| sign * net.voltages[k].value.into_base())
                    .sum(),
                sources,
            }
        })
        .collect()
}

/// Disjoint sets of joined nodes.
pub(super) struct Groups(Vec<usize>);
impl Groups {
    pub(super) fn new(nodes: usize) -> Self {
        Self((0..nodes).collect())
    }
    pub(super) fn of(&mut self, mut node: usize) -> usize {
        while self.0[node] != node {
            self.0[node] = self.0[self.0[node]];
            node = self.0[node];
        }
        node
    }
    /// Join the ends. False when they already were in one group.
    pub(super) fn join(&mut self, [a, b]: [usize; 2]) -> bool {
        let (a, b) = (self.of(a), self.of(b));
        // The smaller root wins, so the reference stays the root of its group.
        self.0[a.max(b)] = a.min(b);
        a != b
    }
}

#[derive(Clone, Debug)]
/// A checked circuit with `STATES` independent capacitor voltages and inductor currents.
pub struct SwitchedCircuit<const STATES: usize> {
    pub(super) parts: SwitchedNetlist,
    /// Capacitors whose voltages are states.
    pub(super) tree: Vec<usize>,
    /// Voltage of every capacitor in terms of the states.
    pub(super) paths: Vec<Path<STATES>>,
    pub(super) curves: Vec<Axis<STATES>>,
    /// Storage with every curved part at its smallest slope.
    pub(super) least: Arc<Stored<STATES>>,
}

/// Voltage or current of a curved part, `weight . x + offset`, and the smallest slope
/// of its curve.
#[derive(Clone, Debug)]
pub(super) struct Axis<const STATES: usize> {
    pub(super) weight: [f64; STATES],
    pub(super) offset: f64,
    pub(super) least: f64,
}
impl<const STATES: usize> Axis<STATES> {
    pub(super) fn at(&self, state: &[f64; STATES]) -> f64 {
        dot(&self.weight, state) + self.offset
    }
}

/// Energy storage of a circuit with every curved part on one piece of its curve.
#[derive(Clone, Debug)]
pub(super) struct Stored<const STATES: usize> {
    /// Capacitance and inductance matrix. Without curved parts the stored energy is
    /// `x' store x / 2`.
    pub(super) metric: Metric<STATES>,
    /// Factor of the capacitance part.
    pub(super) charge: dense::Factor,
}

impl<const STATES: usize> Stored<STATES> {
    /// From the matrix, whose first `c` states are capacitor voltages.
    fn new(store: [[f64; STATES]; STATES], c: usize) -> Result<Self, CircuitError> {
        let charge: Vec<f64> = (0..c * c).map(|n| store[n / c][n % c]).collect();
        let charge = dense::Factor::new(charge, c).ok_or(CircuitError::Component)?;
        let mut inverse: Vec<[f64; STATES]> = (0..STATES)
            .map(|i| std::array::from_fn(|j| if i == j { 1. } else { 0. }))
            .collect();
        dense::Factor::new(store.as_flattened().to_vec(), STATES)
            .ok_or(CircuitError::Component)?
            .solve(&mut inverse);
        Ok(Self {
            metric: Metric {
                store,
                inverse: std::array::from_fn(|i| inverse[i]),
            },
            charge,
        })
    }
}

/// Typed state of a [`SwitchedCircuit`], holding independent capacitor voltages and inductor
/// currents behind an opaque boundary so callers cannot pass raw mixed-unit `[f64; STATES]`
/// arrays.
///
/// Construct via [`SwitchedCircuit::rest`] or [`SwitchedCircuit::state`], update entries with
/// [`SwitchedCircuit::set_voltage`] or [`SwitchedCircuit::set_current`], or read from
/// [`Run::state`](super::Run::state) and [`Interval::start`](super::Interval::start).
///
/// ```compile_fail
/// use electra_circuit::transient::circuit::SwitchedCircuit;
/// fn raw_array_rejected(circuit: &SwitchedCircuit<2>) {
///     let _ = circuit.run([0.0; 2]);
/// }
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(transparent)]
pub struct CircuitState<const STATES: usize> {
    pub(super) values: [f64; STATES],
}

impl<const STATES: usize> CircuitState<STATES> {
    pub(super) const fn from_raw(values: [f64; STATES]) -> Self {
        Self { values }
    }

    /// Read-only view of the underlying SI base state vector (capacitor voltages followed by
    /// inductor currents), for interoperability with [`LinearMode`](crate::transient::LinearMode).
    #[must_use]
    pub const fn as_raw(&self) -> &[f64; STATES] {
        &self.values
    }

    /// True if every entry in this state is finite.
    #[must_use]
    pub fn is_finite(&self) -> bool {
        self.values.iter().all(|v| v.is_finite())
    }
}

impl<const STATES: usize> SwitchedCircuit<STATES> {
    /// Storage with the curved parts on the given pieces of their curves.
    pub(super) fn stored(&self, pieces: &[u16]) -> Result<Arc<Stored<STATES>>, CircuitError> {
        if pieces.is_empty() {
            return Ok(self.least.clone());
        }
        let mut store = self.least.metric.store;
        for ((curved, axis), &piece) in self.parts.curved.iter().zip(&self.curves).zip(pieces) {
            let more = curved.law.slope(piece.into()) - axis.least;
            spread(&mut store, more, &axis.weight);
        }
        Stored::new(store, self.tree.len()).map(Arc::new)
    }

    /// Slope of a capacitor or inductor on the pieces of `conduction`.
    pub(super) fn slope(&self, part: Storage, linear: f64, pieces: &[u16]) -> f64 {
        let mut curved = self.parts.curved.iter().zip(pieces);
        curved
            .find(|(c, _)| c.part == part)
            .map_or(linear, |(c, &piece)| c.law.slope(piece.into()))
    }

    /// State with every capacitor empty and every current zero.
    pub fn rest(&self) -> CircuitState<STATES> {
        CircuitState::from_raw([0.; STATES])
    }

    /// State with the given capacitor voltages and inductor currents, and every other one zero:
    /// a start for [`Self::run`], [`Self::periodic`] and [`Self::timed`] in which a voltage
    /// cannot stand in the place of a current. See [`Self::set_voltage`].
    ///
    /// ```compile_fail
    /// use electra_circuit::{ElectricPotential, transient::circuit::SwitchedCircuit};
    /// use electra_circuit::transient::circuit::{Capacitor, Inductor};
    /// fn start(circuit: &SwitchedCircuit<2>, coil: Inductor, v: ElectricPotential) {
    ///     let _ = circuit.state(&[], &[(coil, v)]);
    /// }
    /// ```
    pub fn state(
        &self,
        voltages: &[(Capacitor, ElectricPotential)],
        currents: &[(Inductor, ElectricCurrent)],
    ) -> Result<CircuitState<STATES>, CircuitError> {
        let mut state = self.rest();
        for &(part, voltage) in voltages {
            self.set_voltage(&mut state, part, voltage)?;
        }
        for &(part, current) in currents {
            self.set_current(&mut state, part, current)?;
        }
        Ok(state)
    }

    /// Set the voltage of a capacitor, first node positive. A capacitor that
    /// closes a loop of capacitors and voltage sources has no voltage of its own and
    /// returns [`CircuitError::State`].
    pub fn set_voltage(
        &self,
        state: &mut CircuitState<STATES>,
        part: Capacitor,
        voltage: ElectricPotential,
    ) -> Result<(), CircuitError> {
        let index = self.tree.iter().position(|&k| k == part.0);
        match index {
            Some(k) if voltage.into_base().is_finite() => state.values[k] = voltage.into_base(),
            _ => return Err(CircuitError::State),
        }
        Ok(())
    }

    /// Set the current of an inductor, positive from its first node.
    pub fn set_current(
        &self,
        state: &mut CircuitState<STATES>,
        part: Inductor,
        current: ElectricCurrent,
    ) -> Result<(), CircuitError> {
        if part.0 >= self.parts.inductors.len() || !current.into_base().is_finite() {
            return Err(CircuitError::State);
        }
        state.values[self.tree.len() + part.0] = current.into_base();
        Ok(())
    }

    /// Read the voltage of a capacitor in `state`, first node positive.
    pub fn voltage(
        &self,
        state: &CircuitState<STATES>,
        part: Capacitor,
    ) -> Result<ElectricPotential, CircuitError> {
        let Some(path) = self.paths.get(part.0) else {
            return Err(CircuitError::State);
        };
        Ok(ElectricPotential::from_base(
            dot(&path.weight, &state.values) + path.offset,
        ))
    }

    /// Read the current of an inductor in `state`, positive from its first node.
    pub fn current(
        &self,
        state: &CircuitState<STATES>,
        part: Inductor,
    ) -> Result<ElectricCurrent, CircuitError> {
        if part.0 >= self.parts.inductors.len() {
            return Err(CircuitError::State);
        }
        Ok(ElectricCurrent::from_base(
            state.values[self.tree.len() + part.0],
        ))
    }

    /// Energy in the capacitors and inductors.
    pub fn stored_energy(&self, state: &CircuitState<STATES>) -> Energy {
        self.stored_energy_raw(&state.values)
    }

    pub(super) fn stored_energy_raw(&self, state: &[f64; STATES]) -> Energy {
        let mut joules = 0.5 * self.square(state);
        // What sources add to the voltage of a capacitor beyond the states.
        for (cap, path) in self.parts.capacitors.iter().zip(&self.paths) {
            if path.offset != 0. {
                let own = 2. * dot(&path.weight, state) + path.offset;
                joules += 0.5 * cap.value.into_base() * path.offset * own;
            }
        }
        // What the curves hold above their smallest slope.
        for (curved, axis) in self.parts.curved.iter().zip(&self.curves) {
            let x = axis.at(state);
            joules += curved.law.energy(x) - 0.5 * axis.least * x * x;
        }
        Energy::from_base(joules)
    }

    /// `x' store x` at the smallest slopes.
    pub(super) fn square(&self, state: &[f64; STATES]) -> f64 {
        let rows = self.least.metric.store.iter().zip(state);
        rows.map(|(row, x)| x * row.iter().zip(state).map(|(m, y)| m * y).sum::<f64>())
            .sum()
    }
}
