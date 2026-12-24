//! Typed parts, connection checks and the choice of states.
use super::{CircuitError, dense};
use crate::{
    Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{Capacitance, Inductance, switched::Metric},
};
use aequitas::systems::si::quantities::Energy;
use electra_ac::piezo::BvdLoad;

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

/// Parts of a switched circuit in construction order.
#[derive(Clone, Debug, Default)]
pub struct SwitchedNetlist {
    /// Nodes besides the reference.
    pub(super) nodes: usize,
    pub(super) resistors: Vec<Link<ElectricConductance>>,
    pub(super) capacitors: Vec<Link<Capacitance>>,
    pub(super) inductors: Vec<Link<Inductance>>,
    couplings: Vec<(usize, usize, f64)>,
    pub(super) voltages: Vec<Link<ElectricPotential>>,
    pub(super) currents: Vec<Link<ElectricCurrent>>,
    pub(super) switches: Vec<Link<SwitchModel>>,
    pub(super) diodes: Vec<Link<DiodeModel>>,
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
        let k = k.into_base();
        if k.is_nan() || k.abs() >= 1. {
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
    /// capacitors, in construction order, then every inductor current. `STATES`
    /// must match; [`CircuitError::States`] gives the count otherwise.
    pub fn prepare<const STATES: usize>(self) -> Result<SwitchedCircuit<STATES>, CircuitError> {
        let mut groups = Groups::new(self.nodes + 1);
        let tree: Vec<usize> = (0..self.capacitors.len())
            .filter(|&k| groups.join(self.capacitors[k].ends))
            .collect();
        if !self.voltages.iter().all(|v| groups.join(v.ends)) {
            return Err(CircuitError::VoltageLoop);
        }
        let (c, l) = (tree.len(), self.inductors.len());
        if c + l != STATES {
            return Err(CircuitError::States { needed: c + l });
        }
        let paths: Vec<[f64; STATES]> = self
            .capacitors
            .iter()
            .map(|cap| path(&self, &tree, cap.ends))
            .collect();
        // Charge matrix of the independent capacitors: each capacitor adds its
        // value on the tree path that spans it.
        let mut store = [[0.; STATES]; STATES];
        for (cap, path) in self.capacitors.iter().zip(&paths) {
            for i in 0..c {
                for j in 0..c {
                    store[i][j] += cap.value.into_base() * path[i] * path[j];
                }
            }
        }
        for (k, coil) in self.inductors.iter().enumerate() {
            store[c + k][c + k] = coil.value.into_base();
        }
        for &(i, j, k) in &self.couplings {
            let size = |n: usize| self.inductors[n].value.into_base().sqrt();
            let mutual = k * size(i) * size(j);
            store[c + i][c + j] += mutual;
            store[c + j][c + i] += mutual;
        }
        let flat: Vec<f64> = (0..l * l).map(|n| store[c + n / l][c + n % l]).collect();
        if !dense::positive_definite(&flat, l) {
            return Err(CircuitError::Coupling);
        }
        let charge: Vec<f64> = (0..c * c).map(|n| store[n / c][n % c]).collect();
        let charge = dense::Factor::new(charge, c).ok_or(CircuitError::Component)?;
        let mut inverse: Vec<[f64; STATES]> = (0..STATES)
            .map(|i| std::array::from_fn(|j| if i == j { 1. } else { 0. }))
            .collect();
        dense::Factor::new(store.as_flattened().to_vec(), STATES)
            .ok_or(CircuitError::Component)?
            .solve(&mut inverse);
        Ok(SwitchedCircuit {
            parts: self,
            tree,
            paths,
            metric: Metric {
                store,
                inverse: std::array::from_fn(|i| inverse[i]),
            },
            charge,
        })
    }
}

/// Signed tree capacitors on the way from one end to the other.
fn path<const N: usize>(net: &SwitchedNetlist, tree: &[usize], ends: [usize; 2]) -> [f64; N] {
    // Voltage of every reached node relative to the first end, in tree voltages.
    let mut level: Vec<Option<[f64; N]>> = vec![None; net.nodes + 1];
    level[ends[1]] = Some([0.; N]);
    let mut changed = true;
    while changed {
        changed = false;
        for (state, &k) in tree.iter().enumerate() {
            let [a, b] = net.capacitors[k].ends;
            for (known, new, sign) in [(b, a, 1.), (a, b, -1.)] {
                if let (Some(mut v), None) = (level[known], level[new]) {
                    v[state] += sign;
                    level[new] = Some(v);
                    changed = true;
                }
            }
        }
    }
    level[ends[0]].unwrap_or([0.; N])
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
    pub(super) paths: Vec<[f64; STATES]>,
    /// Capacitance and inductance matrix: stored energy is `x' store x / 2`.
    pub(super) metric: Metric<STATES>,
    pub(super) charge: dense::Factor,
}

impl<const STATES: usize> SwitchedCircuit<STATES> {
    /// State with every capacitor empty and every current zero.
    pub fn rest(&self) -> [f64; STATES] {
        [0.; STATES]
    }

    /// Set the voltage of a capacitor, first node positive. A capacitor that
    /// closes a loop of capacitors has no voltage of its own and returns
    /// [`CircuitError::State`].
    pub fn set_voltage(
        &self,
        state: &mut [f64; STATES],
        part: Capacitor,
        voltage: ElectricPotential,
    ) -> Result<(), CircuitError> {
        let index = self.tree.iter().position(|&k| k == part.0);
        match index {
            Some(k) if voltage.into_base().is_finite() => state[k] = voltage.into_base(),
            _ => return Err(CircuitError::State),
        }
        Ok(())
    }

    /// Set the current of an inductor, positive from its first node.
    pub fn set_current(
        &self,
        state: &mut [f64; STATES],
        part: Inductor,
        current: ElectricCurrent,
    ) -> Result<(), CircuitError> {
        if part.0 >= self.parts.inductors.len() || !current.into_base().is_finite() {
            return Err(CircuitError::State);
        }
        state[self.tree.len() + part.0] = current.into_base();
        Ok(())
    }

    /// Energy in the capacitors and inductors.
    pub fn stored_energy(&self, state: &[f64; STATES]) -> Energy {
        let twice: f64 = self
            .metric
            .store
            .iter()
            .zip(state)
            .map(|(row, x)| x * row.iter().zip(state).map(|(m, y)| m * y).sum::<f64>())
            .sum();
        Energy::from_base(0.5 * twice)
    }
}
