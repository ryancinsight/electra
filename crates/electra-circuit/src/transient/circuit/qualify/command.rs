//! Whether a command reaches a switch whose reference moves with the circuit.
use super::{
    super::{CircuitError, CircuitState, GROUND, Node, SwitchedCircuit},
    Timeline,
    closing::watch,
};
use crate::{ElectricPotential, transient::Time};

/// What a control interface needs and bears.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CommandLink {
    /// Largest voltage between its two sides. Zero for a logic input without a shifter.
    pub withstand: ElectricPotential,
    /// Fastest change of that voltage during which it still passes a command, in V/s.
    pub slew_v_per_s: f64,
    /// Length of one command.
    pub frame: Time,
    /// Voltage between both sides up to which it passes a command. Infinite for an isolator.
    pub passes: ElectricPotential,
}

/// Why a command does not arrive.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Refused {
    /// The reference moves beyond the voltage that the interface bears.
    Voltage,
    /// The reference moves too fast, or stays within the range too briefly, for one command.
    Window,
}

/// Path of the reference of one interface over a gate pattern, against ground.
#[derive(Clone, Debug, PartialEq)]
pub struct Reference {
    /// The node.
    pub node: Node,
    /// Least and largest voltage.
    pub range: [ElectricPotential; 2],
    /// Fastest change in V/s, over one step of the run.
    pub slew_v_per_s: f64,
    /// Longest time without interruption in which a command passes.
    pub window: Time,
    /// Start of that time.
    pub at: Time,
    /// Reasons against the link, if any.
    pub refused: Option<Refused>,
}

impl<const STATES: usize> SwitchedCircuit<STATES> {
    /// Path of the references of control interfaces, and whether `link` brings a command there
    /// at some instant of the pattern.
    ///
    /// The simulation of a circuit takes its gates as given and so never asks how a gate or a
    /// relay gets its command. An interface that follows an output node sees its whole swing.
    /// `start` is the state at time zero, the steady one for a periodic pattern. A window that
    /// reaches over the end of a period counts in one piece.
    ///
    /// ```
    /// # use electra_circuit::{ElectricPotential, ElectricalImpedance};
    /// # use electra_circuit::transient::{Capacitance, Time};
    /// use electra_circuit::transient::circuit::{GROUND, SwitchedNetlist};
    /// use electra_circuit::transient::circuit::qualify::{CommandLink, Refused, Timeline, Window};
    /// let (volt, ohm) = (ElectricPotential::from_base, ElectricalImpedance::from_base);
    /// let ns = |t: f64| Time::from_base(t * 1e-9);
    /// let mut net = SwitchedNetlist::new();
    /// let [bus, out] = std::array::from_fn(|_| net.node());
    /// net.voltage(bus, GROUND, volt(40.))?;
    /// let high = net.switch(bus, out, ohm(1.))?;
    /// let low = net.switch(out, GROUND, ohm(1.))?;
    /// net.capacitor(out, GROUND, Capacitance::from_base(1e-9))?;
    /// let window = |switch, on, off| Window { switch, on: ns(on), off: ns(off) };
    /// let gates = Timeline::periodic(&[window(high, 0., 240.), window(low, 250., 490.)], ns(500.), 1)?;
    /// let circuit = net.prepare::<1>()?;
    /// let start = circuit.rest();
    /// // A logic input works only while the output rests at ground.
    /// let logic = CommandLink { withstand: volt(50.), slew_v_per_s: 1e8, frame: ns(200.), passes: volt(0.5) };
    /// let seen = &circuit.references(&gates, start, &[out], &logic, ns(1.))?[0];
    /// assert!(seen.refused.is_none() && seen.window > ns(220.));
    /// let slow = CommandLink { frame: ns(300.), ..logic };
    /// let seen = &circuit.references(&gates, start, &[out], &slow, ns(1.))?[0];
    /// assert_eq!(seen.refused, Some(Refused::Window));
    /// # Ok::<(), electra_circuit::transient::circuit::CircuitError>(())
    /// ```
    pub fn references(
        &self,
        gates: &Timeline,
        start: CircuitState<STATES>,
        nodes: &[Node],
        link: &CommandLink,
        step: Time,
    ) -> Result<Vec<Reference>, CircuitError> {
        /// One node on its way.
        #[derive(Clone)]
        struct Path {
            now: f64,
            range: [f64; 2],
            slew: f64,
            /// Start of the open window.
            open: Option<f64>,
            /// Closed windows.
            windows: Vec<[f64; 2]>,
        }
        let ends: Vec<[Node; 2]> = nodes.iter().map(|&n| [n, GROUND]).collect();
        let mut paths = vec![
            Path {
                now: 0.,
                range: [f64::INFINITY, f64::NEG_INFINITY],
                slew: 0.,
                open: None,
                windows: Vec::new(),
            };
            nodes.len()
        ];
        let passes = link.passes.into_base();
        let mut run = self.run(start)?;
        for (closed, duration) in gates.steps() {
            let pattern = self.gates(&closed);
            watch(&mut run, &pattern, duration, &ends, step, |k, piece| {
                let path = &mut paths[k];
                let [low, high] = piece.extremes();
                path.range = [path.range[0].min(low), path.range[1].max(high)];
                let slew = (high - low) / piece.length;
                path.slew = path.slew.max(slew);
                if slew <= link.slew_v_per_s && low.abs().max(high.abs()) <= passes {
                    path.open.get_or_insert(path.now);
                } else if let Some(open) = path.open.take() {
                    path.windows.push([open, path.now]);
                }
                path.now += piece.length;
            })?;
        }
        let list = nodes.iter().zip(paths).map(|(&node, mut path)| {
            if let Some(open) = path.open {
                let wraps = gates.is_periodic() && open > 0.;
                match path.windows.first_mut().filter(|w| wraps && w[0] == 0.) {
                    Some(first) => first[0] = open - path.now,
                    None => path.windows.push([open, path.now]),
                }
            }
            let longest = path
                .windows
                .iter()
                .copied()
                .max_by(|a, b| (a[1] - a[0]).total_cmp(&(b[1] - b[0])))
                .unwrap_or_default();
            let window = longest[1] - longest[0];
            let [low, high] = path.range;
            let refused = if low.abs().max(high.abs()) > link.withstand.into_base() {
                Some(Refused::Voltage)
            } else if window < link.frame.into_base() || window == 0. {
                Some(Refused::Window)
            } else {
                None
            };
            let at = if longest[0] < 0. {
                longest[0] + path.now
            } else {
                longest[0]
            };
            Reference {
                node,
                range: path.range.map(ElectricPotential::from_base),
                slew_v_per_s: path.slew,
                window: Time::from_base(window),
                at: Time::from_base(at),
                refused,
            }
        });
        Ok(list.collect())
    }
}
