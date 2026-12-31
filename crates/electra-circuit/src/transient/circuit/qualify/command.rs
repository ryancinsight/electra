//! Whether a command reaches a switch whose reference moves with the circuit.
use super::{
    super::{CircuitError, CircuitState, GROUND, Node, SwitchedCircuit},
    Timeline,
    closing::watch,
};
use crate::{
    ElectricPotential,
    transient::{ModeError, Time},
};

/// Change in V that no interface sees, so that the ripple of a quiet node is no jump.
const SMALL: f64 = 1e-6;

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
    /// Fastest change in V/s. Infinite if the voltage jumps, as that of a node without a
    /// capacitor does at an edge.
    pub slew_v_per_s: f64,
    /// Longest time without interruption in which a command passes. Infinite if a periodic
    /// pattern never interrupts it.
    pub window: Time,
    /// Start of that time.
    pub at: Time,
    /// Reasons against the link, if any.
    pub refused: Option<Refused>,
}

impl Reference {
    /// True when the peak common-mode slew rate seen by this reference exceeds the interface's
    /// common-mode transient immunity limit (`slew_v_per_s`), even if a quiet command window
    /// exists (`refused == None`).
    #[must_use]
    pub fn exceeds_cmti(&self, link: &CommandLink) -> bool {
        self.slew_v_per_s.is_nan()
            || link.slew_v_per_s.is_nan()
            || self.slew_v_per_s > link.slew_v_per_s
    }

    /// Remaining CMTI slew-rate headroom (`link.slew_v_per_s - self.slew_v_per_s`, in `V/s`).
    /// Negative when the reference slew rate violates the interface CMTI rating.
    #[must_use]
    pub fn cmti_margin_v_per_s(&self, link: &CommandLink) -> f64 {
        link.slew_v_per_s - self.slew_v_per_s
    }

    /// Remaining quiet-window margin after subtracting `required_lead` (typically
    /// `link.frame + max_propagation_delay`). Negative indicates a lead-time deficit.
    #[must_use]
    pub fn lead_margin(&self, required_lead: Time) -> Time {
        self.window - required_lead
    }
}

impl<const STATES: usize> SwitchedCircuit<STATES> {
    /// Path of the references of control interfaces, and whether `link` brings a command there
    /// at some instant of the pattern.
    ///
    /// The simulation of a circuit takes its gates as given and so never asks how a gate or a
    /// relay gets its command. An interface that follows an output node sees its whole swing.
    /// `start` is the state at time zero, the steady one for a periodic pattern: a voltage that
    /// does not return to its start counts as a jump. A window that reaches over the end of a
    /// period counts in one piece.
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
            /// First and last voltage so far.
            ends: Option<[f64; 2]>,
        }
        impl Path {
            /// Whether two voltages at one instant differ by more than rounding.
            fn jumps(&self, from: f64, to: f64) -> bool {
                let [low, high] = self.range;
                (from - to).abs() > SMALL + 1e-6 * low.abs().max(high.abs()).max(to.abs())
            }
            fn close(&mut self) {
                if let Some(open) = self.open.take().filter(|open| *open < self.now) {
                    self.windows.push([open, self.now]);
                }
            }
        }
        let limits = [
            link.withstand.into_base(),
            link.slew_v_per_s,
            link.frame.into_base(),
            link.passes.into_base(),
        ];
        if limits.iter().any(|x| x.is_nan() || *x < 0.) {
            return Err(ModeError::Interval.into());
        }
        let step_s = step.into_base();
        if !(step_s.is_finite() && step_s > 0.) {
            return Err(ModeError::Interval.into());
        }
        if gates
            .windows()
            .iter()
            .any(|w| w.switch.0 >= self.parts.switches.len())
        {
            return Err(CircuitError::Connection);
        }
        if nodes.iter().any(|n| n.0 > self.parts.nodes) {
            return Err(CircuitError::Connection);
        }
        let steps = gates.steps();
        let passes = link.passes.into_base();
        let mut run = self.run(start)?;
        if steps.is_empty() {
            let mut pattern = self.gates(&gates.closed(Time::default()));
            self.place(&mut pattern, &start);
            let phase = self.phase(&pattern)?;
            let mut list = Vec::with_capacity(nodes.len());
            for &node in nodes {
                let v = phase.voltage(node, GROUND)?.at(&start);
                let v_abs = v.into_base().abs();
                let (window, refused) = if v_abs > link.withstand.into_base() {
                    (Time::default(), Some(Refused::Voltage))
                } else if v_abs > passes {
                    (Time::default(), Some(Refused::Window))
                } else {
                    (Time::from_base(f64::INFINITY), None)
                };
                list.push(Reference {
                    node,
                    range: [v, v],
                    slew_v_per_s: 0.,
                    window,
                    at: Time::default(),
                    refused,
                });
            }
            return Ok(list);
        }
        let ends: Vec<[Node; 2]> = nodes.iter().map(|&n| [n, GROUND]).collect();
        let mut paths = vec![
            Path {
                now: 0.,
                range: [f64::INFINITY, f64::NEG_INFINITY],
                slew: 0.,
                open: None,
                windows: Vec::new(),
                ends: None,
            };
            nodes.len()
        ];
        for (closed, duration) in steps {
            let pattern = self.gates(&closed);
            watch(&mut run, &pattern, duration, &ends, step, |k, piece| {
                let path = &mut paths[k];
                let [low, high] = piece.extremes();
                path.range = [path.range[0].min(low), path.range[1].max(high)];
                if path.ends.is_some_and(|e| path.jumps(e[1], piece.ends[0])) {
                    path.slew = f64::INFINITY;
                    path.close();
                }
                let slew = piece.steepest();
                path.slew = path.slew.max(slew);
                if slew <= link.slew_v_per_s && low.abs().max(high.abs()) <= passes {
                    path.open.get_or_insert(path.now);
                } else {
                    path.close();
                }
                let first = path.ends.map_or(piece.ends[0], |e| e[0]);
                path.ends = Some([first, piece.ends[1]]);
                path.now += piece.length;
            })?;
        }
        let list = nodes.iter().zip(paths).map(|(&node, mut path)| {
            let wraps = gates.is_periodic();
            let jump = wraps && path.ends.is_some_and(|e| path.jumps(e[1], e[0]));
            if jump {
                path.slew = f64::INFINITY;
            }
            if let Some(open) = path.open {
                let joins = wraps && !jump;
                if joins && open == 0. {
                    path.windows.push([0., f64::INFINITY]);
                } else if let Some(first) = path.windows.first_mut().filter(|w| joins && w[0] == 0.)
                {
                    first[0] = open - path.now;
                } else {
                    path.close();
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
