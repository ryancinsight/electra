//! Losses of a step-down or step-up converter in its steady state.
use super::super::circuit::{
    CircuitError, Conduction, Element, GROUND, Orbit, SwitchedCircuit, SwitchedNetlist,
};
use super::{
    Capacitance, ElectricCurrent, ElectricPotential, ElectricalImpedance, Inductance, Time,
};
use crate::{Dimensionless, Frequency};
use aequitas::systems::si::quantities::{ElectricCharge, Energy, Power};

/// Direction of a converter with one inductor.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Topology {
    /// Step-down: the control switch is between the input and the inductor.
    Buck,
    /// Step-up: the control switch is between the inductor and ground.
    Boost,
}

/// Transistor of a converter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PowerSwitch {
    /// Resistance when it is on.
    pub on: ElectricalImpedance,
    /// Charge that its driver brings to the gate in each period.
    pub gate: ElectricCharge,
}

/// Part that carries the inductor current while the control switch is open.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Rectifier {
    /// Diode with a forward voltage and a series resistance.
    Diode {
        /// Forward voltage at the onset of the current.
        drop: ElectricPotential,
        /// Series resistance.
        on: ElectricalImpedance,
    },
    /// Synchronous transistor. Its body diode carries the current in the dead times.
    Synchronous {
        /// The transistor.
        switch: PowerSwitch,
        /// Forward voltage of the body diode of both transistors.
        body: ElectricPotential,
        /// Time in which both transistors are off, before and after each closing.
        dead: Time,
    },
}

/// Converter with one inductor that holds its output voltage.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Converter {
    /// Direction.
    pub topology: Topology,
    /// Input voltage.
    pub input: ElectricPotential,
    /// Output voltage that the control holds.
    pub output: ElectricPotential,
    /// Load current.
    pub load: ElectricCurrent,
    /// Switching frequency.
    pub frequency: Frequency,
    /// Inductor.
    pub inductance: Inductance,
    /// Resistance of its winding.
    pub winding: ElectricalImpedance,
    /// Output capacitor.
    pub capacitance: Capacitance,
    /// Control switch.
    pub control: PowerSwitch,
    /// Rise and fall time of the control switch, in which it carries current and voltage together.
    pub edge: Time,
    /// Second switch or diode.
    pub rectifier: Rectifier,
    /// Voltage of the gate drivers.
    pub drive: ElectricPotential,
    /// Own current of the control circuit, from the input.
    pub quiescent: ElectricCurrent,
}

/// Converter that has no steady state.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ConverterError {
    /// A value is outside of its physical range.
    Input,
    /// No duty cycle reaches the output voltage with this load.
    Duty,
    /// The circuit has no solution.
    Circuit(CircuitError),
}

impl From<CircuitError> for ConverterError {
    fn from(error: CircuitError) -> Self {
        Self::Circuit(error)
    }
}
impl std::fmt::Display for ConverterError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Input => f.write_str("converter value is outside of its physical range"),
            Self::Duty => f.write_str("no duty cycle reaches the output voltage"),
            Self::Circuit(error) => error.fmt(f),
        }
    }
}
impl std::error::Error for ConverterError {}

/// Steady state of a [`Converter`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ConverterPoint {
    /// Share of the period in which the control switch is on.
    pub duty: Dimensionless,
    /// Least and largest current of the inductor at the instants where the conduction changes.
    pub inductor: [ElectricCurrent; 2],
    /// Power into the load.
    pub delivered: Power,
    /// Heat in the control switch while it conducts.
    pub control: Power,
    /// Heat in the rectifier, with that of the body diodes.
    pub rectifier: Power,
    /// Heat in the winding.
    pub winding: Power,
    /// Heat of the edges of the control switch.
    pub switching: Power,
    /// Power for the gates.
    pub gates: Power,
    /// Power for the control circuit.
    pub quiescent: Power,
}

impl ConverterPoint {
    /// Sum of all losses.
    #[must_use]
    pub fn loss(&self) -> Power {
        self.control + self.rectifier + self.winding + self.switching + self.gates + self.quiescent
    }
    /// Delivered power over the power taken from the input.
    #[must_use]
    pub fn efficiency(&self) -> Dimensionless {
        self.delivered / (self.delivered + self.loss())
    }
}

/// Resistance of a body diode, small against its forward voltage.
const BODY: f64 = 10e-3;
/// Accepted relative error of the delivered power.
const HELD: f64 = 1e-8;
/// Largest number of trial duty cycles.
const TRIALS: usize = 80;

/// The parts whose energy counts.
struct Parts {
    load: Element,
    control: Element,
    rectifier: [Option<Element>; 3],
    winding: Element,
    coil: Element,
    gates: [super::super::circuit::Switch; 2],
    synchronous: bool,
}

impl Converter {
    /// Find the duty cycle that delivers the load and read the losses from that period.
    ///
    /// The currents and voltages of a period are exact for the given resistances and forward
    /// voltages, also where the inductor current stops with a diode or turns around with a
    /// transistor. The edges are not simulated: each one costs half of the product of its time,
    /// the switched voltage and the inductor current at that instant. The reverse recovery of a
    /// diode and the output capacitance of a transistor are left out, so a real converter loses
    /// a little more.
    ///
    /// ```
    /// use electra_circuit::{ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency};
    /// use electra_circuit::transient::{Capacitance, Inductance, Time};
    /// use electra_circuit::transient::power::{Converter, PowerSwitch, Rectifier, Topology};
    /// let ohm = ElectricalImpedance::from_base;
    /// let volt = ElectricPotential::from_base;
    /// let switch = PowerSwitch { on: ohm(0.08), gate: Default::default() };
    /// let mut buck = Converter {
    ///     topology: Topology::Buck,
    ///     input: volt(12.),
    ///     output: volt(3.3),
    ///     load: ElectricCurrent::from_base(2.),
    ///     frequency: Frequency::from_base(570e3),
    ///     inductance: Inductance::from_base(10e-6),
    ///     winding: ohm(0.03),
    ///     capacitance: Capacitance::from_base(47e-6),
    ///     control: switch,
    ///     edge: Time::from_base(10e-9),
    ///     rectifier: Rectifier::Diode { drop: volt(0.4), on: ohm(0.03) },
    ///     drive: volt(5.),
    ///     quiescent: ElectricCurrent::from_base(1e-4),
    /// };
    /// let diode = buck.steady()?;
    /// buck.rectifier =
    ///     Rectifier::Synchronous { switch, body: volt(0.7), dead: Time::from_base(20e-9) };
    /// let transistor = buck.steady()?;
    /// assert!(transistor.loss() < diode.loss());
    /// # Ok::<(), electra_circuit::transient::power::ConverterError>(())
    /// ```
    pub fn steady(&self) -> Result<ConverterPoint, ConverterError> {
        self.check()?;
        let (net, parts) = self.netlist()?;
        let circuit = net.prepare::<2>()?;
        let mut run = circuit.run(circuit.rest())?;
        let wanted = (self.output * self.load).into_base();
        let mut start = circuit.rest();
        // Excess of the delivered power at a duty cycle, and the period itself.
        let mut trial = |duty: f64| -> Result<(f64, Orbit<'_, 2>), ConverterError> {
            let orbit = run.periodic(&self.pattern(&circuit, &parts, duty), start)?;
            start = orbit.intervals()[0].start;
            Ok((orbit.power(parts.load)?.into_base() / wanted - 1., orbit))
        };
        let [mut low, mut high] = self.range();
        let mut below = trial(low)?.0;
        if below > 0. {
            return Err(ConverterError::Duty);
        }
        let mut duty = self.guess().clamp(low, high);
        let mut above = None;
        let mut rose = None;
        for _ in 0..TRIALS {
            let (excess, orbit) = trial(duty)?;
            if excess.abs() <= HELD {
                return self.point(duty, &orbit, &parts);
            }
            // Of an end that stays twice only half of its excess counts, so that the straight
            // line between the ends does not hold on to it (Illinois method).
            let stays = rose == Some(excess > 0.);
            rose = Some(excess > 0.);
            if excess > 0. {
                (high, above) = (duty, Some(excess));
                if stays {
                    below *= 0.5;
                }
            } else {
                (low, below) = (duty, excess);
                if stays {
                    above = above.map(|excess: f64| 0.5 * excess);
                }
            }
            duty = match above {
                Some(above) => low - below * (high - low) / (above - below),
                None if high - low < 1e-6 => break,
                None => 0.5 * (low + high),
            };
        }
        Err(ConverterError::Duty)
    }

    fn check(&self) -> Result<(), ConverterError> {
        let positive = |v: f64| v.is_finite() && v > 0.;
        let not_negative = |v: f64| v.is_finite() && v >= 0.;
        let [input, output] = [self.input, self.output].map(ElectricPotential::into_base);
        let up = match self.topology {
            Topology::Buck => output < input,
            Topology::Boost => output > input,
        };
        let main = [
            input,
            output,
            self.load.into_base(),
            self.frequency.into_base(),
            self.inductance.into_base(),
            self.winding.into_base(),
            self.capacitance.into_base(),
            self.control.on.into_base(),
        ];
        let other = [
            self.control.gate.into_base(),
            self.edge.into_base(),
            self.drive.into_base(),
            self.quiescent.into_base(),
        ];
        let rectifier = match self.rectifier {
            Rectifier::Diode { drop, on } => {
                not_negative(drop.into_base()) && positive(on.into_base())
            }
            Rectifier::Synchronous { switch, body, dead } => {
                positive(switch.on.into_base())
                    && not_negative(switch.gate.into_base())
                    && positive(body.into_base())
                    && not_negative(dead.into_base())
            }
        };
        let fine = up
            && rectifier
            && main.into_iter().all(positive)
            && other.into_iter().all(not_negative);
        let [low, high] = self.range();
        if fine && low < high {
            Ok(())
        } else {
            Err(ConverterError::Input)
        }
    }

    /// Dead times of a period as a share of it.
    fn dead(&self) -> f64 {
        match self.rectifier {
            Rectifier::Diode { .. } => 0.,
            Rectifier::Synchronous { dead, .. } => (dead * self.frequency).into_base(),
        }
    }

    /// Smallest and largest duty cycle to try. The output rises over all of this range.
    fn range(&self) -> [f64; 2] {
        let most = 1. - 1e-6 - 2. * self.dead();
        let peak = match self.topology {
            Topology::Buck => most,
            Topology::Boost => {
                // With the resistance r in the way of the inductor current, the output is
                // V x / (x² + r/R) for x = 1 - D, which is largest at x = sqrt(r/R).
                let on = match self.rectifier {
                    Rectifier::Diode { on, .. } => on,
                    Rectifier::Synchronous { switch, .. } => switch.on,
                };
                let way = self.winding + self.control.on.max(on);
                1. - (way * self.load / self.output).into_base().sqrt()
            }
        };
        [1e-6, most.min(peak)]
    }

    /// Duty cycle in continuous conduction, from the mean voltage of the inductor.
    fn guess(&self) -> f64 {
        let [input, output] = [self.input, self.output].map(ElectricPotential::into_base);
        let load = self.load.into_base();
        let (drop, on) = match self.rectifier {
            Rectifier::Diode { drop, on } => (drop.into_base(), on.into_base()),
            Rectifier::Synchronous { switch, .. } => (0., switch.on.into_base()),
        };
        let [control, winding] =
            [self.control.on, self.winding].map(ElectricalImpedance::into_base);
        match self.topology {
            Topology::Buck => {
                (output + load * (winding + on) + drop) / (input - load * (control - on) + drop)
            }
            Topology::Boost => {
                let current = load * output / input;
                1. - (input - current * winding) / (output + drop + current * (on - control))
            }
        }
    }

    fn netlist(&self) -> Result<(SwitchedNetlist, Parts), CircuitError> {
        let mut net = SwitchedNetlist::new();
        let [bus, swing, after, out] = std::array::from_fn(|_| net.node());
        net.voltage(bus, GROUND, self.input)?;
        let resistance = ElectricalImpedance::from_base(BODY);
        // The rectifier conducts from the first of its nodes to the second.
        let ((from, to), (first, second)) = match self.topology {
            Topology::Buck => ((bus, swing), (GROUND, swing)),
            Topology::Boost => ((swing, GROUND), (swing, out)),
        };
        let control = net.switch(from, to, self.control.on)?;
        let (rectifier, second_gate, synchronous) = match self.rectifier {
            Rectifier::Diode { drop, on } => {
                let diode = net.diode(first, second, drop, on)?;
                ([Some(diode.into()), None, None], control, false)
            }
            Rectifier::Synchronous { switch, body, .. } => {
                let own = net.switch(first, second, switch.on)?;
                let under = net.diode(first, second, body, resistance)?;
                // A current that has turned around flows through the other body diode.
                let over = net.diode(to, from, body, resistance)?;
                (
                    [Some(own.into()), Some(under.into()), Some(over.into())],
                    own,
                    true,
                )
            }
        };
        let (enter, leave) = match self.topology {
            Topology::Buck => (swing, out),
            Topology::Boost => (bus, swing),
        };
        let coil = net.inductor(enter, after, self.inductance)?;
        let winding = net.resistor(after, leave, self.winding)?;
        net.capacitor(out, GROUND, self.capacitance)?;
        let load = net.resistor(out, GROUND, self.output / self.load)?;
        let parts = Parts {
            load: load.into(),
            control: control.into(),
            rectifier,
            winding: winding.into(),
            coil: coil.into(),
            gates: [control, second_gate],
            synchronous,
        };
        Ok((net, parts))
    }

    fn pattern(
        &self,
        circuit: &SwitchedCircuit<2>,
        parts: &Parts,
        duty: f64,
    ) -> Vec<(Conduction, Time)> {
        let period = self.frequency.into_base().recip();
        let time = |share: f64| Time::from_base(share * period);
        let [control, second] = parts.gates;
        let on = (circuit.gates(&[control]), time(duty));
        if !parts.synchronous {
            return vec![on, (circuit.gates(&[]), time(1. - duty))];
        }
        let dead = self.dead();
        let mut pattern = vec![on];
        if dead > 0. {
            pattern.push((circuit.gates(&[]), time(dead)));
        }
        pattern.push((circuit.gates(&[second]), time(1. - duty - 2. * dead)));
        if dead > 0. {
            pattern.push((circuit.gates(&[]), time(dead)));
        }
        pattern
    }

    fn point(
        &self,
        duty: f64,
        orbit: &Orbit<'_, 2>,
        parts: &Parts,
    ) -> Result<ConverterPoint, ConverterError> {
        let mut ends = [f64::INFINITY, f64::NEG_INFINITY];
        let mut opened = [0.; 2];
        let on = duty / self.frequency.into_base();
        let mut elapsed = 0.;
        for (k, interval) in orbit.intervals().iter().enumerate() {
            let current = interval.phase.current(parts.coil)?;
            let first = current.at(&interval.start).into_base();
            let last = current.at(&interval.state(interval.duration)?).into_base();
            ends = [ends[0].min(first).min(last), ends[1].max(first).max(last)];
            if k == 0 {
                opened[0] = first;
            }
            elapsed += interval.duration.into_base();
            if elapsed <= on * (1. + 1e-9) {
                opened[1] = last;
            }
        }
        let swing = match self.topology {
            Topology::Buck => self.input,
            Topology::Boost => self.output,
        };
        // A current that flows back turns the node over by itself, so that edge costs nothing.
        let [closing, opening] = opened.map(|i| ElectricCurrent::from_base(i.max(0.)));
        let energy: Energy =
            swing * (closing + opening) * self.edge * Dimensionless::from_base(0.5);
        let mut gate = self.control.gate;
        if let Rectifier::Synchronous { switch, .. } = self.rectifier {
            gate += switch.gate;
        }
        let mut rectifier = Power::default();
        for part in parts.rectifier.into_iter().flatten() {
            rectifier += orbit.power(part)?;
        }
        Ok(ConverterPoint {
            duty: Dimensionless::from_base(duty),
            inductor: ends.map(ElectricCurrent::from_base),
            delivered: orbit.power(parts.load)?,
            control: orbit.power(parts.control)?,
            rectifier,
            winding: orbit.power(parts.winding)?,
            switching: energy * self.frequency,
            gates: gate * self.drive * self.frequency,
            quiescent: self.input * self.quiescent,
        })
    }
}
