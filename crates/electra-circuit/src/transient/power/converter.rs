//! Losses of a step-down or step-up converter in its steady state.
use super::super::circuit::{
    Capacitor, CircuitError, Conduction, Element, GROUND, Inductor, Orbit, SwitchedCircuit,
    SwitchedNetlist,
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
        /// Forward voltage of the body diode of both transistors, which have 10 mΩ in series.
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
    /// Output voltage that the control holds. With a ripple this is its effective value, so that
    /// the load takes its power.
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
    /// Rise and fall time of the switched node, in which a transistor carries current and
    /// voltage together.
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
    /// Heat of the edges, in the control switch or, for a current that flows back, in the second
    /// one.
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

/// Asymmetric switching edge durations and optional reverse-recovery / capacitive loss terms
/// for [`Converter::steady_asymmetric`].
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct SwitchingEdges {
    /// Control-switch hard turn-on overlap time `t_r` (`>= 0`).
    pub control_turn_on: Time,
    /// Control-switch hard turn-off overlap time `t_f` (`>= 0`).
    pub control_turn_off: Time,
    /// Synchronous-rectifier hard turn-on overlap time (`>= 0`).
    pub rectifier_turn_on: Time,
    /// Synchronous-rectifier hard turn-off overlap time (`>= 0`).
    pub rectifier_turn_off: Time,
    /// Rectifier diode / low-side body-diode reverse-recovery charge `Q_rr` dissipated on
    /// hard control-switch turn-on (`>= 0`).
    pub rectifier_q_rr: ElectricCharge,
    /// Control-switch body-diode reverse-recovery charge `Q_rr` dissipated on hard
    /// synchronous-rectifier turn-on under negative inductor current (`>= 0`).
    pub control_q_rr: ElectricCharge,
    /// Output-capacitance hard-switching energy `E_oss` per hard turn-on (`>= 0`).
    pub c_oss_energy: Energy,
}

impl SwitchingEdges {
    /// Construct symmetric switching edges matching [`Converter::steady`] with zero extra
    /// reverse-recovery or capacitive energy.
    pub fn symmetric(edge: Time) -> Result<Self, ConverterError> {
        Self::new(edge, edge, edge, edge)
    }

    /// Construct asymmetric switching edge overlap times (all finite and non-negative).
    pub fn new(
        control_turn_on: Time,
        control_turn_off: Time,
        rectifier_turn_on: Time,
        rectifier_turn_off: Time,
    ) -> Result<Self, ConverterError> {
        let edges = Self {
            control_turn_on,
            control_turn_off,
            rectifier_turn_on,
            rectifier_turn_off,
            rectifier_q_rr: ElectricCharge::default(),
            control_q_rr: ElectricCharge::default(),
            c_oss_energy: Energy::default(),
        };
        edges.validate()?;
        Ok(edges)
    }

    /// Attach rectifier and control-switch body-diode reverse-recovery charges (`>= 0`).
    pub fn with_reverse_recovery(
        mut self,
        rectifier_q_rr: ElectricCharge,
        control_q_rr: ElectricCharge,
    ) -> Result<Self, ConverterError> {
        self.rectifier_q_rr = rectifier_q_rr;
        self.control_q_rr = control_q_rr;
        self.validate()?;
        Ok(self)
    }

    /// Attach output-capacitance hard turn-on energy `E_oss` (`>= 0`).
    pub fn with_c_oss_energy(mut self, c_oss_energy: Energy) -> Result<Self, ConverterError> {
        self.c_oss_energy = c_oss_energy;
        self.validate()?;
        Ok(self)
    }

    /// Validate that all durations, charges, and energies are finite and non-negative.
    pub fn validate(&self) -> Result<(), ConverterError> {
        let nonneg = |v: f64| v.is_finite() && v >= 0.;
        let vals = [
            self.control_turn_on.into_base(),
            self.control_turn_off.into_base(),
            self.rectifier_turn_on.into_base(),
            self.rectifier_turn_off.into_base(),
            self.rectifier_q_rr.into_base(),
            self.control_q_rr.into_base(),
            self.c_oss_energy.into_base(),
        ];
        if vals.into_iter().all(nonneg) {
            Ok(())
        } else {
            Err(ConverterError::Input)
        }
    }

    fn is_symmetric_lossless(&self) -> bool {
        let t = self.control_turn_on;
        self.control_turn_off == t
            && self.rectifier_turn_on == t
            && self.rectifier_turn_off == t
            && self.rectifier_q_rr.into_base() == 0.
            && self.control_q_rr.into_base() == 0.
            && self.c_oss_energy.into_base() == 0.
    }
}

/// Per-edge switching loss breakdown produced by [`Converter::steady_asymmetric`].
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct SwitchingLossBreakdown {
    /// Control-switch hard turn-on overlap loss (`close > 0`, not ZVS).
    pub control_turn_on: Power,
    /// Control-switch hard turn-off overlap loss (`open > 0`).
    pub control_turn_off: Power,
    /// Synchronous-rectifier hard turn-on overlap loss (`open <= 0 && second_closes < 0`).
    pub rectifier_turn_on: Power,
    /// Synchronous-rectifier hard turn-off overlap loss (`second_opens < 0`).
    pub rectifier_turn_off: Power,
    /// Reverse-recovery loss (`V_sw * Q_rr * f_sw`) for hard-commutated diode transitions.
    pub reverse_recovery: Power,
    /// Capacitive hard turn-on loss (`E_oss * f_sw`), zero when control turn-on achieves ZVS.
    pub c_oss: Power,
    /// True when forced-CCM negative inductor current (`second_opens < 0`) gives control ZVS.
    pub control_zvs: bool,
    /// True when positive peak inductor current (`open > 0`) gives synchronous-rectifier ZVS.
    pub rectifier_zvs: bool,
}

impl SwitchingLossBreakdown {
    /// Sum of all switching loss components.
    #[must_use]
    pub fn total(&self) -> Power {
        self.control_turn_on
            + self.control_turn_off
            + self.rectifier_turn_on
            + self.rectifier_turn_off
            + self.reverse_recovery
            + self.c_oss
    }
}

/// Steady state of a [`Converter`] with asymmetric turn-on/turn-off switching loss attribution.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct AsymmetricConverterPoint {
    /// Steady-state operating point (`point.switching` equals total asymmetric switching loss).
    pub point: ConverterPoint,
    /// Detailed per-edge switching loss attribution and ZVS flags.
    pub breakdown: SwitchingLossBreakdown,
    /// Inductor currents at `[control_close, control_open, rectifier_close, rectifier_open]`.
    pub edge_currents: [ElectricCurrent; 4],
}

impl AsymmetricConverterPoint {
    /// Sum of all converter losses.
    #[must_use]
    pub fn loss(&self) -> Power {
        self.point.loss()
    }

    /// Delivered power over input power.
    #[must_use]
    pub fn efficiency(&self) -> Dimensionless {
        self.point.efficiency()
    }
}

/// Resistance of a body diode.
const BODY: f64 = 10e-3;
/// Accepted error of the load current, relative to itself or, with a synchronous transistor, to
/// the ripple of the inductor if that is larger.
const HELD: f64 = 1e-8;
/// Periods in which the largest current through the output capacitor would empty it, beyond which
/// the output counts as constant. Its ripple is then below 1e-5 of the voltage, and the change
/// over one period is too small to find the voltage by.
const SLOW: f64 = 1e5;
/// Largest number of trial duty cycles.
const TRIALS: usize = 80;

/// The parts whose energy counts.
struct Parts {
    load: Element,
    control: Element,
    rectifier: [Option<Element>; 3],
    winding: Element,
    coil: Element,
    /// The output capacitor, unless the output is held.
    output: Option<Capacitor>,
    inductor: Inductor,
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
    /// diode, the output capacitance of a transistor, the core and alternating-current losses of
    /// the inductor and the series resistance of the capacitors are left out, so a real converter
    /// loses more.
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
        let edges = SwitchingEdges::symmetric(self.edge)?;
        self.solve_steady(&edges).map(|p| p.point)
    }

    /// Find the steady state with separate turn-on/turn-off switching edges, reverse recovery,
    /// and capacitive switching loss attribution.
    ///
    /// Unlike [`Self::steady`], this method ignores `self.edge` and validates `edges` directly.
    /// When `edges` equals `SwitchingEdges::symmetric(self.edge)`, the returned `point` is
    /// bit-for-bit identical to [`Self::steady`].
    pub fn steady_asymmetric(
        &self,
        edges: &SwitchingEdges,
    ) -> Result<AsymmetricConverterPoint, ConverterError> {
        self.check_common()?;
        edges.validate()?;
        self.solve_steady(edges)
    }

    fn solve_steady(
        &self,
        edges: &SwitchingEdges,
    ) -> Result<AsymmetricConverterPoint, ConverterError> {
        let first = self.guess().ok_or(ConverterError::Duty)?;
        let moved = self.load.max(self.circulating(first));
        let constant = self.output * self.capacitance / moved * self.frequency;
        // The states are the inductor current and, if it moves, the output voltage.
        if constant.into_base() > SLOW {
            return self.search::<1>(first, edges);
        }
        match self.search::<2>(first, edges) {
            // Long dead times move the duty cycle far from the first one. With a constant output
            // the search is safe, and its duty cycle is close.
            Err(ConverterError::Circuit(_)) => {
                let held = self.search::<1>(first, edges)?;
                self.search::<2>(held.point.duty.into_base(), edges)
            }
            found => found,
        }
    }

    fn search<const STATES: usize>(
        &self,
        first: f64,
        edges: &SwitchingEdges,
    ) -> Result<AsymmetricConverterPoint, ConverterError> {
        let held = STATES == 1;
        let (net, parts) = self.netlist(held)?;
        let circuit = net.prepare::<STATES>()?;
        let mut run = circuit.run(circuit.rest())?;
        let wanted = (self.output * self.load).into_base();
        let [low, high] = self.range(held);
        let mut start = self.start(&circuit, &parts, first)?;
        // Excess of the delivered power at a duty cycle, and the period itself.
        let mut trial = |duty: f64| -> Result<(f64, Orbit<'_, STATES>), ConverterError> {
            let orbit = run.periodic(&self.pattern(&circuit, &parts, duty), start)?;
            start = orbit.intervals()[0].start;
            Ok((orbit.power(parts.load)?.into_base() / wanted - 1., orbit))
        };
        let mut duty = first.clamp(low, high);
        // The rounding of a circulating current is all that is left of a much smaller load.
        let close = HELD * (self.circulating(first) / self.load).into_base().max(1.);
        // The closest duty cycles with too little and too much power, and their excess.
        let mut ends: [Option<(f64, f64)>; 2] = [None; 2];
        let mut reach = 1.;
        for _ in 0..TRIALS {
            let (excess, orbit) = trial(duty)?;
            if excess.abs() <= close {
                return self.point(duty, &orbit, &parts, edges);
            }
            let side = usize::from(excess > 0.);
            // Of an end that stays twice only half of its excess counts, so that the straight
            // line between the ends does not hold on to it (Illinois method).
            if ends[side].is_some()
                && let Some((_, other)) = &mut ends[1 - side]
            {
                *other *= 0.5;
            }
            ends[side] = Some((duty, excess));
            duty = if let [Some((low, below)), Some((high, above))] = ends {
                low - below * (high - low) / (above - below)
            } else {
                if duty == [high, low][side] {
                    break;
                }
                // The power follows the square of the duty cycle, or of its rest in a step-up
                // converter. Go further each time until the solution lies between two trials.
                let step = excess * duty.min(1. - duty) * reach;
                reach *= 2.;
                (duty - step.clamp(-0.5 * (1. - duty), 0.5 * duty)).clamp(low, high)
            };
        }
        Err(ConverterError::Duty)
    }

    fn check(&self) -> Result<(), ConverterError> {
        let edge = self.edge.into_base();
        if !(edge.is_finite() && edge >= 0.) {
            return Err(ConverterError::Input);
        }
        self.check_common()
    }

    fn check_common(&self) -> Result<(), ConverterError> {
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
        let [low, high] = self.range(false);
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

    /// Forward voltage and resistance of the rectifier.
    fn second(&self) -> [f64; 2] {
        match self.rectifier {
            Rectifier::Diode { drop, on } => [drop.into_base(), on.into_base()],
            Rectifier::Synchronous { switch, .. } => [0., switch.on.into_base()],
        }
    }

    /// Smallest and largest duty cycle to try. The delivered power rises over all of this range,
    /// with the load as a resistor or, if the output is held, as a voltage.
    fn range(&self, held: bool) -> [f64; 2] {
        let most = 1. - 1e-6 - 2. * self.dead();
        let peak = match self.topology {
            Topology::Buck => most,
            Topology::Boost => {
                // For x = 1 - D and a load R the output is (V x - d x²) / (x² + b x / R + a / R),
                // with the forward voltage d. Into an output U the current is
                // (V x - (U + d) x²) / (a + b x). Each is largest where its derivative is zero.
                let [drop, on] = self.second();
                let input = self.input.into_base();
                let control = self.control.on.into_base();
                let conductance = (self.load / self.output).into_base();
                let [a, b] = [self.winding.into_base() + control, on - control];
                let [square, half, rest] = if held {
                    let output = self.output.into_base() + drop;
                    [output * b, output * a, input * a]
                } else {
                    let [a, b] = [a * conductance, b * conductance];
                    [input + drop * b, drop * a, input * a]
                };
                1. - rest / (half + (half * half + square * rest).sqrt())
            }
        };
        [1e-9, most.min(peak)]
    }

    /// Duty cycle from the mean voltage of the inductor, or in discontinuous conduction from the
    /// charge of one current pulse. `None` if the resistances leave too little voltage.
    fn guess(&self) -> Option<f64> {
        let [input, output, load] = [
            self.input.into_base(),
            self.output.into_base(),
            self.load.into_base(),
        ];
        let [control, winding] =
            [self.control.on, self.winding].map(ElectricalImpedance::into_base);
        let [drop, on] = self.second();
        let high = output + drop;
        // Current for a duty cycle of one half that begins and ends at zero.
        let pulse = 2. * (self.inductance.into_base() * self.frequency.into_base()) * load;
        let (steady, broken) = match self.topology {
            Topology::Buck => (
                (high + load * (winding + on)) / (input + drop - load * (control - on)),
                (pulse * high / ((input - output) * (input + drop))).sqrt(),
            ),
            Topology::Boost => {
                // high x² - (V - I (on - control)) x + I (winding + control) = 0 for x = 1 - D,
                // of which the larger x has the smaller loss.
                let middle = input - load * (on - control);
                let root = middle * middle - 4. * high * load * (winding + control);
                if root < 0. || middle <= 0. {
                    return None;
                }
                (
                    1. - (middle + root.sqrt()) / (2. * high),
                    (pulse * (high - input)).sqrt() / input,
                )
            }
        };
        let duty = match self.rectifier {
            // A diode ends the current at zero. Then a shorter pulse is enough.
            Rectifier::Diode { .. } => steady.min(broken),
            Rectifier::Synchronous { .. } => steady,
        };
        (duty > 0. && duty < 1.).then_some(duty)
    }

    /// Current that swings to and fro beside the load: the ripple of the inductor, which a diode
    /// cuts off at zero and a synchronous transistor does not.
    fn circulating(&self, duty: f64) -> ElectricCurrent {
        match self.rectifier {
            Rectifier::Diode { .. } => ElectricCurrent::default(),
            Rectifier::Synchronous { .. } => self.ripple(duty),
        }
    }

    /// Rise of the inductor current while the control switch is on.
    fn ripple(&self, duty: f64) -> ElectricCurrent {
        let across = match self.topology {
            Topology::Buck => self.input - self.output,
            Topology::Boost => self.input,
        };
        across * Dimensionless::from_base(duty) / (self.inductance * self.frequency)
    }

    /// State at the beginning of a period with this duty cycle: the voltage of the output, and
    /// the inductor current less half of its ripple.
    fn start<const STATES: usize>(
        &self,
        circuit: &SwitchedCircuit<STATES>,
        parts: &Parts,
        duty: f64,
    ) -> Result<crate::transient::circuit::CircuitState<STATES>, CircuitError> {
        let mean = match self.topology {
            Topology::Buck => self.load,
            Topology::Boost => self.load / Dimensionless::from_base(1. - duty),
        };
        let mut least = mean - self.ripple(duty) * Dimensionless::from_base(0.5);
        if matches!(self.rectifier, Rectifier::Diode { .. }) {
            least = least.max(ElectricCurrent::default());
        }
        let mut state = circuit.rest();
        if let Some(output) = parts.output {
            circuit.set_voltage(&mut state, output, self.output)?;
        }
        circuit.set_current(&mut state, parts.inductor, least)?;
        Ok(state)
    }

    fn netlist(&self, held: bool) -> Result<(SwitchedNetlist, Parts), CircuitError> {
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
        let (output, load) = if held {
            (None, net.voltage(out, GROUND, self.output)?.into())
        } else {
            let store = net.capacitor(out, GROUND, self.capacitance)?;
            let load = net.resistor(out, GROUND, self.output / self.load)?;
            (Some(store), load.into())
        };
        let parts = Parts {
            load,
            control: control.into(),
            rectifier,
            winding: winding.into(),
            coil: coil.into(),
            output,
            inductor: coil,
            gates: [control, second_gate],
            synchronous,
        };
        Ok((net, parts))
    }

    fn pattern<const STATES: usize>(
        &self,
        circuit: &SwitchedCircuit<STATES>,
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

    fn point<const STATES: usize>(
        &self,
        duty: f64,
        orbit: &Orbit<'_, STATES>,
        parts: &Parts,
        edges: &SwitchingEdges,
    ) -> Result<AsymmetricConverterPoint, ConverterError> {
        let mut ends = [f64::INFINITY, f64::NEG_INFINITY];
        // Currents where the control switch closes and opens, and where the second one does.
        let period = self.frequency.into_base().recip();
        let dead = self.dead() * period;
        let gates = [0., duty * period, duty * period + dead, period - dead];
        let mut currents = [0.; 4];
        let mut elapsed = 0.;
        for (k, interval) in orbit.intervals().iter().enumerate() {
            let current = interval.phase.current(parts.coil)?;
            let first = current.at(&interval.start).into_base();
            let last = current.at(&interval.state(interval.duration)?).into_base();
            ends = [ends[0].min(first).min(last), ends[1].max(first).max(last)];
            if k == 0 {
                currents = [first; 4];
            }
            elapsed += interval.duration.into_base();
            for (at, current) in gates.iter().zip(&mut currents).skip(1) {
                if elapsed <= at + 1e-9 * period {
                    *current = last;
                }
            }
        }
        let [close, open, second_closes, second_opens] = currents;
        let swing = match self.topology {
            Topology::Buck => self.input,
            Topology::Boost => self.output,
        };
        let half = Dimensionless::from_base(0.5);

        // 1. Control-on / rectifier-off commutation edge.
        let (e_ctrl_on, e_rect_off, e_rr_rect, e_coss, control_zvs) = if second_opens < 0. {
            // Forced-CCM negative valley current: synchronous rectifier turns off hard.
            // Control turn-on achieves ZVS (zeroing C_oss loss) only if reverse current
            // persists through the dead time until control closing (`close < 0`).
            let i_rev = ElectricCurrent::from_base(-second_opens);
            let zvs = close < 0.;
            (
                Energy::default(),
                swing * i_rev * edges.rectifier_turn_off * half,
                Energy::default(),
                if zvs {
                    Energy::default()
                } else {
                    edges.c_oss_energy
                },
                zvs,
            )
        } else if close > 0. {
            // Hard CCM turn-on of the control switch against conducting rectifier diode.
            let i_pos = ElectricCurrent::from_base(close);
            (
                swing * i_pos * edges.control_turn_on * half,
                Energy::default(),
                swing * edges.rectifier_q_rr,
                edges.c_oss_energy,
                false,
            )
        } else {
            // DCM / ZCS control turn-on: zero overlap current and no diode reverse recovery.
            (
                Energy::default(),
                Energy::default(),
                Energy::default(),
                edges.c_oss_energy,
                false,
            )
        };

        // 2. Control-off / rectifier-on commutation edge.
        let (e_ctrl_off, e_rect_on, e_rr_ctrl, rectifier_zvs) = if open > 0. {
            // Positive peak current: hard control turn-off; synchronous rectifier achieves ZVS
            // only if positive inductor current persists through the dead time (`second_closes > 0`).
            let i_pos = ElectricCurrent::from_base(open);
            let zvs = !parts.synchronous || second_closes > 0.;
            (
                swing * i_pos * edges.control_turn_off * half,
                Energy::default(),
                Energy::default(),
                zvs,
            )
        } else if second_closes < 0. {
            // Negative current at rectifier closing: hard rectifier turn-on + control body Q_rr.
            let i_rev = ElectricCurrent::from_base(-second_closes);
            (
                Energy::default(),
                swing * i_rev * edges.rectifier_turn_on * half,
                swing * edges.control_q_rr,
                false,
            )
        } else {
            (
                Energy::default(),
                Energy::default(),
                Energy::default(),
                false,
            )
        };

        let breakdown = SwitchingLossBreakdown {
            control_turn_on: e_ctrl_on * self.frequency,
            control_turn_off: e_ctrl_off * self.frequency,
            rectifier_turn_on: e_rect_on * self.frequency,
            rectifier_turn_off: e_rect_off * self.frequency,
            reverse_recovery: (e_rr_rect + e_rr_ctrl) * self.frequency,
            c_oss: e_coss * self.frequency,
            control_zvs,
            rectifier_zvs,
        };

        // Preserve bit-for-bit equality with `Converter::steady` in the symmetric lossless limit.
        let switching = if edges.is_symmetric_lossless() {
            let closing = if second_opens < 0. {
                -second_opens
            } else {
                close.max(0.)
            };
            let opening = if open > 0. {
                open
            } else {
                (-second_closes).max(0.)
            };
            let [closing, opening] = [closing, opening].map(ElectricCurrent::from_base);
            let energy: Energy = swing * (closing + opening) * edges.control_turn_on * half;
            energy * self.frequency
        } else {
            breakdown.total()
        };

        let mut gate = self.control.gate;
        if let Rectifier::Synchronous { switch, .. } = self.rectifier {
            gate += switch.gate;
        }
        let mut rectifier = Power::default();
        for part in parts.rectifier.into_iter().flatten() {
            rectifier += orbit.power(part)?;
        }
        let point = ConverterPoint {
            duty: Dimensionless::from_base(duty),
            inductor: ends.map(ElectricCurrent::from_base),
            delivered: orbit.power(parts.load)?,
            control: orbit.power(parts.control)?,
            rectifier,
            winding: orbit.power(parts.winding)?,
            switching,
            gates: gate * self.drive * self.frequency,
            quiescent: self.input * self.quiescent,
        };
        Ok(AsymmetricConverterPoint {
            point,
            breakdown,
            edge_currents: currents.map(ElectricCurrent::from_base),
        })
    }
}
