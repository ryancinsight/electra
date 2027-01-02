//! Logic and a circuit in one run.
use crate::{Level, Logic, LogicError, Net, Simulation, ticks::ticks};
use aequitas::systems::si::quantities::{ElectricPotential, Time};
use electra_circuit::nonlinear::{
    Comparator, Control, Controller, InitialConditions, NewtonOptions, NonlinearCircuit,
    NonlinearError, Outputs, TransientAccuracy,
};
use electra_circuit::{TranSignal, TranSpec, Transient};

/// Voltages that a source takes for the levels of a net.
#[derive(Clone, Copy, Debug)]
pub struct Driver {
    /// Voltage for a low net.
    pub low: ElectricPotential,
    /// Voltage for a high net.
    pub high: ElectricPotential,
    /// Voltage while the net is unknown or not driven.
    pub open: ElectricPotential,
    /// Time of the straight line to a higher voltage. It begins when the net changes.
    pub rise: Time,
    /// The same to a lower voltage.
    pub fall: Time,
}

impl Driver {
    /// From zero to a supply, with one time for both edges. An open net is at half the supply.
    #[must_use]
    pub fn supply(high: ElectricPotential, edge: Time) -> Self {
        Self {
            low: ElectricPotential::from_base(0.),
            high,
            open: high * 0.5,
            rise: edge,
            fall: edge,
        }
    }

    fn volts(&self, level: Level) -> ElectricPotential {
        match level.known() {
            Some(true) => self.high,
            Some(false) => self.low,
            None => self.open,
        }
    }
}

/// A [`Logic`] with connections to a circuit of `electra-circuit`.
///
/// Comparators of the circuit give levels to inputs of the logic, and nets of the logic drive
/// voltage sources of the circuit. Each side runs with its own steps, and they meet only where a
/// comparator or the logic changes.
///
/// ```
/// use aequitas::systems::si::quantities::{ElectricPotential, Time};
/// use electra_circuit::{TranSpec, nonlinear::{Comparator, NonlinearCircuit}, parse};
/// use electra_logic::{Delay, Driver, Edge, Gate, Logic, Mixed};
///
/// // An inverter that reads a slow sine and drives a capacitor through a resistor.
/// let volt = ElectricPotential::from_base;
/// let ns = |x: f64| Time::from_base(x * 1e-9);
/// let mut logic = Logic::new();
/// let (input, output) = (logic.net("input"), logic.net("output"));
/// logic.gate("inverter", Gate::Not, &[input], output, Delay::both(ns(5.)))?;
/// let mut mixed = Mixed::new(logic);
/// mixed.sense(input, Comparator::voltage("a", "0", volt(-0.1), volt(0.1)));
/// mixed.drive(output, "VOUT", Driver::supply(volt(3.3), ns(1.)));
///
/// let deck = "VIN a 0 SIN(0 1 1meg)\nRIN a 0 1k\nVOUT b 0 DC 3.3\nR1 b c 100\nC1 c 0 10p";
/// let circuit = NonlinearCircuit::new(parse(deck)?);
/// let spec = TranSpec { step: ns(10.), stop: ns(2000.), start: ns(0.), max_step: None };
/// let run = mixed.run(&circuit, spec, &Default::default(), Default::default(), Default::default())?;
/// assert_eq!(run.logic.edges(output, Edge::Rise).count(), 2);
/// assert_eq!(run.analog.samples.len(), 201);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct Mixed {
    logic: Logic,
    comparators: Vec<Comparator>,
    inputs: Vec<Net>,
    sources: Vec<String>,
    outputs: Vec<(Net, Driver)>,
    signals: Option<Vec<TranSignal>>,
}

/// Result of a [`Mixed`] run.
pub struct MixedRun {
    /// Samples of the circuit.
    pub analog: Transient,
    /// The logic at the end, with its waves and violations.
    pub logic: Simulation,
}

impl Mixed {
    /// Connect this logic. It is complete but for the nets that [`sense`](Self::sense) makes inputs.
    #[must_use]
    pub fn new(logic: Logic) -> Self {
        Self {
            logic,
            comparators: Vec::new(),
            inputs: Vec::new(),
            sources: Vec::new(),
            outputs: Vec::new(),
            signals: None,
        }
    }

    /// Let a net follow a comparator: high while its signal is above, and unknown as long as it
    /// has been between the two levels since the start. The net becomes an
    /// [input](Logic::input).
    pub fn sense(&mut self, net: Net, comparator: Comparator) {
        self.logic.input(net);
        self.inputs.push(net);
        self.comparators.push(comparator);
    }

    /// Let a voltage source follow a net. The source needs a direct voltage, with which the circuit
    /// begins. If this is not the voltage of the net at time zero, the source goes there first.
    ///
    /// A net that is not driven gives [`Driver::open`]. For an output that really lets go, put a
    /// switch behind the source and drive its control voltage with a second net.
    pub fn drive(&mut self, net: Net, source: impl Into<String>, driver: Driver) {
        self.sources.push(source.into());
        self.outputs.push((net, driver));
    }

    /// Keep only these signals in the samples of the circuit.
    pub fn watch(&mut self, signals: Vec<TranSignal>) {
        self.signals = Some(signals);
    }

    /// Run both from the operating point of the circuit, or from `ic` if it is not empty.
    ///
    /// # Errors
    ///
    /// Those of [`NonlinearCircuit::transient_controlled`]. An error of the logic is a
    /// [`NonlinearError::Source`] with its text.
    pub fn run(
        self,
        circuit: &NonlinearCircuit<'_>,
        spec: TranSpec,
        ic: &InitialConditions,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<MixedRun, NonlinearError> {
        let wrong = |error: LogicError| NonlinearError::Source(error.to_string());
        // Better now than after the run.
        if ticks(spec.stop).is_none() {
            return Err(wrong(LogicError::Until(spec.stop)));
        }
        let mut bridge = Bridge {
            logic: Simulation::new(self.logic),
            inputs: self.inputs,
            outputs: self.outputs,
        };
        let sources: Vec<&str> = self.sources.iter().map(String::as_str).collect();
        let control = Control {
            comparators: &self.comparators,
            sources: &sources,
            controller: &mut bridge,
            signals: self.signals.as_deref(),
        };
        let analog = circuit.transient_controlled(spec, ic, options, accuracy, control)?;
        let stop =
            crate::Instant::new(spec.stop).map_err(|_| wrong(LogicError::Until(spec.stop)))?;
        if stop > bridge.logic.now() {
            bridge.logic.advance(stop).map_err(wrong)?;
        }
        Ok(MixedRun {
            analog,
            logic: bridge.logic,
        })
    }
}

struct Bridge {
    logic: Simulation,
    inputs: Vec<Net>,
    outputs: Vec<(Net, Driver)>,
}

impl Controller for Bridge {
    fn next_event(&mut self) -> Option<Time> {
        self.logic.next_event().map(crate::Instant::into_time)
    }

    fn act(
        &mut self,
        now: Time,
        above: &[Option<bool>],
        outputs: &mut Outputs<'_>,
    ) -> Result<(), String> {
        let logic = &mut self.logic;
        let wrong = |error: LogicError| error.to_string();
        let instant = crate::Instant::new(now).map_err(|_| wrong(LogicError::Until(now)))?;
        // First up to this instant, and then the inputs at it.
        logic.advance(instant).map_err(wrong)?;
        for (net, above) in self.inputs.iter().zip(above) {
            let level = above.map_or(Level::Unknown, Level::from);
            if logic.level(*net) != level {
                logic.set(*net, level).map_err(wrong)?;
            }
        }
        logic.advance(instant).map_err(wrong)?;
        for (at, (net, driver)) in self.outputs.iter().enumerate() {
            let to = driver.volts(logic.level(*net));
            outputs.ramp(at, to, [driver.fall, driver.rise]);
        }
        Ok(())
    }
}
