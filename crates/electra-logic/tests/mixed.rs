//! Logic and circuits in one run, against solutions in closed form.
use aequitas::systems::si::quantities::{ElectricCurrent, ElectricPotential, Time};
use electra_circuit::nonlinear::{Comparator, NonlinearCircuit, TransientAccuracy};
use electra_circuit::{TranSignal, TranSpec, parse, parse_nonlinear};
use electra_logic::{
    Block, Delay, Drive, Driver, Edge, FlipFlop, Gate, Level, Logic, Mixed, MixedRun,
};

fn ns(x: f64) -> Time {
    Time::from_base(x * 1e-9)
}

fn volt(x: f64) -> ElectricPotential {
    ElectricPotential::from_base(x)
}

fn run(mixed: Mixed, deck: &str, times: [f64; 2]) -> MixedRun {
    run_on(mixed, &NonlinearCircuit::new(parse(deck).unwrap()), times)
}

fn run_on(mixed: Mixed, circuit: &NonlinearCircuit<'_>, [step, stop]: [f64; 2]) -> MixedRun {
    let spec = TranSpec {
        step: ns(step),
        stop: ns(stop),
        start: ns(0.),
        max_step: None,
    };
    let accuracy = TransientAccuracy::LINEAR;
    let run = mixed.run(
        circuit,
        spec,
        &Default::default(),
        Default::default(),
        accuracy,
    );
    run.unwrap_or_else(|error| panic!("{error}"))
}

/// Voltage of a node in the last sample.
fn last(run: &MixedRun, node: &str) -> f64 {
    let sample = run.analog.samples.last().unwrap();
    let mut volts = sample.volts.iter();
    volts
        .find(|(name, _)| &**name == node)
        .unwrap()
        .1
        .into_base()
}

/// An inverter with 50 Ω that drives 1 MΩ. Its input goes past 1.4 V half way.
#[test]
fn an_inverter_drives_its_load() {
    for (volts, expected) in [("0", 3. * 1e6 / (1e6 + 50.)), ("3", 0.)] {
        let mut logic = Logic::new();
        let (input, output) = (logic.net("in"), logic.net("out"));
        logic
            .gate("not", Gate::Not, &[input], output, Delay::both(ns(2.)))
            .unwrap();
        let mut mixed = Mixed::new(logic);
        mixed.sense(input, Comparator::voltage("a", "0", volt(1.4), volt(1.4)));
        mixed.drive(output, "VOUT", Driver::supply(volt(3.), ns(1.)));
        let deck = format!("VIN a 0 {volts}\nRA a 0 1k\nVOUT b 0 DC 0\nRO b c 50\nRL c 0 1meg");
        let run = run(mixed, &deck, [10., 100.]);
        assert!((last(&run, "c") - expected).abs() < 1e-9, "{volts}");
    }
}

/// A sine clocks a ripple counter, whose outputs charge capacitors.
#[test]
fn a_sine_clocks_a_counter() {
    let mut logic = Logic::new();
    let clock = logic.net("clock");
    let reset = logic.net("reset");
    // The clock is unknown until the sine has left the two levels, so the reset lasts longer.
    let steps = [(ns(0.), Level::High), (ns(200.), Level::Low)];
    logic.stimulus("reset", reset, &steps).unwrap();
    let bits = logic.bus("q", 3);
    let mut before = clock;
    for (at, bit) in bits.iter().enumerate() {
        let not = logic.net(&format!("n{at}"));
        let delay = Delay::both(ns(1.));
        logic.gate("not", Gate::Not, &[*bit], not, delay).unwrap();
        let part = FlipFlop {
            clock: before,
            data: not,
            reset: Some(reset),
            output: *bit,
            delay,
            setup: ns(0.5),
            hold: ns(0.5),
        };
        logic.flip_flop("ff", part).unwrap();
        before = not;
    }
    let mut mixed = Mixed::new(logic);
    mixed.sense(clock, Comparator::voltage("a", "0", volt(-0.5), volt(0.5)));
    let mut deck = String::from("VIN a 0 SIN(0 1 1meg)\nRA a 0 1k");
    for (at, bit) in bits.iter().enumerate() {
        mixed.drive(*bit, format!("V{at}"), Driver::supply(volt(2.), ns(1.)));
        deck += &format!("\nV{at} d{at} 0 DC 0\nR{at} d{at} c{at} 1k\nC{at} c{at} 0 10p");
    }
    // The sine rises past 0.5 V at 1/12 of each period, so there are 14 edges until 13.9 µs,
    // the first one during the reset.
    let run = run(mixed, &deck, [100., 13_900.]);
    let edges: Vec<_> = run.logic.edges(clock, Edge::Rise).collect();
    assert_eq!(edges.len(), 14);
    for (at, time) in edges.iter().enumerate() {
        let expected = ns(1000. * (at as f64 + 1. / 12.));
        assert!(
            (time.into_time() - expected).abs() < ns(1e-3),
            "{at} {time:?}"
        );
    }
    assert_eq!(run.logic.number(&bits), Some(13 % 8));
    assert!(run.logic.violations().is_empty());
    assert_eq!(
        run.logic.now(),
        electra_logic::Instant::new(ns(13_900.)).unwrap()
    );
    for (at, expected) in [(0, 2.), (1, 0.), (2, 2.)] {
        let found = last(&run, &format!("c{at}"));
        // The last change was over 80 time constants ago.
        assert!((found - expected).abs() < 1e-6, "{at} {found}");
    }
}

/// Output that is high for a time after each rising edge of its input.
struct OneShot(Time, Level);

impl Block for OneShot {
    fn react(&mut self, _: electra_logic::Instant, inputs: &[Level], drive: &mut Drive<'_>) {
        if (self.1, inputs[0]) == (Level::Low, Level::High) {
            drive.set(0, Level::High, ns(0.));
            drive.set(0, Level::Low, self.0);
        } else if self.1 == Level::Unknown {
            drive.set(0, Level::Low, ns(0.));
        }
        self.1 = inputs[0];
    }
}

/// A state machine that blanks for 300 ns. The capacitor behind it charges by the response of an
/// RC to a ramp and discharges after that.
#[test]
fn a_state_machine_blanks_for_its_time() {
    let mut logic = Logic::new();
    let (start, blank) = (logic.net("start"), logic.net("blank"));
    let block = OneShot(ns(300.), Level::Unknown);
    logic.block("blank", Box::new(block), &[start], &[blank]);
    let mut mixed = Mixed::new(logic);
    mixed.sense(start, Comparator::voltage("a", "0", volt(0.9), volt(1.)));
    mixed.drive(blank, "VB", Driver::supply(volt(5.), ns(10.)));
    mixed.watch(vec![TranSignal::Voltage("c".into())]);
    let deck = "VIN a 0 PULSE(0 2 100n 20n 20n 50n 1)\nRA a 0 1k\n\
                VB b 0 DC 0\nR1 b c 1k\nC1 c 0 100p";
    let run = run(mixed, deck, [5., 600.]);
    // The input passes 1 V in the middle of its edge.
    let [rise, fall] = [Edge::Rise, Edge::Fall].map(|edge| run.logic.edges(blank, edge).next());
    let (rise, fall) = (
        rise.unwrap().into_time().into_base(),
        fall.unwrap().into_time().into_base(),
    );
    assert!((rise - 110e-9).abs() < 1e-14 && (fall - rise - 300e-9).abs() < 2e-15);
    let tau = 1e-7;
    // Response to a line of 1 V within 10 ns that begins at zero and goes on.
    let line = |t: f64| (t.max(0.) + tau * (-t.max(0.) / tau).exp_m1()) / 1e-8;
    let step = |t: f64| 5. * (line(t) - line(t - 1e-8));
    for sample in &run.analog.samples {
        let t = sample.time.into_base();
        assert_eq!(sample.volts.len(), 1);
        let expected = step(t - rise) - step(t - fall);
        let found = sample.volts[0].into_base();
        assert!((found - expected).abs() < 2e-5, "{t} {found} {expected}");
    }
}

/// A converter that a clock switches on and its own current switches off. In the steady state the
/// current begins each period where the one before has left it.
#[test]
fn a_current_limit_sets_the_duty() {
    let (supply, limit, tau, period) = (10., 3., 10e-6_f64, 2e-6);
    let mut logic = Logic::new();
    let [set, over, q, not] = ["set", "over", "q", "not"].map(|name| logic.net(name));
    logic
        .clock("clock", set, ns(2000.), ns(100.), ns(100.))
        .unwrap();
    let delay = Delay::both(ns(1.));
    logic.gate("q", Gate::Nor, &[over, not], q, delay).unwrap();
    logic.gate("not", Gate::Nor, &[set, q], not, delay).unwrap();
    let ampere = ElectricCurrent::from_base;
    let mut mixed = Mixed::new(logic);
    mixed.sense(over, Comparator::current("L1", ampere(2.9), ampere(limit)));
    mixed.drive(q, "VSW", Driver::supply(volt(supply), ns(1.)));
    let deck = "VSW sw 0 DC 0\nL1 sw out 10u\nR1 out 0 1";
    let run = run(mixed, deck, [500., 100_000.]);
    let on = run.logic.edges(set, Edge::Rise).last().unwrap();
    let off = run.logic.edges(over, Edge::Rise).last().unwrap();
    let on = run
        .logic
        .edges(set, Edge::Rise)
        .filter(|t| *t < off)
        .last()
        .unwrap_or(on);
    let found = off.duration_since(on).unwrap().into_time().into_base();
    // The switch acts two gates and half an edge after the clock, and one gate and half an edge
    // after the limit.
    let (late_on, late_off) = (2.5e-9, 1.5e-9);
    let mut expected = 0.3 * period;
    for _ in 0..200 {
        let peak = supply + (limit - supply) * (-late_off / tau).exp();
        let rest = period - expected - late_off + late_on;
        let valley = peak * (-rest / tau).exp();
        expected = late_on + tau * ((supply - valley) / (supply - limit)).ln();
    }
    assert!((found - expected).abs() < 2e-12, "{found} {expected}");
}

/// A ring without delay that starts at 5 ns, and a driver whose edge has no length.
#[test]
fn errors_of_the_logic_end_the_run() {
    for (gate, edge, text) in [(Gate::Nand, 1., "settles"), (Gate::Or, 0., "line to")] {
        let mut logic = Logic::new();
        let [start, ring] = ["start", "ring"].map(|name| logic.net(name));
        let steps = [(ns(0.), Level::Low), (ns(5.), Level::High)];
        logic.stimulus("start", start, &steps).unwrap();
        logic
            .gate("ring", gate, &[start, ring], ring, Delay::NONE)
            .unwrap();
        let mut mixed = Mixed::new(logic);
        mixed.drive(ring, "V1", Driver::supply(volt(1.), ns(edge)));
        let circuit = NonlinearCircuit::new(parse("V1 x 0 DC 0\nR1 x 0 1k").unwrap());
        let spec = TranSpec {
            step: ns(1.),
            stop: ns(10.),
            start: ns(0.),
            max_step: None,
        };
        let (ic, options) = (Default::default(), Default::default());
        let result = mixed.run(&circuit, spec, &ic, options, Default::default());
        let error = result.err().unwrap().to_string();
        assert!(error.contains(text), "{error}");
    }
}

/// A clock drives a line that is open at its end. Each edge comes there after the delay with its
/// full height and is taken up by the source resistance on its way back.
#[test]
fn edges_travel_along_a_line() {
    let mut logic = Logic::new();
    let clock = logic.net("clock");
    logic
        .clock("clock", clock, ns(61.), ns(29.), ns(7.))
        .unwrap();
    let mut mixed = Mixed::new(logic);
    mixed.drive(clock, "V1", Driver::supply(volt(2.), ns(1.)));
    let circuit = [
        "V1 a 0 DC 0",
        "R1 a b 50",
        "T1 b 0 c 0 Z0=50 TD=13n",
        "R2 c 0 1g",
    ];
    let deck = parse_nonlinear(&circuit.join("\n")).unwrap();
    let run = run_on(mixed, &deck.build().unwrap(), [0.5, 400.]);
    let edges: Vec<(f64, f64)> = run
        .logic
        .wave(clock)
        .skip(1)
        .map(|(t, level)| {
            (
                t.into_time().into_base(),
                if level == Level::High { 2. } else { -2. },
            )
        })
        .collect();
    assert_eq!(edges.len(), 13);
    let wave = |t: f64| -> f64 {
        let parts = edges
            .iter()
            .map(|(at, v)| v * ((t - at) / 1e-9).clamp(0., 1.));
        parts.sum()
    };
    let mut worst = 0_f64;
    for sample in &run.analog.samples {
        let t = sample.time.into_base();
        for (name, v) in &sample.volts {
            let expected = match name {
                "a" => wave(t),
                "b" => 0.5 * (wave(t) + wave(t - 26e-9)),
                "c" => wave(t - 13e-9),
                _ => continue,
            };
            worst = worst.max((v.into_base() - expected).abs());
        }
    }
    // 50 Ω beside 1 GΩ leave 0.1 µV.
    assert!(worst < 1e-6, "{worst}");
}

/// Edges of 0.1 ns from the logic run back and forth on a line that is matched at neither end.
#[test]
fn edges_bounce_on_a_line() {
    let mut logic = Logic::new();
    let clock = logic.net("clock");
    logic
        .clock("clock", clock, ns(61.3), ns(29.1), ns(4.45))
        .unwrap();
    let mut mixed = Mixed::new(logic);
    mixed.drive(clock, "V1", Driver::supply(volt(1.), ns(0.1)));
    let deck = "V1 a 0 DC 0\nR1 a b 10\nT1 b 0 c 0 Z0=50 TD=13.375n\nR2 c 0 1g";
    let deck = parse_nonlinear(deck).unwrap();
    let run = run_on(mixed, &deck.build().unwrap(), [1., 1000.]);
    let edges: Vec<(f64, f64)> = run
        .logic
        .wave(clock)
        .skip(1)
        .map(|(t, level)| {
            (
                t.into_time().into_base(),
                if level == Level::High { 1. } else { -1. },
            )
        })
        .collect();
    let wave = |t: f64| -> f64 {
        let edges = edges.iter();
        edges
            .map(|(at, v)| v * ((t - at) / 1e-10).clamp(0., 1.))
            .sum()
    };
    for sample in &run.analog.samples {
        let t = sample.time.into_base();
        let (mut expected, mut size) = (0., 2. * 50. / 60.);
        for at in 0..40 {
            expected += size * wave(t - 13.375e-9 * f64::from(2 * at + 1));
            size *= -40. / 60.;
        }
        let found = sample.volts.get("c").unwrap().into_base();
        assert!((found - expected).abs() < 2e-5, "{t} {found} {expected}");
    }
}
