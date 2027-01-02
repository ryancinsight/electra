//! The engine against exact results and against a simulator that looks at every time step.
use aequitas::systems::si::quantities::Time;
use electra_logic::{
    Block, Check, Delay, Drive, Edge, FlipFlop, Gate, Instant, Latch, Level, Logic, LogicError,
    Net, Simulation,
};
use std::collections::HashMap;

/// Nanoseconds, as the simulation gives them.
fn ns(x: f64) -> Time {
    Time::from_base((x * 1e6).round() / 1e15)
}

fn inst(t: Time) -> electra_logic::Instant {
    electra_logic::Instant::new(t).unwrap()
}

/// Whole femtoseconds.
fn fs(x: u64) -> Time {
    Time::from_base(x as f64 / 1e15)
}

struct Coin(u64);

impl Coin {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % n as u64) as usize
    }
}

const GATES: [Gate; 10] = [
    Gate::Buffer,
    Gate::Not,
    Gate::And,
    Gate::Nand,
    Gate::Or,
    Gate::Nor,
    Gate::Xor,
    Gate::Xnor,
    Gate::Select,
    Gate::Tristate,
];

fn arity(gate: Gate, coin: &mut Coin) -> usize {
    match gate {
        Gate::Buffer | Gate::Not => 1,
        Gate::Select => 3,
        Gate::Tristate => 2,
        _ => 1 + coin.below(4),
    }
}

/// Values that a gate can have while its unknown inputs take every value.
fn reference(gate: Gate, inputs: &[Level]) -> Level {
    let open: Vec<usize> = (0..inputs.len())
        .filter(|at| inputs[*at].known().is_none())
        .collect();
    let mut seen: Option<Level> = None;
    for choice in 0..1_usize << open.len() {
        let bit = |at: usize| match open.iter().position(|o| *o == at) {
            Some(k) => choice >> k & 1 == 1,
            None => inputs[at] == Level::High,
        };
        let bits: Vec<bool> = (0..inputs.len()).map(bit).collect();
        let all = bits.iter().all(|b| *b);
        let any = bits.iter().any(|b| *b);
        let odd = bits.iter().filter(|b| **b).count() % 2 == 1;
        let out = match gate {
            Gate::Buffer => bits[0],
            Gate::Not => !bits[0],
            Gate::And => all,
            Gate::Nand => !all,
            Gate::Or => any,
            Gate::Nor => !any,
            Gate::Xor => odd,
            Gate::Xnor => !odd,
            Gate::Tristate => bits[1],
            _ => bits[if bits[0] { 2 } else { 1 }],
        };
        let out = if gate == Gate::Tristate && !bits[0] {
            Level::Floating
        } else {
            Level::from(out)
        };
        if seen.replace(out).is_some_and(|before| before != out) {
            return Level::Unknown;
        }
    }
    seen.unwrap()
}

#[test]
fn gates_know_their_output_whenever_it_does_not_depend_on_what_is_unknown() {
    let levels = [Level::Low, Level::High, Level::Unknown, Level::Floating];
    for gate in GATES {
        let widths: &[usize] = match gate {
            Gate::Buffer | Gate::Not => &[1],
            Gate::Select => &[3],
            Gate::Tristate => &[2],
            _ => &[1, 2, 3, 4],
        };
        for &width in widths {
            for code in 0..levels.len().pow(width as u32) {
                let inputs: Vec<Level> = (0..width)
                    .map(|at| levels[code / levels.len().pow(at as u32) % levels.len()])
                    .collect();
                let mut logic = Logic::new();
                let nets = logic.bus("in", width);
                for (net, level) in nets.iter().zip(&inputs) {
                    logic.stimulus("s", *net, &[(ns(0.), *level)]).unwrap();
                }
                let out = logic.net("out");
                logic.gate("g", gate, &nets, out, Delay::NONE).unwrap();
                let mut run = Simulation::new(logic);
                run.advance(inst(ns(1.))).unwrap();
                assert_eq!(
                    run.level(out),
                    reference(gate, &inputs),
                    "{gate:?} {inputs:?}"
                );
            }
        }
    }
}

/// Random gates with loops, compared at every femtosecond with the meaning of their delays: a
/// swallowing gate has the level `v` from the time on at which its inputs have asked for `v` all
/// through the delay to `v`, and a line gives its input later.
#[test]
fn random_circuits_match_a_simulation_of_every_time_step() {
    const STEPS: usize = 400;
    let mut coin = Coin(0x9E37_79B9_7F4A_7C15);
    let mut changes = 0;
    for trial in 0..300 {
        let (inputs, gates) = (1 + coin.below(4), 1 + coin.below(12));
        let mut logic = Logic::new();
        let nets: Vec<Net> = (0..inputs + gates)
            .map(|n| logic.net(&format!("n{n}")))
            .collect();
        let mut stimuli = Vec::new();
        for net in &nets[..inputs] {
            let mut steps = vec![(0, Level::from(coin.below(2) == 1))];
            let mut at = 0;
            while at < STEPS as u64 {
                at += 1 + coin.below(25) as u64;
                let level = [
                    Level::Low,
                    Level::High,
                    Level::High,
                    Level::Low,
                    Level::Unknown,
                ];
                steps.push((at, level[coin.below(5)]));
            }
            let timed: Vec<_> = steps.iter().map(|&(t, level)| (fs(t), level)).collect();
            logic.stimulus("s", *net, &timed).unwrap();
            stimuli.push(steps);
        }
        let mut parts = Vec::new();
        for at in 0..gates {
            let gate = GATES[coin.below(GATES.len())];
            let from: Vec<usize> = (0..arity(gate, &mut coin))
                .map(|_| coin.below(nets.len()))
                .collect();
            let line = coin.below(3) == 0;
            let rise = 1 + coin.below(12);
            let fall = if line { rise } else { 1 + coin.below(12) };
            let delay = Delay {
                rise: fs(rise as u64),
                fall: fs(fall as u64),
                transport: line,
            };
            let wired: Vec<Net> = from.iter().map(|n| nets[*n]).collect();
            logic
                .gate("g", gate, &wired, nets[inputs + at], delay)
                .unwrap();
            parts.push((gate, from, rise, fall, line));
        }
        let mut run = Simulation::new(logic);
        run.advance(inst(fs(STEPS as u64))).unwrap();

        // Level of every net at every step, and what the inputs of each gate ask for.
        let mut levels = vec![vec![Level::Unknown; nets.len()]; STEPS + 1];
        let mut asked = vec![vec![Level::Unknown; gates]; STEPS + 1];
        for t in 0..=STEPS {
            for (net, steps) in stimuli.iter().enumerate() {
                let last = steps.iter().rev().find(|(at, _)| *at <= t as u64);
                levels[t][net] = last.unwrap().1;
            }
            for (at, (_, _, rise, fall, line)) in parts.iter().enumerate() {
                let before = if t == 0 {
                    Level::Unknown
                } else {
                    levels[t - 1][inputs + at]
                };
                let steady = |level: Level, wait: usize| {
                    t >= wait && (t - wait..t).all(|s| asked[s][at] == level)
                };
                levels[t][inputs + at] = if *line {
                    if t >= *rise {
                        asked[t - rise][at]
                    } else {
                        Level::Unknown
                    }
                } else {
                    let options = [
                        (Level::High, *rise),
                        (Level::Low, *fall),
                        (Level::Unknown, *rise.min(fall)),
                        (Level::Floating, *rise.min(fall)),
                    ];
                    let next = options.iter().find(|(level, wait)| steady(*level, *wait));
                    next.map_or(before, |(level, _)| *level)
                };
            }
            for (at, (gate, from, ..)) in parts.iter().enumerate() {
                let inputs: Vec<Level> = from.iter().map(|n| levels[t][*n]).collect();
                asked[t][at] = reference(*gate, &inputs);
            }
        }
        for (n, net) in nets.iter().enumerate() {
            changes += run.wave(*net).len();
            for (t, levels) in levels.iter().enumerate() {
                let found = run.level_at(*net, inst(fs(t as u64)));
                assert_eq!(found, levels[n], "trial {trial} net {n} step {t} {parts:?}");
            }
        }
    }
    assert!(changes > 20_000, "{changes}");
}

/// Synchronous counter with a reset, of flip-flops and gates.
fn counter(width: usize, delay: Delay) -> (Logic, Vec<Net>) {
    let mut logic = Logic::new();
    let (clock, reset) = (logic.net("clock"), logic.net("reset"));
    logic
        .clock("clock", clock, ns(10.), ns(5.), ns(5.))
        .unwrap();
    let steps = [(ns(0.), Level::High), (ns(2.), Level::Low)];
    logic.stimulus("reset", reset, &steps).unwrap();
    let count = logic.bus("q", width);
    for bit in 0..width {
        let data = logic.net(&format!("d{bit}"));
        let carry = logic.net(&format!("c{bit}"));
        if bit == 0 {
            logic
                .stimulus("one", carry, &[(ns(0.), Level::High)])
                .unwrap();
        } else {
            logic
                .gate("and", Gate::And, &count[..bit], carry, delay)
                .unwrap();
        }
        logic
            .gate("xor", Gate::Xor, &[count[bit], carry], data, delay)
            .unwrap();
        let part = FlipFlop {
            clock,
            data,
            reset: Some(reset),
            output: count[bit],
            delay,
            setup: ns(0.5),
            hold: ns(0.1),
        };
        logic.flip_flop(&format!("bit {bit}"), part).unwrap();
    }
    (logic, count)
}

#[test]
fn a_counter_counts() {
    for delay in [
        Delay::both(ns(0.3)),
        Delay::edges(ns(0.7), ns(0.2)),
        Delay::line(ns(1.1)),
    ] {
        let (logic, count) = counter(10, delay);
        let mut run = Simulation::new(logic);
        for n in 0..1500_u32 {
            // Just before the edge that counts on.
            run.advance(inst(ns(5. + 10. * f64::from(n)) - ns(0.01)))
                .unwrap();
            assert_eq!(run.number(&count), Some(u64::from(n) % 1024));
        }
        assert!(run.violations().is_empty());
    }
}

#[test]
fn a_register_without_delay_shifts_by_one_place_for_each_edge() {
    let mut logic = Logic::new();
    let clock = logic.net("clock");
    logic
        .clock("clock", clock, ns(10.), ns(5.), ns(10.))
        .unwrap();
    let stages = logic.bus("s", 6);
    // The data change at the edges themselves. What was there before counts.
    let levels = [
        true, false, true, true, false, false, true, false, true, true,
    ];
    let steps: Vec<_> = (0..)
        .zip(levels)
        .map(|(n, high)| (ns(10. * f64::from(n)), high.into()))
        .collect();
    logic.stimulus("data", stages[0], &steps).unwrap();
    for pair in stages.windows(2) {
        let part = FlipFlop {
            clock,
            data: pair[0],
            reset: None,
            output: pair[1],
            delay: Delay::NONE,
            setup: ns(0.),
            hold: ns(0.),
        };
        logic.flip_flop("stage", part).unwrap();
    }
    let mut run = Simulation::new(logic);
    run.advance(inst(ns(99.))).unwrap();
    for (place, stage) in stages.iter().enumerate() {
        for n in place..levels.len() {
            let level = run.level_at(*stage, inst(ns(10. * n as f64 + 1.)));
            assert_eq!(level, Level::from(levels[n - place]), "{place} {n}");
        }
    }
}

#[test]
fn loops_hold_ring_or_are_refused() {
    // Two NAND gates hold what the last low input has set.
    let mut logic = Logic::new();
    let [set, reset, q, p] = ["set", "reset", "q", "p"].map(|name| logic.net(name));
    let steps = |low: &[f64]| {
        let mut steps = vec![(ns(0.), Level::High)];
        for t in low {
            steps.extend([(ns(*t), Level::Low), (ns(t + 5.), Level::High)]);
        }
        steps
    };
    logic.stimulus("s", set, &steps(&[10., 70.])).unwrap();
    logic.stimulus("r", reset, &steps(&[40.])).unwrap();
    logic
        .gate("a", Gate::Nand, &[set, p], q, Delay::both(ns(1.)))
        .unwrap();
    logic
        .gate("b", Gate::Nand, &[reset, q], p, Delay::both(ns(1.)))
        .unwrap();
    let mut run = Simulation::new(logic);
    run.advance(inst(ns(100.))).unwrap();
    let held = [5., 30., 60., 99.].map(|t| run.level_at(q, inst(ns(t))));
    assert_eq!(held, [Level::Unknown, Level::High, Level::Low, Level::High]);

    // A ring of inverters has the sum of all its delays as the period.
    let mut logic = Logic::new();
    let (start, ring) = (logic.net("start"), logic.bus("r", 5));
    logic
        .stimulus("s", start, &[(ns(0.), Level::Low), (ns(50.), Level::High)])
        .unwrap();
    for n in 0..5 {
        let (from, to) = (ring[n], ring[(n + 1) % 5]);
        let delay = Delay::edges(ns(1.), ns(2.));
        let inputs = [from, start];
        let (gate, inputs) = if n == 0 {
            (Gate::Nand, &inputs[..])
        } else {
            (Gate::Not, &inputs[..1])
        };
        logic.gate("inverter", gate, inputs, to, delay).unwrap();
    }
    let mut run = Simulation::new(logic);
    run.advance(inst(ns(1000.))).unwrap();
    let rises: Vec<Instant> = run
        .edges(ring[3], Edge::Rise)
        .filter(|t| *t > inst(ns(60.)))
        .collect();
    assert!(rises.len() > 50);
    for pair in rises.windows(2) {
        assert!(((pair[1].into_time() - pair[0].into_time()) - ns(15.)).abs() < fs(1));
    }

    // Without delay it never settles.
    let mut logic = Logic::new();
    let (start, a, b) = (logic.net("start"), logic.net("a"), logic.net("b"));
    logic
        .stimulus("s", start, &[(ns(0.), Level::Low), (ns(3.), Level::High)])
        .unwrap();
    logic
        .gate("nand", Gate::Nand, &[start, b], a, Delay::NONE)
        .unwrap();
    logic
        .gate("buffer", Gate::Buffer, &[a], b, Delay::NONE)
        .unwrap();
    let mut run = Simulation::new(logic);
    run.advance(inst(ns(2.))).unwrap();
    let error = run.advance(inst(ns(4.))).unwrap_err();
    let LogicError::Loop { time, names } = &error else {
        panic!("{error}");
    };
    assert_eq!(*time, ns(3.));
    assert!(names.iter().all(|net| net == "a" || net == "b") && !names.is_empty());
}

#[test]
fn data_that_change_too_close_to_an_edge_are_reported() {
    // Changes of the data around the edge at 100 ns, with 2 ns of setup and 1 ns of hold time.
    for (change, expected) in [
        (97.5, None),
        (98., None),
        (98.5, Some((Check::Setup, 0.5, 100.))),
        (100., Some((Check::Hold, 1., 100.))),
        (100.25, Some((Check::Hold, 0.75, 100.25))),
        (101., None),
    ] {
        let mut logic = Logic::new();
        let [clock, data, out] = ["clock", "data", "out"].map(|name| logic.net(name));
        logic
            .clock("clock", clock, ns(100.), ns(50.), ns(100.))
            .unwrap();
        logic
            .stimulus(
                "data",
                data,
                &[(ns(0.), Level::Low), (ns(change), Level::High)],
            )
            .unwrap();
        let part = FlipFlop {
            clock,
            data,
            reset: None,
            output: out,
            delay: Delay::both(ns(3.)),
            setup: ns(2.),
            hold: ns(1.),
        };
        logic.flip_flop("ff", part).unwrap();
        let mut run = Simulation::new(logic);
        run.advance(inst(ns(210.))).unwrap();
        let found = run.violations();
        if let Some((check, missing, time)) = expected {
            assert_eq!(found.len(), 1, "{change}");
            assert_eq!((found[0].check, found[0].part.as_str()), (check, "ff"));
            assert!((found[0].missing - ns(missing)).abs() < fs(1), "{change}");
            assert_eq!(found[0].first, inst(ns(time)));
            assert_eq!(run.level_at(out, inst(ns(150.))), Level::Unknown);
        } else {
            assert!(found.is_empty(), "{change} {found:?}");
            assert_eq!(
                run.level_at(out, inst(ns(150.))),
                Level::from(change < 100.)
            );
        }
        // The next edge is good again.
        assert_eq!(run.level(out), Level::High);
    }
}

#[test]
fn drivers_share_a_net() {
    let mut logic = Logic::new();
    let bus = logic.net("bus");
    let wave = |at: &[(f64, bool)]| -> Vec<(Time, Level)> {
        at.iter()
            .map(|(t, high)| (ns(*t), (*high).into()))
            .collect()
    };
    for (name, on, level) in [
        ("a", wave(&[(0., false), (10., true), (20., false)]), true),
        ("b", wave(&[(0., false), (15., true), (30., false)]), false),
    ] {
        let (enable, data) = (
            logic.net(&format!("{name} on")),
            logic.net(&format!("{name} data")),
        );
        logic.stimulus(name, enable, &on).unwrap();
        logic
            .stimulus(name, data, &[(ns(0.), level.into())])
            .unwrap();
        logic
            .gate(name, Gate::Tristate, &[enable, data], bus, Delay::NONE)
            .unwrap();
    }
    let levels = |logic: Logic| {
        let mut run = Simulation::new(logic);
        run.advance(inst(ns(40.))).unwrap();
        [5., 12., 17., 25., 35.].map(|t| run.level_at(bus, inst(ns(t))))
    };
    use Level::{Floating, High, Low, Unknown};
    let mut pulled = Logic::new();
    std::mem::swap(&mut pulled, &mut logic);
    pulled.pull(bus, High);
    assert_eq!(levels(pulled), [High, High, Unknown, Low, High]);
    let mut logic = Logic::new();
    let (bus, enable) = (logic.net("bus"), logic.net("enable"));
    logic.input(enable);
    logic
        .gate("t", Gate::Tristate, &[enable, enable], bus, Delay::NONE)
        .unwrap();
    let mut run = Simulation::new(logic);
    run.set(enable, Low).unwrap();
    run.advance(inst(ns(1.))).unwrap();
    assert_eq!(run.level(bus), Floating);
    run.set(enable, High).unwrap();
    assert_eq!(run.level(bus), Floating);
    run.advance(inst(ns(1.))).unwrap();
    assert_eq!((run.level(bus), run.now()), (High, inst(ns(1.))));
    assert!(matches!(run.set(bus, Low), Err(LogicError::Driven(_))));
    assert!(matches!(
        run.advance(inst(ns(0.5))),
        Err(LogicError::Past(_))
    ));
}

#[test]
fn a_latch_follows_and_holds() {
    let mut logic = Logic::new();
    let [enable, data, out] = ["enable", "data", "out"].map(|name| logic.net(name));
    logic.clock("e", enable, ns(20.), ns(10.), ns(10.)).unwrap();
    logic.clock("d", data, ns(6.), ns(3.), ns(0.)).unwrap();
    let part = Latch {
        enable,
        data,
        output: out,
        delay: Delay::NONE,
    };
    logic.latch("latch", part).unwrap();
    let mut run = Simulation::new(logic);
    run.advance(inst(ns(200.))).unwrap();
    for n in 20..400 {
        let t = 0.5 * f64::from(n) + 0.25;
        let open = (t / 10.).floor() % 2. == 1.;
        // While it is closed it has the data of the moment before it closed.
        let from = if open {
            t
        } else {
            (t / 20.).floor() * 20. - 1e-3
        };
        assert_eq!(
            run.level_at(out, inst(ns(t))),
            run.level_at(data, inst(ns(from))),
            "{t}"
        );
    }
}

/// Half bridge control: each output goes on a dead time after the other one has gone off.
struct HalfBridge {
    period: Time,
    on: Time,
    dead: Time,
}

impl Block for HalfBridge {
    fn react(&mut self, _: Instant, _: &[Level], drive: &mut Drive<'_>) {
        let none = Time::from_base(0.);
        drive.set(1, Level::Low, none);
        drive.set(0, Level::High, self.dead);
        drive.set(0, Level::Low, self.on);
        drive.set(1, Level::High, self.on + self.dead);
        drive.wake(self.period);
    }
}

#[test]
fn a_block_keeps_its_dead_time() {
    let mut logic = Logic::new();
    let (high, low) = (logic.net("high"), logic.net("low"));
    let control = HalfBridge {
        period: ns(1000.),
        on: ns(400.),
        dead: ns(30.),
    };
    logic.block("control", Box::new(control), &[], &[high, low]);
    let mut run = Simulation::new(logic);
    run.advance(inst(ns(1e6))).unwrap();
    let times = |net, edge| run.edges(net, edge).collect::<Vec<Instant>>();
    let (on, off) = (times(high, Edge::Rise), times(high, Edge::Fall));
    let (low_on, low_off) = (times(low, Edge::Rise), times(low, Edge::Fall));
    assert!(on.len() == 1000 && off.len() == 1000);
    for n in 0..999 {
        assert_eq!(on[n], inst(ns(1000. * n as f64 + 30.)));
        assert_eq!(low_on[n], inst(ns(1000. * n as f64 + 430.)));
        assert!(((low_on[n].into_time() - off[n].into_time()) - ns(30.)).abs() < fs(1));
        assert!(((on[n + 1].into_time() - low_off[n].into_time()) - ns(30.)).abs() < fs(1));
    }
}

#[test]
fn wrong_parts_are_refused() {
    struct Wrong(usize, f64);
    impl Block for Wrong {
        fn react(&mut self, _: Instant, _: &[Level], drive: &mut Drive<'_>) {
            drive.set(self.0, Level::High, ns(self.1));
        }
    }
    let mut logic = Logic::new();
    let (a, b) = (logic.net("a"), logic.net("b"));
    assert_eq!(logic.net("a"), a);
    let gate = logic.gate("g", Gate::Not, &[a, b], b, Delay::NONE);
    assert!(matches!(gate, Err(LogicError::Inputs { given: 2, .. })));
    for bad in [-1e-9, f64::NAN, 1e-16, 1e5] {
        let gate = logic.gate("g", Gate::Not, &[a], b, Delay::both(Time::from_base(bad)));
        assert_eq!(gate, Err(LogicError::Time("g".into())), "{bad}");
    }
    let steps = [(ns(1.), Level::Low), (ns(1.), Level::High)];
    assert!(logic.stimulus("s", a, &steps).is_err());
    assert!(logic.clock("c", a, ns(10.), ns(10.), ns(0.)).is_err());
    for (block, output) in [(Wrong(1, 1.), true), (Wrong(0, -1.), false)] {
        let mut logic = Logic::new();
        let out = logic.net("out");
        logic.block("wrong", Box::new(block), &[], &[out]);
        let error = Simulation::new(logic).advance(inst(ns(1.))).unwrap_err();
        let expected = if output {
            LogicError::Output("wrong".into())
        } else {
            LogicError::Time("wrong".into())
        };
        assert_eq!(error, expected);
    }
}

/// The file leads back to the waves.
#[test]
fn the_vcd_file_holds_every_change() {
    let (logic, _) = counter(40, Delay::both(ns(0.1)));
    let names = ["clock", "reset", "q[0]", "q[3]", "c39", "d39"];
    let mut logic = logic;
    let nets = names.map(|name| logic.net(name));
    let mut run = Simulation::new(logic);
    run.advance(inst(ns(1000.))).unwrap();
    let text = run.vcd();
    let (mut codes, mut now) = (HashMap::new(), 0);
    let mut found: HashMap<&str, Vec<(u64, String)>> = HashMap::new();
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("$var wire 1 ") {
            let words: Vec<&str> = rest.split(' ').collect();
            assert!(codes.insert(words[0], words[1]).is_none());
        } else if let Some(time) = line.strip_prefix('#') {
            let next = time.parse().unwrap();
            assert!(next > now || next == 0);
            now = next;
        } else if !line.starts_with('$') {
            let (level, code) = line.split_at(1);
            found
                .entry(codes[code])
                .or_default()
                .push((now, level.into()));
        }
    }
    assert!(codes.len() > 94);
    for (name, net) in names.iter().zip(nets) {
        let expected: Vec<(u64, String)> = run
            .wave(net)
            .map(|(t, level)| {
                (
                    (t.into_time().into_base() * 1e15).round() as u64,
                    level.to_string(),
                )
            })
            .collect();
        assert_eq!(found[name], expected, "{name}");
    }
}

#[test]
fn a_run_keeps_the_waves_that_are_asked_for() {
    let (mut logic, state) = counter(4, Delay::both(ns(0.1)));
    let clock = logic.net("clock");
    let (again, _) = counter(4, Delay::both(ns(0.1)));
    let mut all = Simulation::new(again);
    let mut few = Simulation::watching(logic, &[state[0]]);
    for run in [&mut all, &mut few] {
        run.advance(inst(ns(1000.))).unwrap();
    }
    assert!(few.wave(state[0]).eq(all.wave(state[0])));
    assert!(all.wave(state[0]).len() > 10);
    for net in [clock, state[1], state[3]] {
        assert_eq!(few.level(net), all.level(net));
        assert!(few.wave(net).eq(all.wave(net).last()));
    }
    assert_eq!(few.vcd().matches("$var").count(), 1);
}

/// Circuit with a flip-flop without delay, whose clock and data come from stimuli that may pass
/// zero-delay buffers.
fn sampled(buffers: usize, [setup, hold]: [f64; 2], change: f64) -> (Logic, Net) {
    let mut logic = Logic::new();
    let (source, data, out) = (logic.net("source"), logic.net("data"), logic.net("out"));
    logic
        .clock("clock", source, ns(100.), ns(50.), ns(100.))
        .unwrap();
    let steps = [(ns(0.), Level::Low), (ns(change), Level::High)];
    logic.stimulus("data", data, &steps).unwrap();
    let mut clock = source;
    for at in 0..buffers {
        let next = logic.net(&format!("b{at}"));
        logic
            .gate("b", Gate::Buffer, &[clock], next, Delay::NONE)
            .unwrap();
        clock = next;
    }
    let part = FlipFlop {
        clock,
        data,
        reset: None,
        output: out,
        delay: Delay::NONE,
        setup: ns(setup),
        hold: ns(hold),
    };
    logic.flip_flop("ff", part).unwrap();
    (logic, out)
}

#[test]
fn zero_delays_before_a_flip_flop_do_not_matter() {
    for buffers in 0..4 {
        let (logic, out) = sampled(buffers, [0., 0.], 100.);
        let mut run = Simulation::new(logic);
        run.advance(inst(ns(150.))).unwrap();
        assert_eq!(run.level(out), Level::Low, "{buffers}");
        assert!(run.violations().is_empty());
        let (logic, out) = sampled(buffers, [0., 1.], 100.);
        let mut run = Simulation::new(logic);
        run.advance(inst(ns(150.))).unwrap();
        assert_eq!(run.level(out), Level::Unknown, "{buffers}");
        let [found] = run.violations() else { panic!() };
        assert_eq!((found.check, found.missing), (Check::Hold, ns(1.)));
    }
    // The second of two flip-flops takes the level of the first one from before the edge, however
    // late its own clock is within the instant.
    let (mut logic, first) = sampled(0, [0., 0.], 50.);
    let (b, out) = (logic.net("b"), logic.net("second"));
    let source = logic.net("source");
    let c = logic.net("c");
    logic
        .gate("b", Gate::Buffer, &[source], b, Delay::NONE)
        .unwrap();
    logic.gate("c", Gate::Buffer, &[b], c, Delay::NONE).unwrap();
    let part = FlipFlop {
        clock: c,
        data: first,
        reset: None,
        output: out,
        delay: Delay::NONE,
        setup: ns(0.),
        hold: ns(0.),
    };
    logic.flip_flop("second", part).unwrap();
    let mut run = Simulation::new(logic);
    run.advance(inst(ns(150.))).unwrap();
    assert_eq!(
        [first, out].map(|net| run.level(net)),
        [Level::High, Level::Unknown]
    );
    run.advance(inst(ns(250.))).unwrap();
    assert_eq!(run.level(out), Level::High);
}

/// A gate that is for no time at another level neither clocks a flip-flop nor counts as a change.
#[test]
fn pulses_without_length_do_not_act() {
    let mut logic = Logic::new();
    let [a, not, clock, data, good, out, still] =
        ["a", "not", "clock", "data", "good", "out", "still"].map(|name| logic.net(name));
    logic.clock("a", a, ns(10.), ns(5.), ns(9.5)).unwrap();
    logic
        .clock("good", good, ns(100.), ns(50.), ns(20.))
        .unwrap();
    logic
        .gate("not", Gate::Not, &[a], not, Delay::NONE)
        .unwrap();
    logic
        .gate("and", Gate::And, &[a, not], clock, Delay::NONE)
        .unwrap();
    logic
        .gate("xor", Gate::Xor, &[a, not], data, Delay::NONE)
        .unwrap();
    for (name, clock, output) in [("never", clock, still), ("once", good, out)] {
        let part = FlipFlop {
            clock,
            data,
            reset: None,
            output,
            delay: Delay::NONE,
            setup: ns(1.),
            hold: ns(1.),
        };
        logic.flip_flop(name, part).unwrap();
    }
    let mut run = Simulation::new(logic);
    run.advance(inst(ns(60.))).unwrap();
    assert_eq!(
        [out, still].map(|net| run.level(net)),
        [Level::High, Level::Unknown]
    );
    assert!(run.violations().is_empty());
}

#[test]
fn the_last_level_of_an_instant_counts() {
    for watched in [true, false] {
        let mut logic = Logic::new();
        let nets = logic.bus("in", 40);
        for net in &nets {
            logic.input(*net);
        }
        let mut run = Simulation::watching(logic, if watched { &nets } else { &[] });
        let all = |run: &mut Simulation, level, at| {
            run.advance(inst(ns(at))).unwrap();
            for net in &nets {
                run.set(*net, level).unwrap();
            }
            run.advance(inst(ns(at))).unwrap();
        };
        run.advance(inst(ns(0.))).unwrap();
        all(&mut run, Level::High, 0.);
        assert_eq!(run.edges(nets[0], Edge::Rise).count(), 0);
        for level in [Level::Low, Level::High, Level::Low, Level::High] {
            all(&mut run, level, 1.);
        }
        assert!(
            run.wave(nets[3]).eq([(inst(ns(0.)), Level::High)]),
            "{watched}"
        );
        all(&mut run, Level::Low, 2.);
        assert_eq!(run.wave(nets[3]).last(), Some((inst(ns(2.)), Level::Low)));
        all(&mut run, Level::High, 2.);
        all(&mut run, Level::Low, 2.);
        assert_eq!(run.wave(nets[3]).last(), Some((inst(ns(2.)), Level::Low)));
        if watched {
            let last = run.vcd().lines().last().unwrap().to_string();
            assert!(last.starts_with('0'), "{last}");
        }
    }
}

/// After some seconds the times of two ticks are one number, and a run from event to event still
/// goes on.
#[test]
fn late_events_are_reached() {
    for start in [0., 8., 9.5, 3000.] {
        let mut logic = Logic::new();
        let clock = logic.net("clock");
        let period = Time::from_base(333_333_333e-15);
        logic
            .clock("clock", clock, period, period * 0.5, Time::from_base(start))
            .unwrap();
        let mut run = Simulation::new(logic);
        for _ in 0..1000 {
            let next = run.next_event().unwrap();
            run.advance(next).unwrap();
        }
        assert!(run.wave(clock).len() > 900, "{start}");
        for (time, level) in run.wave(clock) {
            assert_eq!(run.level_at(clock, time), level, "{start}");
        }
    }
}

/// Block that sets an output after a time, or calls itself again at once.
struct Odd(usize, Option<f64>);

impl Block for Odd {
    fn react(&mut self, now: Instant, _: &[Level], drive: &mut Drive<'_>) {
        if now.into_time() >= ns(1.) {
            if let Some(after) = self.1 {
                drive.wake(ns(after));
            }
            drive.set(self.0, Level::High, ns(0.));
        }
    }
}

#[test]
fn a_failed_run_stays_failed() {
    for (block, text) in [(Odd(1, None), "output"), (Odd(0, Some(0.)), "odd")] {
        let mut logic = Logic::new();
        let (a, b, out) = (logic.net("a"), logic.net("b"), logic.net("out"));
        logic.clock("a", a, ns(2.), ns(1.), ns(1.)).unwrap();
        logic.block("odd", Box::new(block), &[a], &[out]);
        logic.gate("b", Gate::Buffer, &[a], b, Delay::NONE).unwrap();
        let mut run = Simulation::new(logic);
        let error = run.advance(inst(ns(5.))).unwrap_err();
        assert!(error.to_string().contains(text), "{error}");
        assert_eq!(run.advance(inst(ns(9.))), Err(error));
    }
    let mut run = Simulation::new(Logic::new());
    for bad in [f64::NAN, f64::INFINITY] {
        assert!(
            electra_logic::Instant::new(Time::from_base(bad)).is_err(),
            "{bad}"
        );
    }
    for bad in [5000., -1.] {
        let instant = inst(Time::from_base(bad));
        assert!(
            matches!(run.advance(instant), Err(LogicError::Until(_))),
            "{bad}"
        );
    }
    run.advance(inst(Time::from_base(1e-16))).unwrap();
}

/// A long chain without a loop settles, and many drivers of a net that switch together do so in
/// one round.
#[test]
fn large_circuits_without_delay_settle() {
    let mut logic = Logic::new();
    let nets = logic.bus("n", 30_000);
    logic
        .stimulus("first", nets[0], &[(ns(0.), Level::High)])
        .unwrap();
    for pair in nets.windows(2) {
        logic
            .gate("b", Gate::Buffer, &[pair[0]], pair[1], Delay::NONE)
            .unwrap();
    }
    let (enable, bus, seen) = (logic.net("enable"), logic.net("bus"), logic.net("seen"));
    logic
        .clock("enable", enable, ns(2.), ns(1.), ns(1.))
        .unwrap();
    for _ in 0..30_000 {
        let inputs = [enable, nets[0]];
        logic
            .gate("t", Gate::Tristate, &inputs, bus, Delay::NONE)
            .unwrap();
    }
    logic
        .gate("seen", Gate::Buffer, &[bus], seen, Delay::NONE)
        .unwrap();
    let mut run = Simulation::new(logic);
    run.advance(inst(ns(21.))).unwrap();
    assert_eq!(run.level(nets[29_999]), Level::High);
    assert_eq!(run.level(seen), Level::High);
}

/// A pulse without length in front of a slow gate does not begin its delay again.
#[test]
fn pulses_without_length_do_not_restart_a_delay() {
    let mut logic = Logic::new();
    let [s, a, not, k, x, out] = ["s", "a", "not", "k", "x", "out"].map(|name| logic.net(name));
    for (net, at) in [(s, 10.), (a, 14.)] {
        let steps = [(ns(0.), Level::Low), (ns(at), Level::High)];
        logic.stimulus("s", net, &steps).unwrap();
    }
    logic
        .gate("not", Gate::Not, &[a], not, Delay::NONE)
        .unwrap();
    logic
        .gate("k", Gate::Xor, &[a, not], k, Delay::NONE)
        .unwrap();
    logic.gate("x", Gate::And, &[s, k], x, Delay::NONE).unwrap();
    let delay = Delay::both(ns(5.));
    logic.gate("out", Gate::Buffer, &[x], out, delay).unwrap();
    let mut run = Simulation::new(logic);
    run.advance(inst(ns(30.))).unwrap();
    assert!(run.edges(out, Edge::Rise).eq([inst(ns(15.))]));
}
