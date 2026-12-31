//! Checks beyond the nominal run: shorts, stranded coils, driver margins, ratings and faults.
use electra_circuit::transient::circuit::qualify::{
    Campaign, Check, Closing, CommandLink, Correction, Device, Drift, Fault, GateDriver, Permit,
    Protection, Rating, Refused, Timeline, Transistor, TransistorSpec, Trip, Watch, Window, Wiring,
};
use electra_circuit::transient::circuit::{
    CapacitanceCurve, CircuitError, CircuitState, GROUND, Inductor, Level, Node, Switch,
    SwitchedNetlist,
};
use electra_circuit::transient::{Capacitance, Inductance, Instant, Time};
use electra_circuit::{ElectricCurrent, ElectricPotential, ElectricalImpedance};

fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn amp(i: f64) -> ElectricCurrent {
    ElectricCurrent::from_base(i)
}
fn ohm(r: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(r)
}
fn henry(l: f64) -> Inductance {
    Inductance::from_base(l)
}
fn farad(c: f64) -> Capacitance {
    Capacitance::from_base(c)
}
fn ns(t: f64) -> Time {
    Time::from_base(t * 1e-9)
}
/// Instant in nanoseconds.
fn since(t: f64) -> Instant {
    Instant::new(ns(t)).unwrap()
}

/// Transistor with a constant output capacitance.
fn spec(on: f64, saturation: f64, capacitance: f64) -> TransistorSpec {
    TransistorSpec {
        on: ohm(on),
        saturation: amp(saturation),
        reverse: volt(1.8),
        capacitance: CapacitanceCurve::steps(farad(capacitance), &[]).unwrap(),
    }
}

/// One leg of a converter between +400 V, ground and -400 V with an inductive load.
struct Leg {
    net: SwitchedNetlist,
    names: Vec<(&'static str, Switch)>,
    coil: Inductor,
    out: Node,
}

impl Leg {
    fn new(levels: impl FnOnce(&mut Self, [Node; 3])) -> Self {
        let mut net = SwitchedNetlist::new();
        let [up, down, out, load] = std::array::from_fn(|_| net.node());
        net.voltage(up, GROUND, volt(400.)).unwrap();
        net.voltage(down, GROUND, volt(-400.)).unwrap();
        let coil = net.inductor(out, load, henry(20e-6)).unwrap();
        net.resistor(load, GROUND, ohm(5.)).unwrap();
        let names = Vec::new();
        let mut this = Self {
            net,
            names,
            coil,
            out,
        };
        levels(&mut this, [up, GROUND, down]);
        this
    }
    fn transistor(&mut self, name: &'static str, drain: Node, source: Node) {
        let part = self.net.transistor(drain, source, &spec(0.05, 60., 50e-12));
        self.names.push((name, part.unwrap().channel));
    }
    /// Layout inductance of a level, with its damping resistor.
    fn lead(&mut self, from: Node) -> Node {
        let end = self.net.node();
        self.net.inductor(from, end, henry(5e-9)).unwrap();
        self.net.resistor(from, end, ohm(4.)).unwrap();
        end
    }
    fn switch(&self, name: &str) -> Switch {
        self.names.iter().find(|n| n.0 == name).unwrap().1
    }
    fn shorts(&self) -> Vec<Vec<&'static str>> {
        let name = |s: &Switch| self.names.iter().find(|n| n.1 == *s).unwrap().0;
        let shorts = self.net.shorts(&Wiring::default());
        shorts
            .iter()
            .map(|s| s.closed.iter().map(name).collect())
            .collect()
    }

    /// Matrix converter: a pair with common sources from each level to the output.
    fn matrix() -> Self {
        Self::new(|leg, levels| {
            let names = [["A1", "B1"], ["A2", "B2"], ["A3", "B3"]];
            for (level, [a, b]) in levels.into_iter().zip(names) {
                let middle = leg.net.node();
                let level = leg.lead(level);
                leg.transistor(a, leg.out, middle);
                leg.transistor(b, level, middle);
            }
        })
    }
    /// T-type converter: one transistor to each outer level and a pair to ground.
    fn t_type() -> Self {
        Self::new(|leg, levels| {
            let middle = leg.net.node();
            let [up, ground, down] = levels.map(|level| leg.lead(level));
            leg.transistor("T1", up, leg.out);
            leg.transistor("T4", leg.out, down);
            leg.transistor("T2", leg.out, middle);
            leg.transistor("T3", ground, middle);
        })
    }
    /// Active neutral-point-clamped converter: three half bridges.
    fn clamped() -> Self {
        Self::new(|leg, levels| {
            let [high, low] = std::array::from_fn(|_| leg.net.node());
            let [up, ground, down] = levels.map(|level| leg.lead(level));
            leg.transistor("T1", up, high);
            leg.transistor("T5", high, ground);
            leg.transistor("T6", ground, low);
            leg.transistor("T4", low, down);
            leg.transistor("T2", high, leg.out);
            leg.transistor("T3", leg.out, low);
        })
    }
}

#[test]
fn finds_every_set_that_joins_two_levels() {
    // From the direction in which each off transistor conducts: the rules by which these
    // converters commutate.
    let matrix = vec![vec!["A2", "B1"], vec!["A3", "B1"], vec!["A3", "B2"]];
    let t_type = vec![vec!["T1", "T4"], vec!["T1", "T2"], vec!["T3", "T4"]];
    let clamped = vec![
        vec!["T1", "T5"],
        vec!["T4", "T6"],
        vec!["T1", "T2", "T3"],
        vec!["T2", "T3", "T4"],
    ];
    for (leg, mut wanted) in [
        (Leg::matrix(), matrix),
        (Leg::t_type(), t_type),
        (Leg::clamped(), clamped),
    ] {
        let mut found = leg.shorts();
        for set in found.iter_mut().chain(&mut wanted) {
            set.sort_unstable();
        }
        found.sort();
        wanted.sort();
        assert_eq!(found, wanted);
    }
}

#[test]
fn a_short_has_its_levels_and_the_voltage_less_the_diodes() {
    let leg = Leg::t_type();
    let shorts = leg.net.shorts(&Wiring::default());
    let of = |names: [&str; 2]| {
        let mut pair = names.map(|n| leg.switch(n));
        pair.sort_by_key(|s| leg.names.iter().position(|n| n.1 == *s));
        shorts.iter().find(|s| s.closed == pair).unwrap()
    };
    assert!((of(["T1", "T4"]).voltage.into_base() - 800.).abs() < 1e-9);
    // One transistor of the ground pair conducts in reverse.
    let inner = of(["T1", "T2"]);
    assert!((inner.voltage.into_base() - (400. - 1.8)).abs() < 1e-9);
    assert_eq!(inner.to, GROUND);
}

#[test]
fn an_inductor_counts_as_a_path_only_below_the_limit() {
    let mut net = SwitchedNetlist::new();
    let [bus, a, b] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(12.)).unwrap();
    net.switch(bus, a, ohm(0.1)).unwrap();
    net.inductor(a, b, henry(20e-9)).unwrap();
    net.switch(b, GROUND, ohm(0.1)).unwrap();
    assert!(net.shorts(&Wiring::default()).is_empty());
    let wide = Wiring {
        inductance: henry(20e-9),
        ..Wiring::default()
    };
    assert_eq!(net.shorts(&wide).len(), 1);
}

#[test]
fn diodes_alone_can_join_two_levels() {
    let mut net = SwitchedNetlist::new();
    let [high, low, inner] = std::array::from_fn(|_| net.node());
    net.voltage(high, GROUND, volt(5.)).unwrap();
    net.voltage(low, high, volt(-2.)).unwrap();
    net.diode(high, inner, volt(0.7), ohm(0.1)).unwrap();
    net.diode(inner, low, volt(0.7), ohm(0.1)).unwrap();
    let switch = net.switch(high, GROUND, ohm(0.1)).unwrap();
    let shorts = net.shorts(&Wiring::default());
    assert_eq!(shorts.len(), 1, "{shorts:?}");
    assert!(shorts[0].closed.is_empty());
    assert!((shorts[0].voltage.into_base() - 0.6).abs() < 1e-12);
    // The set of one switch contains the empty one and is not listed again.
    assert!(!shorts.iter().any(|s| s.closed == [switch]));
}

#[test]
fn finds_the_coil_without_a_path_and_its_voltage() {
    let wiring = Wiring::default();
    // Diodes to the outer levels catch the current of a T-type leg with every switch open.
    let leg = Leg::t_type();
    assert!(leg.net.stranded(leg.coil, &[], &wiring).is_empty());
    // Nothing does so in a matrix converter.
    let mut leg = Leg::matrix();
    leg.net.capacitor(leg.out, GROUND, farad(20e-12)).unwrap();
    let ends = leg.net.stranded(leg.coil, &[], &wiring);
    assert!(ends.iter().all(|e| e.node == leg.out));
    let mut ways: Vec<bool> = ends.iter().map(|e| e.into).collect();
    ways.sort_unstable();
    assert_eq!(ways, [false, true]);
    // The three transistors at the output and the added capacitor.
    let into = ends.iter().find(|e| e.into).unwrap();
    assert!((into.capacitance.into_base() - 170e-12).abs() < 1e-24);
    let rise = into.rise(amp(1.8)).into_base();
    assert!((rise - 1.8 * (20e-6_f64 / 170e-12).sqrt()).abs() < 1e-9);
    // One pair closed gives it a path. One transistor of a pair does so in one direction.
    let pair = ["A1", "B1"].map(|n| leg.switch(n));
    assert!(leg.net.stranded(leg.coil, &pair, &wiring).is_empty());
    let left = leg.net.stranded(leg.coil, &pair[..1], &wiring);
    assert_eq!(left.len(), 1, "{left:?}");
    // The current out of the leg into the coil has no path: B1 blocks it.
    assert!(!left[0].into);
    // Clamps to the outer levels end it.
    let net = &mut leg.net;
    let [high, low] = std::array::from_fn(|_| net.node());
    net.voltage(high, GROUND, volt(400.)).unwrap();
    net.voltage(low, GROUND, volt(-400.)).unwrap();
    net.diode(leg.out, high, volt(1.), ohm(3.)).unwrap();
    net.diode(low, leg.out, volt(1.), ohm(3.)).unwrap();
    assert!(net.stranded(leg.coil, &[], &wiring).is_empty());
}

#[test]
fn the_rise_is_that_of_the_solved_circuit() {
    let mut net = SwitchedNetlist::new();
    let [node, end] = std::array::from_fn(|_| net.node());
    let source = net.node();
    net.voltage(source, GROUND, volt(1.)).unwrap();
    let coil = net.inductor(source, node, henry(240e-9)).unwrap();
    let switch = net.switch(node, end, ohm(0.1)).unwrap();
    net.resistor(end, GROUND, ohm(1.)).unwrap();
    net.capacitor(node, GROUND, farad(10e-12)).unwrap();
    let ends = net.stranded(coil, &[], &Wiring::default());
    let one = ends.iter().find(|e| e.node == node && e.into).unwrap();
    let rise = one.rise(amp(2.)).into_base();
    let rating = Rating {
        voltage: volt(100.),
        current: amp(5.),
        spike: Time::default(),
    };
    let device = [net.device("Q", &[switch.into()], rating).unwrap()];
    let circuit = net.prepare::<2>().unwrap();
    let mut state = circuit.rest();
    circuit.set_current(&mut state, coil, amp(2.)).unwrap();
    let mut watch = Watch::new(&device, ns(0.5));
    let mut run = circuit.run(state).unwrap();
    run.advance(&circuit.gates(&[]), ns(5.), |i| watch.add(&i).unwrap())
        .unwrap();
    // About the source voltage of 1 V: 1 + sqrt(rise^2 + 1).
    let top = 1. + rise.hypot(1.);
    assert!((watch.stress()[0].voltage.into_base() / top - 1.).abs() < 1e-5);
    assert!(!watch.stress()[0].within(&rating));
}

fn window(switch: Switch, on: f64, off: f64) -> Window {
    Window {
        switch,
        on: ns(on),
        off: ns(off),
    }
}

/// Bus of 48 V, a half bridge and a filtered load. Gaps of 5 ns.
struct Buck {
    net: SwitchedNetlist,
    swing: Node,
    high: Transistor,
    low: Transistor,
    devices: Vec<Device>,
}
impl Buck {
    fn new() -> Self {
        let mut net = SwitchedNetlist::new();
        let [bus, swing, out] = std::array::from_fn(|_| net.node());
        net.voltage(bus, GROUND, volt(48.)).unwrap();
        let part = spec(0.05, 30., 100e-12);
        let high = net.transistor(bus, swing, &part).unwrap();
        let low = net.transistor(swing, GROUND, &part).unwrap();
        net.inductor(swing, out, henry(2e-6)).unwrap();
        net.capacitor(out, GROUND, farad(2e-6)).unwrap();
        net.resistor(out, GROUND, ohm(6.)).unwrap();
        let rating = Rating {
            voltage: volt(100.),
            current: amp(18.),
            // The channel discharges 200 pF at 30 A.
            spike: ns(1.),
        }
        .share(0.8, 1.);
        let device = |name, part: Transistor| {
            let parts = [part.channel.into(), part.reverse.into()];
            net.device(name, &parts, rating).unwrap()
        };
        let devices = vec![device("high", high), device("low", low)];
        assert!(net.unrated(&devices).is_empty());
        assert_eq!(net.unrated(&devices[..1]).len(), 2);
        Self {
            net,
            swing,
            high,
            low,
            devices,
        }
    }
    fn gates(&self) -> Timeline {
        let windows = [
            window(self.high.channel, 0., 250.),
            window(self.low.channel, 255., 995.),
        ];
        Timeline::periodic(&windows, ns(1000.), 2).unwrap()
    }
    fn start(&self, gates: &Timeline) -> CircuitState<3> {
        let circuit = self.net.clone().prepare::<3>().unwrap();
        let steps: Vec<_> = gates
            .steps()
            .iter()
            .map(|(closed, time)| (circuit.gates(closed), *time))
            .collect();
        let orbit = circuit.periodic(&steps, circuit.rest()).unwrap();
        orbit.intervals()[0].start
    }
}

#[test]
fn driver_errors_are_held_against_the_gaps() {
    let buck = Buck::new();
    let gates = buck.gates();
    let shorts = buck.net.shorts(&Wiring::default());
    assert_eq!(shorts.len(), 1);
    let driver = |mismatch: f64, pulse: f64| GateDriver {
        mismatch: ns(mismatch),
        pulse: ns(pulse),
    };
    assert!(gates.tight(&shorts, &driver(4.9, 1.)).is_empty());
    let tight = gates.tight(&shorts, &driver(5.1, 1.));
    assert_eq!(tight.len(), 1);
    assert!((tight[0].gap.into_base() - 5e-9).abs() < 1e-18);
    // A timer with steps of 4 ns moves the edges at 255 and 995 ns to 256 and 996 ns.
    let coarse = gates.rounded(ns(4.)).unwrap();
    let tight = coarse.tight(&shorts, &driver(5., 1.));
    assert!((tight[0].gap.into_base() - 4e-9).abs() < 1e-18);
    // The pauses of the low side are 260 ns long.
    assert!(gates.brief(&driver(5., 200.)).is_empty());
    let brief = gates.brief(&driver(5., 256.));
    let mut kinds: Vec<bool> = brief.iter().map(|b| b.1).collect();
    kinds.sort_unstable();
    assert_eq!(kinds, [false, true], "{brief:?}");
}

#[test]
fn an_overlap_has_a_negative_gap_and_windows_reach_across_the_period() {
    let mut net = SwitchedNetlist::new();
    let node = net.node();
    let [a, b, c] = std::array::from_fn(|_| net.switch(node, GROUND, ohm(1.)).unwrap());
    let period = ns(100.);
    let gates = Timeline::periodic(
        &[
            window(a, -10., 20.),
            window(b, 15., 60.),
            window(c, 60., 87.),
        ],
        period,
        3,
    )
    .unwrap();
    let gap = |set: &[Switch]| gates.gap(set).unwrap().0.into_base() * 1e9;
    assert!((gap(&[a, b]) + 5.).abs() < 1e-9);
    assert!(gap(&[b, c]).abs() < 1e-9);
    // From 87 to 90 ns across the end of the period.
    assert!((gap(&[c, a]) - 3.).abs() < 1e-9);
    // From the end of c at 87 ns to the start of b at 115 ns, while a is on.
    assert!((gap(&[a, b, c]) - 28.).abs() < 1e-9);
    assert_eq!(gates.closed(ns(0.)), [a]);
    assert_eq!(gates.closed(ns(195.)), [a]);
    assert_eq!(gates.edges().len(), 3 * 6);
    let steps = gates.steps();
    let total = steps.iter().fold(Time::default(), |sum, s| sum + s.1);
    assert!((total.into_base() - 100e-9).abs() < 1e-20);
    assert!(steps.iter().any(|s| s.0 == [a, b]));
    // Windows that meet, are empty or too long.
    for bad in [
        vec![window(a, 0., 0.)],
        vec![window(a, 0., 10.), window(a, 10., 20.)],
        vec![window(a, 0., 10.), window(a, 90., 101.)],
        vec![window(a, 0., 120.)],
    ] {
        assert!(Timeline::periodic(&bad, period, 1).is_err(), "{bad:?}");
    }
}

#[test]
fn single_faults_show_what_the_nominal_run_does_not() {
    let buck = Buck::new();
    let gates = buck.gates();
    let start = buck.start(&gates);
    let campaign = Campaign {
        net: &buck.net,
        gates: &gates,
        devices: &buck.devices,
        protection: Protection::default(),
        step: ns(1.),
        length: ns(1500.),
    };
    let reference = campaign.run(start, [Fault::None]).unwrap();
    assert!(reference.beyond(&buck.devices).is_empty(), "{reference:?}");
    let edges = gates.edges();
    let edge = |switch: Switch, on: bool| {
        let same = |e: &electra_circuit::transient::circuit::qualify::Edge| {
            e.switch == switch && e.on == on
        };
        edges.iter().position(same).unwrap()
    };
    // The low side turns on 7 ns early, 2 ns into the pulse of the high side: both saturate.
    let early = Fault::Shift {
        edge: edge(buck.low.channel, true),
        by: ns(-7.),
    };
    // Within the dead time nothing happens but a different current path.
    let slight = Fault::Shift {
        edge: edge(buck.low.channel, true),
        by: ns(-4.),
    };
    let report = campaign.run(start, [slight, early.clone()]).unwrap();
    assert_eq!(report.beyond(&buck.devices), [(1, 0), (1, 1)]);
    let through = report.cases[1].stress[0];
    assert!((through.current.into_base() - 30.).abs() < 1e-6);
    // Above the rating of 18 A for the 2 ns of the overlap, and for the time in which the
    // low side then discharges the node.
    assert!(
        (1.9e-9..12e-9).contains(&through.over.into_base()),
        "{through:?}"
    );
    // An interlock keeps the pair apart.
    let pairs: Vec<Vec<Switch>> = buck
        .net
        .shorts(&Wiring::default())
        .into_iter()
        .map(|s| s.closed)
        .collect();
    let guarded = Campaign {
        protection: Protection {
            interlock: &pairs,
            dead: ns(2.),
            ..Protection::default()
        },
        ..campaign
    };
    let faults = guarded.single_faults([ns(0.), ns(1000.)], &[ns(-7.), ns(7.)]);
    // Four edges with two shifts, and four faults for each of the two pulses.
    assert_eq!(faults.len(), 4 * 2 + 2 * 4);
    // Those after the end of a shorter run are left out, so that it takes the whole list.
    let short = Campaign {
        length: ns(1100.),
        ..guarded
    };
    let list = short.single_faults([ns(0.), ns(2000.)], &[ns(3.)]);
    assert!(short.run(start, list).is_ok());
    let report = guarded.run(start, faults).unwrap();
    for (case, _) in report.beyond(&buck.devices) {
        // A failed transistor shows nothing at its gate, so the interlock does not help, and a
        // high side that stays on charges the output without end.
        let fault = &report.cases[case].fault;
        let expected = matches!(fault, Fault::Shorted { .. })
            || matches!(fault, Fault::Stuck { switch, on: true, .. } if *switch == buck.high.channel);
        assert!(expected, "{fault:?}");
    }
    let shorted = |c: &&electra_circuit::transient::circuit::qualify::Case| {
        c.fault
            == Fault::Shorted {
                switch: buck.low.channel,
                from: since(255.),
            }
    };
    let bad = report.cases.iter().find(shorted).unwrap();
    // The high side feeds the short circuit at its saturation for the whole second pulse.
    assert!((bad.stress[0].over.into_base() / 250e-9 - 1.).abs() < 0.02);
    assert!(bad.stopped.is_none());
    let worst = report.worst();
    assert_eq!(worst.len(), 2);
    let most = report.cases.iter().map(|c| c.stress[1].voltage);
    let largest = report.cases[worst[1].voltage].stress[1].voltage;
    assert!(most.into_iter().all(|v| v <= largest));
}

#[test]
fn a_check_ends_the_fault_after_its_delay() {
    let buck = Buck::new();
    let gates = buck.gates();
    let start = buck.start(&gates);
    // The swing node has to be up 12 ns after the high side turns on.
    let look = |t: f64| Check {
        from: since(t + 12.),
        until: since(t + 12.),
        level: Level::Voltage(buck.swing, GROUND, volt(40.)),
        above: true,
    };
    let checks = [look(0.), look(1000.)];
    let stop = |trip: Trip<'_>| {
        assert_eq!(trip.check, Some(1));
        assert!(trip.closed.contains(&buck.high.channel));
        vec![(Time::default(), Vec::new())]
    };
    let campaign = Campaign {
        net: &buck.net,
        gates: &gates,
        devices: &buck.devices,
        protection: Protection {
            checks: &checks,
            delay: ns(15.),
            stop: Some(&stop),
            ..Protection::default()
        },
        step: ns(0.5),
        length: ns(1500.),
    };
    let fault = Fault::Shorted {
        switch: buck.low.channel,
        from: since(255.),
    };
    let report = campaign.run(start, [Fault::None, fault]).unwrap();
    assert_eq!(report.cases[0].check, None);
    let case = &report.cases[1];
    assert_eq!(case.check, Some(1));
    assert!((case.stopped.unwrap().into_time().into_base() - 1027e-9).abs() < 1e-15);
    // 12 ns to the check and 15 ns to the gate.
    assert!((case.stress[0].over.into_base() - 27e-9).abs() < 1.1e-9);

    // A driver that turns the high side on only with the node above 40 V refuses every pulse of
    // this hard-switched converter. The low side does not depend on it.
    let permits = [Permit {
        switch: buck.high.channel,
        level: Level::Voltage(buck.swing, GROUND, volt(40.)),
        above: true,
    }];
    let refused = Campaign {
        protection: Protection {
            permits: &permits,
            ..Protection::default()
        },
        ..campaign
    };
    let report = refused.run(start, [Fault::None]).unwrap();
    let heat = |r: &electra_circuit::transient::circuit::qualify::Report, k: usize| {
        r.cases[0].stress[k].heat.into_base()
    };
    // The first pulse starts at time zero, before which nothing is known, and passes.
    let whole = campaign.run(start, [Fault::None]).unwrap();
    assert!(heat(&report, 0) < 0.7 * heat(&whole, 0));
    assert!(heat(&report, 1) > 0.);
}

#[test]
fn a_stop_leaves_the_coil_to_the_reverse_conduction() {
    let buck = Buck::new();
    let gates = buck.gates();
    let start = buck.start(&gates);
    let campaign = Campaign {
        net: &buck.net,
        gates: &gates,
        devices: &buck.devices,
        protection: Protection::default(),
        step: ns(1.),
        length: ns(2000.),
    };
    let stops = campaign.stops([since(0.), since(1000.)], 20);
    let report = campaign.run(start, stops).unwrap();
    assert_eq!(report.cases.len(), 20);
    assert!(report.beyond(&buck.devices).is_empty());
    for (k, case) in report.cases.iter().enumerate() {
        assert!((case.stopped.unwrap().into_time().into_base() - k as f64 * 50e-9).abs() < 1e-15);
        assert_eq!(case.error, None);
    }
    // Without any capacitance and reverse path the current is interrupted, and the case says so.
    let mut net = SwitchedNetlist::new();
    let [bus, swing] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(10.)).unwrap();
    let switch = net.switch(bus, swing, ohm(1.)).unwrap();
    net.inductor(swing, GROUND, henry(1e-6)).unwrap();
    let gates = Timeline::new(&[window(switch, 0., 500.)]).unwrap();
    let bare = Campaign {
        net: &net,
        gates: &gates,
        devices: &[],
        protection: Protection::default(),
        step: ns(1.),
        length: ns(400.),
    };
    let zero = net.clone().prepare::<1>().unwrap().rest();
    let report = bare.run(zero, [Fault::None, Fault::Stop { at: since(100.) }]);
    let report = report.unwrap();
    assert_eq!(report.cases[0].error, None);
    assert_eq!(
        report.cases[1].error,
        Some(CircuitError::InterruptedCurrent)
    );
}

#[test]
fn shifted_and_delayed_edges_keep_whole_pulses() {
    // Two pulses of a switch into a resistor: heat counts the time on.
    let mut net = SwitchedNetlist::new();
    let [bus, load] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(10.)).unwrap();
    let switch = net.switch(bus, load, ohm(1.)).unwrap();
    let resistor = net.resistor(load, GROUND, ohm(9.)).unwrap();
    // One state, as a circuit needs.
    let cap = net.capacitor(bus, load, farad(1e-15)).unwrap();
    let rating = Rating {
        voltage: volt(20.),
        current: amp(2.),
        spike: Time::default(),
    };
    let devices = [net.device("R", &[resistor.into()], rating).unwrap()];
    let gates = Timeline::new(&[window(switch, 10., 20.), window(switch, 50., 80.)]).unwrap();
    let campaign = Campaign {
        net: &net,
        gates: &gates,
        devices: &devices,
        protection: Protection::default(),
        step: ns(1.),
        length: ns(100.),
    };
    let late = |by: f64| Fault::Delays(vec![(switch, ns(by))]);
    let shift = |edge, by: f64| Fault::Shift { edge, by: ns(by) };
    let faults = [
        (Fault::None, 40.),
        (late(5.), 40.),
        (shift(1, 5.), 45.),
        (shift(1, -12.), 30.),
        (shift(0, 12.), 30.),
        (Fault::Lost { edge: 2 }, 10.),
        (
            Fault::Stuck {
                switch,
                on: true,
                from: since(10.),
            },
            90.,
        ),
        (
            Fault::Stuck {
                switch,
                on: false,
                from: since(50.),
            },
            10.,
        ),
        (
            Fault::Shorted {
                switch,
                from: since(60.),
            },
            60.,
        ),
        (Fault::Stop { at: since(60.) }, 20.),
    ];
    let list = faults.iter().map(|f| f.0.clone());
    let start = net
        .clone()
        .prepare::<1>()
        .unwrap()
        .state(&[(cap, volt(10.))], &[])
        .unwrap();
    let report = campaign.run(start, list).unwrap();
    for ((fault, on), case) in faults.iter().zip(&report.cases) {
        // 1 A through 9 ohm, or a little more beside the short circuit.
        let time = case.stress[0].heat.into_base() / 9. * 1e9;
        let slack = if matches!(fault, Fault::Shorted { .. }) {
            0.12
        } else {
            1e-3
        };
        assert!(
            (time / on - 1.).abs() < slack,
            "{fault:?}: {time} for {on} ns"
        );
    }
}

#[test]
fn a_supply_without_a_tie_to_the_reference_has_its_own_shorts() {
    // Cell of a cascaded bridge: 400 V that only a bleed resistor ties to ground.
    let mut net = SwitchedNetlist::new();
    let [p, n, middle] = std::array::from_fn(|_| net.node());
    net.voltage(p, n, volt(400.)).unwrap();
    net.resistor(n, GROUND, ohm(1e6)).unwrap();
    let high = net.switch(p, middle, ohm(0.1)).unwrap();
    let low = net.switch(middle, n, ohm(0.1)).unwrap();
    let shorts = net.shorts(&Wiring::default());
    assert_eq!(shorts.len(), 1, "{shorts:?}");
    assert_eq!(shorts[0].closed, [high, low]);
    assert!((shorts[0].voltage.into_base() - 400.).abs() < 1e-9);

    // A path through another supply counts its voltage: 48 V less 5 V.
    let mut net = SwitchedNetlist::new();
    let [bus, x, y] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    net.voltage(x, y, volt(5.)).unwrap();
    let first = net.switch(bus, x, ohm(0.1)).unwrap();
    let second = net.switch(y, GROUND, ohm(0.1)).unwrap();
    let coil = net.inductor(bus, x, henry(1e-6)).unwrap();
    let shorts = net.shorts(&Wiring::default());
    assert_eq!(shorts.len(), 1, "{shorts:?}");
    assert_eq!(shorts[0].closed, [first, second]);
    assert!((shorts[0].voltage.into_base() - 43.).abs() < 1e-9);
    // A coil finds its path through it as well.
    let wiring = Wiring::default();
    assert!(net.stranded(coil, &[second], &wiring).is_empty());
    assert_eq!(net.stranded(coil, &[], &wiring).len(), 2);

    // Equal levels within rounding are no short.
    let mut net = SwitchedNetlist::new();
    let [a, b, c] = std::array::from_fn(|_| net.node());
    net.voltage(a, GROUND, volt(1.1)).unwrap();
    net.voltage(b, a, volt(2.2)).unwrap();
    net.voltage(c, GROUND, volt(3.3)).unwrap();
    net.switch(b, c, ohm(0.1)).unwrap();
    assert!(net.shorts(&Wiring::default()).is_empty());
}

#[test]
fn a_switch_that_is_always_on_has_no_edge() {
    let mut net = SwitchedNetlist::new();
    let [bus, load] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(10.)).unwrap();
    let switch = net.switch(bus, load, ohm(1.)).unwrap();
    let resistor = net.resistor(load, GROUND, ohm(9.)).unwrap();
    let cap = net.capacitor(bus, load, farad(1e-15)).unwrap();
    let rating = Rating {
        voltage: volt(20.),
        current: amp(2.),
        spike: Time::default(),
    };
    let devices = [net.device("R", &[resistor.into()], rating).unwrap()];
    let start = net
        .clone()
        .prepare::<1>()
        .unwrap()
        .state(&[(cap, volt(1.))], &[])
        .unwrap();
    for (from, length) in [(0., 1000.), (-10., 370.), (250., 250.)] {
        let whole = [window(switch, from, from + length)];
        let gates = Timeline::periodic(&whole, ns(length), 10).unwrap();
        assert!(gates.edges().is_empty());
        let campaign = Campaign {
            net: &net,
            gates: &gates,
            devices: &devices,
            protection: Protection::default(),
            step: ns(100.),
            length: ns(10. * length),
        };
        let report = campaign.run(start, [Fault::None]).unwrap();
        let time = report.cases[0].stress[0].heat.into_base() / 9. * 1e9;
        assert!((time / (10. * length) - 1.).abs() < 1e-6, "{time}");
    }
}

#[test]
fn windows_periods_away_count_as_those_of_the_first() {
    let mut net = SwitchedNetlist::new();
    let node = net.node();
    let [a, b] = std::array::from_fn(|_| net.switch(node, GROUND, ohm(1.)).unwrap());
    let gates = |shift: f64| {
        let windows = [window(a, 50. + shift, 90. + shift), window(b, 80., 95.)];
        Timeline::periodic(&windows, ns(100.), 3).unwrap()
    };
    let near = gates(0.);
    for shift in [-300., 200.] {
        let far = gates(shift);
        let [x, y] = [&near, &far].map(|g| g.gap(&[a, b]).unwrap().0.into_base());
        assert!((x + 10e-9).abs() < 1e-18 && (x - y).abs() < 1e-18);
        assert_eq!(far.edges().len(), near.edges().len());
        assert_eq!(far.closed(ns(60.)), [a]);
    }
}

#[test]
fn an_edge_past_its_neighbor_joins_two_pulses() {
    let mut net = SwitchedNetlist::new();
    let [bus, load] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(10.)).unwrap();
    let switch = net.switch(bus, load, ohm(1.)).unwrap();
    let resistor = net.resistor(load, GROUND, ohm(9.)).unwrap();
    let cap = net.capacitor(bus, load, farad(1e-15)).unwrap();
    let rating = Rating {
        voltage: volt(20.),
        current: amp(2.),
        spike: Time::default(),
    };
    let devices = [net.device("R", &[resistor.into()], rating).unwrap()];
    let gates = Timeline::new(&[window(switch, 10., 20.), window(switch, 24., 80.)]).unwrap();
    let campaign = Campaign {
        net: &net,
        gates: &gates,
        devices: &devices,
        protection: Protection::default(),
        step: ns(10.),
        length: ns(100.),
    };
    let shift = |edge, by: f64| Fault::Shift { edge, by: ns(by) };
    let faults = [shift(2, -7.), shift(1, 7.), shift(2, -3.), shift(1, 3.)];
    let start = net
        .clone()
        .prepare::<1>()
        .unwrap()
        .state(&[(cap, volt(10.))], &[])
        .unwrap();
    let report = campaign.run(start, faults).unwrap();
    for (case, on) in report.cases.iter().zip([70., 70., 69., 69.]) {
        let time = case.stress[0].heat.into_base() / 9. * 1e9;
        assert!((time / on - 1.).abs() < 1e-3, "{time} for {on} ns");
    }
}

#[test]
fn a_peak_that_decays_within_the_first_step_is_seen() {
    let mut net = SwitchedNetlist::new();
    let nodes: [Node; 4] = std::array::from_fn(|_| net.node());
    net.voltage(nodes[0], GROUND, volt(400.)).unwrap();
    let mut last = None;
    for pair in nodes.windows(2) {
        last = Some(net.switch(pair[0], pair[1], ohm(0.05)).unwrap());
        net.capacitor(pair[1], GROUND, farad(100e-12)).unwrap();
    }
    let rating = Rating {
        voltage: volt(500.),
        current: amp(100.),
        spike: Time::default(),
    };
    let device = [net.device("last", &[last.unwrap().into()], rating).unwrap()];
    let closed: Vec<Switch> = (0..3)
        .map(|k| match net.unrated(&[])[k] {
            electra_circuit::transient::circuit::Element::Switch(s) => s,
            _ => unreachable!(),
        })
        .collect();
    let circuit = net.prepare::<3>().unwrap();
    let peak = |step: f64| {
        let mut watch = Watch::new(&device, ns(step));
        let mut run = circuit.run(circuit.rest()).unwrap();
        let gates = circuit.gates(&closed);
        run.advance(&gates, ns(20.), |i| watch.add(&i).unwrap())
            .unwrap();
        watch.stress()[0]
    };
    let fine = peak(0.001);
    for step in [1., 5., 20.] {
        let coarse = peak(step);
        assert!((coarse.current / fine.current).into_base() - 1. < 1e-3);
        assert!((fine.current / coarse.current).into_base() - 1. < 1e-3);
        assert!((coarse.over / fine.over).into_base() - 1. < 1e-3, "{step}");
        assert!((fine.over / coarse.over).into_base() - 1. < 1e-3, "{step}");
    }
}

#[test]
fn the_time_above_a_limit_does_not_depend_on_the_step() {
    // 1 uH and 100 pF from 100 V: 1 A at 15.9 MHz.
    let mut net = SwitchedNetlist::new();
    let [node, end] = std::array::from_fn(|_| net.node());
    let coil = net.inductor(node, GROUND, henry(1e-6)).unwrap();
    let c_node = net.capacitor(node, GROUND, farad(100e-12)).unwrap();
    net.capacitor(end, GROUND, farad(1e-12)).unwrap();
    for (limit, share) in [(0.5, 2. / 3.), (0.9995, 0.020_132)] {
        let rating = |spike| Rating {
            voltage: volt(200.),
            current: amp(limit),
            spike,
        };
        let part = [net
            .device("L", &[coil.into()], rating(Time::default()))
            .unwrap()];
        let circuit = net.clone().prepare::<3>().unwrap();
        let start = circuit.state(&[(c_node, volt(100.))], &[]).unwrap();
        for step in [3., 11., 30.] {
            let mut watch = Watch::new(&part, ns(step));
            let mut run = circuit.run(start).unwrap();
            let period = std::f64::consts::TAU * 10.;
            run.advance(&circuit.gates(&[]), ns(period), |i| watch.add(&i).unwrap())
                .unwrap();
            let stress = watch.stress()[0];
            let time = stress.over.into_base() * 1e9 / period;
            assert!((time / share - 1.).abs() < 0.02, "{limit} {step}: {time}");
            assert!(!stress.within(&rating(Time::default())));
            assert!(stress.within(&rating(ns(60.))));
        }
    }
}

#[test]
fn a_campaign_refuses_what_it_cannot_decide() {
    fn shared<T: Sync>(_: &T) {}
    let buck = Buck::new();
    let gates = buck.gates();
    let start = buck.start(&gates);
    let campaign = Campaign {
        net: &buck.net,
        gates: &gates,
        devices: &buck.devices,
        protection: Protection::default(),
        step: ns(1.),
        length: ns(500.),
    };
    shared(&campaign);
    let check = |from: f64, until: f64| Check {
        from: since(from),
        until: since(until),
        level: Level::Voltage(buck.swing, GROUND, volt(1.)),
        above: true,
    };
    for bad in [check(0., 0.), check(400., 600.), check(20., 10.)] {
        let checks = [bad];
        let protection = Protection {
            checks: &checks,
            ..Protection::default()
        };
        let campaign = Campaign {
            protection,
            ..campaign
        };
        let report = campaign.run(start, [Fault::None]);
        assert!(report.is_err(), "{bad:?}");
    }
    // A switch of a larger netlist.
    let mut other = buck.net.clone();
    let far = other.switch(buck.swing, GROUND, ohm(1.)).unwrap();
    let locks = [vec![buck.high.channel, far]];
    let protection = Protection {
        interlock: &locks,
        ..Protection::default()
    };
    let campaign = Campaign {
        protection,
        ..campaign
    };
    let report = campaign.run(start, [Fault::None]);
    assert_eq!(report, Err(CircuitError::Connection));
}

#[test]
fn many_isolated_cells_in_series_take_no_time() {
    // Full bridges with a supply of their own each, one after the other from ground.
    let mut net = SwitchedNetlist::new();
    let mut last = GROUND;
    let cells = 24;
    let part = spec(0.05, 60., 50e-12);
    for _ in 0..cells {
        let [p, n, next] = std::array::from_fn(|_| net.node());
        net.voltage(p, n, volt(48.)).unwrap();
        for node in [last, next] {
            net.transistor(p, node, &part).unwrap();
            net.transistor(node, n, &part).unwrap();
        }
        last = next;
    }
    let load = net.node();
    net.inductor(last, load, henry(100e-6)).unwrap();
    net.resistor(load, GROUND, ohm(10.)).unwrap();
    let start = std::time::Instant::now();
    let shorts = net.shorts(&Wiring::default());
    assert!(start.elapsed().as_secs_f64() < 5.);
    // The two half bridges of each cell.
    assert_eq!(shorts.len(), 2 * cells);
    assert!(shorts.iter().all(|s| s.closed.len() == 2));
    assert!(
        shorts
            .iter()
            .all(|s| (s.voltage.into_base() - 48.).abs() < 1e-9)
    );
}

#[test]
fn windows_that_touch_within_rounding_are_refused() {
    let mut net = SwitchedNetlist::new();
    let node = net.node();
    let switch = net.switch(node, GROUND, ohm(1.)).unwrap();
    for b in 1..99 {
        let b = f64::from(b);
        let touching = [window(switch, 0., b), window(switch, b - 100., -0.5)];
        assert!(Timeline::periodic(&touching, ns(100.), 3).is_err(), "{b}");
    }
    // A switch that is always on stays so on the grid of a timer.
    for (on, period) in [(0.6, 1000.6), (0.3, 1000.3)] {
        let whole = [window(switch, on, on + period)];
        let gates = Timeline::periodic(&whole, ns(period), 3).unwrap();
        assert!(gates.rounded(ns(1.)).unwrap().edges().is_empty());
    }
}

#[test]
fn a_short_pause_late_in_a_long_run_counts() {
    let mut net = SwitchedNetlist::new();
    let node = net.node();
    let switch = net.switch(node, GROUND, ohm(1.)).unwrap();
    let driver = |pulse| GateDriver {
        mismatch: ns(0.),
        pulse: ns(pulse),
    };
    for start in [0., 1e9, 1e10, 1e11] {
        let pair = [
            window(switch, start, start + 100.),
            window(switch, start + 105., start + 200.),
        ];
        let gates = Timeline::new(&pair).unwrap();
        assert_eq!(gates.edges().len(), 4, "{start}");
        assert_eq!(gates.brief(&driver(6.)).len(), 1, "{start}");
        assert!(gates.brief(&driver(4.)).is_empty(), "{start}");
    }
    // Sums that differ only in the last digits leave no pause at any time.
    for start in [0., 1e9, 1e10] {
        let meet = [
            window(switch, start, start + 0.1 + 0.2),
            window(switch, start + 0.3, start + 1.),
        ];
        assert!(Timeline::new(&meet).is_err(), "{start}");
    }
}

/// An error of the driver, with exact parts.
fn drift(edge: f64) -> Drift {
    Drift {
        edge: ns(edge),
        ring: 0.,
    }
}

/// Supply of 48 V, a switch, and a coil to an output of 12 V. The diode has just stopped, so
/// the node rings about the output: `12 V (1 - cos wt)`.
fn ringing_node() -> (SwitchedNetlist, Switch, f64) {
    let mut net = SwitchedNetlist::new();
    let [bus, node, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    net.voltage(out, GROUND, volt(12.)).unwrap();
    let switch = net.switch(bus, node, ohm(0.1)).unwrap();
    net.inductor(node, out, henry(10e-6)).unwrap();
    net.capacitor(node, GROUND, farad(100e-12)).unwrap();
    let period = std::f64::consts::TAU * (10e-6_f64 * 100e-12).sqrt() * 1e9;
    (net, switch, period)
}

#[test]
fn the_voltage_at_a_closing_follows_the_ring_of_the_node() {
    let (net, switch, period) = ringing_node();
    let circuit = net.prepare::<2>().unwrap();
    for turn in [2., 2.1, 2.25, 2.4, 2.5, 2.75] {
        for part in [0.02, 0.125, 0.3] {
            let on = turn * period;
            let gates = Timeline::new(&[window(switch, on, on + 2. * period)]).unwrap();
            let span = drift(part * period);
            let list = circuit.closings(&gates, circuit.rest(), span).unwrap();
            let [only] = list[..] else { panic!("{list:?}") };
            assert_eq!(only.switch, switch);
            assert!((only.at.into_base() * 1e9 - on).abs() < 1e-6);
            // 48 V less the node, sampled finely over the span.
            let wanted = |t: f64| 36. + 12. * (std::f64::consts::TAU * t).cos();
            let near = (0..=4000).map(|k| wanted(turn + part * (f64::from(k) / 2000. - 1.)));
            let [low, high] = near.fold([f64::MAX, 0.], |[a, b], v| [v.min(a), v.max(b)]);
            let got = [only.range[0], only.voltage, only.range[1]].map(|v| v.into_base());
            for (got, wanted) in got.into_iter().zip([low, wanted(turn), high]) {
                assert!((got - wanted).abs() < 2e-3, "{turn} {part}: {got} {wanted}");
            }
            let change = (wanted(turn) - low).max(high - wanted(turn));
            assert!((only.change().into_base() - change).abs() < 4e-3);
        }
    }
}

#[test]
fn a_node_that_rests_gives_the_same_voltage_at_any_time() {
    let mut net = SwitchedNetlist::new();
    let [bus, node] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    let high = net.switch(bus, node, ohm(0.1)).unwrap();
    let low = net.switch(node, GROUND, ohm(0.1)).unwrap();
    net.capacitor(node, GROUND, farad(100e-12)).unwrap();
    // The first window begins at zero, so its past lies in the period before.
    let windows = [window(high, 0., 100.), window(low, 110., 390.)];
    let gates = Timeline::periodic(&windows, ns(400.), 3).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let list = circuit.closings(&gates, circuit.rest(), drift(5.)).unwrap();
    let pairs: Vec<_> = list.iter().map(|c| (c.switch, c.at)).collect();
    assert_eq!(pairs, [(high, ns(0.)), (low, ns(110.))]);
    for closing in &list {
        assert!((closing.voltage.into_base() - 48.).abs() < 1e-9);
        assert!(closing.change().into_base() < 1e-9);
    }
    // Within 15 ns before its edge the low side was still held by the other one.
    let list = circuit
        .closings(&gates, circuit.rest(), drift(15.))
        .unwrap();
    assert!(list[1].change().into_base() < 1e-6);
}

#[test]
fn the_start_of_the_period_does_not_change_a_closing() {
    let (net, switch, period) = ringing_node();
    let mut damped = net.clone();
    // Losses bring every start to the same steady state.
    let [bus, node] = net.nodes_of(switch).unwrap();
    damped.resistor(bus, node, ohm(2e3)).unwrap();
    let circuit = damped.prepare::<2>().unwrap();
    let length = 4.3 * period;
    let run = |offset: f64| {
        let windows = [window(switch, offset, offset + 30.)];
        let gates = Timeline::periodic(&windows, ns(length), 1).unwrap();
        let mut state = circuit.rest();
        for _ in 0..60 {
            for (closed, duration) in gates.steps() {
                let pattern = circuit.gates(&closed);
                state = circuit.advance(&pattern, state, duration).unwrap();
            }
        }
        let list = circuit.closings(&gates, state, drift(8.)).unwrap();
        assert_eq!(list.len(), 1);
        [list[0].range[0], list[0].voltage, list[0].range[1]].map(|v| v.into_base())
    };
    let first = run(0.);
    assert!(first[2] - first[0] > 1., "{first:?}");
    for offset in [3., 200., length - 20., length - 4.] {
        for (a, b) in run(offset).into_iter().zip(first) {
            assert!((a - b).abs() < 1e-3, "{offset}: {a} {b}");
        }
    }
}

#[test]
fn a_closing_that_a_coil_waits_for_has_no_limit() {
    let mut net = SwitchedNetlist::new();
    let [top, node] = std::array::from_fn(|_| net.node());
    net.voltage(top, GROUND, volt(10.)).unwrap();
    let coil = net.inductor(top, node, henry(1e-6)).unwrap();
    let first = net.switch(node, GROUND, ohm(0.1)).unwrap();
    let next = net.switch(node, GROUND, ohm(0.1)).unwrap();
    let windows = [window(first, -1., 50.), window(next, 50., 100.)];
    let gates = Timeline::new(&windows).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let mut start = circuit.rest();
    circuit.set_current(&mut start, coil, amp(1.)).unwrap();
    let list = circuit.closings(&gates, start, drift(5.)).unwrap();
    // The other switch holds the voltage until the edge, and nothing does after it.
    assert_eq!(list.len(), 1);
    assert_eq!(list[0].switch, next);
    assert!(list[0].voltage.into_base() < 0.2);
    assert!(list[0].range[1].into_base().is_infinite());
    assert!(circuit.closings(&gates, start, drift(0.)).is_err());
}

/// Synchronous step-down legs of 48 V with a light load, each with its high side on from its
/// own instant. The low side stops the coil at zero current, and the node then rings until the
/// next period of 4 us.
struct LightLoad {
    net: SwitchedNetlist,
    gates: Timeline,
    legs: Vec<[Switch; 2]>,
}
fn light_load(starts: &[f64]) -> LightLoad {
    let mut net = SwitchedNetlist::new();
    let [bus, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    net.voltage(out, GROUND, volt(12.)).unwrap();
    let part = spec(0.02, 60., 100e-12);
    let mut windows = Vec::new();
    let mut legs = Vec::new();
    for &start in starts {
        let node = net.node();
        let high = net.transistor(bus, node, &part).unwrap().channel;
        let low = net.transistor(node, GROUND, &part).unwrap().channel;
        net.inductor(node, out, henry(2.2e-6)).unwrap();
        windows.push(window(high, start, start + 150.));
        windows.push(window(low, start + 162., start + 592.));
        legs.push([high, low]);
    }
    let gates = Timeline::periodic(&windows, ns(4000.), 1).unwrap();
    LightLoad { net, gates, legs }
}
/// Closings of the high and the low side of each leg in the steady state, for an error of 3 ns of
/// the driver and of a tenth of the inductance.
fn light_load_closings<const STATES: usize>(starts: &[f64]) -> Vec<[Closing; 2]> {
    let LightLoad { net, gates, legs } = light_load(starts);
    let circuit = net.prepare::<STATES>().unwrap();
    let mut state = circuit.rest();
    for _ in 0..40 {
        for (closed, duration) in gates.steps() {
            let pattern = circuit.gates(&closed);
            state = circuit.advance(&pattern, state, duration).unwrap();
        }
    }
    let drift = Drift {
        edge: ns(3.),
        ring: 0.05,
    };
    let list = circuit.closings(&gates, state, drift).unwrap();
    let of = |switch| *list.iter().find(|c| c.switch == switch).unwrap();
    legs.iter().map(|pair| pair.map(of)).collect()
}

#[test]
fn a_ring_drifts_with_its_age_and_a_dead_time_does_not() {
    // Neither the place of the leg within the period nor the edges of another leg change the age
    // of a ring.
    let mut legs = Vec::new();
    for start in [0., 1., 5., 100., 1000., 3900.] {
        legs.extend(light_load_closings::<2>(&[start]));
    }
    for second in [15., 2000., 3985.] {
        legs.extend(light_load_closings::<4>(&[0., second]));
    }
    for [high, low] in legs {
        // The low side has waited for 12 ns and closes on its own body diode.
        assert!((low.span.into_base() - 3.6e-9).abs() < 1e-14, "{low:?}");
        assert!(low.range[1].into_base() < 2.);
        // The high side meets a ring of 3.4 us that can be anywhere in its period.
        let span = (3. + 0.05 * 3408.) * 1e-9;
        assert!((high.span.into_base() - span).abs() < 1e-14, "{high:?}");
        assert!(high.change().into_base() > 5., "{high:?}");
    }
}

#[test]
fn only_the_time_near_a_closing_costs() {
    // 4 ms with looks of 2 ns. The whole of it in such steps would exceed every limit.
    let mut net = SwitchedNetlist::new();
    let [bus, node] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    let high = net.switch(bus, node, ohm(0.1)).unwrap();
    let low = net.switch(node, GROUND, ohm(0.1)).unwrap();
    net.capacitor(node, GROUND, farad(100e-12)).unwrap();
    let windows = [window(high, 0., 1e6), window(low, 1.00001e6, 3.9e6)];
    let gates = Timeline::periodic(&windows, ns(4e6), 1).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let start = std::time::Instant::now();
    let list = circuit.closings(&gates, circuit.rest(), drift(2.)).unwrap();
    assert!(start.elapsed().as_secs_f64() < 1.);
    assert_eq!(list.len(), 2);
    assert!(list.iter().all(|c| c.change().into_base() < 1e-6));
}

#[test]
fn a_closing_at_the_start_of_a_run_and_a_foreign_switch() {
    let mut net = SwitchedNetlist::new();
    let node = net.node();
    let switch = net.switch(node, GROUND, ohm(1.)).unwrap();
    let charge = net.capacitor(node, GROUND, farad(1e-9)).unwrap();
    net.resistor(node, GROUND, ohm(1e3)).unwrap();
    let circuit = net.clone().prepare::<1>().unwrap();
    let mut start = circuit.rest();
    circuit.set_voltage(&mut start, charge, volt(15.)).unwrap();
    let gates = Timeline::new(&[window(switch, 0., 10.)]).unwrap();
    let list = circuit.closings(&gates, start, drift(5.)).unwrap();
    let [only] = list[..] else { panic!("{list:?}") };
    // Left open, the node loses charge with a time constant of 1 us, also after the pulse.
    assert!((only.voltage.into_base() - 15.).abs() < 1e-9);
    let after = 15. * (-5e-3_f64).exp();
    assert!((only.range[0].into_base() - after).abs() < 1e-6);
    // A switch that this circuit does not have.
    let foreign = net.switch(node, GROUND, ohm(1.)).unwrap();
    let gates = Timeline::new(&[window(foreign, 0., 10.)]).unwrap();
    assert_eq!(
        circuit.closings(&gates, start, drift(5.)),
        Err(CircuitError::Connection)
    );
}

#[test]
fn a_coil_without_a_path_from_the_start_has_no_limit_either() {
    let mut net = SwitchedNetlist::new();
    let [top, node] = std::array::from_fn(|_| net.node());
    net.voltage(top, GROUND, volt(10.)).unwrap();
    let coil = net.inductor(top, node, henry(1e-6)).unwrap();
    let switch = net.switch(node, GROUND, ohm(0.1)).unwrap();
    let gates = Timeline::new(&[window(switch, 0., 50.)]).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let mut start = circuit.rest();
    circuit.set_current(&mut start, coil, amp(1.)).unwrap();
    let list = circuit.closings(&gates, start, drift(5.)).unwrap();
    assert_eq!(list.len(), 1);
    assert_eq!(list[0].change().into_base(), f64::INFINITY);
}

#[test]
fn a_dead_time_late_in_a_long_run_counts() {
    let mut net = SwitchedNetlist::new();
    let [bus, node] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    let high = net.switch(bus, node, ohm(0.1)).unwrap();
    let low = net.switch(node, GROUND, ohm(0.1)).unwrap();
    net.capacitor(node, GROUND, farad(100e-12)).unwrap();
    // 10 s, of which a billionth is longer than the dead time of 5 ns.
    let end = 1e10;
    let windows = [
        window(high, end - 1e3, end),
        window(low, end + 5., end + 1e3),
    ];
    let gates = Timeline::new(&windows).unwrap();
    let drift = Drift {
        edge: ns(1.),
        ring: 0.05,
    };
    let circuit = net.prepare::<1>().unwrap();
    let list = circuit.closings(&gates, circuit.rest(), drift).unwrap();
    assert_eq!(list[1].switch, low);
    let span = list[1].span.into_base() * 1e9;
    assert!((span - 1.25).abs() < 1e-5, "{span}");
    assert!((list[1].voltage.into_base() - 48.).abs() < 1e-6);
    assert!(list[1].change().into_base() < 1e-6);
}

#[test]
fn what_comes_just_before_an_edge_is_seen_after_a_long_step() {
    let (net, switch, period) = ringing_node();
    let circuit = net.prepare::<2>().unwrap();
    // 10 s of ring in one step; the span of 4 ns is less than a billionth of it.
    let on = (5e7 + 0.25) * period;
    let part = 0.02;
    let gates = Timeline::new(&[window(switch, on, on + 100.)]).unwrap();
    let list = circuit
        .closings(&gates, circuit.rest(), drift(part * period))
        .unwrap();
    // The node passes 12 V with its largest slope, up before and after the edge.
    let swing = 12. * (std::f64::consts::TAU * part).sin();
    let got = [list[0].range[0], list[0].voltage, list[0].range[1]].map(|v| v.into_base());
    for (got, wanted) in got.into_iter().zip([36. - swing, 36., 36. + swing]) {
        assert!((got - wanted).abs() < 2e-3, "{got} {wanted}");
    }
}

#[test]
fn the_number_of_periods_does_not_change_a_span() {
    let mut net = SwitchedNetlist::new();
    let [bus, node] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    let high = net.switch(bus, node, ohm(0.1)).unwrap();
    let low = net.switch(node, GROUND, ohm(0.1)).unwrap();
    net.capacitor(node, GROUND, farad(100e-12)).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let windows = [window(high, 0., 245.), window(low, 250., 495.)];
    let drift = Drift {
        edge: ns(1.),
        ring: 0.05,
    };
    // A billionth of 10 s is longer than the dead time of 5 ns.
    for count in [1, 20_000_000] {
        let gates = Timeline::periodic(&windows, ns(500.), count).unwrap();
        for closing in circuit.closings(&gates, circuit.rest(), drift).unwrap() {
            let span = closing.span.into_base() * 1e9;
            assert!((span - 1.25).abs() < 1e-5, "{count}: {span}");
        }
    }
}

#[test]
fn a_shorted_and_a_broken_load_match_their_closed_forms() {
    // 48 V through 0.1 ohm and a switch of 0.05 ohm onto 10 ohm beside 1 nF.
    let mut net = SwitchedNetlist::new();
    let [bus, node, load] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    let feed = net.switch(bus, node, ohm(0.05)).unwrap();
    let lead = net.resistor(node, load, ohm(0.1)).unwrap();
    let cap = net.capacitor(node, GROUND, farad(1e-9)).unwrap();
    net.resistor(load, GROUND, ohm(10.)).unwrap();
    let rating = Rating {
        voltage: volt(60.),
        current: amp(10.),
        spike: Time::default(),
    };
    let devices = [net.device("feed", &[feed.into()], rating).unwrap()];
    let other = [
        net.device("feed", &[feed.into()], rating).unwrap(),
        net.device("lead", &[lead.into()], rating).unwrap(),
    ];
    let gates = Timeline::periodic(&[window(feed, 0., 900.)], ns(1000.), 1).unwrap();
    let campaign = Campaign {
        net: &net,
        gates: &gates,
        devices: &devices,
        protection: Protection::default(),
        step: ns(1.),
        length: ns(800.),
    };
    let start = net
        .clone()
        .prepare::<1>()
        .unwrap()
        .state(&[(cap, volt(48. * 10.1 / 10.15))], &[])
        .unwrap();
    let short = Fault::Bridged {
        nodes: [load, GROUND],
        through: ohm(0.02),
        from: since(300.),
    };
    let open = Fault::Broken {
        resistor: lead,
        from: since(300.),
    };
    let report = campaign
        .run(start, [Fault::None, short, open.clone()])
        .unwrap();
    let whole = 48. / 10.15;
    let [none, shorted, broken] = std::array::from_fn(|k| report.cases[k].stress[0]);
    let charge = |s: electra_circuit::transient::circuit::qualify::Stress| s.charge.into_base();
    assert!((none.current.into_base() / whole - 1.).abs() < 1e-6);
    assert!((charge(none) / (whole * 800e-9) - 1.).abs() < 1e-6);
    // The bridge lies beside the 10 ohm.
    let current = 48. / (0.15 + 1. / (1. / 0.02 + 0.1));
    assert!(
        (shorted.current.into_base() / current - 1.).abs() < 1e-4,
        "{shorted:?}"
    );
    assert!((shorted.over.into_base() / 500e-9 - 1.).abs() < 2e-3);
    // The current ends with the connection; 1 nF then rises by the drop on the switch.
    let wanted = whole * 300e-9 + 1e-9 * whole * 0.05;
    assert!((charge(broken) / wanted - 1.).abs() < 1e-4, "{broken:?}");
    // The connection carries its current until then, and a check of it does not fail before.
    let checks = [Check {
        from: since(100.),
        until: since(200.),
        level: Level::Current(lead.into(), amp(1.)),
        above: true,
    }];
    let watched = Campaign {
        devices: &other,
        protection: Protection {
            checks: &checks,
            ..Protection::default()
        },
        ..campaign
    };
    let case = &watched.run(start, [open]).unwrap().cases[0];
    assert_eq!(case.stopped, None);
    assert!((case.stress[1].current.into_base() / whole - 1.).abs() < 1e-5);
    assert!((charge(case.stress[1]) / (whole * 300e-9) - 1.).abs() < 1e-5);
    // A fault after the end of the run is no fault, nor is one of no switch.
    let late = Fault::Broken {
        resistor: lead,
        from: since(800.),
    };
    assert!(campaign.run(start, [late]).is_err());
    let nobody = Fault::Dropped {
        switches: Vec::new(),
        from: since(0.),
    };
    assert_eq!(campaign.run(start, [nobody]), Err(CircuitError::Connection));
    // Parts of another netlist are refused.
    let mut foreign = SwitchedNetlist::new();
    let far = std::array::from_fn::<_, 9, _>(|_| foreign.node())[8];
    let bad = Fault::Bridged {
        nodes: [far, GROUND],
        through: ohm(1.),
        from: since(0.),
    };
    assert_eq!(campaign.run(start, [bad]), Err(CircuitError::Connection));
}

#[test]
fn a_driver_without_supply_ignores_the_pattern_and_the_stop_plan() {
    let buck = Buck::new();
    let gates = buck.gates();
    let start = buck.start(&gates);
    let campaign = Campaign {
        net: &buck.net,
        gates: &gates,
        devices: &buck.devices,
        protection: Protection::default(),
        step: ns(1.),
        length: ns(1900.),
    };
    let both = vec![buck.high.channel, buck.low.channel];
    // Dropping one gate is the same as that gate stuck off.
    let from = ns(100.);
    let one = Fault::Dropped {
        switches: vec![buck.high.channel],
        from: Instant::new(from).unwrap(),
    };
    let stuck = Fault::Stuck {
        switch: buck.high.channel,
        on: false,
        from: Instant::new(from).unwrap(),
    };
    let all = Fault::Dropped {
        switches: both,
        from: Instant::new(from).unwrap(),
    };
    let report = campaign.run(start, [one, stuck, all.clone()]).unwrap();
    assert_eq!(report.cases[0].stress, report.cases[1].stress);
    // With both gates low the coil empties through the reverse conduction of the low side: every
    // coulomb costs its drop of 1.8 V and a little more. A channel costs far less.
    let heat = |k: usize| report.cases[k].stress[1].heat.into_base();
    let drop = |k: usize| heat(k) / report.cases[k].stress[1].charge.into_base();
    assert!((1.7..2.5).contains(&drop(2)), "{}", drop(2));
    assert!(drop(0) < 0.5, "{}", drop(0));
    // A stop plan that wants the low side on does not get it.
    let checks = [Check {
        from: since(1012.),
        until: since(1012.),
        level: Level::Voltage(buck.swing, GROUND, volt(40.)),
        above: true,
    }];
    let stop = |_: Trip<'_>| vec![(Time::default(), vec![buck.low.channel])];
    let guarded = Campaign {
        protection: Protection {
            checks: &checks,
            stop: Some(&stop),
            ..Protection::default()
        },
        ..campaign
    };
    let held = guarded.run(start, [all]).unwrap();
    assert_eq!(held.cases[0].check, Some(0));
    let rest = held.cases[0].stress[1].heat.into_base();
    assert!((rest / heat(2) - 1.).abs() < 1e-9);
}

#[test]
fn a_broken_connection_of_a_coil_ends_the_run_and_charge_counts_both_directions() {
    let mut net = SwitchedNetlist::new();
    let [bus, node, end] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(4.)).unwrap();
    let feed = net.switch(bus, node, ohm(1e-6)).unwrap();
    let coil = net.inductor(node, end, henry(1e-6)).unwrap();
    let lead = net.resistor(end, GROUND, ohm(1e-6)).unwrap();
    let rating = Rating {
        voltage: volt(60.),
        current: amp(10.),
        spike: Time::default(),
    };
    let devices = [net.device("coil", &[coil.into()], rating).unwrap()];
    let gates = Timeline::periodic(&[window(feed, 0., 1900.)], ns(2000.), 1).unwrap();
    // From -1 A to 3 A in a microsecond: 1/8 and 9/8 of a microcoulomb.
    for step in [1000., 170., 10.] {
        let campaign = Campaign {
            net: &net,
            gates: &gates,
            devices: &devices,
            protection: Protection::default(),
            step: ns(step),
            length: ns(1000.),
        };
        let broken = Fault::Broken {
            resistor: lead,
            from: since(300.),
        };
        let start = net
            .clone()
            .prepare::<1>()
            .unwrap()
            .state(&[], &[(coil, amp(-1.))])
            .unwrap();
        let report = campaign.run(start, [Fault::None, broken]).unwrap();
        let charge = report.cases[0].stress[0].charge.into_base();
        assert!((charge / 1.25e-6 - 1.).abs() < 1e-4, "{charge}");
        assert_eq!(
            report.cases[1].error,
            Some(CircuitError::InterruptedCurrent)
        );
    }
}

#[test]
fn a_loop_settles_exactly_up_to_its_largest_part() {
    // Three times that act on the readings after them, corrected by their own slopes only.
    let effect = [[1.2, 0.3, -0.4], [0.9, 1.1, 0.2], [0.6, 0.8, 0.7]];
    let gain = std::array::from_fn(|i| {
        std::array::from_fn(|j| if i == j { 1. / effect[i][i] } else { 0. })
    });
    let loop_ = Correction { effect, gain };
    let part = loop_.largest_part().unwrap();
    // The iteration itself, from an error of one in each reading.
    let left = |part: f64| {
        let mut t = [1f64, -1., 0.5];
        for _ in 0..4000 {
            let e: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| effect[i][j] * t[j]).sum());
            t = std::array::from_fn(|i| {
                t[i] - part * (0..3).map(|j| gain[i][j] * e[j]).sum::<f64>()
            });
        }
        t.iter().fold(0f64, |a, x| a.max(x.abs()))
    };
    assert!(
        left(0.98 * part) < 1e-6 && left(1.02 * part) > 1e3,
        "{part}"
    );
    // Closed forms: one time, a rotation, readings in very different units, a time that no
    // reading follows, an entry that is no number.
    let one = Correction {
        effect: [[2.]],
        gain: [[0.5]],
    };
    assert!((one.rest(0.4) - 0.6).abs() < 1e-12);
    assert!((one.largest_part().unwrap() - 2.).abs() < 1e-9);
    assert_eq!(
        Correction {
            effect: [[-1.]],
            gain: [[1.]]
        }
        .largest_part(),
        None
    );
    assert_eq!(
        Correction {
            effect: [[0.]],
            gain: [[1.]]
        }
        .largest_part(),
        None
    );
    let two = |effect, gain| Correction::<2> { effect, gain }.largest_part();
    let one = [[1., 0.], [0., 1.]];
    let turn = two([[1e-5, 1.], [-1., 1e-5]], one).unwrap();
    assert!((turn / 2e-5 - 1.).abs() < 1e-6, "{turn}");
    let units = two([[1e12, 0.], [0., 1.]], [[1e-12, 0.], [0., 1.]]).unwrap();
    assert!((units - 2.).abs() < 1e-9);
    assert!((two([[1., 0.], [0., 1e-8]], one).unwrap() - 2.).abs() < 1e-9);
    assert_eq!(two([[1., 1.], [1., 1.]], one), None);
    // Rank two with entries that are not exact: the third combination is never corrected.
    let effect: [[f64; 3]; 3] = std::array::from_fn(|i| {
        let [a, b] = [[0.1, 0.7, -0.3], [0.9, -0.2, 0.37]].map(|r| r[i]);
        [a + 0.3 * b, 0.7 * a - 0.11 * b, 0.13 * a + 1.7 * b]
    });
    let gain = std::array::from_fn(|i| std::array::from_fn(|j| f64::from(u8::from(i == j))));
    assert_eq!(Correction { effect, gain }.largest_part(), None);
    let broken = Correction {
        effect: [[f64::NAN]],
        gain: [[1.]],
    };
    assert_eq!(broken.largest_part(), None);
    assert!(broken.rest(0.5).is_infinite());
}

#[test]
fn an_interface_on_the_output_sees_the_swing_and_its_windows() {
    // An output between +40 V and -40 V with edges of 50 ns through a coil at half swing.
    let mut net = SwitchedNetlist::new();
    let [up, down, out] = std::array::from_fn(|_| net.node());
    net.voltage(up, GROUND, volt(40.)).unwrap();
    net.voltage(down, GROUND, volt(-40.)).unwrap();
    let high = net.switch(up, out, ohm(0.5)).unwrap();
    let low = net.switch(out, down, ohm(0.5)).unwrap();
    let rest = net.switch(out, GROUND, ohm(0.5)).unwrap();
    net.capacitor(out, GROUND, farad(400e-12)).unwrap();
    let windows = [
        window(high, 0., 150.),
        window(rest, 160., 240.),
        window(low, 250., 490.),
    ];
    let gates = Timeline::periodic(&windows, ns(500.), 1).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let mut start = circuit.rest();
    for _ in 0..3 {
        for (closed, duration) in gates.steps() {
            start = circuit
                .advance(&circuit.gates(&closed), start, duration)
                .unwrap();
        }
    }
    let link = |withstand, frame, passes| CommandLink {
        withstand: volt(withstand),
        slew_v_per_s: 5e7,
        frame: ns(frame),
        passes: volt(passes),
    };
    let see = |l| {
        circuit
            .references(&gates, start, &[out], &l, ns(0.5))
            .unwrap()
            .remove(0)
    };
    let logic = see(link(60., 60., 0.5));
    assert!((logic.range[1] - logic.range[0]).into_base() > 79.9);
    // The rest at ground: 80 ns and the 10 ns in which nothing moves the node, less the edge.
    let window = logic.window.into_base() * 1e9;
    assert!((85. ..90.).contains(&window), "{window}");
    assert!((160. ..165.).contains(&(logic.at.into_base() * 1e9)));
    assert_eq!(logic.refused, None);
    assert_eq!(see(link(60., 120., 0.5)).refused, Some(Refused::Window));
    assert_eq!(see(link(30., 60., 0.5)).refused, Some(Refused::Voltage));
    // An isolator passes at any level, but not through the edges. The hold at the lower level
    // and the pause after it are its longest window.
    let isolator = see(link(60., 200., f64::INFINITY));
    assert!((240. ..251.).contains(&(isolator.window.into_base() * 1e9)));
    assert_eq!(isolator.refused, None);
}

#[test]
fn an_interface_is_refused_over_a_jump_and_free_on_a_node_that_rests() {
    // A resistive output jumps between 40 V and ground, and nothing slows it.
    let mut net = SwitchedNetlist::new();
    let [bus, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(40.)).unwrap();
    let high = net.switch(bus, out, ohm(1.)).unwrap();
    net.resistor(out, GROUND, ohm(100.)).unwrap();
    let other = net.node();
    net.resistor(bus, other, ohm(1.)).unwrap();
    net.capacitor(other, GROUND, farad(1e-9)).unwrap();
    let gates = Timeline::periodic(&[window(high, 0., 250.)], ns(500.), 1).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let link = |frame, slew| CommandLink {
        withstand: volt(60.),
        slew_v_per_s: slew,
        frame: ns(frame),
        passes: volt(f64::INFINITY),
    };
    let see = |l: &CommandLink| {
        circuit
            .references(&gates, circuit.rest(), &[out, bus, GROUND], l, ns(1.))
            .unwrap()
    };
    let seen = see(&link(400., 1e8));
    assert!(seen[0].slew_v_per_s.is_infinite());
    assert!((seen[0].window.into_base() * 1e9 - 250.).abs() < 1e-6);
    assert_eq!(seen[0].refused, Some(Refused::Window));
    // The supply and ground never move: no frame is too long for them.
    for rests in &seen[1..] {
        assert!(rests.window.into_base().is_infinite() && rests.refused.is_none());
    }
    let nan = link(f64::NAN, 1e8);
    assert!(
        circuit
            .references(&gates, circuit.rest(), &[out], &nan, ns(1.))
            .is_err()
    );
}

#[test]
fn the_slew_is_that_of_the_steepest_instant() {
    // 40 V over 1 ohm on 1 nF: 40 V/ns at the edge, whatever the step.
    let mut net = SwitchedNetlist::new();
    let [bus, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(40.)).unwrap();
    let high = net.switch(bus, out, ohm(1.)).unwrap();
    net.capacitor(out, GROUND, farad(1e-9)).unwrap();
    let gates = Timeline::new(&[window(high, 10., 100.)]).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let link = CommandLink {
        withstand: volt(60.),
        slew_v_per_s: 1e8,
        frame: ns(5.),
        passes: volt(1.),
    };
    for step in [0.05, 1., 50.] {
        let seen = circuit
            .references(&gates, circuit.rest(), &[out], &link, ns(step))
            .unwrap();
        let slew = seen[0].slew_v_per_s;
        assert!((slew / 4e10 - 1.).abs() < 0.01, "{step} {slew}");
        assert!((seen[0].window.into_base() * 1e9 - 10.).abs() < 0.1);
    }
}
