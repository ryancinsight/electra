//! Integration tests for `review_switching_timing` and `B1`/`B3`/`B7`/`B9` review flagging.
use aequitas::systems::si::quantities::Power;
use electra_circuit::receiver::BlankingWindow;
use electra_circuit::transient::circuit::qualify::{
    CommandLink, CurrentSense, DeadTimeBudget, DelayCorners, Drift, DriverTiming, GateDriver,
    LeadTimeBudget, Timeline, Window, Wiring, ZvsTransitionSpec,
};
use electra_circuit::transient::circuit::{GROUND, Switch, SwitchedNetlist};
use electra_circuit::transient::{Capacitance, Inductance, Time};
use electra_circuit::{
    ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency, Instant,
};
use electra_review::{
    BlankingCheck, CommandLinkCheck, DeadTimeLossCheck, Level, SenseDelayCheck, SwitchingSubject,
    SwitchingTimingSubject, Verdict, review_switching, review_switching_timing,
};

fn ns(v: f64) -> Time {
    Time::from_base(v * 1e-9)
}
fn us(v: f64) -> Time {
    Time::from_base(v * 1e-6)
}
fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn amp(v: f64) -> ElectricCurrent {
    ElectricCurrent::from_base(v)
}
fn ohm(v: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(v)
}
fn farad(v: f64) -> Capacitance {
    Capacitance::from_base(v)
}
fn henry(v: f64) -> Inductance {
    Inductance::from_base(v)
}
fn khz(v: f64) -> Frequency {
    Frequency::from_base(v * 1e3)
}

fn half_bridge() -> (SwitchedNetlist, Switch, Switch) {
    let mut net = SwitchedNetlist::new();
    let [bus, sw, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    let high = net.switch(bus, sw, ohm(0.02)).unwrap();
    let low = net.switch(sw, GROUND, ohm(0.02)).unwrap();
    net.capacitor(sw, GROUND, farad(1e-9)).unwrap();
    net.inductor(sw, out, henry(10e-6)).unwrap();
    net.resistor(out, GROUND, ohm(10.)).unwrap();
    (net, high, low)
}

#[test]
fn b1_review_switching_flags_invalid_gate_driver() {
    let (net, high, low) = half_bridge();
    let gates = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(0.),
                off: ns(250.),
            },
            Window {
                switch: low,
                on: ns(245.),
                off: ns(490.),
            },
        ],
        ns(500.),
        1,
    )
    .unwrap();
    let name = |s: Switch| if s == high { "Q1" } else { "Q2" }.to_owned();
    let subject = SwitchingSubject {
        net: &net,
        gates: &gates,
        name: &name,
        wiring: Wiring::default(),
        driver: Some(GateDriver {
            mismatch: Time::from_base(f64::NAN),
            pulse: ns(5.),
        }),
        interlock: &[],
        coils: &[],
        devices: &[],
        closings: None,
        faults: None,
    };
    let report = review_switching(&subject);
    assert!(
        report.findings.iter().any(|f| f.rule == "edge-margin"
            && f.level == Level::Error
            && f.verdict == Verdict::Found),
        "invalid GateDriver must produce edge-margin Error: {:?}",
        report.findings
    );
}

#[test]
fn rule_1_asymmetric_dead_time_uncompensated_vs_precompensated_and_open() {
    let (net, high, low) = half_bridge();
    // 25 ns nominal dead time.
    let gates = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(0.),
                off: ns(225.),
            },
            Window {
                switch: low,
                on: ns(250.),
                off: ns(475.),
            },
        ],
        ns(500.),
        1,
    )
    .unwrap();
    let name = |s: Switch| if s == high { "Q1" } else { "Q2" }.to_owned();
    let base = SwitchingSubject {
        net: &net,
        gates: &gates,
        name: &name,
        wiring: Wiring::default(),
        driver: None,
        interlock: &[],
        coils: &[],
        devices: &[],
        closings: None,
        faults: None,
    };

    // Without asymmetric timing -> Verdict::Open.
    let open_rep = review_switching_timing(&SwitchingTimingSubject::new(base));
    assert!(
        open_rep
            .findings
            .iter()
            .any(|f| f.rule == "asymmetric-dead-time" && f.verdict == Verdict::Open)
    );

    // Turn-on [10, 15, 20] ns, turn-off [35, 45, 55] ns -> uncompensated eats 45 ns > 25 ns!
    let budget = LeadTimeBudget::new(
        DelayCorners::new(ns(10.), ns(15.), ns(20.)).unwrap(),
        DelayCorners::new(ns(35.), ns(45.), ns(55.)).unwrap(),
    )
    .unwrap();
    let lookup = |_: Switch| budget;
    let bad_rep =
        review_switching_timing(&SwitchingTimingSubject::new(base).with_lead_budgets(&lookup));
    assert!(
        bad_rep.findings.iter().any(|f| {
            f.rule == "asymmetric-dead-time"
                && f.level == Level::Error
                && f.verdict == Verdict::Found
        }),
        "expected asymmetric-dead-time Error, got {:?}",
        bad_rep.findings
    );

    // With precompensation enabled, residual uncertainty is 15 ns < 25 ns -> clean!
    let good_rep = review_switching_timing(
        &SwitchingTimingSubject::new(base)
            .with_lead_budgets(&lookup)
            .with_precompensated(true),
    );
    assert!(
        !good_rep
            .findings
            .iter()
            .any(|f| f.rule == "asymmetric-dead-time"),
        "precompensated timing should pass: {:?}",
        good_rep.findings
    );
}

#[test]
fn rule_2_dead_time_loss_flags_zvs_miss_and_excessive_body_diode_loss() {
    let (net, high, low) = half_bridge();
    let gates = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(0.),
                off: ns(200.),
            },
            Window {
                switch: low,
                on: ns(250.),
                off: ns(450.),
            },
        ],
        ns(500.),
        1,
    )
    .unwrap();
    let name = |s: Switch| if s == high { "Q1" } else { "Q2" }.to_owned();
    let base = SwitchingSubject {
        net: &net,
        gates: &gates,
        name: &name,
        wiring: Wiring::default(),
        driver: None,
        interlock: &[],
        coils: &[],
        devices: &[],
        closings: None,
        faults: None,
    };
    let bud_sw = LeadTimeBudget::new(
        DelayCorners::fixed(ns(10.)).unwrap(),
        DelayCorners::fixed(ns(10.)).unwrap(),
    )
    .unwrap();
    let lookup = |_: Switch| bud_sw;

    // 1. ZVS miss (insufficient LC energy).
    let miss_zvs = ZvsTransitionSpec::resonant_lc(
        volt(400.),
        amp(1.0),
        henry(10e-6),
        farad(250e-12),
        volt(0.),
    )
    .unwrap()
    .evaluate()
    .unwrap();
    let miss_budget =
        DeadTimeBudget::new(&bud_sw, &bud_sw, ns(5.), ns(0.), Some(miss_zvs)).unwrap();

    // 2. ZVS achieved (t_zvs = 20 ns), but excessive dead time (200 ns) blows body-diode loss limit.
    let ok_zvs = ZvsTransitionSpec::constant_current(volt(400.), amp(4.), farad(200e-12))
        .unwrap()
        .evaluate()
        .unwrap();
    let ok_budget = DeadTimeBudget::new(&bud_sw, &bud_sw, ns(5.), ns(0.), Some(ok_zvs)).unwrap();

    let checks = [
        DeadTimeLossCheck::new(
            "leg_miss",
            ns(50.),
            miss_budget,
            khz(100.),
            volt(0.8),
            amp(1.),
        ),
        DeadTimeLossCheck::new("leg_bd", ns(200.), ok_budget, khz(200.), volt(0.8), amp(4.))
            .with_max_loss(Power::from_base(0.01)),
    ];
    let rep = review_switching_timing(
        &SwitchingTimingSubject::new(base)
            .with_lead_budgets(&lookup)
            .with_dead_time_losses(&checks),
    );
    let dt_findings: Vec<_> = rep
        .findings
        .iter()
        .filter(|f| f.rule == "dead-time-loss")
        .collect();
    assert_eq!(dt_findings.len(), 2, "{dt_findings:?}");
}

#[test]
fn rule_3_command_link_flags_open_cmti_even_when_refused_none_and_lead_deficit() {
    let mut net = SwitchedNetlist::new();
    let [bus, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(40.)).unwrap();
    let high = net.switch(bus, out, ohm(1.)).unwrap();
    let low = net.switch(out, GROUND, ohm(1.)).unwrap();
    net.capacitor(out, GROUND, farad(1e-9)).unwrap();
    let gates = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(0.),
                off: ns(240.),
            },
            Window {
                switch: low,
                on: ns(250.),
                off: ns(490.),
            },
        ],
        ns(500.),
        1,
    )
    .unwrap();
    let circuit = net.clone().prepare::<1>().unwrap();
    // Link with 100 ns quiet frame (refused == None since quiet window ~235 ns),
    // but CMTI = 1 V/ns while node slews at ~40 V/ns!
    let link = CommandLink {
        withstand: volt(60.),
        slew_v_per_s: 1e9,
        frame: ns(100.),
        passes: volt(1.),
    };
    let reference = circuit
        .references(&gates, circuit.rest(), &[out], &link, ns(1.))
        .unwrap()
        .remove(0);
    assert_eq!(reference.refused, None);

    // Lead budget requiring 200 ns delay -> frame (100) + delay (200) = 300 ns > window (~235 ns)!
    let slow_budget = LeadTimeBudget::new(
        DelayCorners::fixed(ns(200.)).unwrap(),
        DelayCorners::fixed(ns(200.)).unwrap(),
    )
    .unwrap();
    let safe_sw = LeadTimeBudget::new(
        DelayCorners::fixed(ns(1.)).unwrap(),
        DelayCorners::fixed(ns(1.)).unwrap(),
    )
    .unwrap();
    let name = |s: Switch| if s == high { "Q1" } else { "Q2" }.to_owned();
    let base = SwitchingSubject {
        net: &net,
        gates: &gates,
        name: &name,
        wiring: Wiring::default(),
        driver: None,
        interlock: &[],
        coils: &[],
        devices: &[],
        closings: None,
        faults: None,
    };
    let lookup = |_: Switch| safe_sw;
    let links = [
        CommandLinkCheck::new("U_open", link),
        CommandLinkCheck::new("U_cmti_and_lead", link)
            .with_reference(&reference)
            .with_lead_budget(slow_budget),
    ];
    let rep = review_switching_timing(
        &SwitchingTimingSubject::new(base)
            .with_lead_budgets(&lookup)
            .with_command_links(&links),
    );
    let cl: Vec<_> = rep
        .findings
        .iter()
        .filter(|f| f.rule == "command-link")
        .collect();
    assert!(
        cl.iter()
            .any(|f| f.verdict == Verdict::Open && f.parts == ["U_open"])
    );
    assert!(
        cl.iter().any(|f| f.verdict == Verdict::Found
            && f.level == Level::Error
            && f.message.contains("CMTI")),
        "expected CMTI Error even with refused==None: {cl:?}"
    );
    assert!(
        cl.iter().any(|f| f.verdict == Verdict::Found
            && f.level == Level::Warning
            && f.message.contains("lead time")),
        "expected lead-time deficit Warning: {cl:?}"
    );
}

#[test]
fn rule_4_pulse_blanking_collision_flags_brief_asymmetric_and_uncovered_ringdown() {
    let (net, high, low) = half_bridge();
    // 15 ns high pulse; driver has min_pulse = 10 ns and on_pulse_shrinkage = 15 ns -> limit 25 ns!
    let gates = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(0.),
                off: ns(15.),
            },
            Window {
                switch: low,
                on: ns(100.),
                off: ns(450.),
            },
        ],
        ns(500.),
        1,
    )
    .unwrap();
    let drv = DriverTiming::new(
        DelayCorners::new(ns(18.), ns(22.), ns(28.)).unwrap(),
        DelayCorners::new(ns(14.), ns(18.), ns(24.)).unwrap(),
        ns(1.),
        ns(1.),
        ns(10.),
        volt(12.),
        volt(0.),
        ohm(1.),
        ohm(1.),
    )
    .unwrap();
    let name = |s: Switch| if s == high { "Q1" } else { "Q2" }.to_owned();
    let base = SwitchingSubject {
        net: &net,
        gates: &gates,
        name: &name,
        wiring: Wiring::default(),
        driver: None,
        interlock: &[],
        coils: &[],
        devices: &[],
        closings: None,
        faults: None,
    };
    let inst = |t: f64| Instant::new(us(t)).unwrap();
    let tx_windows = [(inst(0.), inst(2.))];
    // Blanking ends at 3 us, but ringdown guard extends TX to 2 + 2 = 4 us -> 1 us uncovered!
    let blanking_windows = [BlankingWindow::new(inst(0.), inst(3.)).unwrap()];
    let blanking = [BlankingCheck::new(
        "TX1",
        &tx_windows,
        us(2.),
        &blanking_windows,
    )];
    let drv_lookup = |_: Switch| drv;
    let rep = review_switching_timing(
        &SwitchingTimingSubject::new(base)
            .with_driver_timing(&drv_lookup)
            .with_blanking(&blanking),
    );
    let pb: Vec<_> = rep
        .findings
        .iter()
        .filter(|f| f.rule == "pulse-blanking-collision")
        .collect();
    assert!(
        pb.iter()
            .any(|f| f.parts == ["Q1"] && f.level == Level::Error),
        "expected brief_asymmetric Error: {pb:?}"
    );
    assert!(
        pb.iter()
            .any(|f| f.parts == ["TX1"] && f.level == Level::Error),
        "expected uncovered blanking Error: {pb:?}"
    );
}

#[test]
fn rule_5_quantization_closing_drift_flags_freq_drift_and_closing_span() {
    let (net, high, low) = half_bridge();
    // Period = 3003 ns with 10 ns timer step -> 0.1% freq drift (> 1e-4).
    let gates = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(0.),
                off: ns(1400.),
            },
            Window {
                switch: low,
                on: ns(1500.),
                off: ns(2900.),
            },
        ],
        ns(3003.),
        1,
    )
    .unwrap();
    let circuit = net.clone().prepare::<2>().unwrap();
    let closings = circuit
        .closings(
            &gates,
            circuit.rest(),
            Drift {
                edge: ns(5.),
                ring: 0.,
            },
        )
        .unwrap();
    let name = |s: Switch| if s == high { "Q1" } else { "Q2" }.to_owned();
    let base = SwitchingSubject {
        net: &net,
        gates: &gates,
        name: &name,
        wiring: Wiring::default(),
        driver: None,
        interlock: &[],
        coils: &[],
        devices: &[],
        closings: Some(&closings),
        faults: None,
    };
    let fast_bud = LeadTimeBudget::new(
        DelayCorners::fixed(ns(5.)).unwrap(),
        DelayCorners::fixed(ns(5.)).unwrap(),
    )
    .unwrap();
    let lookup = |_: Switch| fast_bud;
    // Timer step = 10 ns > 0.5 * 5 ns closing span AND causes 1e-3 period freq drift!
    let rep = review_switching_timing(
        &SwitchingTimingSubject::new(base)
            .with_lead_budgets(&lookup)
            .with_timer_step(ns(10.)),
    );
    let qd: Vec<_> = rep
        .findings
        .iter()
        .filter(|f| f.rule == "quantization-closing-drift")
        .collect();
    assert!(
        qd.iter().any(|f| f.message.contains("frequency")),
        "expected B9 periodic freq drift finding: {qd:?}"
    );
    assert!(
        qd.iter().any(|f| f.message.contains("drift span")),
        "expected closing-span resolution finding: {qd:?}"
    );
}

#[test]
fn rule_6_sense_delay_trip_flags_overshoot_false_trip_leb_and_phase_lag() {
    let (net, high, low) = half_bridge();
    let gates = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(0.),
                off: ns(200.),
            },
            Window {
                switch: low,
                on: ns(250.),
                off: ns(450.),
            },
        ],
        ns(500.),
        1,
    )
    .unwrap();
    let name = |s: Switch| if s == high { "Q1" } else { "Q2" }.to_owned();
    let base = SwitchingSubject {
        net: &net,
        gates: &gates,
        name: &name,
        wiring: Wiring::default(),
        driver: None,
        interlock: &[],
        coils: &[],
        devices: &[],
        closings: None,
        faults: None,
    };
    let fast_bud = LeadTimeBudget::new(
        DelayCorners::fixed(ns(5.)).unwrap(),
        DelayCorners::fixed(ns(5.)).unwrap(),
    )
    .unwrap();
    let lookup = |_: Switch| fast_bud;

    let sense = CurrentSense::new(
        ohm(0.05),
        0.15,
        henry(5e-9),
        volt(10e-3),
        ns(300.), // 300 ns delay -> at 100 kHz, 360 * 1e5 * 3e-7 = 10.8 deg > 10 deg!
        ns(20.),
    )
    .unwrap();
    let checks = [SenseDelayCheck::new(
        "CS1",
        sense,
        amp(10.), // trip threshold
        amp(12.), // peak rating (overshoot will exceed 12 A!)
        amp(8.5), // nominal peak (readout error will push apparent peak >= 10 A!)
        volt(24.),
        henry(2.4e-6), // di/dt = 10 A/us
    )
    .with_leb(ns(120.), ns(100.)) // LEB 120 ns >= min_on_time 100 ns -> collision!
    .with_crossover(khz(100.), Some(10.0))];

    let rep = review_switching_timing(
        &SwitchingTimingSubject::new(base)
            .with_lead_budgets(&lookup)
            .with_sense_delays(&checks),
    );
    let sd: Vec<_> = rep
        .findings
        .iter()
        .filter(|f| f.rule == "sense-delay-trip")
        .collect();
    assert!(
        sd.iter()
            .any(|f| f.message.contains("exceeds the peak current rating")),
        "expected trip overshoot Error: {sd:?}"
    );
    assert!(
        sd.iter().any(|f| f.message.contains("falsely trip")),
        "expected false trip Warning: {sd:?}"
    );
    assert!(
        sd.iter()
            .any(|f| f.message.contains("Leading-edge blanking")),
        "expected LEB collision Error: {sd:?}"
    );
    assert!(
        sd.iter().any(|f| f.message.contains("phase lag")),
        "expected phase-lag Warning: {sd:?}"
    );
}
