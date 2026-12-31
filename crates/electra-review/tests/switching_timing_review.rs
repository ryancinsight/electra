//! Integration tests for `review_switching_timing` and `B1`/`B3`/`B7`/`B9` review flagging.
use aequitas::systems::si::levels::{AmplitudeLevel, Neper};
use aequitas::systems::si::quantities::Power;
use electra_circuit::nonlinear::{
    LoopMarginLimits, LoopProbeSpec, NewtonOptions, NonlinearCircuit, compute_stability_margins,
};
use electra_circuit::receiver::BlankingWindow;
use electra_circuit::transient::circuit::qualify::{
    CommandLink, Correction, CurrentSense, DeadTimeBudget, DelayCorners, Drift, DriverTiming,
    GateDriver, LeadTimeBudget, Timeline, Window, Wiring, ZvsTransitionSpec,
};
use electra_circuit::transient::circuit::{GROUND, Switch, SwitchedNetlist};
use electra_circuit::transient::{Capacitance, Inductance, Time};
use electra_circuit::{
    ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency, Instant, parse,
};
use electra_review::{
    BlankingCheck, CommandLinkCheck, ContinuousLoopCheck, DeadTimeLossCheck, DiscreteLoopCheck,
    Level, SenseDelayCheck, SwitchingSubject, SwitchingTimingSubject, Verdict, review_switching,
    review_switching_timing,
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

#[test]
fn rule_7_feedback_loop_margin_flags_discrete_and_continuous_instability_and_peaking() {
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

    // 1. Discrete timing loop: unstable at delay = 1 with part = 1.2 (ceiling is 1.0).
    let corr = Correction {
        effect: [[1.0]],
        gain: [[1.0]],
    };
    let bad_discrete = corr.audit(1.2, 1, &[], None);
    let good_discrete = corr.audit(0.4, 1, &[[[1.1]]], Some([1e-3]));

    // 2. Continuous loop via SmallSignal::loop_gain on an unstable 3-pole loop:
    //    3 cascaded RC stages (f0 = 1 kHz, R=1k, C=159.15n) with inverting gain -20.
    let c_stage = 1.0 / (std::f64::consts::TAU * 1000.0 * 1000.0);
    let deck = format!(
        "\
Eamp p0 0 fb 0 -20
R1 p0 p1 1k
C1 p1 0 {c_stage:.16e}
E1 b1 0 p1 0 1
R2 b1 p2 1k
C2 p2 0 {c_stage:.16e}
E2 b2 0 p2 0 1
R3 b2 out 1k
C3 out 0 {c_stage:.16e}
Vprobe fb out 0
"
    );
    let nl = NonlinearCircuit::new(parse(&deck).unwrap());
    let ss = nl.small_signal(NewtonOptions::default()).unwrap();
    let freqs: Vec<Frequency> = (0..180)
        .map(|k| Frequency::from_base(10.0 * (10_000.0_f64).powf(k as f64 / 179.0)))
        .collect();
    let pts = ss.loop_gain(&LoopProbeSpec::new("Vprobe"), freqs).unwrap();
    let bad_margins = compute_stability_margins(&pts);
    let limits = LoopMarginLimits::new(
        45.0,
        AmplitudeLevel::from_unit::<Neper>(10.0 * (std::f64::consts::LN_10 / 20.0)),
        2.0,
        1.5,
    )
    .with_min_delay_margin(us(10.));

    let d_checks = [
        DiscreteLoopCheck::new("timing_bad", &bad_discrete),
        DiscreteLoopCheck::new("timing_good", &good_discrete),
    ];
    let c_checks = [ContinuousLoopCheck::new("vloop_bad", &bad_margins, limits)];

    let rep = review_switching_timing(
        &SwitchingTimingSubject::new(base)
            .with_lead_budgets(&lookup)
            .with_discrete_loops(&d_checks)
            .with_continuous_loops(&c_checks),
    );
    let fl: Vec<_> = rep
        .findings
        .iter()
        .filter(|f| f.rule == "feedback-loop-margin")
        .collect();

    assert!(
        fl.iter()
            .any(|f| f.parts == ["timing_bad"] && f.level == Level::Error),
        "expected discrete instability Error: {fl:?}"
    );
    assert!(
        !fl.iter().any(|f| f.parts == ["timing_good"]),
        "well-damped discrete loop should pass: {fl:?}"
    );
    assert!(
        fl.iter().any(|f| {
            f.parts == ["vloop_bad"]
                && f.level == Level::Error
                && f.message.contains("phase margin")
        }),
        "expected continuous phase-margin Error: {fl:?}"
    );
    assert!(
        fl.iter().any(|f| {
            f.parts == ["vloop_bad"] && f.level == Level::Error && f.message.contains("gain margin")
        }),
        "expected continuous gain-margin Error: {fl:?}"
    );

    // Edge cases: empty continuous sweep must emit Verdict::Open (never silently pass!),
    // infinite sensitivity peak must emit Error without NaN/Inf formatting issues,
    // and inverted TX window / NaN peak_rating must emit Error.
    let empty_margins = compute_stability_margins(&[]);
    let open_c = [ContinuousLoopCheck::new(
        "vloop_empty",
        &empty_margins,
        limits,
    )];
    let bad_tx = [(
        Instant::new(ns(200.)).unwrap(),
        Instant::new(ns(100.)).unwrap(),
    )];
    let bad_blank = [BlankingCheck::new("tx_inv", &bad_tx, ns(10.), &[])];
    let nan_sense =
        CurrentSense::new(ohm(0.05), 0.05, henry(1e-9), volt(1e-3), ns(10.), ns(1.)).unwrap();
    let bad_sense = [SenseDelayCheck::new(
        "isense_nan",
        nan_sense,
        amp(10.),
        amp(f64::NAN),
        amp(5.),
        volt(12.),
        henry(10e-6),
    )];
    let rep_edge = review_switching_timing(
        &SwitchingTimingSubject::new(base)
            .with_lead_budgets(&lookup)
            .with_continuous_loops(&open_c)
            .with_blanking(&bad_blank)
            .with_sense_delays(&bad_sense),
    );
    assert!(
        rep_edge.findings.iter().any(|f| {
            f.rule == "feedback-loop-margin"
                && f.parts == ["vloop_empty"]
                && f.verdict == Verdict::Open
        }),
        "empty Bode sweep must emit Verdict::Open: {:?}",
        rep_edge.findings
    );
    assert!(
        rep_edge.findings.iter().any(|f| {
            f.rule == "pulse-blanking-collision" && f.parts == ["tx_inv"] && f.level == Level::Error
        }),
        "inverted TX window must emit Error: {:?}",
        rep_edge.findings
    );
    assert!(
        rep_edge.findings.iter().any(|f| {
            f.rule == "sense-delay-trip" && f.parts == ["isense_nan"] && f.level == Level::Error
        }),
        "NaN peak_rating must emit Error: {:?}",
        rep_edge.findings
    );
}

#[test]
fn hardening_delayed_noise_inf_gain_margin_and_nan_input_validation() {
    let (net, high, low) = half_bridge();
    let timeline = Timeline::periodic(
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
    let name = |s: Switch| if s == high { "HS" } else { "LS" }.to_owned();
    let base = SwitchingSubject {
        net: &net,
        gates: &timeline,
        name: &name,
        wiring: Wiring::default(),
        driver: None,
        interlock: &[],
        coils: &[],
        devices: &[],
        closings: None,
        faults: None,
    };

    // 1. Regression #2: delayed discrete loop (part = 0.9, delay = 1) amplifies noise by ~2.4283x
    //    (exceeding default 2.0x limit), which review_switching_timing must flag as Warning!
    let c = Correction {
        effect: [[1.0]],
        gain: [[1.0]],
    };
    let delayed_audit = c.audit(0.9, 1, &[], Some([1.0]));
    assert!(
        (delayed_audit.noise_amplification.unwrap() - (0.9_f64 * 1.9 / (0.1 * 2.9)).sqrt()).abs()
            < 1e-9
    );
    let discrete = [DiscreteLoopCheck::new("delay1_loop", &delayed_audit)];
    let rep_d =
        review_switching_timing(&SwitchingTimingSubject::new(base).with_discrete_loops(&discrete));
    assert!(
        rep_d.findings.iter().any(|f| {
            f.rule == "feedback-loop-margin"
                && f.parts == ["delay1_loop"]
                && f.level == Level::Warning
                && f.message.contains("amplifies measurement noise")
        }),
        "delayed 2.43x noise amplification must be flagged: {:?}",
        rep_d.findings
    );

    // 2. Regression #8b: +inf dB gain margin passes review cleanly, while -inf dB and NaN emit Error.
    let c_stage = 1.0 / (std::f64::consts::TAU * 1000.0 * 1000.0);
    let deck_stable = format!(
        "\
Eamp p0 0 fb 0 -10
R1 p0 out 1k
C1 out 0 {c_stage:.16e}
Vprobe fb out 0
"
    );
    let nl = NonlinearCircuit::new(parse(&deck_stable).unwrap());
    let ss = nl.small_signal(NewtonOptions::default()).unwrap();
    let freqs: Vec<Frequency> = (0..120)
        .map(|k| Frequency::from_base(10.0 * (10_000.0_f64).powf(k as f64 / 119.0)))
        .collect();
    let pts = ss.loop_gain(&LoopProbeSpec::new("Vprobe"), freqs).unwrap();
    let mut m_pos_inf = compute_stability_margins(&pts);
    m_pos_inf.gain_margin = Some(AmplitudeLevel::from_unit::<Neper>(f64::INFINITY));
    let mut m_neg_inf = m_pos_inf.clone();
    m_neg_inf.gain_margin = Some(AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY));
    let mut m_nan = m_pos_inf.clone();
    m_nan.gain_margin = Some(AmplitudeLevel::from_unit::<Neper>(f64::NAN));
    let limits = LoopMarginLimits::default();

    let cont = [
        ContinuousLoopCheck::new("gm_pos_inf", &m_pos_inf, limits),
        ContinuousLoopCheck::new("gm_neg_inf", &m_neg_inf, limits),
        ContinuousLoopCheck::new("gm_nan", &m_nan, limits),
    ];
    let rep_gm =
        review_switching_timing(&SwitchingTimingSubject::new(base).with_continuous_loops(&cont));
    assert!(
        !rep_gm.findings.iter().any(|f| f.parts == ["gm_pos_inf"]),
        "+inf dB gain margin must NOT be rejected as unstable: {:?}",
        rep_gm.findings
    );
    assert!(
        rep_gm.findings.iter().any(|f| {
            f.rule == "feedback-loop-margin" && f.parts == ["gm_neg_inf"] && f.level == Level::Error
        }),
        "-inf dB gain margin must emit Error: {:?}",
        rep_gm.findings
    );
    assert!(
        rep_gm.findings.iter().any(|f| {
            f.rule == "feedback-loop-margin" && f.parts == ["gm_nan"] && f.level == Level::Error
        }),
        "NaN gain margin must emit Error: {:?}",
        rep_gm.findings
    );

    // 2b. R14-5: NaN / invalid limits on DiscreteLoopCheck and ContinuousLoopCheck must emit Error
    //     rather than failing open.
    let good_disc_audit = Correction {
        effect: [[1.0]],
        gain: [[1.0]],
    }
    .audit(0.5, 0, &[], Some([1e-9]));
    let bad_disc_limits = [
        DiscreteLoopCheck::new("disc_nan_rho", &good_disc_audit).with_limits(f64::NAN, 2.5, 2.0),
        DiscreteLoopCheck::new("disc_nan_ms", &good_disc_audit).with_limits(0.95, f64::NAN, 2.0),
        DiscreteLoopCheck::new("disc_nan_noise", &good_disc_audit).with_limits(0.95, 2.5, f64::NAN),
    ];
    let rep_bad_disc = review_switching_timing(
        &SwitchingTimingSubject::new(base).with_discrete_loops(&bad_disc_limits),
    );
    for name in ["disc_nan_rho", "disc_nan_ms", "disc_nan_noise"] {
        assert!(
            rep_bad_disc.findings.iter().any(|f| {
                f.rule == "feedback-loop-margin" && f.parts == [name] && f.level == Level::Error
            }),
            "R14-5: NaN limit on {name} must emit Level::Error: {:?}",
            rep_bad_disc.findings
        );
    }

    let bad_cont_limits = [
        ContinuousLoopCheck::new(
            "cont_nan_pm",
            &m_pos_inf,
            LoopMarginLimits::new(f64::NAN, AmplitudeLevel::from_unit::<Neper>(1.0), 2.0, 1.5),
        ),
        ContinuousLoopCheck::new(
            "cont_nan_gm",
            &m_pos_inf,
            LoopMarginLimits::new(45.0, AmplitudeLevel::from_unit::<Neper>(f64::NAN), 2.0, 1.5),
        ),
        ContinuousLoopCheck::new(
            "cont_nan_ms",
            &m_pos_inf,
            LoopMarginLimits::new(45.0, AmplitudeLevel::from_unit::<Neper>(1.0), f64::NAN, 1.5),
        ),
        ContinuousLoopCheck::new(
            "cont_nan_mt",
            &m_pos_inf,
            LoopMarginLimits::new(45.0, AmplitudeLevel::from_unit::<Neper>(1.0), 2.0, f64::NAN),
        ),
        ContinuousLoopCheck::new(
            "cont_nan_dm",
            &m_pos_inf,
            LoopMarginLimits::default().with_min_delay_margin(Time::from_base(f64::NAN)),
        ),
    ];
    let rep_bad_cont = review_switching_timing(
        &SwitchingTimingSubject::new(base).with_continuous_loops(&bad_cont_limits),
    );
    for name in [
        "cont_nan_pm",
        "cont_nan_gm",
        "cont_nan_ms",
        "cont_nan_mt",
        "cont_nan_dm",
    ] {
        assert!(
            rep_bad_cont.findings.iter().any(|f| {
                f.rule == "feedback-loop-margin" && f.parts == [name] && f.level == Level::Error
            }),
            "R14-5: NaN limit on {name} must emit Level::Error: {:?}",
            rep_bad_cont.findings
        );
    }

    // 3. Regression #9c: NaN/non-finite inputs in DeadTimeLossCheck and SenseDelayCheck emit Error.
    let bud_sw = LeadTimeBudget::new(
        DelayCorners::new(ns(10.), ns(15.), ns(20.)).unwrap(),
        DelayCorners::new(ns(10.), ns(15.), ns(20.)).unwrap(),
    )
    .unwrap();
    let zvs = ZvsTransitionSpec::constant_current(volt(48.), amp(4.), farad(200e-12))
        .unwrap()
        .evaluate()
        .unwrap();
    let dt_bud = DeadTimeBudget::new(&bud_sw, &bud_sw, ns(5.), ns(0.), Some(zvs)).unwrap();
    let bad_dt = [
        DeadTimeLossCheck::new(
            "dt_nan_cmd",
            Time::from_base(f64::NAN),
            dt_bud,
            khz(100.),
            volt(0.7),
            amp(4.),
        ),
        DeadTimeLossCheck::new(
            "dt_nan_limit",
            ns(40.),
            dt_bud,
            khz(100.),
            volt(0.7),
            amp(4.),
        )
        .with_max_loss(Power::from_base(f64::NAN)),
        DeadTimeLossCheck::new(
            "dt_neg_limit",
            ns(40.),
            dt_bud,
            khz(100.),
            volt(0.7),
            amp(4.),
        )
        .with_max_loss(Power::from_base(-0.1)),
    ];

    let good_sense =
        CurrentSense::new(ohm(0.05), 0.01, henry(1e-9), volt(1e-3), ns(20.), ns(2.)).unwrap();
    let bad_sense = [
        SenseDelayCheck::new(
            "sense_nan_fc",
            good_sense,
            amp(10.),
            amp(20.),
            amp(5.),
            volt(12.),
            henry(10e-6),
        )
        .with_crossover(Frequency::from_base(f64::NAN), None),
        SenseDelayCheck::new(
            "sense_nan_lag",
            good_sense,
            amp(10.),
            amp(20.),
            amp(5.),
            volt(12.),
            henry(10e-6),
        )
        .with_crossover(khz(10.), Some(f64::NAN)),
    ];

    let rep_nan = review_switching_timing(
        &SwitchingTimingSubject::new(base)
            .with_dead_time_losses(&bad_dt)
            .with_sense_delays(&bad_sense),
    );
    for (rule, part) in [
        ("dead-time-loss", "dt_nan_cmd"),
        ("dead-time-loss", "dt_nan_limit"),
        ("dead-time-loss", "dt_neg_limit"),
        ("sense-delay-trip", "sense_nan_fc"),
        ("sense-delay-trip", "sense_nan_lag"),
    ] {
        assert!(
            rep_nan
                .findings
                .iter()
                .any(|f| f.rule == rule && f.parts == [part] && f.level == Level::Error),
            "expected Level::Error ({rule}) for {part}: {:?}",
            rep_nan.findings
        );
    }

    // Defect E: When min_delay_margin is required and margins.phase_margin_deg is Some(60.0)
    // but margins.delay_margin is None, LoopMarginLimits::satisfied_by returns false, so
    // review_switching_timing must emit a finding instead of silently passing.
    let mut m_missing_dm = m_pos_inf.clone();
    m_missing_dm.phase_margin_deg = Some(60.0);
    m_missing_dm.gain_margin = Some(AmplitudeLevel::from_unit::<Neper>(3.0));
    m_missing_dm.peak_sensitivity = 1.2;
    m_missing_dm.peak_complementary_sensitivity = 1.1;
    m_missing_dm.delay_margin = None;
    let lim_req_dm = LoopMarginLimits::default().with_min_delay_margin(ns(500.));
    assert!(!lim_req_dm.satisfied_by(&m_missing_dm));
    let missing_dm_check = [ContinuousLoopCheck::new(
        "cont_missing_dm",
        &m_missing_dm,
        lim_req_dm,
    )];
    let rep_missing_dm = review_switching_timing(
        &SwitchingTimingSubject::new(base).with_continuous_loops(&missing_dm_check),
    );
    assert!(
        rep_missing_dm
            .findings
            .iter()
            .any(|f| f.rule == "feedback-loop-margin" && f.parts == ["cont_missing_dm"]),
        "Defect E: missing delay_margin when min_delay_margin is configured must emit a finding: {:?}",
        rep_missing_dm.findings
    );

    // Round 16: LoopMarginLimits::satisfied_by and review_switching_timing must agree on every
    // negative, infinite, or NaN limit across all 5 fields (with both gain_margin=None and Some).
    let mut m_no_gm = m_pos_inf.clone();
    m_no_gm.phase_margin_deg = Some(60.0);
    m_no_gm.gain_margin = None;
    m_no_gm.peak_sensitivity = 1.2;
    m_no_gm.peak_complementary_sensitivity = 1.1;
    m_no_gm.delay_margin = Some(ns(1000.));

    let invalid_limit_cases: [(&str, LoopMarginLimits); 15] = [
        (
            "neg_pm",
            LoopMarginLimits::new(-1.0, AmplitudeLevel::from_unit::<Neper>(1.0), 2.0, 1.5),
        ),
        (
            "neg_inf_pm",
            LoopMarginLimits::new(
                f64::NEG_INFINITY,
                AmplitudeLevel::from_unit::<Neper>(1.0),
                2.0,
                1.5,
            ),
        ),
        (
            "pos_inf_pm",
            LoopMarginLimits::new(
                f64::INFINITY,
                AmplitudeLevel::from_unit::<Neper>(1.0),
                2.0,
                1.5,
            ),
        ),
        (
            "neg_gm",
            LoopMarginLimits::new(45.0, AmplitudeLevel::from_unit::<Neper>(-1.0), 2.0, 1.5),
        ),
        (
            "neg_inf_gm",
            LoopMarginLimits::new(
                45.0,
                AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY),
                2.0,
                1.5,
            ),
        ),
        (
            "pos_inf_gm",
            LoopMarginLimits::new(
                45.0,
                AmplitudeLevel::from_unit::<Neper>(f64::INFINITY),
                2.0,
                1.5,
            ),
        ),
        (
            "neg_ms",
            LoopMarginLimits::new(45.0, AmplitudeLevel::from_unit::<Neper>(1.0), -1.0, 1.5),
        ),
        (
            "neg_inf_ms",
            LoopMarginLimits::new(
                45.0,
                AmplitudeLevel::from_unit::<Neper>(1.0),
                f64::NEG_INFINITY,
                1.5,
            ),
        ),
        (
            "pos_inf_ms",
            LoopMarginLimits::new(
                45.0,
                AmplitudeLevel::from_unit::<Neper>(1.0),
                f64::INFINITY,
                1.5,
            ),
        ),
        (
            "neg_mt",
            LoopMarginLimits::new(45.0, AmplitudeLevel::from_unit::<Neper>(1.0), 2.0, -1.0),
        ),
        (
            "neg_inf_mt",
            LoopMarginLimits::new(
                45.0,
                AmplitudeLevel::from_unit::<Neper>(1.0),
                2.0,
                f64::NEG_INFINITY,
            ),
        ),
        (
            "pos_inf_mt",
            LoopMarginLimits::new(
                45.0,
                AmplitudeLevel::from_unit::<Neper>(1.0),
                2.0,
                f64::INFINITY,
            ),
        ),
        (
            "neg_dm",
            LoopMarginLimits::default().with_min_delay_margin(Time::from_base(-1e-6)),
        ),
        (
            "neg_inf_dm",
            LoopMarginLimits::default().with_min_delay_margin(Time::from_base(f64::NEG_INFINITY)),
        ),
        (
            "pos_inf_dm",
            LoopMarginLimits::default().with_min_delay_margin(Time::from_base(f64::INFINITY)),
        ),
    ];
    for margins_case in [&m_no_gm, &m_pos_inf] {
        let checks: Vec<ContinuousLoopCheck<'_>> = invalid_limit_cases
            .iter()
            .map(|&(name, lim)| {
                assert!(
                    !lim.satisfied_by(margins_case),
                    "LoopMarginLimits::satisfied_by must reject {name}"
                );
                ContinuousLoopCheck::new(name, margins_case, lim)
            })
            .collect();
        let rep = review_switching_timing(
            &SwitchingTimingSubject::new(base).with_continuous_loops(&checks),
        );
        for &(name, _) in &invalid_limit_cases {
            assert!(
                rep.findings.iter().any(|f| {
                    f.rule == "feedback-loop-margin" && f.parts == [name] && f.level == Level::Error
                }),
                "review_switching_timing must emit Level::Error for {name}: {:?}",
                rep.findings
            );
        }
    }
}
