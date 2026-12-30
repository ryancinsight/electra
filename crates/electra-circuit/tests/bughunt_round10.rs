//! Regression tests for Round-10 bug hunt in `electra-circuit` (R10-7, R10-8, R10-9, R10-10, R10-13).
use electra_circuit::transient::circuit::qualify::{
    Campaign, Fault, GateDriver, Protection, Timeline, Trip, Window,
};
use electra_circuit::transient::circuit::{
    CircuitError, GROUND, InductanceCurve, Switch, SwitchedNetlist,
};
use electra_circuit::transient::{Capacitance, Inductance, Instant, ModeError, Time};
use electra_circuit::{ElectricCurrent, ElectricPotential, ElectricalImpedance};

fn ns(t: f64) -> Time {
    Time::from_base(t * 1e-9)
}

fn simple_switch_net() -> (SwitchedNetlist, Switch) {
    let mut net = SwitchedNetlist::new();
    let a = net.node();
    net.voltage(a, GROUND, ElectricPotential::from_base(10.0))
        .unwrap();
    let b = net.node();
    let s = net
        .switch(a, b, ElectricalImpedance::from_base(1.0))
        .unwrap();
    net.resistor(b, GROUND, ElectricalImpedance::from_base(10.0))
        .unwrap();
    net.capacitor(b, GROUND, Capacitance::from_base(1e-9))
        .unwrap();
    (net, s)
}

fn make_switches(n: usize) -> Vec<Switch> {
    let mut net = SwitchedNetlist::new();
    let node = net.node();
    (0..n)
        .map(|_| {
            net.switch(node, GROUND, ElectricalImpedance::from_base(1.0))
                .unwrap()
        })
        .collect()
}

#[test]
fn r10_7_campaign_and_follow_reject_non_positive_or_non_finite_step() {
    let (net, s) = simple_switch_net();
    let gates = Timeline::new(&[Window {
        switch: s,
        on: ns(10.0),
        off: ns(50.0),
    }])
    .unwrap();
    let circuit = net.clone().prepare::<1>().unwrap();
    let start = circuit.rest();

    for bad_step in [
        Time::from_base(-1e-9),
        Time::from_base(-0.0),
        Time::from_base(0.0),
        Time::from_base(f64::INFINITY),
        Time::from_base(f64::NEG_INFINITY),
        Time::from_base(f64::NAN),
    ] {
        let campaign = Campaign {
            net: &net,
            gates: &gates,
            devices: &[],
            protection: Protection::default(),
            length: ns(100.0),
            step: bad_step,
        };
        assert_eq!(
            campaign.run(start, [Fault::None]),
            Err(CircuitError::Mode(ModeError::Interval)),
            "step={bad_step:?} must be rejected"
        );
    }
}

#[test]
fn r10_8_timeline_gap_handles_periodic_always_on_windows() {
    let sw = make_switches(3);
    let (s0, s1, s2) = (sw[0], sw[1], sw[2]);
    let period = ns(10.0);

    // Single always-on switch has gap = -INFINITY, not -10 ns.
    let always_only = Timeline::periodic(
        &[Window {
            switch: s0,
            on: ns(0.0),
            off: ns(10.0),
        }],
        period,
        4,
    )
    .unwrap();
    let (gap, _) = always_only.gap(&[s0]).unwrap();
    assert_eq!(gap.into_base(), f64::NEG_INFINITY);

    // Two always-on switches also have gap = -INFINITY regardless of window phases.
    let both_always = Timeline::periodic(
        &[
            Window {
                switch: s0,
                on: ns(0.0),
                off: ns(10.0),
            },
            Window {
                switch: s1,
                on: ns(3.0),
                off: ns(13.0),
            },
        ],
        period,
        4,
    )
    .unwrap();
    let (gap2, _) = both_always.gap(&[s0, s1]).unwrap();
    assert_eq!(gap2.into_base(), f64::NEG_INFINITY);

    // One always-on switch (at arbitrary phase) + one switching pulse [1ns, 3ns]:
    // gap must be -2ns (full width of S1's pulse), completely independent of S0's phase!
    for phase in [0.0, 2.0, 5.0, 7.5] {
        let mixed = Timeline::periodic(
            &[
                Window {
                    switch: s0,
                    on: ns(phase),
                    off: ns(phase + 10.0),
                },
                Window {
                    switch: s1,
                    on: ns(1.0),
                    off: ns(3.0),
                },
            ],
            period,
            4,
        )
        .unwrap();
        let (gap, at) = mixed.gap(&[s0, s1]).unwrap();
        assert!(
            (gap.into_base() - (-2e-9)).abs() < 1e-18,
            "phase={phase}: expected -2ns, got {}",
            gap.into_base()
        );
        assert!(
            (at.into_base() - 2e-9).abs() < 1e-18,
            "phase={phase}: expected at=2ns, got {}",
            at.into_base()
        );
    }

    // Empty switch set or switch that never turns on still returns None.
    assert!(always_only.gap(&[]).is_none());
    assert!(always_only.gap(&[s0, s2]).is_none());
}

#[test]
fn r10_13_timeline_brief_ignores_periodic_always_on_windows() {
    let sw = make_switches(2);
    let (s0, s1) = (sw[0], sw[1]);
    let period = ns(50.0);
    let gates = Timeline::periodic(
        &[
            Window {
                switch: s0,
                on: ns(0.0),
                off: ns(50.0),
            },
            Window {
                switch: s1,
                on: ns(10.0),
                off: ns(20.0),
            },
        ],
        period,
        3,
    )
    .unwrap();
    // Limit = 40ns + 20ns = 60ns > period (50ns), so S0's window length < limit,
    // yet S0 has NO edges and must NOT be reported as a brief pulse.
    let driver = GateDriver {
        pulse: ns(40.0),
        mismatch: ns(20.0),
    };
    let briefs = gates.brief(&driver);
    assert!(
        briefs.iter().all(|(w, _)| w.switch != s0),
        "always-on switch S0 must never appear in brief(): {briefs:?}"
    );
    // S1 (10ns pulse, 40ns pause) IS legitimately reported.
    assert!(
        briefs
            .iter()
            .any(|(w, is_pulse)| w.switch == s1 && *is_pulse)
    );
}

#[test]
fn r10_9_campaign_rejects_negative_fault_stop_and_invalid_stop_plan_delays() {
    let (net, s) = simple_switch_net();
    let gates = Timeline::new(&[Window {
        switch: s,
        on: ns(10.0),
        off: ns(80.0),
    }])
    .unwrap();
    let circuit = net.clone().prepare::<1>().unwrap();
    let start = circuit.rest();

    // Negative Fault::Stop must be rejected upfront.
    let campaign = Campaign {
        net: &net,
        gates: &gates,
        devices: &[],
        protection: Protection::default(),
        length: ns(100.0),
        step: ns(5.0),
    };
    let neg_at = Instant::new(ns(-10.0)).unwrap();
    assert_eq!(
        campaign.run(start, [Fault::Stop { at: neg_at }]),
        Err(CircuitError::Mode(ModeError::Interval))
    );

    // Stop callback returning NaN, negative, or infinite delay must report Interval error (no stall).
    for bad_delay in [
        Time::from_base(f64::NAN),
        Time::from_base(-f64::NAN),
        Time::from_base(-5e-9),
        Time::from_base(f64::INFINITY),
    ] {
        let stop = move |_: Trip<'_>| vec![(bad_delay, vec![])];
        let protected = Campaign {
            net: &net,
            gates: &gates,
            devices: &[],
            protection: Protection {
                stop: Some(&stop),
                ..Protection::default()
            },
            length: ns(100.0),
            step: ns(5.0),
        };
        let report = protected
            .run(
                start,
                [Fault::Stop {
                    at: Instant::new(ns(20.0)).unwrap(),
                }],
            )
            .unwrap();
        assert_eq!(
            report.cases[0].error,
            Some(CircuitError::Mode(ModeError::Interval)),
            "bad stop delay {bad_delay:?} must fail cleanly with ModeError::Interval"
        );
    }
}

#[test]
fn r10_10_inductance_curve_saturating_rejects_zero_pieces() {
    let err = InductanceCurve::saturating(
        Inductance::from_base(10e-6),
        Inductance::from_base(2e-6),
        ElectricCurrent::from_base(5.0),
        ElectricCurrent::from_base(15.0),
        0,
    );
    assert_eq!(err.unwrap_err(), CircuitError::Component);
}
