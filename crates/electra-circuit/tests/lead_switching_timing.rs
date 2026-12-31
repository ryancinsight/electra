//! Comprehensive verification of Workstream 4: B1-B11 bug fixes, asymmetric switching &
//! lead-time budgets, pre-compensated timelines, ZVS dead-time optimization, asymmetric
//! converter losses, and waveform timing measurements.
use aequitas::systems::si::quantities::{ElectricCharge, Energy};
use electra_circuit::receiver::BlankingWindow;
use electra_circuit::semiconductor::Recovery;
use electra_circuit::transient::circuit::qualify::{
    Campaign, CommandLink, CurrentSense, DeadTimeBudget, DelayCorners, Drift, DriverTiming,
    EdgeCompensation, EdgeWindowShift, Fault, GateDriver, LeadTimeBudget, Protection, Refused,
    SwitchChargeSpec, Timeline, Window, Wiring, ZvsTransitionSpec,
};
use electra_circuit::transient::circuit::{
    CapacitanceCurve, CircuitError, GROUND, SwitchedNetlist,
};
use electra_circuit::transient::power::{
    Converter, PowerSwitch, Rectifier, SwitchingEdges, Topology,
};
use electra_circuit::transient::{Capacitance, Inductance, Time};
use electra_circuit::{
    CrossingEdge, CrossingSpec, ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency,
    Instant, MeasureError, MeasureValue, TranMeasure, TranSample, TranSignal, TranStats, Transient,
    parse,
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
fn nc(v: f64) -> ElectricCharge {
    ElectricCharge::from_base(v * 1e-9)
}
fn khz(v: f64) -> Frequency {
    Frequency::from_base(v * 1e3)
}

#[test]
fn b1_gate_driver_nan_and_negative_never_hide_shoot_through_or_brief_pulses() {
    let mut net = SwitchedNetlist::new();
    let [bus, sw_node, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    let high = net.switch(bus, sw_node, ohm(0.02)).unwrap();
    let low = net.switch(sw_node, GROUND, ohm(0.02)).unwrap();
    net.inductor(sw_node, out, henry(10e-6)).unwrap();
    let shorts = net.shorts(&Wiring::default());

    // Overlapping gates (5 ns shoot-through: gap = -5 ns).
    let overlap = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(0.),
                off: ns(105.),
            },
            Window {
                switch: low,
                on: ns(100.),
                off: ns(490.),
            },
        ],
        ns(500.),
        1,
    )
    .unwrap();

    // NaN mismatch must NOT hide shoot-through; negative mismatch must NOT hide gap <= 0.
    for bad_mismatch in [f64::NAN, -20e-9, -1e-9] {
        let drv = GateDriver {
            mismatch: Time::from_base(bad_mismatch),
            pulse: ns(5.),
        };
        assert!(!drv.is_valid());
        assert!(GateDriver::new(drv.mismatch, drv.pulse).is_err());
        assert!(overlap.tight_checked(&shorts, &drv).is_err());
        assert!(overlap.brief_checked(&drv).is_err());
        let tight = overlap.tight(&shorts, &drv);
        assert_eq!(
            tight.len(),
            1,
            "shoot-through must not hide for mismatch={bad_mismatch}"
        );
        assert!(tight[0].gap.into_base() < 0.);
    }

    // NaN pulse or mismatch in brief() must flag pulses conservatively rather than returning empty.
    let nan_pulse = GateDriver {
        mismatch: ns(2.),
        pulse: Time::from_base(f64::NAN),
    };
    assert!(!overlap.brief(&nan_pulse).is_empty());
    let neg_mismatch = GateDriver {
        mismatch: Time::from_base(-50e-9),
        pulse: ns(200.),
    };
    assert!(
        !overlap.brief(&neg_mismatch).is_empty(),
        "negative mismatch must not cancel positive pulse limit"
    );
}

#[test]
fn b2_references_guards_empty_timeline_and_validates_switches_nodes_and_step() {
    let mut net = SwitchedNetlist::new();
    let [bus, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(24.)).unwrap();
    let high = net.switch(bus, out, ohm(1.)).unwrap();
    net.resistor(out, GROUND, ohm(100.)).unwrap();
    net.capacitor(out, GROUND, farad(1e-9)).unwrap();
    let circuit = net.prepare::<1>().unwrap();

    let empty = Timeline::new(&[]).unwrap();
    let link = CommandLink {
        withstand: volt(50.),
        slew_v_per_s: 1e9,
        frame: ns(100.),
        passes: volt(1.0),
    };

    // Empty timeline on resting nodes: finite range [0, 0] and [24, 24], no [+inf, -inf].
    let seen = circuit
        .references(&empty, circuit.rest(), &[out, bus, GROUND], &link, ns(1.))
        .unwrap();
    assert_eq!(seen[0].range, [volt(0.), volt(0.)]);
    assert_eq!(seen[0].slew_v_per_s, 0.);
    assert!(seen[0].refused.is_none());
    assert!(seen[0].window.into_base().is_infinite());

    // bus rests at 24 V (> passes=1 V, <= withstand=50 V) -> Refused::Window, not Voltage.
    assert_eq!(seen[1].range, [volt(24.), volt(24.)]);
    assert_eq!(seen[1].refused, Some(Refused::Window));

    // GROUND is finite and unrefused.
    assert_eq!(seen[2].range, [volt(0.), volt(0.)]);
    assert!(seen[2].refused.is_none());

    // Invalid step must fail even on an empty timeline.
    for bad_step in [0., -1e-9, f64::NAN, f64::INFINITY] {
        assert!(
            circuit
                .references(
                    &empty,
                    circuit.rest(),
                    &[out],
                    &link,
                    Time::from_base(bad_step)
                )
                .is_err()
        );
    }

    // Foreign node index must fail even on an empty timeline.
    let mut other_net = SwitchedNetlist::new();
    let [n1, n2, n3, n4] = std::array::from_fn(|_| other_net.node());
    let _ = (n1, n2, n3);
    assert_eq!(
        circuit.references(&empty, circuit.rest(), &[n4], &link, ns(1.)),
        Err(CircuitError::Connection)
    );

    // Foreign switch index in Timeline must fail cleanly.
    let foreign_sw = other_net.switch(n1, n2, ohm(1.)).unwrap();
    let foreign_sw2 = other_net.switch(n2, n3, ohm(1.)).unwrap();
    let _ = (high, foreign_sw);
    let foreign_tl = Timeline::new(&[Window {
        switch: foreign_sw2,
        on: ns(10.),
        off: ns(20.),
    }])
    .unwrap();
    assert_eq!(
        circuit.references(&foreign_tl, circuit.rest(), &[out], &link, ns(1.)),
        Err(CircuitError::Connection)
    );
}

#[test]
fn b3_reference_exceeds_cmti_even_when_quiet_window_exists() {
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
    let circuit = net.prepare::<1>().unwrap();
    let link = CommandLink {
        withstand: volt(60.),
        slew_v_per_s: 1e9, // 1 V/ns CMTI rating; node slews at ~40 V/ns!
        frame: ns(100.),
        passes: volt(1.),
    };
    let seen = &circuit
        .references(&gates, circuit.rest(), &[out], &link, ns(1.))
        .unwrap()[0];
    // Quiet window exists -> refused is None, yet CMTI is severely violated!
    assert_eq!(seen.refused, None);
    assert!(seen.exceeds_cmti(&link));
    assert!(seen.cmti_margin_v_per_s(&link) < 0.);

    // High-CMTI isolator (100 V/ns) passes CMTI.
    let strong_link = CommandLink {
        slew_v_per_s: 1e11,
        ..link
    };
    assert!(!seen.exceeds_cmti(&strong_link));
    assert!(seen.cmti_margin_v_per_s(&strong_link) > 0.);
}

#[test]
fn b4_current_sense_checked_error_and_exact_worst_case_readout_vs_trip() {
    let sense = CurrentSense::new(
        ohm(0.05),
        0.10, // 10% shunt tolerance
        henry(2e-9),
        volt(5e-3),
        ns(20.),
        ns(5.),
    )
    .unwrap();
    let i_op = amp(10.);
    let v_coil = volt(24.);
    let l_coil = henry(4.8e-6); // di/dt = 5 A/us = 5e6 A/s
    let err = sense.checked_error(i_op, v_coil, l_coil).unwrap();

    // Direct physical worst-case verification at R_true = R_nom * (1 + spread):
    let r_nom = 0.05;
    let s = 0.10;
    let di_dt = 24. / 4.8e-6;
    let r_hi = r_nom * (1. + s);
    let v_meas_hi = (10. + di_dt * (20e-9 + 5e-9)) * r_hi + 2e-9 * di_dt + 5e-3;
    let direct_readout_err = v_meas_hi / r_nom - 10.;
    let api_readout_err = err.worst_case_readout(s).unwrap().into_base();
    assert!(
        (api_readout_err - direct_readout_err).abs() < 1e-12,
        "api={api_readout_err} direct={direct_readout_err}"
    );

    // Direct physical worst-case trip verification at R_true = R_nom * (1 - spread):
    let r_lo = r_nom * (1. - s);
    // Comparator detects when I_det * r_lo - L*di/dt - V_off = I_thresh * r_nom
    let i_det = (10. * r_nom + 2e-9 * di_dt + 5e-3) / r_lo;
    let i_actual_max = i_det + di_dt * (20e-9 + 5e-9);
    let direct_trip_overshoot = i_actual_max - 10.;
    let api_trip_overshoot = err.worst_case_trip(s).unwrap().into_base();
    assert!(
        (api_trip_overshoot - direct_trip_overshoot).abs() < 1e-12,
        "api={api_trip_overshoot} direct={direct_trip_overshoot}"
    );

    // Invalid inputs rejected cleanly.
    assert!(CurrentSense::new(ohm(0.), 0.1, henry(0.), volt(0.), ns(0.), ns(0.)).is_err());
    assert!(CurrentSense::new(ohm(0.1), -0.1, henry(0.), volt(0.), ns(0.), ns(0.)).is_err());
    assert!(sense.checked_error(i_op, v_coil, henry(0.)).is_err());
    assert!(sense.checked_error(amp(f64::NAN), v_coil, l_coil).is_err());
    assert!(err.worst_case_trip(1.0).is_err());
    assert!(err.worst_case_trip(-0.01).is_err());
    assert!(err.worst_case_readout(-0.01).is_err());
    assert!(err.worst_case_readout(f64::NAN).is_err());
}

#[test]
fn b5_campaign_fault_shift_guards_t0_finiteness_and_off_before_on_tiebreak() {
    let mut net = SwitchedNetlist::new();
    let [bus, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(10.)).unwrap();
    let sw = net.switch(bus, out, ohm(1.)).unwrap();
    net.resistor(out, GROUND, ohm(10.)).unwrap();
    net.capacitor(out, GROUND, farad(1e-9)).unwrap();

    // Switch is OFF at t = 0, pulse at [20 ns, 40 ns].
    let gates = Timeline::new(&[Window {
        switch: sw,
        on: ns(20.),
        off: ns(40.),
    }])
    .unwrap();
    let rest = net.clone().prepare::<1>().unwrap().rest();
    let campaign = Campaign {
        net: &net,
        gates: &gates,
        devices: &[],
        protection: Protection::default(),
        step: ns(1.),
        length: ns(60.),
    };

    // Shifting edge 0 (at +20 ns) by -30 ns across t = 0 must not corrupt t = 0 state.
    let report = campaign
        .run(
            rest,
            [Fault::Shift {
                edge: 0,
                by: ns(-30.),
            }],
        )
        .unwrap();
    assert!(report.cases[0].error.is_none());

    // Overflowing edges[*edge].at + *by must return Err.
    let far_gates = Timeline::new(&[Window {
        switch: sw,
        on: Time::from_base(f64::MAX * 0.6),
        off: Time::from_base(f64::MAX * 0.8),
    }])
    .unwrap();
    let far_campaign = Campaign {
        gates: &far_gates,
        ..campaign
    };
    assert!(
        far_campaign
            .run(
                rest,
                [Fault::Shift {
                    edge: 0,
                    by: Time::from_base(f64::MAX * 0.6),
                }]
            )
            .is_err()
    );
}

#[test]
fn b6_measure_rejects_nonfinite_tangent_touch_and_handles_t0_crossing() {
    let make_trace = |pts: &[(f64, f64)]| Transient {
        step: ns(1.),
        samples: pts
            .iter()
            .map(|&(t, v)| TranSample {
                time: Time::from_base(t),
                volts: vec![("v".into(), volt(v))],
                amperes: Vec::new(),
            })
            .collect(),
        residual_amperes: amp(0.),
        residual_volts: volt(0.),
        stats: TranStats::default(),
    };

    // 1. Tangent touch (0 -> 0.5 -> 0) must NOT count as a crossing of 0.5!
    let tangent = make_trace(&[(0., 0.), (1e-9, 0.5), (2e-9, 0.), (3e-9, 0.2)]);
    let spec = TranMeasure::when(
        "touch",
        CrossingSpec::voltage(
            TranSignal::Voltage("v".into()),
            volt(0.5),
            CrossingEdge::Rise(1),
            None,
        ),
    );
    assert!(matches!(
        tangent.measure(&spec),
        Err(MeasureError::NoCrossing { .. })
    ));

    // 2. Genuine crossing passing through an exact threshold sample (0 -> 0.5 -> 1.0) DOES count!
    let genuine = make_trace(&[(0., 0.), (1e-9, 0.5), (2e-9, 1.0)]);
    let MeasureValue::Time(t_hit) = genuine.measure(&spec).unwrap() else {
        panic!("expected Time");
    };
    assert!((t_hit.into_base() - 1e-9).abs() < 1e-18);

    // 3. Crossing leaving samples[0] (starts at 0.5, immediately rises to 1.0).
    let at_zero = make_trace(&[(0., 0.5), (1e-9, 1.0), (2e-9, 0.0)]);
    let MeasureValue::Time(t_zero) = at_zero.measure(&spec).unwrap() else {
        panic!("expected Time");
    };
    assert!((t_zero.into_base() - 0.).abs() < 1e-18);

    // 4. Non-finite samples rejected in both find_crossing and windowed.
    let bad = make_trace(&[(0., 0.), (1e-9, f64::NAN), (2e-9, 1.0)]);
    assert!(matches!(
        bad.measure(&spec),
        Err(MeasureError::InvalidSpec { .. })
    ));
    let avg_spec = TranMeasure::avg("avg", TranSignal::Voltage("v".into()), None, None);
    assert!(matches!(
        bad.measure(&avg_spec),
        Err(MeasureError::InvalidSpec { .. })
    ));
}

#[test]
fn b8_blanking_window_duration_overlaps_contains_and_uncovered_duration() {
    let inst = |t: f64| Instant::new(us(t)).unwrap();
    let w1 = BlankingWindow::new(inst(0.), inst(5.)).unwrap();
    let w2 = BlankingWindow::new(inst(4.), inst(8.)).unwrap();
    let w3 = BlankingWindow::new(inst(8.), inst(10.)).unwrap();
    let w_empty = BlankingWindow::new(inst(5.), inst(5.)).unwrap();

    assert!((w1.duration().into_base() - 5e-6).abs() < 1e-18);
    assert!(w1.overlaps(w2));
    assert!(!w2.overlaps(w3)); // adjacent half-open intervals do not overlap
    assert!(!w1.overlaps(w_empty));
    assert!(w1.contains_interval(inst(1.), inst(4.)));
    assert!(w1.contains_interval(inst(0.), inst(5.)));
    assert!(!w1.contains_interval(inst(0.), inst(5.1)));
    assert!(!w1.contains_interval(inst(4.), inst(2.))); // inverted

    // Union of unsorted overlapping/adjacent windows covers [0, 10) completely.
    assert_eq!(
        BlankingWindow::uncovered_duration(&[w3, w1, w2], inst(0.), inst(10.)).into_base(),
        0.
    );
    // Gap between [0, 5) and [8, 10) leaves 3 us uncovered in [0, 10).
    let uncovered = BlankingWindow::uncovered_duration(&[w3, w1], inst(0.), inst(10.));
    assert!((uncovered.into_base() - 3e-6).abs() < 1e-18);
    // Empty blanking slice leaves full interval uncovered.
    let all = BlankingWindow::uncovered_duration(&[], inst(2.), inst(7.));
    assert!((all.into_base() - 5e-6).abs() < 1e-18);
}

#[test]
fn b9_timeline_rounded_period_drift_quantifies_frequency_error() {
    let mut net = SwitchedNetlist::new();
    let [a, b] = std::array::from_fn(|_| net.node());
    let sw = net.switch(a, b, ohm(1.)).unwrap();
    // Period = 3003 ns (~333 kHz), timer step = 10 ns -> rounded period = 3000 ns -> drift = 1e-3.
    let gates = Timeline::periodic(
        &[Window {
            switch: sw,
            on: ns(0.),
            off: ns(1500.),
        }],
        ns(3003.),
        1,
    )
    .unwrap();
    assert_eq!(gates.period(), Some(ns(3003.)));
    assert_eq!(gates.repetitions(), Some(1));
    let drift = gates.rounded_period_drift(ns(10.)).unwrap().unwrap();
    assert!((drift - 1e-3).abs() < 1e-12, "drift={drift}");
    // Exact multiple -> zero drift.
    assert_eq!(gates.rounded_period_drift(ns(1.)).unwrap(), Some(0.));
    // Non-periodic -> None.
    let single = Timeline::new(&[Window {
        switch: sw,
        on: ns(0.),
        off: ns(100.),
    }])
    .unwrap();
    assert_eq!(single.rounded_period_drift(ns(10.)).unwrap(), None);
}

#[test]
fn b10_closing_at_t0_with_interrupted_current_avoids_pos_inf_low_bound() {
    let mut net = SwitchedNetlist::new();
    let [top, node] = std::array::from_fn(|_| net.node());
    net.voltage(top, GROUND, volt(10.)).unwrap();
    let coil = net.inductor(top, node, henry(1e-6)).unwrap();
    let sw = net.switch(node, GROUND, ohm(0.1)).unwrap();
    // Switch closes at exact t = 0 with inductor current = 1 A and no freewheel path when open.
    let gates = Timeline::new(&[Window {
        switch: sw,
        on: ns(0.),
        off: ns(100.),
    }])
    .unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let mut start = circuit.rest();
    circuit.set_current(&mut start, coil, amp(1.)).unwrap();

    let list = circuit
        .closings(
            &gates,
            start,
            Drift {
                edge: ns(5.),
                ring: 0.,
            },
        )
        .unwrap();
    assert_eq!(list.len(), 1);
    assert!(
        list[0].range[0].into_base().is_finite(),
        "low bound must not be +inf: {:?}",
        list[0].range
    );
    assert!(list[0].range[1].into_base().is_infinite());
}

#[test]
fn b11_converter_steady_asymmetric_matches_steady_bit_for_bit_and_separates_edges() {
    let sw = PowerSwitch {
        on: ohm(0.05),
        gate: nc(10.),
    };
    let buck = Converter {
        topology: Topology::Buck,
        input: volt(12.),
        output: volt(3.3),
        load: amp(3.),
        frequency: khz(500.),
        inductance: henry(4.7e-6),
        winding: ohm(0.02),
        capacitance: farad(47e-6),
        control: sw,
        edge: ns(12.),
        rectifier: Rectifier::Synchronous {
            switch: sw,
            body: volt(0.7),
            dead: ns(15.),
        },
        drive: volt(5.),
        quiescent: amp(1e-4),
    };

    // 1. Symmetric limit is bit-for-bit identical to steady().
    let sym = buck.steady().unwrap();
    let asym_sym = buck
        .steady_asymmetric(&SwitchingEdges::symmetric(buck.edge).unwrap())
        .unwrap();
    assert_eq!(asym_sym.point, sym);
    assert!(!asym_sym.breakdown.control_zvs);
    assert!(asym_sym.breakdown.rectifier_zvs);
    assert!(asym_sym.breakdown.control_turn_on.into_base() > 0.);
    assert!(asym_sym.breakdown.control_turn_off.into_base() > 0.);

    // 2. B11: steady_asymmetric ignores buck.edge (even NaN/negative!).
    let mut decoupled = buck;
    decoupled.edge = Time::from_base(f64::NAN);
    assert!(decoupled.steady().is_err());
    let asym_edges = SwitchingEdges::new(ns(8.), ns(20.), ns(10.), ns(15.))
        .unwrap()
        .with_reverse_recovery(nc(15.), nc(5.))
        .unwrap()
        .with_c_oss_energy(Energy::from_base(1e-7))
        .unwrap();
    let asym = decoupled.steady_asymmetric(&asym_edges).unwrap();
    assert!(asym.breakdown.control_turn_off > asym.breakdown.control_turn_on);
    assert!(asym.breakdown.reverse_recovery.into_base() > 0.);
    assert!(asym.breakdown.c_oss.into_base() > 0.);
    assert!((asym.point.switching.into_base() - asym.breakdown.total().into_base()).abs() < 1e-15);

    // 3. Forced-CCM light load (negative valley current -> second_opens < 0):
    //    sync rectifier turns off hard, control switch achieves ZVS with zero rectifier Q_rr!
    let forced_ccm = Converter {
        load: amp(0.05),
        inductance: henry(2.2e-6),
        ..buck
    };
    let zvs_pt = forced_ccm.steady_asymmetric(&asym_edges).unwrap();
    assert!(zvs_pt.edge_currents[3].into_base() < 0.);
    assert!(zvs_pt.breakdown.control_zvs);
    assert_eq!(zvs_pt.breakdown.control_turn_on.into_base(), 0.);
    assert!(zvs_pt.breakdown.rectifier_turn_off.into_base() > 0.);
    assert_eq!(zvs_pt.breakdown.reverse_recovery.into_base(), 0.);
    assert_eq!(zvs_pt.breakdown.c_oss.into_base(), 0.);
}

#[test]
fn driver_timing_switch_charge_and_current_limiting() {
    let prop_on = DelayCorners::new(ns(18.), ns(22.), ns(28.)).unwrap();
    let prop_off = DelayCorners::new(ns(14.), ns(18.), ns(24.)).unwrap();
    let driver = DriverTiming::new(
        prop_on,
        prop_off,
        ns(2.),
        ns(1.),
        ns(10.),
        volt(12.),
        volt(0.),
        ohm(1.5),
        ohm(0.8),
    )
    .unwrap()
    .with_current_limits(amp(2.0), amp(4.0))
    .unwrap();

    // Directional shrinkage checks:
    // on_pulse_shrinkage = (28 - 14 + 1) = 15 ns
    assert!((driver.on_pulse_shrinkage().into_base() - 15e-9).abs() < 1e-18);
    // off_pause_shrinkage = (24 - 18 + 1) = 7 ns
    assert!((driver.off_pause_shrinkage().into_base() - 7e-9).abs() < 1e-18);
    // PWD = |22 - 18| = 4 ns
    assert!((driver.pulse_width_distortion().into_base() - 4e-9).abs() < 1e-18);
    let gd = driver.to_gate_driver();
    assert!((gd.mismatch.into_base() - 17e-9).abs() < 1e-18);
    assert_eq!(gd.pulse, ns(10.));

    // SwitchChargeSpec with nonlinear C_oss and diode Recovery.
    let c_oss = CapacitanceCurve::steps(farad(400e-12), &[(volt(20.), farad(120e-12))]).unwrap();
    let recovery = Recovery::new(ns(40.), ns(15.)).unwrap();
    let spec = SwitchChargeSpec::new(
        volt(2.5),
        volt(4.5),
        nc(6.),
        nc(8.),
        nc(12.),
        ohm(1.0),
        ohm(1.5), // R_on total = 1.5 + 1.5 + 1.0 = 4.0 ohm -> (12 - 4.5)/4 = 1.875 A (< 2.0 A limit)
        ohm(0.2), // R_off total = 0.8 + 0.2 + 1.0 = 2.0 ohm -> (4.5 - 0)/2 = 2.25 A (< 4.0 A limit)
    )
    .unwrap()
    .with_post_plateau_charge(nc(10.))
    .unwrap()
    .with_capacitance_curve(c_oss)
    .with_recovery(recovery);

    let times = spec.switching_times(&driver, volt(48.), amp(10.)).unwrap();
    assert!((times.i_gate_on.into_base() - 1.875).abs() < 1e-12);
    assert!((times.i_gate_off.into_base() - 2.25).abs() < 1e-12);
    assert!((times.t_miller_on.into_base() - 12e-9 / 1.875).abs() < 1e-18);
    assert!((times.t_miller_off.into_base() - 12e-9 / 2.25).abs() < 1e-18);
    assert!(times.t_d_on.into_base() > 0. && times.t_d_off.into_base() > 0.);
    assert!(times.t_rr.into_base() > 0. && times.q_rr.into_base() > 0.);
    assert!(times.q_oss.unwrap().into_base() > 0. && times.e_oss.unwrap().into_base() > 0.);

    // Verify i_source_max clamping when R_g_on is small.
    let limited_driver = DriverTiming::new(
        prop_on,
        prop_off,
        ns(0.),
        ns(0.),
        ns(5.),
        volt(12.),
        volt(0.),
        ohm(0.1),
        ohm(0.1),
    )
    .unwrap()
    .with_current_limits(amp(1.0), amp(1.5))
    .unwrap();
    let clamped_spec = SwitchChargeSpec::new(
        volt(2.5),
        volt(4.5),
        nc(6.),
        nc(8.),
        nc(12.),
        ohm(0.1),
        ohm(0.1),
        ohm(0.1),
    )
    .unwrap();
    let clamped = clamped_spec
        .switching_times(&limited_driver, volt(48.), amp(10.))
        .unwrap();
    assert!((clamped.i_gate_on.into_base() - 1.0).abs() < 1e-12);
    assert!((clamped.i_gate_off.into_base() - 1.5).abs() < 1e-12);
    assert!((clamped.t_miller_on.into_base() - 12e-9).abs() < 1e-18);
}

#[test]
fn lead_time_budget_precompensation_equivalence_and_asymmetric_gaps() {
    let mut net = SwitchedNetlist::new();
    let [bus, sw, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    let high = net.switch(bus, sw, ohm(0.01)).unwrap();
    let low = net.switch(sw, GROUND, ohm(0.01)).unwrap();
    net.inductor(sw, out, henry(10e-6)).unwrap();
    let shorts = net.shorts(&Wiring::default());

    // Dead time = 20 ns on both transitions.
    let nominal = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(0.),
                off: ns(230.),
            },
            Window {
                switch: low,
                on: ns(250.),
                off: ns(480.),
            },
        ],
        ns(500.),
        1,
    )
    .unwrap();

    // Asymmetric budget: turn-on [10, 15, 20] ns, turn-off [35, 45, 55] ns.
    // Uncompensated: off_max - on_min = 55 - 10 = 45 ns > 20 ns dead time -> -25 ns overlap!
    // Precompensated: uncertainty = (-5 ns, +10 ns) -> 15 ns total < 20 ns -> +5 ns safe gap!
    let budget = LeadTimeBudget::new(
        DelayCorners::new(ns(10.), ns(15.), ns(20.)).unwrap(),
        DelayCorners::new(ns(35.), ns(45.), ns(55.)).unwrap(),
    )
    .unwrap();

    let raw_gaps = nominal
        .tight_asymmetric(&shorts, |_| budget.command_conduction_bounds())
        .unwrap();
    assert_eq!(raw_gaps.len(), 1);
    assert!((raw_gaps[0].effective_gap.into_base() - (-25e-9)).abs() < 1e-18);

    // Precompensate timeline and check with command_conduction_bounds() vs nominal with precompensated_uncertainty().
    let precomp = nominal.precompensated(|_| budget.compensation()).unwrap();
    let via_precomp = precomp
        .tight_asymmetric_within(&shorts, |_| budget.command_conduction_bounds(), ns(10.))
        .unwrap();
    let via_unc = nominal
        .tight_asymmetric_within(&shorts, |_| budget.precompensated_uncertainty(), ns(10.))
        .unwrap();
    assert_eq!(via_precomp.len(), 1);
    assert_eq!(via_unc.len(), 1);
    assert!(
        (via_precomp[0].effective_gap.into_base() - 5e-9).abs() < 1e-18,
        "got {:?}",
        via_precomp[0].effective_gap
    );
    assert!(
        (via_precomp[0].effective_gap.into_base() - via_unc[0].effective_gap.into_base()).abs()
            < 1e-18
    );

    // precompensated_shifted keeps single-shot timeline edges >= 0.
    let shot = Timeline::new(&[Window {
        switch: high,
        on: ns(10.),
        off: ns(100.),
    }])
    .unwrap();
    let shifted = shot
        .precompensated_shifted(
            |_| EdgeCompensation {
                advance_on: ns(15.),
                advance_off: ns(45.),
            },
            ns(50.),
        )
        .unwrap();
    assert!((shifted.windows()[0].on.into_base() - 45e-9).abs() < 1e-18);
    assert!((shifted.windows()[0].off.into_base() - 105e-9).abs() < 1e-18);

    // required_command_lead = frame + max(on_max, off_max).
    let link = CommandLink {
        withstand: volt(60.),
        slew_v_per_s: 1e10,
        frame: ns(30.),
        passes: volt(1.),
    };
    let req = budget.required_command_lead(&link).unwrap();
    assert!((req.into_base() - 85e-9).abs() < 1e-18);
}

#[test]
fn zvs_constant_current_resonant_lc_and_dead_time_budget_body_diode_loss() {
    // 1. Constant-current ZVS with linear C = 200 pF, V_bus = 400 V, I = 4 A -> t_zvs = 20 ns.
    let cc = ZvsTransitionSpec::constant_current(volt(400.), amp(4.), farad(200e-12))
        .unwrap()
        .evaluate()
        .unwrap();
    assert!(cc.achieved);
    assert!((cc.t_zvs.unwrap().into_base() - 20e-9).abs() < 1e-18);
    assert_eq!(cc.i_at_zvs.unwrap(), amp(4.));
    assert!(cc.t_zvs_max.is_none());

    // 2. Resonant LC ZVS (unloaded LC tank: L = 10 uH, C = 250 pF, Z0 = 200 ohm, V_bus = 400 V).
    //    I0 = 2.5 A -> I0*Z0 = 500 V > 400 V -> ZVS achieved!
    let lc = ZvsTransitionSpec::resonant_lc(
        volt(400.),
        amp(2.5),
        henry(10e-6),
        farad(250e-12),
        volt(0.),
    )
    .unwrap()
    .evaluate()
    .unwrap();
    assert!(lc.achieved);
    let omega0 = (10e-6_f64 * 250e-12).sqrt().recip();
    let expected_tzvs = (400.0_f64 / 500.0).asin() / omega0;
    let expected_izvs = (2.5_f64 * 2.5 - 2.0_f64 * 2.0).sqrt(); // 1.5 A
    let expected_tmax = expected_tzvs + 10e-6 * expected_izvs / 400.;
    assert!((lc.t_zvs.unwrap().into_base() - expected_tzvs).abs() < 1e-15);
    assert!((lc.i_at_zvs.unwrap().into_base() - expected_izvs).abs() < 1e-12);
    assert!((lc.t_zvs_max.unwrap().into_base() - expected_tmax).abs() < 1e-15);

    // 3. Resonant LC ZVS miss: I0 = 1.5 A -> I0*Z0 = 300 V < 400 V -> residual = 100 V.
    let miss = ZvsTransitionSpec::resonant_lc(
        volt(400.),
        amp(1.5),
        henry(10e-6),
        farad(250e-12),
        volt(0.),
    )
    .unwrap()
    .evaluate()
    .unwrap();
    assert!(!miss.achieved);
    assert!((miss.residual_voltage.into_base() - 100.).abs() < 1e-12);
    assert!((miss.hard_switch_energy.into_base() - 0.5 * 250e-12 * 100. * 100.).abs() < 1e-15);

    // 4. DeadTimeBudget & body-diode conduction loss.
    let bud_sw = LeadTimeBudget::new(
        DelayCorners::new(ns(10.), ns(15.), ns(20.)).unwrap(),
        DelayCorners::new(ns(20.), ns(25.), ns(30.)).unwrap(),
    )
    .unwrap();
    let dt = DeadTimeBudget::new(&bud_sw, &bud_sw, ns(5.), ns(12.), Some(cc)).unwrap();
    // t_dead_min = 30 - 10 + 5 = 25 ns; with_rr = 37 ns; nom_asym = 25 - 15 = 10 ns
    // zvs_cmd = 20 + 10 = 30 ns -> t_dead_opt = max(25, 30) = 30 ns
    assert!((dt.t_dead_min.into_base() - 25e-9).abs() < 1e-18);
    assert!((dt.t_dead_min_with_rr.into_base() - 37e-9).abs() < 1e-18);
    assert!((dt.t_dead_opt.into_base() - 30e-9).abs() < 1e-18);

    // At commanded dead time = 50 ns -> effective = 40 ns -> t_bd = 40 - 20 = 20 ns
    // P_bd = 0.7 V * 4 A * 20 ns * 100 kHz = 5.6 mW
    let p_bd = dt
        .body_diode_loss(ns(50.), volt(0.7), amp(4.), khz(100.))
        .unwrap();
    assert!((p_bd.into_base() - 5.6e-3).abs() < 1e-12);
}

#[test]
fn waveform_timing_measurements_rise_fall_prop_skew_duty_dead_setup_hold_settling() {
    // Synthesize exact piecewise-linear gate, data, clock, and step-response waveforms.
    let mut samples = Vec::new();
    let n = 400;
    let dt = 1e-9; // 1 ns steps over 400 ns
    for k in 0..=n {
        let t = k as f64 * dt;
        // Ramp helper: 0 -> 1 over [a, b], 1 -> 0 over [c, d]
        let pulse = |t: f64, a: f64, b: f64, c: f64, d: f64| -> f64 {
            if t <= a {
                0.
            } else if t < b {
                (t - a) / (b - a)
            } else if t <= c {
                1.
            } else if t < d {
                1. - (t - c) / (d - c)
            } else {
                0.
            }
        };
        // Two 200 ns cycles of input PWM (rise 10..20 ns, fall 90..100 ns -> 40% duty).
        let tc = t % 200e-9;
        let vin = 5.0 * pulse(tc, 10e-9, 20e-9, 90e-9, 100e-9);
        // Output delayed by +12 ns on rise, +18 ns on fall (PWD = 6 ns).
        let vout = 5.0 * pulse(tc, 22e-9, 32e-9, 108e-9, 118e-9);
        // Complementary low-side gate WITH 20 ns dead time: rises 120..124, falls 190..194.
        let vlow_safe = 5.0 * pulse(tc, 120e-9, 124e-9, 190e-9, 194e-9);
        // Complementary low-side gate WITH 5 ns SHOOT-THROUGH overlap!
        // High falls through 2.5 V at 95 ns; low_overlap rises through 2.5 V at 90 ns -> -5 ns!
        let vlow_overlap = 5.0 * pulse(tc, 88e-9, 92e-9, 190e-9, 194e-9);
        // Clock rises at 150 ns; data changes at 140 ns (setup = 10 ns) and 156 ns (hold = 6 ns).
        let vclk = if t < 149e-9 {
            0.
        } else if t < 151e-9 {
            5. * (t - 149e-9) / 2e-9
        } else {
            5.
        };
        let vdata = 5.0 * pulse(t, 139e-9, 141e-9, 155e-9, 157e-9);
        // Underdamped settling to 1.0 V: 1 - exp(-t / 30ns)
        let vsettle = 1.0 - (-t / 30e-9).exp();

        samples.push(TranSample {
            time: Time::from_base(t),
            volts: vec![
                ("in".into(), volt(vin)),
                ("out".into(), volt(vout)),
                ("low_safe".into(), volt(vlow_safe)),
                ("low_ov".into(), volt(vlow_overlap)),
                ("clk".into(), volt(vclk)),
                ("data".into(), volt(vdata)),
                ("settle".into(), volt(vsettle)),
            ],
            amperes: Vec::new(),
        });
    }
    let trace = Transient {
        step: ns(1.),
        samples,
        residual_amperes: amp(0.),
        residual_volts: volt(0.),
        stats: TranStats::default(),
    };

    let s_in = TranSignal::Voltage("in".into());
    let s_out = TranSignal::Voltage("out".into());
    let s_low_safe = TranSignal::Voltage("low_safe".into());
    let s_low_ov = TranSignal::Voltage("low_ov".into());
    let s_clk = TranSignal::Voltage("clk".into());
    let s_data = TranSignal::Voltage("data".into());
    let s_settle = TranSignal::Voltage("settle".into());

    // 1. Rise / fall time (10% to 90% of 5 V = 0.5 V to 4.5 V over 10 ns ramp = 8 ns).
    let tr = trace.measure_rise_time(&s_in, 0.5, 4.5, 1, None).unwrap();
    let tf = trace.measure_fall_time(&s_in, 4.5, 0.5, 1, None).unwrap();
    assert!((tr.into_base() - 8e-9).abs() < 1e-12, "tr={tr:?}");
    assert!((tf.into_base() - 8e-9).abs() < 1e-12, "tf={tf:?}");
    // TranMeasure constructor matches.
    let MeasureValue::Time(tr_m) = trace
        .measure(&TranMeasure::rise_time(
            "tr",
            s_in.clone(),
            0.5,
            4.5,
            1,
            None,
        ))
        .unwrap()
    else {
        panic!("expected Time");
    };
    assert!((tr_m.into_base() - 8e-9).abs() < 1e-12);

    // 2. Propagation delay (t_PLH = 12 ns, t_PHL = 18 ns, PWD = 6 ns).
    let prop = trace
        .measure_propagation_delay(&s_in, &s_out, 2.5, 2.5, false, None)
        .unwrap();
    assert!((prop.t_plh.unwrap().into_base() - 12e-9).abs() < 1e-12);
    assert!((prop.t_phl.unwrap().into_base() - 18e-9).abs() < 1e-12);
    assert!((prop.pulse_width_distortion.unwrap().into_base() - 6e-9).abs() < 1e-12);

    // 3. Skew = +12 ns on rise 1.
    let skew = trace
        .measure_skew(&s_in, &s_out, 2.5, CrossingEdge::Rise(1), None)
        .unwrap();
    assert!((skew.into_base() - 12e-9).abs() < 1e-12);

    // 4. Duty cycle: period = 200 ns, t_on = 80 ns, duty = 0.40, freq = 5 MHz.
    let dc = trace.measure_duty_cycle(&s_in, 2.5, 1, None).unwrap();
    assert!((dc.period.into_base() - 200e-9).abs() < 1e-12);
    assert!((dc.t_on.into_base() - 80e-9).abs() < 1e-12);
    assert!((dc.duty.into_base() - 0.4).abs() < 1e-6);
    assert!((dc.frequency.into_base() - 5e6).abs() < 1.0);

    // 5. Dead time (safe = +27 ns H->L and +23 ns L->H; overlap = -5 ns negative dead time!).
    let dt_safe = trace
        .measure_dead_time(&s_in, &s_low_safe, 2.5, None)
        .unwrap();
    assert!(!dt_safe.has_shoot_through);
    assert_eq!(dt_safe.max_overlap.into_base(), 0.);
    assert!((dt_safe.high_to_low[0].into_base() - 27e-9).abs() < 1e-12);
    assert!((dt_safe.low_to_high[0].into_base() - 23e-9).abs() < 1e-12);

    let dt_ov = trace
        .measure_dead_time(&s_in, &s_low_ov, 2.5, None)
        .unwrap();
    assert!(dt_ov.has_shoot_through);
    assert!(
        (dt_ov.high_to_low[0].into_base() - (-5e-9)).abs() < 1e-12,
        "shoot-through must report -5 ns, got {:?}",
        dt_ov.high_to_low
    );
    assert!((dt_ov.max_overlap.into_base() - 5e-9).abs() < 1e-12);
    assert!((dt_ov.min_dead_time.into_base() - (-5e-9)).abs() < 1e-12);

    // 6. Setup & hold: setup = 10 ns, hold = 6 ns around clock at 150 ns.
    let sh = trace
        .measure_setup_hold(&s_data, &s_clk, 2.5, 2.5, CrossingEdge::Rise(1), None)
        .unwrap();
    assert!((sh.clock_time.into_base() - 150e-9).abs() < 1e-12);
    assert!((sh.setup_time.unwrap().into_base() - 10e-9).abs() < 1e-12);
    assert!((sh.hold_time.unwrap().into_base() - 6e-9).abs() < 1e-12);

    // 7. Settling time: 1 - exp(-t/30ns) enters 2% band at 30ns * ln(50) = 117.36 ns.
    let settle = trace
        .measure_settling_time(&s_settle, 1.0, 0.02, None)
        .unwrap();
    assert!(settle.settled);
    let want_ts = 30e-9 * 50.0_f64.ln();
    assert!(
        (settle.settling_time.unwrap().into_base() - want_ts).abs() < 2e-10,
        "got {:?}, want {want_ts}",
        settle.settling_time
    );

    // 8. Also check real SPICE transient run with measure_rise_time / measure_settling_time.
    let deck = "\
V1 in 0 PULSE(0 1 0 1p 1p 10n 20n)
R1 in out 1k
C1 out 0 1p
.tran 10p 6n
.end
";
    let run = parse(deck).unwrap().transient().unwrap();
    let tr_rc = run
        .measure_rise_time(&TranSignal::Voltage("out".into()), 0.1, 0.9, 1, None)
        .unwrap();
    // Analytic 10%-90% RC rise time = tau * ln(9) = 2.1972 ns.
    let want_tr = 1e-9 * 9.0_f64.ln();
    assert!(
        (tr_rc.into_base() - want_tr).abs() / want_tr < 1e-2,
        "tr_rc={tr_rc:?} want={want_tr}"
    );
}

#[test]
fn multi_period_shifted_gap_and_vanished_pulse_handling() {
    use electra_circuit::transient::circuit::qualify::EdgeWindowShift;

    let mut net = SwitchedNetlist::new();
    let [bus, sw_node, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    let high = net.switch(bus, sw_node, ohm(0.02)).unwrap();
    let low = net.switch(sw_node, GROUND, ohm(0.02)).unwrap();
    net.inductor(sw_node, out, henry(2e-6)).unwrap();
    let shorts = net.shorts(&Wiring::default());

    // 10 MHz (100 ns period) half-bridge with 5 ns nominal dead time:
    // H = [0, 45 ns], L = [50, 95 ns].
    let tl = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(0.),
                off: ns(45.),
            },
            Window {
                switch: low,
                on: ns(50.),
                off: ns(95.),
            },
        ],
        ns(100.),
        1,
    )
    .unwrap();

    // Multi-period isolator+driver propagation delay (200 ns on, 210 ns off = 2+ periods!).
    // Shifted conduction envelopes mod 100 ns are [0, 55 ns] and [50, 105 ns] -> 5 ns shoot-through!
    let multi_shift = EdgeWindowShift {
        on_shift: ns(200.),
        off_shift: ns(210.),
    };
    let gaps = tl.tight_asymmetric(&shorts, |_| multi_shift).unwrap();
    assert_eq!(
        gaps.len(),
        1,
        "multi-period shift must still detect shoot-through"
    );
    assert!(
        (gaps[0].effective_gap.into_base() - (-5e-9)).abs() < 1e-12,
        "expected -5 ns effective gap, got {:?}",
        gaps[0].effective_gap
    );

    // A pulse completely swallowed by shifts (shifted_dur <= 0) never conducts -> no shoot-through.
    let swallowed = tl
        .tight_asymmetric(&shorts, |s| {
            if s == high {
                EdgeWindowShift {
                    on_shift: ns(60.),
                    off_shift: ns(0.),
                }
            } else {
                EdgeWindowShift::default()
            }
        })
        .unwrap();
    assert!(swallowed.is_empty());
}

#[test]
fn step_discontinuity_crossings_and_contained_dead_time_overlap() {
    let make_trace = |pts: &[(f64, f64, f64)]| Transient {
        step: ns(1.),
        samples: pts
            .iter()
            .map(|&(t, vh, vl)| TranSample {
                time: Time::from_base(t),
                volts: vec![("h".into(), volt(vh)), ("l".into(), volt(vl))],
                amperes: Vec::new(),
            })
            .collect(),
        residual_amperes: amp(0.),
        residual_volts: volt(0.),
        stats: TranStats::default(),
    };

    // 1. Step discontinuity with duplicate timestamp (1 ns, -1 V) -> (1 ns, +1 V).
    let step_trace = make_trace(&[
        (0.0, -1.0, 0.0),
        (1e-9, -1.0, 0.0),
        (1e-9, 1.0, 0.0),
        (2e-9, 1.5, 0.0),
        (3e-9, 1.5, 0.0),
        (3e-9, -1.0, 0.0),
        (4e-9, -1.0, 0.0),
    ]);
    let s_h = TranSignal::Voltage("h".into());
    let s_l = TranSignal::Voltage("l".into());
    let t_rise = step_trace
        .measure(&TranMeasure::when(
            "step_rise",
            CrossingSpec::voltage(s_h.clone(), volt(0.0), CrossingEdge::Rise(1), None),
        ))
        .unwrap();
    assert!((t_rise.into_base() - 1e-9).abs() < 1e-15, "got {t_rise:?}");
    let t_fall = step_trace
        .measure(&TranMeasure::when(
            "step_fall",
            CrossingSpec::voltage(s_h.clone(), volt(0.0), CrossingEdge::Fall(1), None),
        ))
        .unwrap();
    assert!((t_fall.into_base() - 3e-9).abs() < 1e-15, "got {t_fall:?}");

    // 2. Contained shoot-through: H = [100 ns, 300 ns], L = [200 ns, 250 ns] -> overlap = 50 ns,
    //    min_dead_time must be -50 ns (not -150 ns!).
    let contained = make_trace(&[
        (0.0, 0.0, 0.0),
        (100e-9, 0.0, 0.0),
        (100e-9, 5.0, 0.0),
        (200e-9, 5.0, 0.0),
        (200e-9, 5.0, 5.0),
        (250e-9, 5.0, 5.0),
        (250e-9, 5.0, 0.0),
        (300e-9, 5.0, 0.0),
        (300e-9, 0.0, 0.0),
        (400e-9, 0.0, 0.0),
    ]);
    let dt = contained.measure_dead_time(&s_h, &s_l, 2.5, None).unwrap();
    assert!(dt.has_shoot_through);
    assert!(
        (dt.max_overlap.into_base() - 50e-9).abs() < 1e-12,
        "max_overlap={:?}",
        dt.max_overlap
    );
    assert!(
        (dt.min_dead_time.into_base() - (-50e-9)).abs() < 1e-12,
        "min_dead_time={:?}",
        dt.min_dead_time
    );
}

#[test]
fn nonlinear_coss_resonant_zvs_uses_exact_energy_balance() {
    // Super-junction MOSFET style C_oss(V): 2000 pF below 25 V, 40 pF above 25 V.
    // At V_bus = 400 V:
    //   Q_oss(400 V) = 2000p * 25 + 40p * 375 = 65 nC -> C_q = 162.5 pF -> 0.5*C_q*V^2 = 13.0 uJ
    //   E_oss(400 V) = 0.5*2000p*25^2 + 0.5*40p*(400^2 - 25^2) = 0.625 uJ + 3.1875 uJ = 3.8125 uJ!
    // Notice 0.5*C_q*V^2 is >3.4x larger than the true stored energy E_oss(400 V)!
    let curve = CapacitanceCurve::steps(farad(2000e-12), &[(volt(25.0), farad(40e-12))]).unwrap();
    let v_bus = volt(400.0);
    let e_oss = curve.energy(v_bus).into_base();
    assert!((e_oss - 3.8125e-6).abs() < 1e-12);

    // Choose L = 10 uH and i0 = 1.0 A -> E_ind = 0.5 * 10u * 1^2 = 5.0 uJ > E_oss (3.8125 uJ),
    // yet E_ind (5.0 uJ) << 0.5 * C_q * V^2 (13.0 uJ)!
    let l = henry(10e-6);
    let spec_hit =
        ZvsTransitionSpec::resonant_lc_curve(v_bus, amp(1.0), l, curve.clone(), volt(0.0)).unwrap();
    let res = spec_hit.evaluate().unwrap();
    assert!(
        res.achieved,
        "exact energy balance (5.0 uJ > 3.8125 uJ) must achieve ZVS"
    );
    // Exact remaining current: 0.5 * L * i_zvs^2 = 5.0 uJ - 3.8125 uJ = 1.1875 uJ.
    let want_i_zvs = (2.0 * (5.0e-6 - e_oss) / 10e-6).sqrt();
    assert!(
        (res.i_at_zvs.unwrap().into_base() - want_i_zvs).abs() < 1e-12,
        "got={:?} want={want_i_zvs}",
        res.i_at_zvs
    );
    // Cross-check t_zvs against analytic 2-piece integration:
    //   Piece 1 [0, 25]: C1 = 2000 pF, w1 = 1/sqrt(L C1), Z1 = sqrt(L/C1), t1 = asin(25/(1*Z1))/w1
    //   Piece 2 [25, 400]: C2 = 40 pF, i_25 = sqrt(2*(5u - 0.625u)/L), A2 = hypot(25, i_25*Z2)
    let w1 = (10e-6 * 2000e-12_f64).sqrt().recip();
    let z1 = (10e-6 / 2000e-12_f64).sqrt();
    let t1 = (25.0 / z1).asin() / w1;
    let i_25 = (2.0_f64 * (5.0e-6 - 0.625e-6) / 10e-6).sqrt();
    let w2 = (10e-6 * 40e-12_f64).sqrt().recip();
    let z2 = (10e-6 / 40e-12_f64).sqrt();
    let a2 = 25.0_f64.hypot(i_25 * z2);
    let t2 = ((400.0 / a2).asin() - 25.0_f64.atan2(i_25 * z2)) / w2;
    assert!(
        (res.t_zvs.unwrap().into_base() - (t1 + t2)).abs() < 1e-15,
        "t_zvs={:?} want={}",
        res.t_zvs,
        t1 + t2
    );

    // Miss case: E_ind = 2.0 uJ < E_oss (3.8125 uJ) -> peaks above 25 V in piece 2:
    // 0.625 uJ + 0.5*40p*(v_peak^2 - 25^2) = 2.0 uJ -> v_peak = sqrt(25^2 + 1.375e-6 / 20e-12)
    let i_miss = (2.0 * 2.0e-6 / 10e-6_f64).sqrt();
    let spec_miss =
        ZvsTransitionSpec::resonant_lc_curve(v_bus, amp(i_miss), l, curve.clone(), volt(0.0))
            .unwrap();
    let miss = spec_miss.evaluate().unwrap();
    assert!(!miss.achieved);
    let want_vpeak = (25.0_f64 * 25.0 + (2.0e-6 - 0.625e-6) / (0.5 * 40e-12)).sqrt();
    assert!(
        (miss.v_peak.into_base() - want_vpeak).abs() < 1e-9,
        "got={:?} want={want_vpeak}",
        miss.v_peak
    );
    let q_bus = curve.stored(v_bus).into_base();
    let q_pk = curve.stored(volt(want_vpeak)).into_base();
    let e_pk = curve.energy(volt(want_vpeak)).into_base();
    let want_hard_e = 400.0 * (q_bus - q_pk) - (e_oss - e_pk);
    assert!(
        (miss.hard_switch_energy.into_base() - want_hard_e).abs() < 1e-15,
        "got={:?} want={want_hard_e}",
        miss.hard_switch_energy
    );
}

#[test]
fn converter_steady_asymmetric_zvs_requires_surviving_current_at_both_edges() {
    let sw = PowerSwitch {
        on: ohm(0.05),
        gate: nc(10.),
    };
    let edges = SwitchingEdges::new(ns(8.), ns(20.), ns(10.), ns(15.))
        .unwrap()
        .with_reverse_recovery(nc(15.), nc(5.))
        .unwrap()
        .with_c_oss_energy(Energy::from_base(1e-7))
        .unwrap();

    // 1. Control-on edge: second_opens < 0, but dead time is long enough that negative current
    //    ramps back to 0.0 before control closes (`close == 0.0`) -> NO control_zvs, C_oss NOT zeroed!
    //    With V_in=12V, V_out=3.3V, L=10uH: di/dt during dead time = (12+0.7-3.3)/10uH ~ 0.94 A/us.
    //    At f_sw=500 kHz (T=2us), dead=250ns -> delta_i ~ 0.235 A. Light load I_load=0.1A gives
    //    small negative second_opens that hits zero before t=period.
    let buck_lose_ctrl_zvs = Converter {
        topology: Topology::Buck,
        input: volt(12.),
        output: volt(3.3),
        load: amp(0.1),
        frequency: khz(500.),
        inductance: henry(10e-6),
        winding: ohm(0.02),
        capacitance: farad(47e-6),
        control: sw,
        edge: ns(12.),
        rectifier: Rectifier::Synchronous {
            switch: sw,
            body: volt(0.7),
            dead: ns(250.),
        },
        drive: volt(5.),
        quiescent: amp(1e-4),
    };
    let pt1 = buck_lose_ctrl_zvs.steady_asymmetric(&edges).unwrap();
    let [close1, _open1, _sec_close1, sec_open1] =
        pt1.edge_currents.map(ElectricCurrent::into_base);
    assert!(
        sec_open1 < 0.0 && close1 == 0.0,
        "expected second_opens < 0 and close == 0, got edge_currents={:?}",
        pt1.edge_currents
    );
    assert!(
        !pt1.breakdown.control_zvs,
        "control_zvs must be false when reverse current decays to 0 before control closes"
    );
    assert!(
        pt1.breakdown.c_oss.into_base() > 0.0,
        "c_oss loss must not be zeroed when control_zvs is lost"
    );
    assert!(
        pt1.breakdown.rectifier_turn_off.into_base() > 0.0,
        "rectifier still turned off hard against negative second_opens"
    );

    // 2. Rectifier-on edge: open > 0 and synchronous rectifier, but dead time is long enough that
    //    positive inductor current decays to 0.0 before rectifier closes (`second_closes == 0.0`)
    //    -> NO rectifier_zvs!
    //    Use V_in=12V, V_out=8V, L=10uH: di/dt during control-off dead time = -(8+0.7)/10uH = -0.87 A/us.
    //    At f_sw=500 kHz, dead=350ns -> delta_i ~ -0.30 A; very light load so open > 0 is smaller than 0.30 A!
    let buck_lose_rect_zvs = Converter {
        topology: Topology::Buck,
        input: volt(12.),
        output: volt(8.0),
        load: amp(0.02),
        frequency: khz(500.),
        inductance: henry(15e-6),
        winding: ohm(0.02),
        capacitance: farad(47e-6),
        control: sw,
        edge: ns(12.),
        rectifier: Rectifier::Synchronous {
            switch: sw,
            body: volt(0.7),
            dead: ns(350.),
        },
        drive: volt(5.),
        quiescent: amp(1e-4),
    };
    let pt2 = buck_lose_rect_zvs.steady_asymmetric(&edges).unwrap();
    let [_close2, open2, sec_close2, _sec_open2] =
        pt2.edge_currents.map(ElectricCurrent::into_base);
    assert!(
        open2 > 0.0 && sec_close2 == 0.0,
        "expected open > 0 and second_closes == 0, got edge_currents={:?}",
        pt2.edge_currents
    );
    assert!(
        !pt2.breakdown.rectifier_zvs,
        "rectifier_zvs must be false when positive current decays to 0 before sync rectifier closes"
    );

    // 3. Diode rectifier with open > 0 still reports rectifier_zvs = true (passive diode commutation).
    let buck_diode = Converter {
        rectifier: Rectifier::Diode {
            drop: volt(0.5),
            on: ohm(0.05),
        },
        ..buck_lose_rect_zvs
    };
    let pt3 = buck_diode.steady_asymmetric(&edges).unwrap();
    assert!(pt3.edge_currents[1].into_base() > 0.0);
    assert!(pt3.breakdown.rectifier_zvs);
}

#[test]
fn timeline_shifted_gap_merges_overlapping_adjacent_and_full_period_intervals() {
    let mut net = SwitchedNetlist::new();
    let [bus, sw, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    let high = net.switch(bus, sw, ohm(0.01)).unwrap();
    let low = net.switch(sw, GROUND, ohm(0.01)).unwrap();
    net.inductor(sw, out, henry(10e-6)).unwrap();
    let shorts = net.shorts(&Wiring::default());

    // 1. Aperiodic: high has two pulses [0, 50 ns] and [60, 110 ns].
    //    Extending off_shift by +20 ns makes them [0, 70 ns] and [60, 130 ns] -> merged [0, 130 ns].
    //    Low is [0, 130 ns] with zero shift -> exact overlap depth must be -130 ns (not understated!).
    let aperiodic = Timeline::new(&[
        Window {
            switch: high,
            on: ns(0.),
            off: ns(50.),
        },
        Window {
            switch: high,
            on: ns(60.),
            off: ns(110.),
        },
        Window {
            switch: low,
            on: ns(0.),
            off: ns(130.),
        },
    ])
    .unwrap();
    let gaps = aperiodic
        .tight_asymmetric(&shorts, |s| {
            if s == high {
                EdgeWindowShift {
                    on_shift: ns(0.),
                    off_shift: ns(20.),
                }
            } else {
                EdgeWindowShift::default()
            }
        })
        .unwrap();
    assert_eq!(gaps.len(), 1);
    assert!(
        (gaps[0].effective_gap.into_base() - (-130e-9)).abs() < 1e-18,
        "merged aperiodic overlap must be -130 ns, got {:?}",
        gaps[0].effective_gap
    );

    // 2. Periodic full-period merge: period = 100 ns, high has [0, 45 ns] and [50, 95 ns].
    //    With off_shift = +10 ns, shifted pulses [0, 55 ns] and [50, 105 ns] cover the full period
    //    -> high becomes always-on!
    //    Against low [20, 40 ns] (zero shift), overlap must equal low's full duration -20 ns.
    let periodic = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(0.),
                off: ns(45.),
            },
            Window {
                switch: high,
                on: ns(50.),
                off: ns(95.),
            },
            Window {
                switch: low,
                on: ns(20.),
                off: ns(40.),
            },
        ],
        ns(100.),
        1,
    )
    .unwrap();
    let pgaps = periodic
        .tight_asymmetric(&shorts, |s| {
            if s == high {
                EdgeWindowShift {
                    on_shift: ns(0.),
                    off_shift: ns(10.),
                }
            } else {
                EdgeWindowShift::default()
            }
        })
        .unwrap();
    assert_eq!(pgaps.len(), 1);
    assert!(
        (pgaps[0].effective_gap.into_base() - (-20e-9)).abs() < 1e-18,
        "always-on high vs 20 ns low must yield -20 ns overlap, got {:?}",
        pgaps[0].effective_gap
    );

    // When BOTH switches merge to cover the full period, effective_gap must be -inf!
    let both_full = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(0.),
                off: ns(45.),
            },
            Window {
                switch: high,
                on: ns(50.),
                off: ns(95.),
            },
            Window {
                switch: low,
                on: ns(0.),
                off: ns(45.),
            },
            Window {
                switch: low,
                on: ns(50.),
                off: ns(95.),
            },
        ],
        ns(100.),
        1,
    )
    .unwrap();
    let bgaps = both_full
        .tight_asymmetric(&shorts, |_| EdgeWindowShift {
            on_shift: ns(0.),
            off_shift: ns(10.),
        })
        .unwrap();
    assert_eq!(bgaps.len(), 1);
    assert!(
        bgaps[0].effective_gap.into_base().is_infinite()
            && bgaps[0].effective_gap.into_base().is_sign_negative(),
        "both switches merged to full period must yield -inf gap, got {:?}",
        bgaps[0].effective_gap
    );

    // 3. Periodic partial wrap-around touching at exact ULP boundary:
    //    period = 100 ns, high has [1 ns, 30 ns] and [51 ns, 100 ns] with off_shift = +1 ns ->
    //    shifted [1, 31] and [51, 101] merge across 100 ns (= 0 ns) into one continuous 80 ns pulse
    //    [-49 ns, 31 ns]. Without ULP-tolerant merging, (51 + 50) - 100 = 1 ns - 4.3e-24 s leaves a
    //    phantom slit at 1 ns that cuts overlap with low [0 ns, 2 ns] in half (-1 ns vs -2 ns).
    let wrap_slit = Timeline::periodic(
        &[
            Window {
                switch: high,
                on: ns(1.),
                off: ns(30.),
            },
            Window {
                switch: high,
                on: ns(51.),
                off: ns(100.),
            },
            Window {
                switch: low,
                on: ns(0.),
                off: ns(2.),
            },
        ],
        ns(100.),
        1,
    )
    .unwrap();
    let wgaps = wrap_slit
        .tight_asymmetric(&shorts, |s| {
            if s == high {
                EdgeWindowShift {
                    on_shift: ns(0.),
                    off_shift: ns(1.),
                }
            } else {
                EdgeWindowShift::default()
            }
        })
        .unwrap();
    assert_eq!(wgaps.len(), 1);
    assert!(
        (wgaps[0].effective_gap.into_base() - (-2e-9)).abs() < 1e-18,
        "partial wrap-around merged pulse must yield exact -2 ns overlap (not -1 ns slit), got {:?}",
        wgaps[0].effective_gap
    );
}
