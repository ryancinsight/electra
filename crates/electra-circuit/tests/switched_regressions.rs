//! Regressions and fail-closed checks for switched-linear zero-drop diodes and periodic steady state.
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{
        Capacitance, Inductance, Time,
        circuit::{CircuitError, Conduction, GROUND, SwitchedCircuit, SwitchedNetlist},
    },
};

fn ohm(v: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(v)
}
fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn amp(v: f64) -> ElectricCurrent {
    ElectricCurrent::from_base(v)
}
fn farad(v: f64) -> Capacitance {
    Capacitance::from_base(v)
}
fn henry(v: f64) -> Inductance {
    Inductance::from_base(v)
}
fn sec(v: f64) -> Time {
    Time::from_base(v)
}

#[test]
fn two_zero_drop_diodes_at_rest_settle_without_chattering() {
    // 1. Two zero-drop diodes in antiparallel across a resting RC-RC node at 0 V, 10 V, and ULP-perturbed equilibrium.
    for v_init in [0., 10., 10. + 1e-14, 10. - 1e-14] {
        let mut net = SwitchedNetlist::new();
        let [bus, a, b] = [(); 3].map(|()| net.node());
        net.voltage(bus, GROUND, volt(10.)).unwrap();
        net.resistor(bus, a, ohm(100.)).unwrap();
        net.capacitor(a, GROUND, farad(1e-9)).unwrap();
        net.diode(a, b, volt(0.), ohm(0.01)).unwrap();
        net.diode(b, a, volt(0.), ohm(0.02)).unwrap();
        net.capacitor(b, GROUND, farad(1e-9)).unwrap();
        let c = net.prepare::<2>().unwrap();
        let mut run = c.run([v_init, v_init]).unwrap();
        let mut events = 0usize;
        run.advance(&c.gates(&[]), sec(1e-2), |_| events += 1)
            .unwrap();
        assert_eq!(events, 1, "expected single settled step at v_init={v_init}");
        let tol = if v_init == 0. { 1e-9 } else { 1e-12 };
        for v in run.state() {
            assert!(
                (v - 10.).abs() < tol,
                "v_init={v_init} state={:?}",
                run.state()
            );
        }
    }

    // 2. Two series zero-drop diodes meeting at a node without storage, at rest at 0 V and 12 V.
    for (v1, v2) in [(0., 0.), (5., 5.), (12., 12.)] {
        let mut net = SwitchedNetlist::new();
        let [a, b, c_n] = [(); 3].map(|()| net.node());
        net.capacitor(a, GROUND, farad(1e-6)).unwrap();
        net.diode(a, b, volt(0.), ohm(0.1)).unwrap();
        net.diode(b, c_n, volt(0.), ohm(0.2)).unwrap();
        net.capacitor(c_n, GROUND, farad(1e-6)).unwrap();
        let c = net.prepare::<2>().unwrap();
        let mut run = c.run([v1, v2]).unwrap();
        let mut events = 0usize;
        run.advance(&c.gates(&[]), sec(1e-3), |_| events += 1)
            .unwrap();
        assert_eq!(events, 1);
        assert!((run.state()[0] - v1).abs() < 1e-12);
        assert!((run.state()[1] - v2).abs() < 1e-12);
    }

    // 3. Full bridge of four zero-drop diodes on an idle secondary winding while primary operates.
    {
        let mut net = SwitchedNetlist::new();
        let [rail, swing, hot, a, b, plus] = [(); 6].map(|()| net.node());
        net.voltage(rail, GROUND, volt(51.3)).unwrap();
        let high = net
            .limited_switch(rail, swing, ohm(5e-3), amp(0.703))
            .unwrap();
        net.capacitor(swing, hot, farad(0.318e-6)).unwrap();
        let l1 = net.inductor(hot, GROUND, henry(7.66e-6)).unwrap();
        let l2 = net.inductor(a, b, henry(2.26e-6)).unwrap();
        net.couple(l1, l2, Dimensionless::from_base(0.356)).unwrap();
        for (p, n, on) in [
            (a, plus, 0.028),
            (b, plus, 0.0037),
            (GROUND, a, 0.108),
            (GROUND, b, 0.218),
        ] {
            net.diode(p, n, volt(0.), ohm(on)).unwrap();
        }
        net.capacitor(plus, GROUND, farad(0.229e-6)).unwrap();
        net.resistor(plus, GROUND, ohm(41.9)).unwrap();
        let c = net.prepare::<4>().unwrap();
        let off = c.advance(&c.gates(&[]), [0.; 4], sec(20e-6)).unwrap();
        for s in off {
            assert!(s.abs() < 1e-12);
        }
        c.advance(&c.gates(&[high]), [0.; 4], sec(20e-6)).unwrap();
    }

    // 4. Two zero-drop diodes clamped around an inductor/capacitor reaching post-pulse zero rest.
    {
        let mut net = SwitchedNetlist::new();
        let [bus, a, b] = [(); 3].map(|()| net.node());
        net.voltage(bus, GROUND, volt(10.)).unwrap();
        let sw = net.switch(bus, a, ohm(0.01)).unwrap();
        net.inductor(a, b, henry(1e-6)).unwrap();
        net.diode(GROUND, a, volt(0.), ohm(0.05)).unwrap();
        net.diode(b, GROUND, volt(0.), ohm(0.05)).unwrap();
        net.capacitor(b, GROUND, farad(1e-6)).unwrap();
        let c = net.prepare::<2>().unwrap();
        let mut run = c.run([0., 0.]).unwrap();
        run.advance(&c.gates(&[sw]), sec(1e-6), |_| {}).unwrap();
        run.advance(&c.gates(&[]), sec(1e-3), |_| {}).unwrap();
        for s in run.state() {
            assert!(s.abs() < 1e-9);
        }
    }
}

/// Two capacitors with little between them, charged through a large resistor. The currents
/// between them are far above the slow rise that a diode has to stop.
#[test]
fn a_slow_rise_in_a_stiff_circuit_meets_its_diode() {
    for (feed, clamp) in [(1e6, 99.99), (1e7, 99.9), (1e5, 99.), (1e6, 90.)] {
        let mut net = SwitchedNetlist::new();
        let [bus, a, b, limit] = [(); 4].map(|()| net.node());
        net.voltage(bus, GROUND, volt(100.)).unwrap();
        net.voltage(limit, GROUND, volt(clamp)).unwrap();
        net.resistor(bus, a, ohm(feed)).unwrap();
        net.capacitor(a, GROUND, farad(1e-9)).unwrap();
        net.resistor(a, b, ohm(1e-3)).unwrap();
        net.capacitor(b, GROUND, farad(1e-9)).unwrap();
        net.diode(b, limit, volt(0.), ohm(1e-3)).unwrap();
        let c = net.prepare::<2>().unwrap();
        let settled = sec(100. * feed * 2e-9);
        let end = c.advance(&c.gates(&[]), [0.; 2], settled).unwrap();
        for v in end {
            assert!((v - clamp).abs() < 1e-6, "{feed:e} {clamp} {v}");
        }
    }

    // A leak drains two capacitors that start on the level of the diode's source.
    let mut net = SwitchedNetlist::new();
    let [a, b, limit] = [(); 3].map(|()| net.node());
    net.voltage(limit, GROUND, volt(10.)).unwrap();
    net.capacitor(a, GROUND, farad(1e-9)).unwrap();
    net.resistor(a, b, ohm(1e-3)).unwrap();
    net.capacitor(b, GROUND, farad(1e-9)).unwrap();
    net.resistor(b, GROUND, ohm(1e11)).unwrap();
    net.diode(limit, b, volt(0.), ohm(1e-3)).unwrap();
    let c = net.prepare::<2>().unwrap();
    let end = c.advance(&c.gates(&[]), [10.; 2], sec(1e3)).unwrap();
    for v in end {
        assert!((v - 10.).abs() < 1e-6, "{v}");
    }
}

/// A coil between two nodes at zero volt carries no current, but its state holds the rounding
/// of the capacitor voltages, which changes by its full size from period to period.
#[test]
fn a_state_of_rounding_does_not_hide_a_period() {
    let mut net = SwitchedNetlist::new();
    let [low, high, a, b] = [(); 4].map(|()| net.node());
    net.voltage(high, GROUND, volt(25.366)).unwrap();
    net.voltage(GROUND, low, volt(6.4505)).unwrap();
    net.capacitor(high, a, farad(3.1535e-9)).unwrap();
    net.capacitor(b, low, farad(1.8188e-9)).unwrap();
    net.inductor(a, b, henry(0.98181e-6)).unwrap();
    net.resistor(b, GROUND, ohm(75.382)).unwrap();
    let first = net.switch(GROUND, a, ohm(0.49393)).unwrap();
    let second = net.switch(a, GROUND, ohm(0.097864)).unwrap();
    let c = net.prepare::<3>().unwrap();
    let pattern = [
        (c.gates(&[second]), sec(41.4e-9)),
        (c.gates(&[first, second]), sec(109.6e-9)),
    ];
    let orbit = c.periodic(&pattern, [0.; 3]).unwrap();
    let [upper, lower, current] = orbit.intervals()[0].start;
    assert!((upper - 25.366).abs() < 1e-12 && (lower - 6.4505).abs() < 1e-12);
    assert!(current.abs() < 1e-12 && orbit.closure() < 1e-9);
}

/// Slow filters in a row. The last ones have hardly moved after the first period, so the way to
/// their value is long.
#[test]
fn filters_behind_a_converter_do_not_hide_its_period() {
    for filter in [1e-3, 0.1, 10., 1e5] {
        let mut net = SwitchedNetlist::new();
        let [bus, swing, out] = [(); 3].map(|()| net.node());
        net.voltage(bus, GROUND, volt(12.)).unwrap();
        let gate = net.switch(bus, swing, ohm(0.05)).unwrap();
        net.diode(GROUND, swing, volt(0.7), ohm(0.05)).unwrap();
        net.inductor(swing, out, henry(10e-6)).unwrap();
        net.capacitor(out, GROUND, farad(10e-6)).unwrap();
        net.resistor(out, GROUND, ohm(5.)).unwrap();
        let mut last = out;
        for size in [1e3, 1e4, 1e5, 1e6] {
            let next = net.node();
            net.resistor(last, next, ohm(size)).unwrap();
            net.capacitor(next, GROUND, farad(filter / size)).unwrap();
            last = next;
        }
        let c = net.prepare::<6>().unwrap();
        let pattern = [(c.gates(&[gate]), sec(0.4e-6)), (c.gates(&[]), sec(0.6e-6))];
        let orbit = c.periodic(&pattern, [0.; 6]).unwrap();
        let [first, .., end, _] = orbit.intervals()[0].start;
        assert!(orbit.closure() < 1e-9 && first > 4. && (first - end).abs() < 0.05);
    }
}

/// Coils across a constant voltage. Their current grows by 1/3 A per period and nothing limits
/// it, but rounding lets Newton's step end at a fixed point of 1e13 A.
#[test]
fn a_current_that_grows_for_ever_has_no_period() {
    for (second, third, capacitance, off) in [
        (1e-6, 1e-6, 3e-9, 100e-9),
        (1e-6, 1e-6, 3e-9, 300e-9),
        (2e-6, 3e-6, 1e-9, 100e-9),
    ] {
        let mut net = SwitchedNetlist::new();
        let [bus, a, b] = [(); 3].map(|()| net.node());
        net.voltage(bus, GROUND, volt(5.)).unwrap();
        net.inductor(bus, a, henry(1e-6)).unwrap();
        net.inductor(a, b, henry(second)).unwrap();
        net.inductor(b, GROUND, henry(third)).unwrap();
        net.capacitor(a, GROUND, farad(capacitance)).unwrap();
        net.resistor(b, GROUND, ohm(1e3)).unwrap();
        let gate = net.switch(b, GROUND, ohm(1.)).unwrap();
        let c = net.prepare::<4>().unwrap();
        let pattern = [(c.gates(&[gate]), sec(100e-9)), (c.gates(&[]), sec(off))];
        for start in [[0.; 4], [3., 40., -20., 7.], [0., 2e3, 2e3, 2e3]] {
            let search = c.periodic(&pattern, start);
            assert!(matches!(search, Err(CircuitError::Periodic)));
        }
    }
}

#[test]
fn a_periodic_search_needs_a_finite_start() {
    let mut net = SwitchedNetlist::new();
    let [bus, a] = [(); 2].map(|()| net.node());
    net.voltage(bus, GROUND, volt(5.)).unwrap();
    let gate = net.switch(bus, a, ohm(0.1)).unwrap();
    net.capacitor(a, GROUND, farad(1e-6)).unwrap();
    net.resistor(a, GROUND, ohm(10.)).unwrap();
    let c = net.prepare::<1>().unwrap();
    let pattern = [(c.gates(&[gate]), sec(1e-6)), (c.gates(&[]), sec(1e-6))];
    let mut run = c.run([0.]).unwrap();
    for start in [f64::NAN, f64::INFINITY] {
        let search = run.periodic(&pattern, [start]);
        assert!(matches!(search, Err(CircuitError::State)));
    }
    assert!(run.periodic(&pattern, [1e3]).is_ok());
}

#[test]
fn genuine_excessive_switching_and_interrupted_current_fail_closed() {
    // Undamped high-frequency LC oscillator with antiparallel zero-drop diodes:
    // ~159 MHz ring over 1 ms exceeds MAX_EVENTS (4096) legitimately and must return Events.
    let mut net = SwitchedNetlist::new();
    let [a, b] = [(); 2].map(|()| net.node());
    net.capacitor(a, GROUND, farad(1e-9)).unwrap();
    net.inductor(b, GROUND, henry(1e-9)).unwrap();
    net.diode(a, b, volt(0.), ohm(1e-3)).unwrap();
    net.diode(b, a, volt(0.), ohm(1e-3)).unwrap();
    let c = net.prepare::<2>().unwrap();
    let err = c.advance(&c.gates(&[]), [5., 0.], sec(1e-3)).unwrap_err();
    assert_eq!(err, CircuitError::Events);

    // Opening a live inductor with no freewheeling path must fail closed with InterruptedCurrent.
    let mut net = SwitchedNetlist::new();
    let [bus, a] = [(); 2].map(|()| net.node());
    net.voltage(bus, GROUND, volt(10.)).unwrap();
    let sw = net.switch(bus, a, ohm(0.1)).unwrap();
    net.inductor(a, GROUND, henry(1e-3)).unwrap();
    let c = net.prepare::<1>().unwrap();
    let mut run = c.run([0.]).unwrap();
    run.advance(&c.gates(&[sw]), sec(1e-4), |_| {}).unwrap();
    let err = run.advance(&c.gates(&[]), sec(1e-4), |_| {}).unwrap_err();
    assert_eq!(err, CircuitError::InterruptedCurrent);
}

#[test]
fn periodic_converges_from_displaced_starts_and_rejects_unbounded_circuits() {
    // Slow-RC buck converter (tau = 0.2 s, T = 10 us -> 20,000 periods/tau):
    // all starts including displaced negative/high-voltage states converge to the same fixed point.
    {
        let mut net = SwitchedNetlist::new();
        let (bus, swing, out) = (net.node(), net.node(), net.node());
        net.voltage(bus, GROUND, volt(12.)).unwrap();
        let gate = net.switch(bus, swing, ohm(1e-3)).unwrap();
        net.diode(GROUND, swing, volt(0.7), ohm(1e-3)).unwrap();
        net.inductor(swing, out, henry(20e-6)).unwrap();
        net.capacitor(out, GROUND, farad(200e-6)).unwrap();
        net.resistor(out, GROUND, ohm(1000.)).unwrap();
        let c = net.prepare::<2>().unwrap();
        let pattern = [(c.gates(&[gate]), sec(2.5e-6)), (c.gates(&[]), sec(7.5e-6))];
        let reference = c.periodic(&pattern, [0., 0.]).unwrap();
        for start in [[5., 0.], [100., 50.], [-2., 0.]] {
            let orbit = c.periodic(&pattern, start).unwrap();
            assert!(orbit.closure() < 1e-9);
            for (got, want) in orbit.intervals()[0]
                .start
                .iter()
                .zip(reference.intervals()[0].start)
            {
                assert!(
                    (got - want).abs() < 1e-6,
                    "start={start:?} got={got} want={want}"
                );
            }
        }
    }

    // Flyback converter with coupled transformer and RCD clamp: converges from displaced starts.
    {
        let mut net = SwitchedNetlist::new();
        let (bus, drain, hot, out, clamp) =
            (net.node(), net.node(), net.node(), net.node(), net.node());
        net.voltage(bus, GROUND, volt(24.)).unwrap();
        let primary = net.inductor(bus, drain, henry(50e-6)).unwrap();
        let secondary = net.inductor(GROUND, hot, henry(200e-6)).unwrap();
        net.couple(primary, secondary, Dimensionless::from_base(0.995))
            .unwrap();
        let gate = net.switch(drain, GROUND, ohm(5e-3)).unwrap();
        net.diode(hot, out, volt(0.7), ohm(0.02)).unwrap();
        net.diode(drain, clamp, volt(0.7), ohm(0.05)).unwrap();
        net.capacitor(clamp, GROUND, farad(1e-6)).unwrap();
        net.resistor(clamp, bus, ohm(500.)).unwrap();
        net.capacitor(out, GROUND, farad(100e-6)).unwrap();
        net.resistor(out, GROUND, ohm(50.)).unwrap();
        let c = net.prepare::<4>().unwrap();
        let pattern = [(c.gates(&[gate]), sec(5e-6)), (c.gates(&[]), sec(5e-6))];
        let reference = c.periodic(&pattern, [0., 0., 0., 0.]).unwrap();
        for start in [[10., 10., 0., 0.], [24., 48., 1., 0.], [100., 100., 0., 0.]] {
            let orbit = c.periodic(&pattern, start).unwrap();
            assert!(orbit.closure() < 1e-9);
            for (got, want) in orbit.intervals()[0]
                .start
                .iter()
                .zip(reference.intervals()[0].start)
            {
                assert!(
                    (got - want).abs() < 1e-6,
                    "start={start:?} got={got} want={want}"
                );
            }
        }
    }

    // Fail-closed: an ideal voltage source directly across an inductor ramps current forever
    // (`Phi = I`, `b != 0`), so no periodic orbit exists and `periodic` returns `CircuitError::Periodic`.
    {
        let mut net = SwitchedNetlist::new();
        let bus = net.node();
        net.voltage(bus, GROUND, volt(5.)).unwrap();
        net.inductor(bus, GROUND, henry(1e-3)).unwrap();
        let c = net.prepare::<1>().unwrap();
        let pattern = [(c.gates(&[]), sec(1e-5))];
        let Err(err) = c.periodic(&pattern, [0.]) else {
            panic!("ramping inductor across ideal source must not converge to a periodic orbit");
        };
        assert_eq!(err, CircuitError::Periodic);
    }
}

/// State after many periods from a start, by running them all.
fn settled(circuit: &SwitchedCircuit<1>, pattern: &[(Conduction, Time)], start: f64) -> f64 {
    let mut run = circuit.run([start]).unwrap();
    for _ in 0..20_000 {
        let before = run.state()[0];
        for (gates, time) in pattern {
            run.advance(gates, *time, |_| {}).unwrap();
        }
        if (run.state()[0] - before).abs() <= 1e-12 * before.abs() {
            break;
        }
    }
    run.state()[0]
}

#[test]
fn a_capacitor_that_nothing_discharges_keeps_its_voltage() {
    for k in 0..60_u32 {
        let part = |n: u32, of: u32| f64::from((k / n) % of);
        let mut net = SwitchedNetlist::new();
        let [bus, node, out, open] = std::array::from_fn(|_| net.node());
        net.voltage(bus, GROUND, volt(12.)).unwrap();
        net.switch(bus, node, ohm(0.05)).unwrap();
        net.resistor(node, out, ohm(0.416 + 1.7 * part(1, 5)))
            .unwrap();
        net.resistor(out, open, ohm(0.36)).unwrap();
        net.capacitor(out, GROUND, farad(1e-9 * 10_f64.powf(part(5, 4))))
            .unwrap();
        let c = net.prepare::<1>().unwrap();
        let pattern = [
            (c.gates(&[]), sec(1.3e-6)),
            (c.gates(&[]), sec(0.7e-6 + 1e-6 * part(20, 3))),
        ];
        let start = 18.485 + 0.37 * f64::from(k);
        let orbit = c.periodic(&pattern, [start]).unwrap();
        let state = orbit.intervals()[0].start[0];
        assert!(
            (state / start - 1.).abs() < 1e-9,
            "{k}: {state} is not {start}"
        );
    }
}

#[test]
fn a_circuit_with_one_state_stays_at_the_first_periodic_state_ahead() {
    // A diode charges a capacitor that nothing discharges, so every voltage above the peak comes
    // back as well. 12 V behind 1 ohm and across 1 kiloohm leave 11.988 V, less 0.5 V.
    let mut net = SwitchedNetlist::new();
    let [bus, node, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(12.)).unwrap();
    let gate = net.switch(bus, node, ohm(1.)).unwrap();
    net.resistor(node, GROUND, ohm(1e3)).unwrap();
    net.diode(node, out, volt(0.5), ohm(0.1)).unwrap();
    net.capacitor(out, GROUND, farad(1e-6)).unwrap();
    let c = net.prepare::<1>().unwrap();
    let pattern = [(c.gates(&[gate]), sec(1e-6)), (c.gates(&[]), sec(1e-6))];
    let peak = 12e3 / 1001. - 0.5;
    for (start, end) in [(0., peak), (5., peak), (peak - 1e-3, peak), (20., 20.)] {
        let orbit = c.periodic(&pattern, [start]).unwrap();
        let state = orbit.intervals()[0].start[0];
        assert!(
            (state - end).abs() < 1e-9,
            "from {start}: {state} is not {end}"
        );
    }

    // Two unlike diodes, and a switch that limits its current: Newton's step from rest ends far
    // beyond the voltage at which the first one, or the limit, lets go.
    for k in 0..24_u32 {
        let part = |n: u32, of: u32| f64::from((k / n) % of);
        let mut net = SwitchedNetlist::new();
        let [bus, node, out] = std::array::from_fn(|_| net.node());
        net.voltage(bus, GROUND, volt(12.)).unwrap();
        let limited = part(1, 2) > 0.;
        let gate = if limited {
            net.limited_switch(bus, node, ohm(1.), amp(1.)).unwrap()
        } else {
            net.switch(bus, node, ohm(0.02)).unwrap()
        };
        let shunt = [100., 1e3, 1e5][part(2, 3) as usize];
        net.resistor(node, GROUND, ohm(shunt)).unwrap();
        net.diode(node, out, volt(0.4), ohm(0.1)).unwrap();
        net.diode(node, out, volt(0.7), ohm(0.01)).unwrap();
        net.capacitor(out, GROUND, farad([0.5e-6, 2.2e-6][part(6, 2) as usize]))
            .unwrap();
        let c = net.prepare::<1>().unwrap();
        let on = [0.3e-6, 1.5e-6][part(12, 2) as usize];
        let pattern = [(c.gates(&[gate]), sec(on)), (c.gates(&[]), sec(5e-6 - on))];
        let orbit = c.periodic(&pattern, [0.]).unwrap();
        let state = orbit.intervals()[0].start[0];
        let end = settled(&c, &pattern, 0.);
        assert!(
            (state - end).abs() < 1e-6 * end,
            "{k}: {state} is not {end}"
        );
    }

    // With a second diode to a lower and a higher level, from both sides and over many values.
    for k in 0..48_u32 {
        let part = |n: u32, of: u32| f64::from((k / n) % of);
        let mut net = SwitchedNetlist::new();
        let [bus, node, out, low] = std::array::from_fn(|_| net.node());
        net.voltage(bus, GROUND, volt(12.)).unwrap();
        net.voltage(low, GROUND, volt(3. + 5. * part(1, 4)))
            .unwrap();
        let gate = net.switch(bus, node, ohm(1.)).unwrap();
        net.resistor(node, GROUND, ohm(100.)).unwrap();
        net.diode(node, out, volt(0.5), ohm(0.1 + 5. * part(4, 3)))
            .unwrap();
        net.diode(out, low, volt(0.3), ohm(0.5 + part(12, 2)))
            .unwrap();
        net.capacitor(out, GROUND, farad(1e-6)).unwrap();
        let c = net.prepare::<1>().unwrap();
        let share = 0.2 + 0.5 * part(24, 2);
        let pattern = [
            (c.gates(&[gate]), sec(share * 2e-6)),
            (c.gates(&[]), sec((1. - share) * 2e-6)),
        ];
        for start in [0., 4., 40.] {
            let orbit = c.periodic(&pattern, [start]).unwrap();
            let state = orbit.intervals()[0].start[0];
            let end = settled(&c, &pattern, start);
            assert!(
                (state - end).abs() < 1e-3 * end,
                "{k} from {start}: {state} is not {end}"
            );
        }
    }
}
