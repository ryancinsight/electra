//! Switching times of circuits: aims met in the periodic state, against runs of their own.
use electra_circuit::transient::circuit::{
    Aim, CapacitanceCurve, CircuitError, Conduction, GROUND, Inductor, Level, Node, Search,
    SwitchedCircuit, SwitchedNetlist,
};
use electra_circuit::transient::{Capacitance, Inductance, Time};
use electra_circuit::{ElectricCurrent, ElectricPotential, ElectricalImpedance};

fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn ohm(v: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(v)
}
fn ns(v: f64) -> Time {
    Time::from_base(v * 1e-9)
}

/// Half bridge at +-40 V whose capacitive output is moved by an inductor to ground through a
/// switch: 700 pF, 470 nH. With `curved`, a part of the capacitance depends on the voltage and
/// diodes clamp the output.
fn pole(curved: bool) -> (SwitchedCircuit<2>, [Conduction; 3], Node, Inductor) {
    let mut net = SwitchedNetlist::new();
    let [high, low, out, tap] = std::array::from_fn(|_| net.node());
    net.voltage(high, GROUND, volt(40.)).unwrap();
    net.voltage(low, GROUND, volt(-40.)).unwrap();
    let upper = net.switch(high, out, ohm(0.1)).unwrap();
    let lower = net.switch(out, low, ohm(0.1)).unwrap();
    let link = net.switch(tap, GROUND, ohm(0.5)).unwrap();
    let coil = net
        .inductor(out, tap, Inductance::from_base(470e-9))
        .unwrap();
    // The current that is left when the link opens has a path.
    net.resistor(tap, GROUND, ohm(1e4)).unwrap();
    net.capacitor(out, GROUND, Capacitance::from_base(500e-12))
        .unwrap();
    if curved {
        let farad = |c: f64| Capacitance::from_base(c * 1e-12);
        let curve = CapacitanceCurve::steps(
            farad(300.),
            &[(volt(20.), farad(200.)), (volt(50.), farad(120.))],
        )
        .unwrap();
        net.nonlinear_capacitor(out, low, &curve).unwrap();
        net.diode(out, high, volt(0.7), ohm(0.5)).unwrap();
        net.diode(low, out, volt(0.7), ohm(0.5)).unwrap();
    } else {
        net.capacitor(out, low, Capacitance::from_base(200e-12))
            .unwrap();
    }
    let circuit = net.prepare::<2>().unwrap();
    let gates = [
        circuit.gates(&[upper, link]),
        circuit.gates(&[link]),
        circuit.gates(&[lower, link]),
    ];
    (circuit, gates, out, coil)
}

/// Hold at a supply level until the coil carries 1.6 A, free move to `reach` volts on the
/// other side, and back.
fn solve(curved: bool, reach: f64, guess: [f64; 4]) -> Result<(), CircuitError> {
    let (circuit, [up, free, down], out, coil) = pole(curved);
    let zero = ns(0.);
    let pattern = [(up, zero), (free.clone(), zero), (down, zero), (free, zero)];
    // Each step is an unknown of its own.
    let shares: [[f64; 4]; 4] =
        std::array::from_fn(|k| std::array::from_fn(|j| f64::from(u8::from(j == k))));
    let aims = [
        // Current at the release, and arrival, for both edges.
        Aim {
            after: 1,
            level: Level::Current(coil.into(), ElectricCurrent::from_base(1.6)),
        },
        Aim {
            after: 2,
            level: Level::Voltage(out, GROUND, volt(-reach)),
        },
        Aim {
            after: 3,
            level: Level::Current(coil.into(), ElectricCurrent::from_base(-1.6)),
        },
        Aim {
            after: 4,
            level: Level::Voltage(out, GROUND, volt(reach)),
        },
    ];
    let search = Search {
        pattern: &pattern,
        shares: &shares,
        aims: &aims,
        guess: guess.map(ns),
        reach: ns(20.),
    };
    let found = circuit.timed(&search, circuit.rest())?;
    assert!(found.residual < 1e-7 && found.orbit.closure() < 1e-7);
    // The times stand for themselves: a periodic search with them gives the same levels.
    let steps: Vec<_> = pattern
        .iter()
        .zip(&found.durations)
        .map(|((gates, _), time)| (gates.clone(), *time))
        .collect();
    let orbit = circuit.periodic(&steps, circuit.rest())?;
    let mut run = circuit.run(orbit.intervals()[0].start)?;
    let mut seen = Vec::new();
    for (gates, time) in &steps {
        let mut last = None;
        run.advance(gates, *time, |i| last = Some(i))?;
        let i = last.unwrap();
        let state = i.state(i.duration)?;
        seen.push((
            i.phase.voltage(out, GROUND)?.at(&state).into_base(),
            i.phase.current(coil)?.at(&state).into_base(),
        ));
    }
    assert!((seen[0].1 - 1.6).abs() < 1e-6, "{seen:?}");
    assert!((seen[1].0 + reach).abs() < 1e-5, "{seen:?}");
    assert!((seen[2].1 + 1.6).abs() < 1e-6, "{seen:?}");
    assert!((seen[3].0 - reach).abs() < 1e-5, "{seen:?}");
    let period: f64 = found.durations.iter().map(|t| t.into_base()).sum();
    assert!((period - found.orbit.period().into_base()).abs() < 1e-18);
    Ok(())
}

#[test]
fn linear_pole_meets_its_aims() {
    solve(false, 39., [35., 30., 35., 30.]).unwrap();
}

#[test]
fn curved_and_clamped_pole_meets_its_aims() {
    solve(true, 39., [35., 30., 35., 30.]).unwrap();
}

#[test]
fn level_beyond_the_swing_has_no_times() {
    // The clamps end the swing at 40.7 V and the drop in their resistance.
    assert_eq!(
        solve(true, 60., [35., 30., 35., 30.]).unwrap_err(),
        CircuitError::Times
    );
}

#[test]
fn parts_of_a_search_must_fit() {
    let (circuit, [up, free, _], out, _) = pole(false);
    let pattern = [(up, ns(100.)), (free, ns(100.))];
    let search = |after, guess: f64, shares: &'static [[f64; 1]]| {
        let aims = [Aim {
            after,
            level: Level::Voltage(out, GROUND, volt(0.)),
        }];
        circuit
            .timed(
                &Search {
                    pattern: &pattern,
                    shares,
                    aims: &aims,
                    guess: [ns(guess)],
                    reach: ns(10.),
                },
                circuit.rest(),
            )
            .err()
    };
    let shares: &[[f64; 1]] = &[[1.], [-1.]];
    assert_eq!(search(0, 0., shares), Some(CircuitError::Aims));
    assert_eq!(search(3, 0., shares), Some(CircuitError::Aims));
    assert_eq!(search(1, 200., shares), Some(CircuitError::Aims));
    assert_eq!(search(1, 0., &[[1.]]), Some(CircuitError::Aims));
    assert_eq!(search(1, f64::NAN, shares), Some(CircuitError::Aims));
}

/// Capacitor of 1 nF that charges from 10 V through 1 kOhm and discharges through 2 kOhm.
fn charger() -> (SwitchedCircuit<1>, [Conduction; 2], Node) {
    let mut net = SwitchedNetlist::new();
    let [bus, out] = std::array::from_fn(|_| net.node());
    net.voltage(bus, GROUND, volt(10.)).unwrap();
    let charge = net.switch(bus, out, ohm(1e3)).unwrap();
    net.resistor(out, GROUND, ohm(2e3)).unwrap();
    net.capacitor(out, GROUND, Capacitance::from_base(1e-9))
        .unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let gates = [circuit.gates(&[charge]), circuit.gates(&[])];
    (circuit, gates, out)
}

#[test]
fn hold_that_fills_a_period_takes_the_rest() {
    let (circuit, [charge, rest], out) = charger();
    // 2 us in all. The share of 0.5 splits the unknown between two steps with the same gates.
    let pattern = [
        (charge.clone(), ns(0.)),
        (charge, ns(0.)),
        (rest, ns(2000.)),
    ];
    let aims = [Aim {
        after: 2,
        level: Level::Voltage(out, GROUND, volt(4.)),
    }];
    let search = Search {
        pattern: &pattern,
        shares: &[[0.5], [0.5], [-1.]],
        aims: &aims,
        guess: [ns(100.)],
        reach: ns(200.),
    };
    let found = circuit.timed(&search, circuit.rest()).unwrap();
    // Charge towards 20/3 V with 2/3 us, discharge to zero with 2 us.
    let end = 20. / 3.;
    let time = found.unknowns[0].into_base() * 1e6;
    let low = 4. * (-(2. - time) / 2.).exp();
    assert!((end + (low - end) * (-time * 1.5).exp() - 4.).abs() < 1e-7);
    assert!((found.orbit.period().into_base() - 2e-6).abs() < 1e-18);
    assert!((found.durations[2].into_base() * 1e6 + time - 2.).abs() < 1e-12);
}

#[test]
fn step_of_zero_length_up_to_rounding_is_allowed() {
    let (circuit, [charge, rest], out) = charger();
    let aims = [Aim {
        after: 2,
        level: Level::Voltage(out, GROUND, volt(3.)),
    }];
    for k in 1..200 {
        // The guess leaves nothing for the last step but the rounding of the sum.
        let (a, b) = (0.1 * f64::from(k), 700.3 + f64::from(k) / 3.);
        let pattern = [
            (rest.clone(), ns(a)),
            (charge.clone(), ns(0.)),
            (rest.clone(), Time::from_base((a + b) * 1e-9 - a * 1e-9)),
        ];
        let search = Search {
            pattern: &pattern,
            shares: &[[0.], [1.], [-1.]],
            aims: &aims,
            guess: [ns(b)],
            reach: ns(100.),
        };
        let found = circuit.timed(&search, circuit.rest());
        assert!(!matches!(found, Err(CircuitError::Aims)), "{k}");
    }
}

#[test]
fn pattern_without_time_is_refused() {
    let (circuit, [charge, _], out) = charger();
    let search = Search {
        pattern: &[(charge, ns(0.))],
        shares: &[[1.]],
        aims: &[Aim {
            after: 1,
            level: Level::Voltage(out, GROUND, volt(5.)),
        }],
        guess: [ns(0.)],
        reach: ns(100.),
    };
    let found = circuit.timed(&search, circuit.rest());
    assert_eq!(found.err(), Some(CircuitError::Aims));
    let none: Search<'_, 0> = Search {
        pattern: &[],
        shares: &[],
        aims: &[],
        guess: [],
        reach: ns(1.),
    };
    let found = circuit.timed(&none, circuit.rest());
    assert_eq!(found.err(), Some(CircuitError::Aims));
}

#[test]
fn timed_rejects_slow_steady_drift_like_periodic() {
    // Issue #287: 12 V buck converter (100 uH, 100 uF, 3 ohm, 10 us period) beside an isolated
    // 100 pF capacitor charged by a constant current source producing `dv_per_pattern` per 10 us.
    let period = 10e-6_f64;
    let c_drift = 100e-12_f64;
    for dv in [1e-9, 5e-9, 1e-8] {
        let mut net = SwitchedNetlist::new();
        let [vin, sw_node, vout, vdrift] = std::array::from_fn(|_| net.node());
        net.voltage(vin, GROUND, volt(12.)).unwrap();
        let high = net.switch(vin, sw_node, ohm(0.05)).unwrap();
        net.diode(GROUND, sw_node, volt(0.5), ohm(0.05)).unwrap();
        let l_buck = net
            .inductor(sw_node, vout, Inductance::from_base(100e-6))
            .unwrap();
        let c_out = net
            .capacitor(vout, GROUND, Capacitance::from_base(100e-6))
            .unwrap();
        net.resistor(vout, GROUND, ohm(3.)).unwrap();
        // Isolated drifting capacitor charged by I = C * dV / T.
        let i_drift = electra_circuit::ElectricCurrent::from_base(c_drift * dv / period);
        net.current(GROUND, vdrift, i_drift).unwrap();
        let c_drift_cap = net
            .capacitor(vdrift, GROUND, Capacitance::from_base(c_drift))
            .unwrap();

        let circuit = net.prepare::<3>().unwrap();
        let on = circuit.gates(&[high]);
        let off = circuit.gates(&[]);
        let pattern = [(on.clone(), ns(0.)), (off.clone(), Time::from_base(period))];
        let fixed_steps = [
            (on, Time::from_base(0.5 * period)),
            (off, Time::from_base(0.5 * period)),
        ];
        let aims = [Aim {
            after: 2,
            level: Level::Voltage(vout, GROUND, volt(5.7)),
        }];
        let search = Search {
            pattern: &pattern,
            shares: &[[1.], [-1.]],
            aims: &aims,
            guess: [Time::from_base(0.5 * period)],
            reach: Time::from_base(2e-6),
        };
        // Compare `periodic` and `timed`: whenever `periodic` rejects the drifting state
        // (relative drift > CLOSED = 1e-9), `timed` must also reject it instead of accepting
        // at NEAR = 100 * CLOSED. (Drift below relative CLOSED is tracked by #292.)
        for start in [
            circuit.rest(),
            circuit
                .state(
                    &[(c_out, volt(5.7)), (c_drift_cap, volt(0.5))],
                    &[(l_buck, ElectricCurrent::from_base(1.9))],
                )
                .unwrap(),
            circuit
                .state(
                    &[(c_out, volt(5.7)), (c_drift_cap, volt(1.0))],
                    &[(l_buck, ElectricCurrent::from_base(1.9))],
                )
                .unwrap(),
        ] {
            if circuit.periodic(&fixed_steps, start).is_err() {
                assert_eq!(
                    circuit.timed(&search, start).err(),
                    Some(CircuitError::Times),
                    "timed should reject drift dv={dv} start={start:?}"
                );
            }
        }
    }
    // Specifically verify the rest-start dv=1e-9 V case from #287 is rejected by both.
    let mut net = SwitchedNetlist::new();
    let [vin, sw_node, vout, vdrift] = std::array::from_fn(|_| net.node());
    net.voltage(vin, GROUND, volt(12.)).unwrap();
    let high = net.switch(vin, sw_node, ohm(0.05)).unwrap();
    net.diode(GROUND, sw_node, volt(0.5), ohm(0.05)).unwrap();
    net.inductor(sw_node, vout, Inductance::from_base(100e-6))
        .unwrap();
    net.capacitor(vout, GROUND, Capacitance::from_base(100e-6))
        .unwrap();
    net.resistor(vout, GROUND, ohm(3.)).unwrap();
    net.current(
        GROUND,
        vdrift,
        electra_circuit::ElectricCurrent::from_base(c_drift * 1e-9 / period),
    )
    .unwrap();
    net.capacitor(vdrift, GROUND, Capacitance::from_base(c_drift))
        .unwrap();
    let circuit = net.prepare::<3>().unwrap();
    let on = circuit.gates(&[high]);
    let off = circuit.gates(&[]);
    let fixed_steps = [
        (on.clone(), Time::from_base(0.5 * period)),
        (off.clone(), Time::from_base(0.5 * period)),
    ];
    let pattern = [(on, ns(0.)), (off, Time::from_base(period))];
    let aims = [Aim {
        after: 2,
        level: Level::Voltage(vout, GROUND, volt(5.7)),
    }];
    let search = Search {
        pattern: &pattern,
        shares: &[[1.], [-1.]],
        aims: &aims,
        guess: [Time::from_base(0.5 * period)],
        reach: Time::from_base(2e-6),
    };
    assert_eq!(
        circuit.periodic(&fixed_steps, circuit.rest()).err(),
        Some(CircuitError::Periodic)
    );
    assert_eq!(
        circuit.timed(&search, circuit.rest()).err(),
        Some(CircuitError::Times)
    );
}
