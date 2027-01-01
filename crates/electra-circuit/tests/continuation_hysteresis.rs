//! Runs that go on from the end of another one, and a capacitor with hysteresis against its closed forms.
use electra_circuit::components::{HystereticCapacitor, Play};
use electra_circuit::nonlinear::{
    NewtonOptions, NonlinearCircuit, NonlinearError, TranState, TransientAccuracy,
};
use electra_circuit::{
    Capacitance, ElectricPotential, NonlinearDeck, Time, TranSample, TranSpec, Transient,
    parse_nonlinear,
};

fn farad(c: f64) -> Capacitance {
    Capacitance::from_base(c)
}
fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn spec(step: f64, stop: f64) -> TranSpec {
    TranSpec {
        step: Time::from_base(step),
        stop: Time::from_base(stop),
        start: Time::from_base(0.),
        max_step: None,
    }
}
fn accuracy() -> TransientAccuracy {
    TransientAccuracy {
        relative: electra_circuit::Dimensionless::from_base(1e-7),
        ..TransientAccuracy::default()
    }
}
fn at(sample: &TranSample, node: &str) -> f64 {
    let found = sample.volts.iter().find(|(n, _)| &**n == node);
    found.unwrap().1.into_base()
}

/// A rectifier with a coil, fed with pulses of period 1 µs. The second period from the state at the
/// end of the first one equals the second period of one run. The diode has a node inside.
#[test]
fn a_run_goes_on_from_the_end_of_another_one() {
    let deck = "* rectifier\n\
        V1 a 0 PULSE(-3 5 0.1u 20n 20n 0.4u 1u)\n\
        L1 a b 1u\n\
        D1 b c DX\n\
        C1 c 0 2n\n\
        R1 c 0 200\n\
        Bs 0 c I=1m*tanh(V(b))\n\
        .model DX D(IS=1e-12 RS=0.5 CJO=100p)\n\
        .end\n";
    let deck = parse_nonlinear(deck).unwrap();
    let circuit = deck.build().unwrap();
    let options = NewtonOptions::default();
    let whole = circuit
        .transient_within(spec(5e-9, 2e-6), options, accuracy())
        .unwrap();
    let (first, state) = circuit
        .transient_from(None, spec(5e-9, 1e-6), options, accuracy())
        .unwrap();
    let c = state.node_voltage("C").unwrap().into_base();
    assert_eq!(at(first.samples.last().unwrap(), "c"), c);
    let (second, _) = circuit
        .transient_from(Some(&state), spec(5e-9, 1e-6), options, accuracy())
        .unwrap();
    let near = |t: f64, run: &Transient| -> TranSample {
        let least = run.samples.iter().min_by(|a, b| {
            let far = |s: &TranSample| (s.time.into_base() - t).abs();
            far(a).total_cmp(&far(b))
        });
        least.unwrap().clone()
    };
    for k in 1..=40 {
        let t = 25e-9 * f64::from(k);
        let (a, b) = (near(1e-6 + t, &whole), near(t, &second));
        for node in ["b", "c"] {
            let error = (at(&a, node) - at(&b, node)).abs();
            assert!(error < 2e-3, "{node} at {t:e}: {error}");
        }
        let error = (a.amperes[1].into_base() - b.amperes[1].into_base()).abs();
        assert_eq!(&*a.amperes.names()[1], "L1");
        assert!(error < 2e-5, "coil at {t:e}: {error}");
    }
}

#[test]
fn a_changed_state_and_a_changed_circuit_are_met() {
    let deck = |v: f64, series: &str| {
        parse_nonlinear(&format!(
            "* decay\nV1 a 0 {v}\nR1 a b 1k\nC1 b 0 1n\nD1 b 0 DX\n.model DX D(IS=1e-15 CJO=1p {series})\n.end\n"
        ))
        .unwrap()
    };
    let (one, two, other) = (deck(0.2, "RS=1"), deck(0.1, "RS=1"), deck(0.1, ""));
    fn go_on(
        state: Option<&TranState>,
        deck: &NonlinearDeck,
        stop: f64,
    ) -> Result<(Transient, TranState), NonlinearError> {
        let circuit = deck.build().unwrap();
        circuit.transient_from(
            state,
            spec(1e-8, stop),
            NewtonOptions::default(),
            accuracy(),
        )
    }
    let (_, mut state) = go_on(None, &one, 1e-7).unwrap();
    // The source changes between the runs, the capacitor keeps its charge.
    let (second, _) = go_on(Some(&state), &two, 1e-6).unwrap();
    let last = at(second.samples.last().unwrap(), "b");
    assert!((at(&second.samples[0], "b") - 0.2).abs() < 1e-5);
    // Its node is given as it was before the change.
    assert!((at(&second.samples[0], "a") - 0.2).abs() < 1e-9);
    assert!((last - 0.1 - 0.1 * f64::exp(-1.)).abs() < 2e-4, "{last}");
    assert!(state.set_node_voltage("B", volt(0.)) && !state.set_node_voltage("x", volt(0.)));
    let (third, _) = go_on(Some(&state), &two, 1e-6).unwrap();
    let last = at(third.samples.last().unwrap(), "b");
    assert!((last - 0.1 + 0.1 * f64::exp(-1.)).abs() < 2e-4, "{last}");
    // A diode without a series resistance has no node inside.
    assert!(go_on(Some(&state), &other, 1e-6).is_err());
}

/// Charges stay when a source has another value at the start of the next run, so that a step goes
/// through a capacitor as it does within one run.
#[test]
fn a_step_between_two_runs_goes_through_the_capacitors() {
    let options = NewtonOptions::default();
    let go_on = |text: [String; 2], node: &str| {
        let [one, two] = text.map(|t| parse_nonlinear(&t).unwrap());
        let (one, two) = (one.build().unwrap(), two.build().unwrap());
        let first = one.transient_from(None, spec(1e-8, 1e-7), options, accuracy());
        let state = first.unwrap().1;
        let next = two.transient_from(Some(&state), spec(1e-8, 1e-7), options, accuracy());
        let run = next.unwrap().0;
        at(&run.samples[1], node)
    };
    let pass = |v: f64| format!("* high pass\nV1 a 0 {v}\nC1 a b 1n\nR1 b 0 1k\n.end\n");
    let got = go_on([pass(0.), pass(5.)], "b");
    assert!((got - 5. * f64::exp(-0.01)).abs() < 1e-3, "{got}");
    // A source between two nodes: equal capacitors share its step.
    let float = |v: f64| {
        format!("* floating\nV1 a b {v}\nC1 a 0 1n\nC2 b 0 1n\nR1 a 0 1g\nR2 b 0 1g\n.end\n")
    };
    let got = go_on([float(2.), float(4.)], "a");
    assert!((got - 2.).abs() < 1e-3, "{got}");
    // A play with a threshold of 2 V takes a step of 10 V.
    let play = Play {
        threshold: volt(2.),
        capacitance: farad(1e-10),
    };
    let part = HystereticCapacitor::new(farad(1e-10), vec![play]).unwrap();
    let decks = [0., 10.].map(|v| parse_nonlinear(&format!("* play\nV1 a 0 {v}\n.end\n")).unwrap());
    let [rest, step] = [0, 1].map(|k| {
        let mut circuit = decks[k].build().unwrap();
        part.stamp(&mut circuit, "X", ["a", "0"], Time::from_base(1e-10))
            .unwrap();
        circuit
    });
    let first = rest.transient_from(None, spec(1e-8, 1e-7), options, accuracy());
    let state = first.unwrap().1;
    let next = step.transient_from(Some(&state), spec(1e-8, 1e-7), options, accuracy());
    let got = at(next.unwrap().0.samples.last().unwrap(), "X_0");
    assert!((got - 2.).abs() < 1e-3, "{got}");
}

/// Charge at the turns and energy of the last of three periods of a triangle around a bias.
fn cycle(part: &HystereticCapacitor, bias: f64, amplitude: f64, period: f64) -> (f64, f64) {
    let deck = parse_nonlinear(&format!(
        "* triangle\nV1 a 0 PULSE({} {} 0 {h} {h} 1f {period})\nVm b 0 0\n.end\n",
        bias - amplitude,
        bias + amplitude,
        h = 0.5 * period - 1e-15,
    ))
    .unwrap();
    let mut circuit: NonlinearCircuit<'_> = deck.build().unwrap();
    part.stamp(
        &mut circuit,
        "X",
        ["a", "b"],
        Time::from_base(period * 1e-5),
    )
    .unwrap();
    let run = circuit
        .transient_within(
            spec(period / 2000., 3. * period),
            NewtonOptions::default(),
            accuracy(),
        )
        .unwrap();
    let from = 2. * period * (1. - 1e-9);
    let last: Vec<&TranSample> = run
        .samples
        .iter()
        .filter(|s| s.time.into_base() >= from)
        .collect();
    let current = |s: &TranSample| {
        let part = s.amperes.iter().find(|(n, _)| &**n == "Vm");
        part.unwrap().1.into_base()
    };
    let (mut q, mut least, mut most, mut work) = (0f64, 0f64, 0f64, 0f64);
    for w in last.windows(2) {
        let dt = w[1].time.into_base() - w[0].time.into_base();
        let i = 0.5 * (current(w[0]) + current(w[1]));
        q += i * dt;
        work += i * dt * 0.5 * (at(w[0], "a") + at(w[1], "a"));
        (least, most) = (least.min(q), most.max(q));
    }
    (most - least, work)
}

#[test]
fn the_loop_has_the_charge_and_the_energy_of_its_closed_form_at_any_bias_and_rate() {
    let part = HystereticCapacitor::new(
        farad(100e-12),
        vec![
            Play {
                threshold: volt(2.),
                capacitance: farad(20e-12),
            },
            Play {
                threshold: volt(7.),
                capacitance: farad(50e-12),
            },
        ],
    )
    .unwrap();
    // By hand for 10 V: 2 * 10 V * (100 + 20 * 0.8 + 50 * 0.3) pF and 4 * (20 * 2 * 8 + 50 * 7 * 3) pJ.
    assert!((part.capacitance(volt(10.)).into_base() - 131e-12).abs() < 1e-24);
    assert!((part.loop_energy(volt(10.)).into_base() - 5.48e-9).abs() < 1e-20);
    for (bias, amplitude, period) in [
        (0., 10., 1e-6),
        (30., 10., 1e-6),
        (0., 10., 1e-3),
        (0., 5., 1e-6),
        (0., 1., 1e-6),
    ] {
        let (charge, work) = cycle(&part, bias, amplitude, period);
        let want = 2. * amplitude * part.capacitance(volt(amplitude)).into_base();
        let lost = part.loop_energy(volt(amplitude)).into_base();
        assert!((charge / want - 1.).abs() < 2e-3, "{charge:e} {want:e}");
        let scale = 2. * amplitude * amplitude * 100e-12;
        assert!((work - lost).abs() < 3e-3 * scale, "{work:e} {lost:e}");
    }
}

/// Rayleigh: the capacitance rises in proportion to the amplitude, and the energy of a loop with its
/// third power, `2/3 * density * A^3` with a density of the plays of `2 * rise / reach`.
#[test]
fn many_plays_follow_the_law_of_rayleigh() {
    let part = HystereticCapacitor::rayleigh(farad(300e-12), farad(60e-12), volt(50.), 25).unwrap();
    for amplitude in [20., 30., 50.] {
        let c = part.capacitance(volt(amplitude)).into_base();
        assert!((c / (300e-12 + 60e-12 * amplitude / 50.) - 1.).abs() < 1e-3);
        let density = 2. * 60e-12 / 50.;
        let want = 2. / 3. * density * f64::powi(amplitude, 3);
        let got = part.loop_energy(volt(amplitude)).into_base();
        assert!((got / want - 1.).abs() < 0.006, "{got:e} {want:e}");
    }
    let (charge, work) = cycle(&part, 0., 40., 5e-7);
    assert!((charge / (80. * part.capacitance(volt(40.)).into_base()) - 1.).abs() < 2e-3);
    assert!((work / part.loop_energy(volt(40.)).into_base() - 1.).abs() < 5e-3);
}

#[test]
fn values_without_meaning_are_refused() {
    let play = |v: f64, c: f64| Play {
        threshold: volt(v),
        capacitance: farad(c),
    };
    for (c, p) in [
        (0., play(1., 1e-12)),
        (1e-12, play(-1., 1e-12)),
        (1e-12, play(1., f64::NAN)),
    ] {
        assert!(HystereticCapacitor::new(farad(c), vec![p]).is_err());
    }
    assert!(HystereticCapacitor::rayleigh(farad(1e-12), farad(1e-12), volt(1.), 0).is_err());
}
