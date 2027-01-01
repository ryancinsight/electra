//! Coupled inductors (`K` cards) in every analysis, against closed forms and each other.
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{
    AcExcitation, HarmonicBalanceSpec, HbExcitation, LoopProbeSpec, NewtonOptions,
    NonlinearCircuit, SensitivityResult, ShootingSpec, TranState, TransientAccuracy, TwoToneHbSpec,
};
use electra_circuit::optimize::adjoint_ac_sensitivities;
use electra_circuit::tolerance::{Spread, Study};
use electra_circuit::transient::circuit::{GROUND, SwitchedNetlist};
use electra_circuit::{
    ControlOptions, ControlScript, Dimensionless, ElectricPotential, ElectricalImpedance,
    Inductance, Time, TranSpec, Transient, parse, parse_nonlinear,
};
use std::f64::consts::TAU;

const R: f64 = 50.;
const L: f64 = 1e-6;

/// Two equal windings behind equal resistors, the first one driven.
fn windings(k: f64, source: &str, tail: &str) -> String {
    format!(
        "* windings\nV1 a 0 {source}\nR1 a b {R}\nL1 b 0 {L:e}\nR2 c 0 {R}\nK1 L1 L2 {k}\n\
         L2 c 0 {L:e}\n{tail}\n.end\n"
    )
}

fn column(run: &Transient, node: &str) -> Vec<(f64, f64)> {
    let find = |sample: &electra_circuit::TranSample| {
        let volts = sample.volts.iter().find(|(name, _)| &**name == node);
        (sample.time.into_base(), volts.unwrap().1.into_base())
    };
    run.samples.iter().map(find).collect()
}

fn current(run: &Transient, part: &str) -> Vec<f64> {
    let find = |sample: &electra_circuit::TranSample| {
        let amperes = sample.amperes.iter().find(|(name, _)| &**name == part);
        amperes.unwrap().1.into_base()
    };
    run.samples.iter().map(find).collect()
}

/// Accuracy at which the errors of the method are far below those that the tests allow.
fn fine() -> TransientAccuracy {
    TransientAccuracy {
        relative: Dimensionless::from_base(1e-8),
        ..TransientAccuracy::LINEAR
    }
}

#[test]
fn a_step_splits_into_the_common_and_the_differential_mode() {
    for k in [0.5, -0.8, 0.99] {
        let deck = windings(k, "PULSE(0 1 0 1p 1p 1 2)", ".tran 1n 200n");
        let linear = parse(&deck).unwrap().transient().unwrap();
        let general = parse_nonlinear(&deck)
            .unwrap()
            .transient(NewtonOptions::default(), fine())
            .unwrap();
        for run in [linear, general] {
            let currents = current(&run, "L1").into_iter().zip(current(&run, "L2"));
            for ((t, second), (first, other)) in column(&run, "c").into_iter().zip(currents) {
                // The step is complete after 1 ps, and its middle counts.
                let t = t - 0.5e-12;
                if t < 1e-12 {
                    continue;
                }
                let rise = |l: f64| 0.5 / R * -(-R * t / l).exp_m1();
                let (common, apart) = (rise(L * (1. + k)), rise(L * (1. - k)));
                let error = first - (common + apart);
                assert!(error.abs() < 5e-8, "{k} {t:e} {first} {error:e}");
                assert!((other - (common - apart)).abs() < 5e-8, "{k} {t:e} {other}");
                assert!((second + R * other).abs() < 1e-9, "{k} {t:e} {second}");
            }
        }
    }
}

#[test]
fn phasors_follow_the_equations_of_the_windings() {
    for k in [0.3, -0.97, 1.] {
        let deck = windings(k, "AC 1", ".ac dec 3 100k 100meg");
        let points = parse_nonlinear(&deck)
            .unwrap()
            .ac_sweep(NewtonOptions::default())
            .unwrap();
        assert!(points.len() > 5);
        for point in points {
            let s = Complex64::new(0., TAU * point.frequency.into_base());
            // (R + sL) i1 + sM i2 = 1 and sM i1 + (R + sL) i2 = 0.
            let (own, mutual) = (s * L + R, s * (k * L));
            let second = -mutual / (own * own - mutual * mutual);
            let volts = point.volts.iter().find(|(name, _)| &**name == "c");
            let found = volts.unwrap().1.into_base();
            let want = second * -R;
            assert!((found - want).norm() < 1e-12, "{k} {found} {want}");
        }
    }
}

#[test]
fn poles_are_those_of_the_two_modes() {
    let k = 0.6;
    let deck = windings(k, "0", ".pz a 0 c 0 vol pz");
    let found = parse_nonlinear(&deck)
        .unwrap()
        .run_pole_zero(NewtonOptions::default())
        .unwrap();
    let mut poles: Vec<f64> = found.poles.iter().map(|p| p.into_base().re).collect();
    poles.sort_by(f64::total_cmp);
    let want = [-R / (L * (1. - k)), -R / (L * (1. + k))];
    assert_eq!(poles.len(), 2);
    for (pole, want) in poles.iter().zip(want) {
        assert!((pole / want - 1.).abs() < 1e-9, "{pole} {want}");
    }
}

/// Perfectly coupled windings have one flux and so one pole, whatever their inductances.
#[test]
fn perfect_coupling_leaves_one_pole() {
    for (first, second, k) in [
        (1e-5, 4e-5, 1.),
        (3e-6, 7e-6, -1.),
        (1e-3, 0.1, 1.),
        (1e-6, 1e-6, 1.),
    ] {
        let deck = format!(
            "* pz\nV1 a 0 0\nR1 a b 10\nL1 b 0 {first:e}\nL2 c 0 {second:e}\nK1 L1 L2 {k}\n\
             R2 c 0 200\n.pz a 0 c 0 vol pz\n.end"
        );
        let found = parse_nonlinear(&deck)
            .unwrap()
            .run_pole_zero(NewtonOptions::default())
            .unwrap();
        // The magnetizing inductance beside R1 and the load seen from the first winding.
        let load = 200. * first / second;
        let want = -(10. * load / (10. + load)) / first;
        let poles: Vec<f64> = found.poles.iter().map(|p| p.into_base().re).collect();
        assert_eq!(poles.len(), 1, "{first:e} {second:e} {k}: {poles:?}");
        assert!((poles[0] / want - 1.).abs() < 1e-9, "{poles:?} {want}");
        assert_eq!(found.zeros.len(), 1);
    }
    let deck = "* three\nV1 a 0 0\nR1 a b 10\nL1 b 0 10u\nL2 c 0 40u\nL3 d 0 7u\n\
                K1 L1 L2 L3 1\nR2 c 0 200\nC1 d 0 1n\nR3 d 0 1k\n.pz a 0 c 0 vol pz\n.end";
    let found = parse_nonlinear(deck)
        .unwrap()
        .run_pole_zero(NewtonOptions::default())
        .unwrap();
    assert!(found.is_stable());
    assert_eq!(found.poles.len(), 2, "{:?}", found.poles);
}

/// A perfect transformer keeps the ratio of its voltages at every instant.
#[test]
fn perfect_coupling_gives_the_ratio_of_turns() {
    let deck = "* ideal\nV1 a 0 SIN(0 1 1meg)\nR1 a b 10\nL1 b 0 10u\nL2 c 0 40u\nK1 L1 L2 1\n\
                R2 c 0 200\n.tran 10n 3u\n.end";
    let run = parse(deck).unwrap().transient().unwrap();
    let second = column(&run, "c");
    assert!(second.iter().any(|(_, v)| v.abs() > 0.5));
    for ((_, second), (_, first)) in second.iter().zip(column(&run, "b")) {
        assert!((second - 2. * first).abs() < 1e-9, "{second} {first}");
    }
    let refused = parse_nonlinear(deck)
        .unwrap()
        .transient(NewtonOptions::default(), fine());
    let message = refused.unwrap_err().to_string();
    assert!(
        message.contains("L1") && message.contains("leakage"),
        "{message}"
    );
}

/// A rectifier behind a transformer with leakage: the periodic state that Newton's method finds
/// is the one that a long transient comes to, and harmonic balance has the same harmonics.
#[test]
fn periodic_states_of_a_rectifier_agree() {
    let deck = |tail: &str| {
        format!(
            "* rectifier\nV1 a 0 SIN(0 5 1meg)\nR1 a b 5\nL1 b 0 10u\nL2 c 0 10u\nL3 0 d 10u\n\
             K1 L1 L2 L3 0.95\nD1 c out dm\nD2 d out dm\nC1 out 0 20n\nR2 out 0 100\n\
             .model dm D(IS=1e-9 N=1.5 RS=0.5 CJO=20p)\n{tail}\n.end"
        )
    };
    let options = NewtonOptions::default();
    let spec = ShootingSpec {
        tolerance: Dimensionless::from_base(1e-8),
        ..ShootingSpec::new(Time::from_base(1e-6))
    };
    let accuracy = TransientAccuracy::default();
    let orbit = parse_nonlinear(&deck(".tran 5n 1u"))
        .unwrap()
        .shooting_pss(&spec, options, accuracy)
        .unwrap();
    let long = parse_nonlinear(&deck(".tran 5n 17u 16u"))
        .unwrap()
        .transient(options, accuracy)
        .unwrap();
    let mean = |wave: &[(f64, f64)]| {
        let area = |w: &[(f64, f64)]| 0.5 * (w[1].0 - w[0].0) * (w[0].1 + w[1].1);
        wave.windows(2).map(area).sum::<f64>() / (wave[wave.len() - 1].0 - wave[0].0)
    };
    let (closed, run) = (
        mean(&column(&orbit.waveform, "out")),
        mean(&column(&long, "out")),
    );
    assert!((2. ..4.5).contains(&closed), "{closed}");
    assert!((closed - run).abs() < 5e-3, "{closed} {run}");
    let balance = HarmonicBalanceSpec {
        fundamental: Frequency::from_base(1e6),
        harmonics: 16,
        source: "V1".into(),
        excitation: HbExcitation::Voltage {
            dc: ElectricPotential::default(),
            amplitude: ElectricPotential::from_base(5.),
            phase: Default::default(),
        },
        max_iterations: 100,
        tolerance: Dimensionless::from_base(1e-8),
    };
    let found = parse_nonlinear(&deck(""))
        .unwrap()
        .harmonic_balance(&balance, options)
        .unwrap();
    let dc = found.harmonic("out", 0).unwrap().into_base().re;
    assert!((dc - closed).abs() < 2e-2, "{dc} {closed}");
}

#[test]
fn slopes_include_the_change_of_the_mutual_inductance() {
    let build = |first: f64, second: f64| {
        let deck = format!(
            "V1 a 0 0\nR1 a b 50\nL1 b 0 {first:.15e}\nL2 c 0 {second:.15e}\nK1 L1 L2 0.7\nR2 c 0 80\n"
        );
        NonlinearCircuit::new(parse(&deck).unwrap())
    };
    let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1., 0.)));
    let at = Frequency::from_base(5e6);
    let volts = |first: f64, second: f64| {
        let net = build(first, second);
        let small = net.small_signal(NewtonOptions::default()).unwrap();
        let driven = small.with_source("V1", one).unwrap();
        driven.solve(at).unwrap().voltage("c").unwrap().into_base()
    };
    let (first, second) = (1e-6, 3e-6);
    let net = build(first, second);
    let small = net.small_signal(NewtonOptions::default()).unwrap();
    let slopes = adjoint_ac_sensitivities(&small, "V1", one, at, "c", None).unwrap();
    let slope = |name: &str| {
        slopes
            .iter()
            .find(|s| s.part_name == name)
            .unwrap()
            .dv_dvalue
    };
    let h = 1e-5;
    let by_first =
        (volts(first * (1. + h), second) - volts(first * (1. - h), second)) / (2. * h * first);
    let by_second =
        (volts(first, second * (1. + h)) - volts(first, second * (1. - h))) / (2. * h * second);
    for (name, want) in [("L1", by_first), ("L2", by_second)] {
        let found = slope(name);
        assert!(
            (found - want).norm() < 1e-7 * want.norm(),
            "{name} {found} {want}"
        );
    }
}

#[test]
fn instances_couple_their_own_windings() {
    let deck = ".subckt pair a b params: f=0.5x\nL1 a 0 1u\nL2 b 0 1u\nK1 L1 L2 {f}\n.ends\n\
                V1 s 0 PULSE(0 1 0 1n 1n 1 2)\nR1 s p 50\nR2 q 0 50\nR3 s u 50\nR4 w 0 50\n\
                X1 p q pair\nX2 u w pair f=-0.5\n.tran 1n 100n\n.end";
    let linear = parse(deck).unwrap().transient().unwrap();
    let general = parse_nonlinear(deck)
        .unwrap()
        .transient(NewtonOptions::default(), fine())
        .unwrap();
    for run in [&linear, &general] {
        let (plus, minus) = (column(run, "q"), column(run, "w"));
        assert!(plus.iter().any(|(_, v)| *v > 0.1));
        for ((_, plus), (_, minus)) in plus.iter().zip(minus) {
            assert!((plus + minus).abs() < 1e-9, "{plus} {minus}");
        }
    }
    for ((_, a), (_, b)) in column(&linear, "q").iter().zip(column(&general, "q")) {
        assert!((a - b).abs() < 5e-7, "{a} {b}");
    }
}

/// Currents at the start give the flux of all windings of a group.
#[test]
fn initial_currents_share_their_flux() {
    let deck = "* start\nR1 b 0 50\nL1 b 0 1u\nR2 c 0 50\nL2 c 0 1u\nK1 L1 L2 0.5\n\
                D1 0 far dm\nR3 far 0 1k\n.model dm D\n\
                .ic I(L1)=10m I(L2)=0\n.tran 0.5n 60n\n.end";
    let run = parse_nonlinear(deck)
        .unwrap()
        .transient(NewtonOptions::default(), fine())
        .unwrap();
    for ((t, _), second) in column(&run, "c").into_iter().zip(current(&run, "L2")) {
        let fall = |k: f64| 5e-3 * (-R * t / (L * (1. + k))).exp();
        let want = fall(0.5) - fall(-0.5);
        assert!((second - want).abs() < 1e-7, "{t:e} {second} {want}");
    }
}

#[test]
fn wrong_cards_are_named() {
    let deck = |cards: &str| {
        format!(
            "V1 a 0 1\nR1 a b 1\nL1 b 0 1u\nL2 c 0 1u\nL3 d 0 1u\nR2 c 0 1\nR3 d 0 1\n{cards}\n"
        )
    };
    for (cards, reason) in [
        ("K1 L1 L9 0.5", "no inductor L9"),
        ("K1 L1 R1 0.5", "no inductor R1"),
        ("K1 L1 l1 0.5", "itself"),
        ("K1 L1 L2 1.01", "from -1 to 1"),
        ("K1 L1 L2 -1.01", "from -1 to 1"),
        ("K1 L1 L2 5V", "expected x"),
        ("K1 L1 0.5", "expected Kname"),
        ("K1 L1 L2 0.5\nK2 L2 L1 0.4", "already coupled"),
        ("K1 L1 L2 L3 -0.6", "energy"),
        ("K1 L1 L2 1\nK2 L2 L3 1\nK3 L1 L3 0.9", "energy"),
    ] {
        let deck = deck(cards);
        let flat = parse(&deck).unwrap_err().to_string();
        assert!(
            flat.contains(reason) && flat.contains("line"),
            "{cards}: {flat}"
        );
        let options = NewtonOptions::default();
        let general = parse_nonlinear(&deck)
            .map(|deck| deck.operating_point(options).err().map(|e| e.to_string()));
        let general = match general {
            Err(error) => error.to_string(),
            Ok(message) => message.expect(cards),
        };
        assert!(general.contains(reason), "{cards}: {general}");
    }
    // The message points to a card of the group at fault.
    let deck_error = parse(&deck(
        "K1 L1 L2 L3 -0.6\nL4 e 0 1u\nL5 f 0 1u\nR4 e 0 1\nR5 f 0 1\nK2 L4 L5 0.5",
    ));
    assert!(deck_error.unwrap_err().to_string().contains("K1"));
    // Factors that only the last card makes passive are fine in any order.
    assert!(parse(&deck("K1 L1 L2 1\nK2 L2 L3 1\nK3 L1 L3 1")).is_ok());
    let hidden =
        ".subckt s a b\nL1 a 0 1u\nK1 L1 L2 0.5\n.ends\nV1 a 0 1\nR1 a b 1\nL2 b 0 1u\nX1 b 0 s\n";
    let error = parse(hidden).unwrap_err().to_string();
    assert!(error.contains("L2 must name a local inductor"), "{error}");

    // 3-inductor non-PD triangle where every pairwise |k| < 1 yet the 3x3 matrix is indefinite.
    let non_pd_triangle = deck("K12 L1 L2 0.8\nK23 L2 L3 0.8\nK13 L1 L3 -0.8");
    assert!(
        parse(&non_pd_triangle)
            .unwrap_err()
            .to_string()
            .contains("energy")
    );
    assert!(
        parse_nonlinear(&non_pd_triangle)
            .err()
            .expect("nonlinear must reject non-PD triangle")
            .to_string()
            .contains("energy")
    );

    // Non-finite coupling factors are refused by both readers.
    for bad_k in ["NaN", "inf", "-inf", "{1/0}"] {
        let bad = deck(&format!("K1 L1 L2 {bad_k}"));
        assert!(parse(&bad).is_err(), "flat must reject k={bad_k}");
        assert!(
            parse_nonlinear(&bad).is_err(),
            "nonlinear must reject k={bad_k}"
        );
    }
}

fn interp(series: &[(f64, f64)], t_target: f64) -> f64 {
    for w in series.windows(2) {
        if w[0].0 <= t_target && t_target <= w[1].0 {
            let span = w[1].0 - w[0].0;
            let frac = if span.abs() < 1e-30 {
                0.0
            } else {
                (t_target - w[0].0) / span
            };
            return w[0].1 + frac * (w[1].1 - w[0].1);
        }
    }
    panic!("time {t_target:e} not covered by transient samples");
}

fn current_series(run: &Transient, part: &str) -> Vec<(f64, f64)> {
    run.samples
        .iter()
        .map(|s| {
            let i = s
                .amperes
                .iter()
                .find(|(n, _)| &**n == part)
                .unwrap()
                .1
                .into_base();
            (s.time.into_base(), i)
        })
        .collect()
}

/// Direct comparison against `SwitchedNetlist::couple` on the same two-inductor circuit (#461).
#[test]
fn nonlinear_transient_matches_switched_netlist_couple() {
    let mut net = SwitchedNetlist::new();
    let (a, b, c) = (net.node(), net.node(), net.node());
    net.voltage(a, GROUND, ElectricPotential::from_base(1.0))
        .unwrap();
    net.resistor(a, b, ElectricalImpedance::from_base(R))
        .unwrap();
    let l1 = net.inductor(b, GROUND, Inductance::from_base(L)).unwrap();
    let l2 = net.inductor(c, GROUND, Inductance::from_base(L)).unwrap();
    net.couple(l1, l2, Dimensionless::from_base(0.5)).unwrap();
    net.resistor(c, GROUND, ElectricalImpedance::from_base(R))
        .unwrap();
    let switched = net.prepare::<2>().unwrap();
    let gates = switched.gates(&[]);
    let phase = switched.phase(&gates).unwrap();
    let mut state = switched.rest();

    let deck = windings(0.5, "PULSE(0 1 0 1p 1p 1 2)", ".tran 1n 100n");
    let nl = parse_nonlinear(&deck)
        .unwrap()
        .transient(NewtonOptions::default(), fine())
        .unwrap();
    let vb_series = column(&nl, "b");
    let vc_series = column(&nl, "c");
    let il1_series = current_series(&nl, "L1");
    let il2_series = current_series(&nl, "L2");

    let vb_probe = phase.voltage(b, GROUND).unwrap();
    let vc_probe = phase.voltage(c, GROUND).unwrap();
    let mut t_prev = 0.0;
    for t in [5e-9, 10e-9, 25e-9, 50e-9, 80e-9, 100e-9] {
        // Match the 0.5 ps midpoint of the 1 ps step ramp.
        let t_sw = t - 0.5e-12;
        state = phase.state(&state, Time::from_base(t_sw - t_prev)).unwrap();
        t_prev = t_sw;
        let sw_vb = vb_probe.at(&state).into_base();
        let sw_vc = vc_probe.at(&state).into_base();
        let sw_il1 = switched.current(&state, l1).unwrap().into_base();
        let sw_il2 = switched.current(&state, l2).unwrap().into_base();

        assert!((sw_vb - interp(&vb_series, t)).abs() < 1e-6);
        assert!((sw_vc - interp(&vc_series, t)).abs() < 1e-6);
        assert!((sw_il1 - interp(&il1_series, t)).abs() < 5e-8);
        assert!((sw_il2 - interp(&il2_series, t)).abs() < 5e-8);
    }
}

/// Issue #461 repro deck cross-checked against live ngspice-47 OP, AC, `.pz`, and transient.
#[test]
fn repro_461_matches_ngspice_47_reference() {
    let deck = "\
* two coupled inductors
V1 a 0 PULSE(0 1 0 1n 1n 100n 200n) AC 1
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
.ac lin 5 1meg 10meg
.pz a 0 c 0 vol pz
.tran 1n 200n
.end
";
    let parsed = parse_nonlinear(deck).unwrap();
    let opts = NewtonOptions::default();

    // OP: coupled inductors are ideal DC shorts.
    let op = parsed.operating_point(opts).unwrap();
    for node in ["a", "b", "c"] {
        let v = op
            .volts
            .iter()
            .find(|(n, _)| &**n == node)
            .unwrap()
            .1
            .into_base();
        assert!(v.abs() < 1e-12, "OP v({node})={v}");
    }

    // AC V(c) vs ngspice-47 reference points.
    let ng_ac_vc = [
        (1.0e6, Complex64::new(1.518958e-2, 5.972161e-2)),
        (3.25e6, Complex64::new(1.164258e-1, 1.247056e-1)),
        (5.5e6, Complex64::new(2.056719e-1, 9.548321e-2)),
        (7.75e6, Complex64::new(2.446277e-1, 3.625209e-2)),
        (10.0e6, Complex64::new(2.486621e-1, -1.82397e-2)),
    ];
    let ac = parsed.ac_sweep(opts).unwrap();
    assert_eq!(ac.len(), ng_ac_vc.len());
    for (pt, (f_ref, vc_ref)) in ac.iter().zip(ng_ac_vc) {
        assert!((pt.frequency.into_base() - f_ref).abs() < 1e-3);
        let vc = pt
            .volts
            .iter()
            .find(|(n, _)| &**n == "c")
            .unwrap()
            .1
            .into_base();
        assert!((vc - vc_ref).norm() < 1e-5, "f={f_ref}: {vc} vs {vc_ref}");
    }

    // `.pz` poles and zero vs ngspice-47.
    let pz = parsed.run_pole_zero(opts).unwrap();
    let mut poles: Vec<f64> = pz.poles.iter().map(|p| p.into_base().re).collect();
    poles.sort_by(f64::total_cmp);
    assert_eq!(poles.len(), 2);
    assert!((poles[0] - (-1.0e8)).abs() < 1e2);
    assert!((poles[1] - (-1.0e8 / 3.0)).abs() < 1e2);
    assert_eq!(pz.zeros.len(), 1);
    assert!(pz.zeros[0].into_base().norm() < 1e-6);

    // Transient vs ngspice-47 (`tran 1n 200n 0 0.2n`).
    let run = parsed.transient(opts, fine()).unwrap();
    let vb_s = column(&run, "b");
    let vc_s = column(&run, "c");
    let il1_s = current_series(&run, "L1");
    let il2_s = current_series(&run, "L2");
    for (t, vb_ref, vc_ref, il1_ref, il2_ref) in [
        (10e-9, 5.57763e-1, 1.70848e-1, 8.84473e-3, -3.41695e-3),
        (50e-9, 9.95722e-2, 9.24866e-2, 1.80086e-2, -1.84973e-3),
        (110e-9, -5.77450e-1, -1.49862e-1, 1.15490e-2, 2.99724e-3),
    ] {
        assert!((interp(&vb_s, t) - vb_ref).abs() < 5e-4);
        assert!((interp(&vc_s, t) - vc_ref).abs() < 5e-4);
        assert!((interp(&il1_s, t) - il1_ref).abs() < 5e-5);
        assert!((interp(&il2_s, t) - il2_ref).abs() < 5e-5);
    }
}

/// `.control` `alter K...` updates 2-winding and multi-winding couplings and validates bounds/units.
#[test]
fn control_alter_updates_coupling_cards_and_rejects_invalid_values() {
    let deck = "\
* alter K1
V1 a 0 AC 1
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
.control
op
print i(L1) i(L2)
ac lin 1 5meg 5meg
print i(L1) i(L2)
alter K1 0.8
ac lin 1 5meg 5meg
alter K1 k=-0.4
ac lin 1 5meg 5meg
alter L1 2u
ac lin 1 5meg 5meg
.endc
.end
";
    let report = ControlScript::parse(deck)
        .unwrap()
        .run(ControlOptions::default())
        .unwrap();
    assert_eq!(report.ac_results.len(), 4);
    let vc = |idx: usize| {
        report.ac_results[idx][0]
            .volts
            .iter()
            .find(|(n, _)| &**n == "c")
            .unwrap()
            .1
            .into_base()
    };
    let analytic = |l1: f64, k: f64| {
        let s = Complex64::new(0.0, TAU * 5e6);
        let m = k * (l1 * L).sqrt();
        let det = (R + s * l1) * (R + s * L) - (s * m) * (s * m);
        R * s * m / det
    };
    assert!((vc(0) - analytic(L, 0.5)).norm() < 1e-10);
    assert!((vc(1) - analytic(L, 0.8)).norm() < 1e-10);
    assert!((vc(2) - analytic(L, -0.4)).norm() < 1e-10);
    assert!((vc(3) - analytic(2e-6, -0.4)).norm() < 1e-10);

    // Multi-winding K card preserves all winding names when altered.
    let multi = "\
V1 a 0 AC 1
R1 a b 50
L1 b 0 1u
L2 c 0 1u
L3 d 0 1u
K1 L1 L2 L3 0.3
R2 c 0 50
R3 d 0 50
.control
ac lin 1 5meg 5meg
alter K1 factor=0.6
ac lin 1 5meg 5meg
.endc
.end
";
    let rep_multi = ControlScript::parse(multi)
        .unwrap()
        .run(ControlOptions::default())
        .unwrap();
    let v_at = |idx: usize, node: &str| {
        rep_multi.ac_results[idx][0]
            .volts
            .iter()
            .find(|(n, _)| &**n == node)
            .unwrap()
            .1
            .into_base()
    };
    assert!((v_at(1, "c") - v_at(1, "d")).norm() < 1e-12);
    assert!(v_at(1, "c").norm() > 1.5 * v_at(0, "c").norm());

    // Invalid `alter K1` cases fail cleanly.
    for cmd in [
        "alter K1 1.2",
        "alter K1 -1.01",
        "alter K1 5V",
        "alter K1 bogus=0.5",
    ] {
        let bad = format!(
            "V1 a 0 AC 1\nR1 a b 50\nL1 b 0 1u\nL2 c 0 1u\nK1 L1 L2 0.5\nR2 c 0 50\n\
             .control\n{cmd}\nac lin 1 5meg 5meg\n.endc\n.end\n"
        );
        assert!(
            ControlScript::parse(&bad)
                .unwrap()
                .run(ControlOptions::default())
                .is_err(),
            "expected error for `{cmd}`"
        );
    }

    // Altering one K card to create a non-PSD 3-inductor triangle fails on analysis.
    let bad_tri = "\
V1 a 0 AC 1
R1 a b 50
L1 b 0 1u
L2 c 0 1u
L3 d 0 1u
K12 L1 L2 0.8
K23 L2 L3 0.8
K13 L1 L3 0.5
R2 c 0 50
R3 d 0 50
.control
alter K13 -0.8
ac lin 1 5meg 5meg
.endc
.end
";
    let err = ControlScript::parse(bad_tri)
        .unwrap()
        .run(ControlOptions::default())
        .unwrap_err()
        .to_string();
    assert!(err.contains("energy"), "{err}");
}

/// Coupled inductors propagate cleanly through S-params, noise, tolerance study, TranState,
/// `.tf`, `.sens`, `.disto`, loop gain, two-tone HB, series windings, and single-winding `.ic`.
#[test]
fn couplings_work_across_sp_noise_tolerance_resume_and_rf_analyses() {
    let opts = NewtonOptions::default();

    // 1. S-parameters
    let sp_deck = "\
V1 a 0 portnum 1 z0 50
V2 c 0 portnum 2 z0 50
L1 a 0 1u
L2 c 0 1u
K1 L1 L2 0.5
.sp lin 1 5meg 5meg
.end
";
    let sp = parse_nonlinear(sp_deck).unwrap().sp_sweep(opts).unwrap();
    let s21 = sp.s(0, 1, 0).unwrap();
    let s = Complex64::new(0.0, TAU * 5e6);
    let own = s * L + R;
    let m = s * (0.5 * L);
    let s21_want = 2.0 * R * m / (own * own - m * m);
    assert!((s21 - s21_want).norm() < 1e-10, "{s21} vs {s21_want}");

    // 2. Noise
    let noise_deck = windings(0.5, "AC 1", ".noise V(c) V1 lin 1 5meg 5meg");
    let onoise = parse_nonlinear(&noise_deck)
        .unwrap()
        .run_noise(opts)
        .unwrap()
        .points[0]
        .output
        .into_base();
    let onoise_zero = parse_nonlinear(&windings(0.0, "AC 1", ".noise V(c) V1 lin 1 5meg 5meg"))
        .unwrap()
        .run_noise(opts)
        .unwrap()
        .points[0]
        .output
        .into_base();
    assert!((onoise - onoise_zero).abs() > 1e-22);

    // 3. Tolerance Study (`with_scaled_parts` preserves `k` and updates `M = k sqrt(L1 L2)`)
    let tol_net = NonlinearCircuit::new(parse(&windings(0.5, "AC 1", "")).unwrap());
    let mut study = Study::new(&tol_net, opts);
    study
        .vary_reactive(&["L1"], Dimensionless::from_base(0.2), Spread::Uniform)
        .unwrap();
    let probe = study.ac_voltage_magnitude("c").unwrap();
    let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0)));
    let corners = study
        .ac_corners("V1", one, Frequency::from_base(5e6))
        .unwrap();
    let [lo, hi] = corners.range(probe);
    let mag = |l1: f64| {
        let mv = 0.5 * (l1 * L).sqrt();
        let det = (R + s * l1) * (R + s * L) - (s * mv) * (s * mv);
        (R * s * mv / det).norm()
    };
    let (w_lo, w_hi) = (mag(0.8e-6).min(mag(1.2e-6)), mag(0.8e-6).max(mag(1.2e-6)));
    assert!((lo.into_base() - w_lo).abs() < 1e-10);
    assert!((hi.into_base() - w_hi).abs() < 1e-10);

    // 4. `TranState` (`transient_from`) preserves coupled flux across pause/resume.
    let net_p1 =
        NonlinearCircuit::new(parse(&windings(0.5, "PULSE(0 1 0 1n 1n 100n 200n)", "")).unwrap());
    let spec100 = TranSpec {
        step: Time::from_base(1e-9),
        stop: Time::from_base(100e-9),
        start: Time::default(),
        max_step: None,
    };
    let spec50 = TranSpec {
        step: Time::from_base(1e-9),
        stop: Time::from_base(50e-9),
        start: Time::default(),
        max_step: None,
    };
    let (full, _) = net_p1.transient_from(None, spec100, opts, fine()).unwrap();
    let (_p1, state): (_, TranState) = net_p1.transient_from(None, spec50, opts, fine()).unwrap();
    let net_p2 = NonlinearCircuit::new(parse(&windings(0.5, "1", "")).unwrap());
    let (p2, _) = net_p2
        .transient_from(Some(&state), spec50, opts, fine())
        .unwrap();
    let full_c = column(&full, "c");
    let p2_c = column(&p2, "c");
    for dt in [10e-9, 25e-9, 45e-9] {
        assert!((interp(&full_c, 50e-9 + dt) - interp(&p2_c, dt)).abs() < 1e-5);
    }

    // 5. `.tf`, `.sens` AC, `.disto`, loop gain, and two-tone HB
    let tf = parse_nonlinear(&windings(0.5, "1", ".tf V(c) V1"))
        .unwrap()
        .run_tf(opts)
        .unwrap();
    assert!(
        tf.transfer_function
            .voltage_gain()
            .unwrap()
            .into_base()
            .abs()
            < 1e-12
    );

    let sens = parse_nonlinear(&windings(0.7, "AC 1", ".sens V(c) AC lin 1 5meg 5meg"))
        .unwrap()
        .run_sens(opts)
        .unwrap();
    let SensitivityResult::Ac(pts) = sens else {
        panic!("expected AC sensitivity");
    };
    let l1_sens = pts[0]
        .entries
        .iter()
        .find(|e| e.part_name == "L1")
        .unwrap()
        .sensitivity;
    assert!(l1_sens.norm() > 1e3);

    let disto_deck = "\
V1 a 0 1.0 DISTOF1 0.1
R1 a b 50
L1 b 0 10u
L2 c 0 10u
K1 L1 L2 0.7
D1 c d dm
R2 d 0 100
.model dm D(IS=1e-12 N=1.0 RS=1)
.disto lin 1 1meg 1meg
.end
";
    let disto = parse_nonlinear(disto_deck)
        .unwrap()
        .run_disto(opts)
        .unwrap();
    let hd2_d = disto[0]
        .hd2
        .iter()
        .find(|(n, _)| n == "d")
        .unwrap()
        .1
        .into_base();
    assert!(hd2_d.norm() > 0.0);

    let lg_deck = "\
V1 in 0 0
R1 in a 1k
E1 drv 0 a 0 -10
Rdrv drv out 50
L1 out 0 10u
L2 fb 0 10u
K1 L1 L2 0.8
R2 fb 0 1k
Vprobe fb a 0
.end
";
    let lg_net = NonlinearCircuit::new(parse(lg_deck).unwrap());
    let lg_pts = lg_net
        .small_signal(opts)
        .unwrap()
        .loop_gain(&LoopProbeSpec::new("Vprobe"), [Frequency::from_base(1e6)])
        .unwrap();
    assert!(lg_pts[0].loop_gain.norm() > 0.1);

    let hb2_deck = "\
V1 a 0 0
R1 a b 50
L1 b 0 10u
L2 c 0 10u
K1 L1 L2 0.8
D1 c out dm
R2 out 0 100
C1 out 0 1n
.model dm D(IS=1e-12 N=1.0 RS=1)
.end
";
    let hb2 = parse_nonlinear(hb2_deck)
        .unwrap()
        .two_tone_harmonic_balance(
            &TwoToneHbSpec {
                f1: Frequency::from_base(1.0e6),
                f2: Frequency::from_base(1.13e6),
                max_order: 3,
                source: "V1".into(),
                dc: ElectricPotential::default(),
                amp1: ElectricPotential::from_base(1.5),
                amp2: ElectricPotential::from_base(1.5),
                max_iterations: 50,
                tolerance: Dimensionless::from_base(1e-7),
            },
            opts,
        )
        .unwrap();
    assert!(hb2.tone("out", 1, 0).unwrap().into_base().norm() > 1e-2);
    assert!(hb2.tone("out", 2, -1).unwrap().into_base().norm() > 1e-5);

    // 6. Single-winding `.ic I(L1)=10m` initializes mutual flux Phi2(0) = M * I1(0).
    let ic1 = "\
R1 b 0 50
L1 b 0 1u
R2 c 0 50
L2 c 0 1u
K1 L1 L2 0.5
.ic I(L1)=10m
.tran 0.5n 50n
.end
";
    let ic_run = parse_nonlinear(ic1)
        .unwrap()
        .transient(opts, fine())
        .unwrap();
    let i2_20 = interp(&current_series(&ic_run, "L2"), 20e-9);
    let fall = |k: f64| 5e-3 * (-R * 20e-9 / (L * (1.0 + k))).exp();
    assert!((i2_20 - (fall(0.5) - fall(-0.5))).abs() < 1e-6);

    // 7. Extreme inductance ratio (1 nH / 1 H) stays well-conditioned across AC, `.pz`, and tran.
    let ratio = "\
V1 a 0 PULSE(0 1 0 1n 1n 100n 200n) AC 1
R1 a b 50
L1 b 0 1n
L2 c 0 1
K1 L1 L2 0.9
R2 c 0 50
.ac lin 1 1meg 1meg
.pz a 0 c 0 vol pz
.tran 1n 20n
.end
";
    let dr = parse_nonlinear(ratio).unwrap();
    let vc_r = dr.ac_sweep(opts).unwrap()[0]
        .volts
        .iter()
        .find(|(n, _)| &**n == "c")
        .unwrap()
        .1
        .into_base();
    let s_r = Complex64::new(0.0, TAU * 1e6);
    let m_r = 0.9 * (1e-9_f64 * 1.0).sqrt();
    let vc_r_want =
        50.0 * s_r * m_r / ((50.0 + s_r * 1e-9) * (50.0 + s_r * 1.0) - (s_r * m_r).powi(2));
    assert!((vc_r - vc_r_want).norm() < 1e-9 * vc_r_want.norm());
    assert_eq!(dr.run_pole_zero(opts).unwrap().poles.len(), 2);
    let _ = dr.transient(opts, fine()).unwrap();
}

/// Inductors that close loops start from rest, as in a linear deck.
#[test]
fn a_source_can_drive_a_winding_directly() {
    for parts in [
        "V1 a 0 SIN(0 1 1meg)\nL1 a 0 10u\nL2 c 0 40u\nK1 L1 L2 0.9\nR2 c 0 200",
        "V1 a 0 PULSE(0 1 10n 1n 1n 1 2)\nR1 a c 50\nL1 c 0 10u\nL2 c 0 30u",
        "V1 a 0 SIN(0 1 1meg)\nL1 a 0 10u\nF1 0 c L1 1\nVs a b 0\nR1 b 0 50\nH1 d 0 Vs 1\nR3 d 0 1\n\
         R2 c 0 10",
    ] {
        let deck = format!("* loop\n{parts}\n.tran 10n 2u\n.end");
        let linear = parse(&deck).unwrap().transient().unwrap();
        let general = parse_nonlinear(&deck)
            .unwrap()
            .transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
            .unwrap();
        assert!(column(&linear, "c").iter().any(|(_, v)| v.abs() > 0.1));
        for ((t, want), (_, found)) in column(&linear, "c").iter().zip(column(&general, "c")) {
            assert!((found - want).abs() < 5e-6, "{parts}: {t:e} {found} {want}");
        }
    }
    let held = parse_nonlinear("* dc\nV1 a 0 1\nL1 a 0 10u\nR1 a 0 1\n.tran 10n 1u\n.end").unwrap();
    let error = held
        .transient(NewtonOptions::default(), fine())
        .unwrap_err();
    assert!(error.to_string().contains(".ic I(L1)"), "{error}");
    let clamped = "* ic\nV1 a 0 1\nL1 a 0 10u\nD1 c 0 dm\n.model dm D\nR1 a c 1k\n\
                   .ic I(L1)=5m\n.tran 10n 100n\n.end";
    let run = parse_nonlinear(clamped)
        .unwrap()
        .transient(NewtonOptions::default(), fine())
        .unwrap();
    let last = *current(&run, "L1").last().unwrap();
    assert!((last - 15e-3).abs() < 1e-8, "{last}");
}

/// k12 = ±1 implies row 2 = k12 row 1 in any positive semidefinite
/// correlation matrix. The determinant is exactly -(k23 - k12*k13)^2.
#[test]
fn perfect_windings_have_identical_signed_correlations_in_every_order() {
    for order in [["b", "c", "d"], ["b", "d", "c"], ["d", "b", "c"]] {
        let mut parts = String::from("V1 a 0 1 AC 1\nR1 a b 1\nR2 c 0 1\nR3 d 0 1\n");
        for node in order {
            parts.push_str(&format!("L{node} {node} 0 1\n"));
        }
        for sign in [-1., 1.] {
            for (k, other) in [
                (0., 5e-7),
                (0.25, 0.25_f64.next_up()),
                (-0.5, -0.5_f64.next_down()),
            ] {
                let deck = |third: f64| {
                    format!(
                        "{parts}K12 Lb Lc {sign}\nK13 Lb Ld {k}\nK23 Lc Ld {}\n.pz a 0 c 0 vol pz\n.end",
                        sign * third
                    )
                };
                let invalid = deck(other);
                assert!(
                    parse(invalid.split_once(".pz").unwrap().0)
                        .err()
                        .is_some_and(|e| e.to_string().contains("energy")),
                    "{invalid}"
                );
                assert!(
                    parse_nonlinear(&invalid)
                        .err()
                        .is_some_and(|e| e.to_string().contains("energy")),
                    "{invalid}"
                );
                let valid = deck(k);
                assert!(parse_nonlinear(&valid).is_ok(), "{valid}");
            }
        }
    }
}

#[test]
fn common_winding_mode_resolves_adjacent_couplings() {
    // Correlation eigenvalues are 1-k (twice) and 1+2k.
    let deck = |k: f64| {
        format!(
            "V1 a 0 1 AC 1\nR1 a b 1\nL1 b 0 1\nL2 c 0 1\nL3 d 0 1\nR2 c 0 1\nR3 d 0 1\nK123 L1 L2 L3 {k}\n.pz a 0 c 0 vol pz\n.end"
        )
    };
    let edge = -0.5_f64;
    assert!(parse_nonlinear(&deck(edge.next_down())).is_err());
    for (k, count) in [(edge, 2), (edge.next_up(), 3)] {
        let modes = parse_nonlinear(&deck(k))
            .unwrap()
            .run_pole_zero(NewtonOptions::default())
            .unwrap();
        assert_eq!(modes.poles.len(), count);
        assert!(modes.is_stable());
    }
}

#[test]
fn adjoint_slope_remains_finite_across_inductance_scales() {
    // H=sM/((1+sL1)(1+sL2)-s²M²), s=j/ L2. Terms in L1/L2
    // perturb H and 2 L1 dH/dL1 by < 4 L1/L2, below one ulp here.
    for first in [1e-25, 1e-290, 1e-299, 1e-300] {
        for k in [-0.5, 0.5] {
            let deck = format!(
                "V1 a 0 0\nR1 a b 1\nL1 b 0 {first:e}\nL2 c 0 1e10\nK1 L1 L2 {k}\nR2 c 0 1\n.end"
            );
            let net = NonlinearCircuit::new(parse(&deck).unwrap());
            let small = net.small_signal(NewtonOptions::default()).unwrap();
            let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::from(1.)));
            let slopes = adjoint_ac_sensitivities(
                &small,
                "V1",
                one,
                Frequency::from_base(1e-10 / TAU),
                "c",
                None,
            )
            .unwrap();
            let slope = slopes.iter().find(|s| s.part_name == "L1").unwrap();
            let part = k * 0.25 * (first * 1e10_f64).sqrt() * 1e-10 / first;
            // Two triangular solves on a five-variable unit-scaled system,
            // allowing a complex multiply-add per entry in each direction.
            for (v, expected) in [
                (slope.dv_dvalue.re, part),
                (slope.dv_dvalue.im, part),
                (slope.dmag_dvalue, part.hypot(part)),
            ] {
                assert!(
                    (v / expected - 1.).abs() <= 2. * 5. * 5. * 8. * f64::EPSILON,
                    "{first} {k} {v} {expected}"
                );
            }
        }
    }
}

#[test]
fn deck_and_optimizer_agree_on_binary_winding_slope() {
    // At ω=1/L2, each component of H rounds to k sqrt(L1/L2)/2,
    // and of its derivative to H/(2L1). The relative correction is O(2^-1040).
    use electra_circuit::nonlinear::SensitivityResult;

    let first = 2_f64.powi(-1000);
    let second = 2_f64.powi(40);
    let f = 1. / (TAU * second);
    let source = format!(
        "V1 a 0 0 AC 1\nR1 a b 1\nL1 b 0 {first:e}\nL2 c 0 {second:e}\nK1 L1 L2 0.5\nR2 c 0 1\n"
    );
    let deck = format!("{source}.sens V(c) AC lin 1 {f:e} {f:e}\n.end");
    let parsed = parse_nonlinear(&deck).unwrap();
    let SensitivityResult::Ac(pts) = parsed.run_sens(parsed.options()).unwrap() else {
        panic!("expected AC")
    };
    let row = pts[0].entries.iter().find(|s| s.part_name == "L1").unwrap();
    let net = NonlinearCircuit::new(parse(&source).unwrap());
    let small = net.small_signal(NewtonOptions::default()).unwrap();
    let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1., 0.)));
    let slopes =
        adjoint_ac_sensitivities(&small, "V1", one, Frequency::from_base(f), "c", None).unwrap();
    let other = slopes.iter().find(|s| s.part_name == "L1").unwrap();
    let v = 2_f64.powi(-522);
    let d = 2_f64.powi(477);
    assert_eq!(pts[0].output_phasor, Complex64::new(v, v));
    assert_eq!(
        (row.sensitivity, other.dv_dvalue),
        (Complex64::new(d, d), Complex64::new(d, d))
    );
}

/// Couplings of a circuit that is built without a deck, in any order of the pairs.
#[test]
fn calls_couple_like_cards() {
    let cards = "V1 a 0 0\nR1 a b 50\nL1 b 0 1u\nL2 c 0 2u\nR2 c 0 80\nL3 d 0 3u\nR3 d 0 30\n";
    let factor = Dimensionless::from_base;
    let volts = |net: &NonlinearCircuit<'_>| {
        let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1., 0.)));
        let small = net.small_signal(NewtonOptions::default()).unwrap();
        let driven = small.with_source("V1", one).unwrap();
        let point = driven.solve(Frequency::from_base(5e6)).unwrap();
        point.voltage("d").unwrap().into_base()
    };
    let mut net = NonlinearCircuit::new(parse(cards).unwrap());
    for (name, first, second) in [("K1", "L1", "L2"), ("K2", "l3", "L2"), ("K3", "L1", "L3")] {
        net.couple_inductors(name, first, second, factor(1.))
            .unwrap();
    }
    let deck = parse(&format!("{cards}K1 L1 L2 L3 1\n")).unwrap();
    assert!((volts(&net) - volts(&NonlinearCircuit::new(deck))).norm() < 1e-12);
    for (name, first, second, k) in [
        ("K4", "L1", "L2", 0.5),
        ("K4", "L1", "l1", 0.5),
        ("K4", "L1", "R1", 0.5),
        ("K4", "L1", "L2", f64::NAN),
        ("k1", "L1", "L2", 0.5),
    ] {
        assert!(
            net.couple_inductors(name, first, second, factor(k))
                .is_err()
        );
    }
    let mut net = NonlinearCircuit::new(parse(cards).unwrap());
    net.couple_inductors("K1", "L1", "L2", factor(0.8)).unwrap();
    assert!(net.couple_inductors("K1", "L2", "L3", factor(0.8)).is_err());
    net.couple_inductors("K2", "L2", "L3", factor(0.8)).unwrap();
    net.couple_inductors("K3", "L1", "L3", factor(-0.8))
        .unwrap();
    let error = net.operating_point(NewtonOptions::default()).unwrap_err();
    assert!(error.to_string().contains("energy"), "{error}");
}

/// The slope by a coupling factor agrees with the difference of two circuits.
#[test]
fn sensitivity_names_the_coupling_factor() {
    let deck = |k: f64| {
        format!(
            "* k\nV1 a 0 DC 0 AC 1\nR1 a b 50\nL1 b 0 1u\nL2 c 0 2u\nR2 c 0 80\nL3 c d 3u\n\
             R3 d 0 30\nKx L1 L2 L3 {k:.12}\n.sens V(c) AC LIN 1 5meg 5meg\n.end"
        )
    };
    let run = |k: f64| {
        let deck = parse_nonlinear(&deck(k)).unwrap();
        let electra_circuit::nonlinear::SensitivityResult::Ac(mut points) =
            deck.run_sens(NewtonOptions::default()).unwrap()
        else {
            panic!("an AC analysis")
        };
        points.remove(0)
    };
    let step = 1e-5;
    let [low, high] = [0.4 - step, 0.4 + step].map(|k| run(k).output_phasor);
    let want = (high - low) * (0.5 / step);
    let point = run(0.4);
    let mut entries = point.entries.iter().filter(|entry| entry.parameter == "K");
    let entry = entries.next().unwrap();
    assert_eq!(entry.part_name.to_ascii_lowercase(), "kx");
    assert!(entries.next().is_none());
    assert!(
        (entry.sensitivity - want).norm() < 1e-8 * want.norm().max(1.),
        "{want}"
    );
}
