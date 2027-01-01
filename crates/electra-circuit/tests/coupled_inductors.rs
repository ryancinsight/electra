//! Coupled inductors (`K` cards) in every analysis, against closed forms and each other.
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{
    AcExcitation, HarmonicBalanceSpec, HbExcitation, NewtonOptions, NonlinearCircuit, ShootingSpec,
    TransientAccuracy,
};
use electra_circuit::optimize::adjoint_ac_sensitivities;
use electra_circuit::{Dimensionless, ElectricPotential, Time, Transient, parse, parse_nonlinear};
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
