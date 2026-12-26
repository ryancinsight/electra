//! Harmonic balance against closed forms and ngspice.
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{
    HarmonicBalancePoint, HarmonicBalanceSpec, HbExcitation, NewtonOptions, NonlinearError,
    TwoToneHbPoint, TwoToneHbSpec,
};
use electra_circuit::{
    Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential, parse_nonlinear,
};
use std::f64::consts::TAU;

/// Thermal voltage at 27 °C.
const VT: f64 = 1.380_649e-23 * 300.15 / 1.602_176_634e-19;

fn volts(value: f64) -> ElectricPotential {
    ElectricPotential::from_base(value)
}

fn balance(
    deck: &str,
    excitation: HbExcitation,
    source: &str,
    frequency: f64,
    harmonics: usize,
) -> Result<HarmonicBalancePoint, NonlinearError> {
    let spec = HarmonicBalanceSpec {
        fundamental: Frequency::from_base(frequency),
        harmonics,
        source: source.into(),
        excitation,
        max_iterations: 50,
        tolerance: Dimensionless::from_base(1e-10),
    };
    let options = NewtonOptions {
        leakage: ElectricConductance::from_base(0.),
        ..Default::default()
    };
    parse_nonlinear(deck)
        .unwrap()
        .harmonic_balance(&spec, options)
}

fn drive(dc: f64, amplitude: f64) -> HbExcitation {
    HbExcitation::Voltage {
        dc: volts(dc),
        amplitude: volts(amplitude),
        phase: Default::default(),
    }
}

fn phasor(point: &HarmonicBalancePoint, node: &str, k: usize) -> Complex64 {
    point.harmonic(node, k).unwrap().into_base()
}

/// Modified Bessel function of the first kind.
fn bessel(order: i32, x: f64) -> f64 {
    let first = (1..=order).fold(1., |term, k| term * 0.5 * x / f64::from(k));
    let next = |(k, term): &(i32, f64)| {
        let k = k + 1;
        Some((k, term * 0.25 * x * x / f64::from(k * (k + order))))
    };
    std::iter::successors(Some((0, first)), next)
        .take(40)
        .map(|(_, term)| term)
        .sum()
}

#[test]
fn an_exponential_diode_has_the_harmonics_of_the_bessel_functions() {
    // Biased for 1 mA. The current passes a meter and comes back as volts per milliampere.
    let bias = VT * 1e11_f64.ln();
    let deck = "V1 in 0 0\nD1 in m DM\nVM m 0 0\nF1 0 out VM 1000\nR1 out 0 1\n\
                .model DM D(IS=1e-14)\n.end\n";
    for x in [1., 2., 6.] {
        // Few harmonics, where a coarse grid would fold the others back.
        for harmonics in [2, 4, 9] {
            let point = balance(deck, drive(bias, x * VT), "V1", 1e3, harmonics).unwrap();
            let constant = phasor(&point, "out", 0).re;
            assert!(
                (constant / bessel(0, x) - 1.).abs() < 1e-9,
                "{x} {constant}"
            );
            for k in 1..=harmonics {
                let exact = 2. * bessel(k as i32, x);
                let error = (phasor(&point, "out", k) - Complex64::new(exact, 0.)).norm();
                assert!(error < 1e-9 * bessel(0, x), "{x} {harmonics} {k} {error}");
            }
            assert!(point.aliasing().into_base() < 1e-10);
        }
    }
}

#[test]
fn the_charge_of_a_junction_enters_the_balance() {
    // A small signal at a reverse bias of 5 V sees the capacitance 100 pF / √6.
    let deck = "V1 in 0 -5\nR1 in a 1k\nD1 a 0 DM\n.model DM D(IS=1e-18 CJO=100p)\n.end\n";
    let point = balance(deck, drive(-5., 1e-4), "V1", 1e7, 3).unwrap();
    let turn = TAU * 1e7 * 1e3 * 100e-12 / 6_f64.sqrt();
    let exact = Complex64::new(1e-4, 0.) / Complex64::new(1., turn);
    let found = phasor(&point, "a", 1);
    assert!(
        (found - exact).norm() < 1e-7 * exact.norm(),
        "{found:?} {exact:?}"
    );
}

#[test]
fn a_transistor_stage_with_charges_matches_ngspice() {
    let deck = "VCC vcc 0 12\nV1 in 0 0.7\nRB in base 1k\nRC vcc out 2k\nQ1 out base 0 QM\n\
                .model QM NPN(IS=1e-14 BF=100 CJE=5p CJC=2p TF=100p)\n.end\n";
    let point = balance(deck, drive(0.7, 0.05), "V1", 1e7, 6).unwrap();
    // ngspice 42, transient with steps of 20 ps after 1 µs, whose own error is up to 4e-4 in the
    // second harmonic and 1e-3 in the third.
    let known = [
        (7.351_979, 1e-5),
        (0.743_423, 1e-5),
        (4.0965e-3, 1e-3),
        (1.7133e-4, 2.5e-3),
    ];
    for (k, (peak, share)) in known.into_iter().enumerate() {
        let found = phasor(&point, "out", k).norm();
        assert!((found / peak - 1.).abs() < share, "{k} {found} {peak}");
    }
}

#[test]
fn a_peak_detector_holds_the_balance_of_the_charge() {
    // Without load, I₀(Vp / Vt) exp(-Vo / Vt) = 1. The parts differ by 18 decades.
    let deck = "V1 in 0 0\nD1 in o DM\nC1 o 0 1m\nR1 o 0 1e15\n.model DM D(IS=1e-9)\n.end\n";
    let point = balance(deck, drive(0., 4. * VT), "V1", 1e6, 16).unwrap();
    let found = phasor(&point, "o", 0).re / VT;
    assert!((found - bessel(0, 4.).ln()).abs() < 1e-6, "{found}");
}

#[test]
fn picoamperes_are_as_accurate_as_amperes() {
    // 0.1 pA through 1 TΩ, and 1 mA through 100 Ω.
    let solve = |saturation: f64, ohms: f64| {
        let deck = format!(
            "V1 in 0 0\nR1 in a {ohms:e}\nD1 a 0 DM\n.model DM D(IS={saturation:e})\n.end\n"
        );
        let point = balance(&deck, drive(0.1, 0.2), "V1", 1e3, 8).unwrap();
        (0..=8).map(|k| phasor(&point, "a", k)).collect::<Vec<_>>()
    };
    // The same product of current and resistance has the same voltages.
    let (small, large) = (solve(1e-13, 1e12), solve(1e-3, 1e2));
    assert!(large[2].norm() > 1e-3);
    for (small, large) in small.iter().zip(&large) {
        assert!((small - large).norm() < 1e-10, "{small:?} {large:?}");
    }
}

#[test]
fn a_linear_circuit_has_its_phasor_for_both_kinds_of_source() {
    let (omega, r, l, c) = (TAU * 1e7, 50., 1e-6, 1e-9);
    let reactance = omega * l - 1. / (omega * c);
    let current = Complex64::new(1., 0.) / Complex64::new(r, reactance);
    // 14.585 mA that lag by 43.18°.
    assert!((current.norm() - 14.584_7e-3).abs() < 1e-7 && current.im < 0.);
    let deck = "V1 in 0 0\nR1 in a 50\nL1 a b 1u\nC1 b 0 1n\nR2 b 0 1e12\n.end\n";
    let phase = aequitas::systems::si::quantities::Angle::from_base(0.3);
    let turned = Complex64::from_polar(1., 0.3);
    let excitation = HbExcitation::Voltage {
        dc: volts(0.),
        amplitude: volts(1.),
        phase,
    };
    let point = balance(deck, excitation, "V1", 1e7, 2).unwrap();
    let found = (phasor(&point, "in", 1) - phasor(&point, "a", 1)) / r;
    assert!((found - current * turned).norm() < 1e-9 * current.norm());
    // A current from ground into the node, beside its constant value in the deck.
    let deck = "I1 0 a 5\nR1 a 0 50\nC1 a 0 1n\n.end\n";
    let excitation = HbExcitation::Current {
        dc: ElectricCurrent::from_base(0.01),
        amplitude: ElectricCurrent::from_base(0.02),
        phase,
    };
    let point = balance(deck, excitation, "I1", 1e7, 1).unwrap();
    assert!((phasor(&point, "a", 0).re - 0.5).abs() < 1e-12);
    let exact = turned * 0.02 / Complex64::new(1. / 50., omega * c);
    assert!((phasor(&point, "a", 1) - exact).norm() < 1e-12);
}

fn two_tones(amplitudes: [f64; 2], max_order: usize) -> TwoToneHbPoint {
    let deck = "V1 in 0 0\nR1 in 0 1k\nB1 out 0 V=10*V(in)-V(in)*V(in)*V(in)\nR2 out 0 1k\n.end\n";
    let spec = TwoToneHbSpec {
        f1: Frequency::from_base(1e6),
        f2: Frequency::from_base(1.1e6),
        max_order,
        source: "V1".into(),
        dc: volts(0.),
        amp1: volts(amplitudes[0]),
        amp2: volts(amplitudes[1]),
        max_iterations: 40,
        tolerance: Dimensionless::from_base(1e-11),
    };
    let deck = parse_nonlinear(deck).unwrap();
    deck.two_tone_harmonic_balance(&spec, NewtonOptions::default())
        .unwrap()
}

#[test]
fn a_cubic_mixes_two_tones_as_its_expansion() {
    for (a, b) in [(0.1, 0.1), (0.1, 0.03), (0.02, 0.2)] {
        let point = two_tones([a, b], 4);
        let tone = |k1, k2| point.tone("out", k1, k2).unwrap().into_base();
        let known = [
            ((1, 0), 10. * a - 0.75 * a * a * a - 1.5 * a * b * b),
            ((0, 1), 10. * b - 0.75 * b * b * b - 1.5 * a * a * b),
            ((2, -1), -0.75 * a * a * b),
            ((-2, 1), -0.75 * a * a * b),
            ((2, 1), -0.75 * a * a * b),
            ((1, 2), -0.75 * a * b * b),
            ((3, 0), -0.25 * a * a * a),
            ((2, 0), 0.),
            ((0, 0), 0.),
        ];
        for ((k1, k2), exact) in known {
            let error = (tone(k1, k2) - Complex64::new(exact, 0.)).norm();
            assert!(error < 1e-13, "{k1} {k2} {exact} {error}");
        }
        // √(4/3 · 10) V and ten times that, less the compression of the gain in this solution.
        let intercept = 10. * (40. / 3_f64).log10();
        let compressed = 10. * (tone(1, 0).re / (10. * a)).log10();
        assert!((point.iip3_dbv("out").unwrap() - intercept - compressed).abs() < 1e-9);
        let out = point.oip3_dbv("out").unwrap();
        assert!((out - intercept - 20. - 3. * compressed).abs() < 1e-9);
    }
}

#[test]
fn a_corner_reports_what_its_harmonics_leave() {
    let deck = "V1 in 0 0\nR1 in 0 1k\nB1 out 0 V=abs(V(in))\nR2 out 0 1k\n.end\n";
    let point = balance(deck, drive(0., 1.), "V1", 1e3, 4).unwrap();
    let left = point.aliasing().into_base();
    assert!(left > 1e-10 && left < 1e-6, "{left}");
    // |cos| has the harmonics 2/π, 4/3π and -4/15π.
    for (k, exact) in [(0, 2.), (1, 0.), (2, 4. / 3.), (3, 0.), (4, -4. / 15.)] {
        let exact = Complex64::new(exact / std::f64::consts::PI, 0.);
        let error = (phasor(&point, "out", k) - exact).norm();
        assert!(error < 4. * left, "{k} {error} {left}");
    }
}

#[test]
fn harmonics_that_fold_on_every_doubled_grid_are_seen() {
    // The Chebyshev polynomial of tenth order gives the tenth harmonic alone.
    let coefficients = [-1., 50., -400., 1120., -1280., 512.];
    let powers = coefficients.iter().enumerate();
    let terms = powers.map(|(k, c)| format!("({c}{})", "*V(in)*V(in)".repeat(k)));
    let sum = terms.collect::<Vec<_>>().join("+");
    let deck = format!("V1 in 0 0\nR1 in 0 1\nB1 out 0 V={sum}\nR2 out 0 1\n.end\n");
    for harmonics in [1, 2, 10] {
        let point = balance(&deck, drive(0., 1.), "V1", 1., harmonics).unwrap();
        for k in 0..=harmonics {
            let exact = if k == 10 { 1. } else { 0. };
            let error = (phasor(&point, "out", k) - Complex64::new(exact, 0.)).norm();
            assert!(error < 1e-9, "{harmonics} {k} {error}");
        }
    }
}

#[test]
fn a_kilovolt_through_a_diode_without_resistance_is_solved() {
    // The diode takes the positive half of the wave, whose mean is 1/π of the peak, beside its
    // own voltage. Few harmonics follow this only roughly.
    for (peak, harmonics) in [
        (1e3, 10),
        (1e4, 10),
        (1e3, 60),
        (1e4, 2),
        (1e5, 5),
        (1e5, 10),
    ] {
        let deck = "V1 in 0 0\nR1 in a 1k\nD1 a 0 DM\n.model DM D(IS=1e-14)\n.end\n";
        let point = balance(deck, drive(0., peak), "V1", 1e3, harmonics).unwrap();
        let mean = phasor(&point, "a", 0).re / peak;
        let exact = -1. / std::f64::consts::PI;
        assert!(
            (mean - exact).abs() < 5e-4 + 0.04 / harmonics as f64,
            "{peak} {mean}"
        );
        assert!(point.aliasing().into_base() < 1e-9);
    }
}

#[test]
fn a_grid_that_misses_a_spike_is_refined_on() {
    // The error first rises with the density of the grid.
    let curve = |curve: &str| {
        let deck = format!("V1 in 0 0\nR1 in 0 1\nB1 out 0 V={curve}\nR2 out 0 1\n.end\n");
        let point = balance(&deck, drive(0., 1.), "V1", 1e3, 1).unwrap();
        [phasor(&point, "out", 0).re, phasor(&point, "out", 1).re]
    };
    // J₀(300), from its asymptotic series.
    let [constant, first] = curve("cos(300*V(in))");
    assert!((constant + 0.033_298_554_876).abs() < 1e-9, "{constant}");
    assert!(first.abs() < 1e-9);
    // A Gaussian of the angle, by the sum of 1e6 samples in numpy.
    let [constant, _] = curve("exp(-1000*(V(in)-0.3)*(V(in)-0.3))");
    assert!((constant - 0.018_709_378_59).abs() < 1e-9, "{constant}");
    let deck = "VCC vcc 0 12\nV1 in 0 0\nRB in b 100\nRC vcc o 2k\nQ1 o b 0 QM\n\
                .model QM NPN(IS=1e-14 BF=100)\n.end\n";
    let point = balance(deck, drive(0., 5.), "V1", 1e3, 1).unwrap();
    // From a solution of another program on 4096 samples.
    assert!((phasor(&point, "o", 0).re - 7.817_91).abs() < 2e-5);
    assert!((phasor(&point, "o", 1).re + 7.817_62).abs() < 2e-5);
}

#[test]
fn a_short_pulse_does_not_depend_on_the_phase() {
    let deck = "V1 in 0 0\nR1 in a 50\nD1 a b DM\nVB b 0 50\n.model DM D(IS=1e-14)\n.end\n";
    let solve = |peak: f64, phase: f64| {
        let excitation = HbExcitation::Voltage {
            dc: volts(0.),
            amplitude: volts(peak),
            phase: aequitas::systems::si::quantities::Angle::from_base(phase),
        };
        let point = balance(deck, excitation, "V1", 1e3, 1).unwrap();
        [0, 1].map(|k| phasor(&point, "a", k).norm())
    };
    for peak in [50.75, 51.] {
        let known = solve(peak, 0.);
        for phase in [0.1, 0.3, 0.9] {
            for (found, known) in solve(peak, phase).into_iter().zip(known) {
                assert!(
                    (found - known).abs() < 1e-8,
                    "{peak} {phase} {found} {known}"
                );
            }
        }
    }
}

#[test]
fn a_current_far_above_the_others_does_not_hide_their_errors() {
    let deck = |diode: &str| {
        format!(
            "V1 in 0 0\n{diode}R1 in a 4k\nR3 a 0 20k\nRC vcc c 1k\nVB vcc 0 5\nQ1 c a 0 QN\n\
             .model DM D(IS=1e-14)\n.model QN NPN(IS=1e-14 BF=100)\n.end\n"
        )
    };
    let solve = |diode: &str, peak: f64| {
        let point = balance(&deck(diode), drive(0., peak), "V1", 1e3, 3).unwrap();
        [0, 1, 2, 3].map(|k| phasor(&point, "c", k))
    };
    for peak in [1.5, 5.] {
        // A diode across an ideal source changes nothing else.
        let pairs = solve("", peak).into_iter().zip(solve("D1 in 0 DM\n", peak));
        for (alone, beside) in pairs {
            assert!(
                (alone - beside).norm() < 1e-8,
                "{peak} {alone:?} {beside:?}"
            );
        }
    }
}

#[test]
fn a_size_beyond_the_memory_is_an_error() {
    let deck = "V1 a 0 0\nR1 a 0 1\n.end\n";
    assert!(balance(deck, drive(0., 1.), "V1", 1e3, 100_000).is_err());
}

#[test]
fn another_varying_source_and_a_wrong_kind_are_errors() {
    let deck = "V1 a 0 0\nV2 b 0 SIN(0 1 1k)\nR1 a b 1k\n.end\n";
    let error = balance(deck, drive(0., 1.), "V1", 1e3, 2).unwrap_err();
    assert!(error.to_string().contains("V2"), "{error}");
    // The waveform of the driven source gives way to the excitation.
    assert!(
        balance(
            "V1 a 0 SIN(0 1 1k)\nR1 a 0 1\n.end\n",
            drive(0., 1.),
            "v1",
            1e3,
            2
        )
        .is_ok()
    );
    assert!(balance("I1 a 0 0\nR1 a 0 1\n.end\n", drive(0., 1.), "I1", 1e3, 2).is_err());
    assert!(balance("V1 a 0 0\nR1 a 0 1\n.end\n", drive(0., 1.), "V1", 1e3, 0).is_err());
}
