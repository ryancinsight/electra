//! Periodic steady states against closed forms and harmonic balance.
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{
    HarmonicBalanceSpec, HbExcitation, NewtonOptions, NonlinearError, ShootingResult, ShootingSpec,
    TransientAccuracy,
};
use electra_circuit::{Dimensionless, ElectricPotential, Time, parse_nonlinear};
use std::f64::consts::{PI, TAU};

fn solve(
    deck: &str,
    period: f64,
    accuracy: TransientAccuracy,
) -> Result<ShootingResult, NonlinearError> {
    let spec = ShootingSpec {
        tolerance: Dimensionless::from_base(1e-9),
        ..ShootingSpec::new(Time::from_base(period))
    };
    let deck = parse_nonlinear(deck).unwrap();
    deck.shooting_pss(&spec, NewtonOptions::default(), accuracy)
}

/// Instants and voltages of a node.
fn wave(found: &ShootingResult, node: &str) -> Vec<(f64, f64)> {
    let samples = found.waveform.samples.iter();
    let volts = samples.map(|sample| {
        let mut volts = sample.volts.iter();
        let (_, volts) = volts.find(|(name, _)| name.as_ref() == node).unwrap();
        (sample.time.into_base(), volts.into_base())
    });
    volts.collect()
}

/// Coefficient of `exp(jkωt)` for k = 0, or twice it, over the samples but the first.
fn harmonic(wave: &[(f64, f64)], k: usize) -> Complex64 {
    let count = (wave.len() - 1) as f64;
    let turn = |n: usize| Complex64::from_polar(1., -TAU * (k * n) as f64 / count);
    let products = wave
        .iter()
        .enumerate()
        .skip(1)
        .map(|(n, (_, v))| turn(n) * *v);
    products.sum::<Complex64>() * (if k == 0 { 1. } else { 2. } / count)
}

const RC: f64 = 1e-7;

fn low_pass(source: &str) -> String {
    format!("V1 in 0 {source}\nR1 in out 1k\nC1 out 0 100p\n.end\n")
}

#[test]
fn a_sine_through_a_low_pass_has_its_phasor_with_any_delay() {
    let turn = Complex64::new(1., TAU * 1e6 * RC);
    for (source, delay) in [
        ("SIN(0 1 1meg)", 0.),
        ("SIN(0 1 1meg 0.3u)", 0.3e-6),
        ("SIN(0 1 1meg 7.6u)", 7.6e-6),
        ("SIN(0 1 1meg -0.2u)", -0.2e-6),
    ] {
        let found = solve(&low_pass(source), 1e-6, TransientAccuracy::LINEAR).unwrap();
        for (t, volts) in wave(&found, "out") {
            let phase = Complex64::from_polar(1., TAU * 1e6 * (t - delay));
            let exact = (phase / turn).im;
            assert!((volts - exact).abs() < 1e-8, "{source} {t} {volts} {exact}");
        }
        let multiplier = found.floquet_multipliers[0];
        assert!((multiplier.re - (-10_f64).exp()).abs() < 1e-9 && found.is_stable);
    }
}

#[test]
fn a_square_wave_has_its_exponentials() {
    // On for 0.3 µs. The table and the pulse have the same course, with a jump at the start of
    // each period, or within it.
    let high = |t: f64| 1. - (-t / RC).exp() * (1. - (-7_f64).exp()) / (1. - (-10_f64).exp());
    let exact = |t: f64| {
        if t <= 0.3e-6 {
            high(t)
        } else {
            high(0.3e-6) * (-(t - 0.3e-6) / RC).exp()
        }
    };
    for (source, delay) in [
        ("PULSE(0 1 0 0 0 0.3u 1u)", 0.),
        ("PULSE(0 1 3.4u 0 0 0.3u 1u)", 0.4e-6),
        ("PULSE(0 1 0 0 0 0.3u)", 0.),
        ("PWL(0 1 0.3u 1 0.3u 0)", 0.),
    ] {
        let found = solve(&low_pass(source), 1e-6, TransientAccuracy::LINEAR).unwrap();
        for (t, volts) in wave(&found, "out") {
            let exact = exact((t - delay).rem_euclid(1e-6));
            assert!((volts - exact).abs() < 1e-8, "{source} {t} {volts} {exact}");
        }
    }
}

#[test]
fn a_period_can_hold_several_of_the_sources() {
    let deck = "V1 a 0 SIN(0 1 3meg)\nV2 b a PULSE(0 1 0 0.1u 0.1u 0.1u 0.5u)\nR1 b out 1k\n\
                C1 out 0 100p\n.end\n";
    let found = solve(deck, 1e-6, TransientAccuracy::LINEAR).unwrap();
    let out = harmonic(&wave(&found, "out"), 3);
    let exact = Complex64::new(0., -1.) / Complex64::new(1., 3. * TAU * 1e6 * RC);
    assert!((out - exact).norm() < 1e-7, "{out:?} {exact:?}");
}

#[test]
fn the_error_of_a_sharp_resonance_does_not_add_up() {
    let (l, c) = (1e-3_f64, 1e-6_f64);
    let omega = (l * c).sqrt().recip();
    let period = TAU / omega;
    for quality in [50., 1000.] {
        // Volts and microvolts, with the accuracy that a user gets without asking.
        for peak in [1., 1e-6] {
            let deck = format!(
                "V1 in 0 SIN(0 {peak:e} {:e})\nR1 in a {:e}\nL1 a out {l:e}\nC1 out 0 {c:e}\n.end\n",
                period.recip(),
                (l / c).sqrt() / quality,
            );
            let found = solve(&deck, period, TransientAccuracy::default()).unwrap();
            let largest = quality * peak;
            for (t, volts) in wave(&found, "out") {
                let exact = -largest * (omega * t).cos();
                assert!(
                    (volts - exact).abs() < 1e-5 * largest,
                    "{quality} {volts} {exact}"
                );
            }
            let decay = (-PI / quality).exp();
            for multiplier in &found.floquet_multipliers {
                assert!((multiplier.norm() - decay).abs() < 1e-6, "{multiplier:?}");
            }
            assert!(found.waveform_error_volts.into_base() < 1e-4 * largest + 1e-6);
        }
    }
}

#[test]
fn a_transistor_and_a_rectifier_agree_with_harmonic_balance() {
    let transistor = "VCC vcc 0 12\nV1 in 0 SIN(0.7 0.05 10meg)\nRB in base 1k\nRC vcc out 2k\n\
                      Q1 out base 0 QM\n\
                      .model QM NPN(IS=1e-14 BF=100 CJE=5p CJC=2p TF=100p)\n.end\n";
    // A bridge whose output floats against the source, with stored charge.
    let bridge = "V1 a b SIN(0 3 1meg)\nRA a c 50\nD1 c out DM\nD2 b out DM\nD3 0 c DM\n\
                  D4 0 b DM\nRL out 0 1k\nCL out 0 1n\nRB b 0 1meg\n\
                  .model DM D(IS=1e-9 N=1.5 CJO=5p TT=5n)\n.end\n";
    for (deck, frequency, dc, amplitude, harmonics, near) in [
        (transistor, 1e7, 0.7, 0.05, 10, 1e-6),
        (bridge, 1e6, 0., 3., 60, 3e-4),
    ] {
        let accuracy = TransientAccuracy {
            relative: Dimensionless::from_base(1e-6),
            ..TransientAccuracy::LINEAR
        };
        let found = solve(deck, 1. / frequency, accuracy).unwrap();
        let spec = HarmonicBalanceSpec {
            fundamental: Frequency::from_base(frequency),
            harmonics,
            source: "V1".into(),
            excitation: HbExcitation::Voltage {
                dc: ElectricPotential::from_base(dc),
                amplitude: ElectricPotential::from_base(amplitude),
                phase: Default::default(),
            },
            max_iterations: 50,
            tolerance: Dimensionless::from_base(1e-10),
        };
        let balance = parse_nonlinear(deck).unwrap();
        let balance = balance.harmonic_balance(&spec, NewtonOptions::default());
        let balance = balance.unwrap();
        let out = wave(&found, "out");
        for k in 0..=3 {
            // The excitation of the balance is a cosine.
            let turned = harmonic(&out, k) * Complex64::from_polar(1., 0.5 * PI * k as f64);
            let known = balance.harmonic("out", k).unwrap().into_base();
            assert!(
                (turned - known).norm() < near,
                "{frequency} {k} {turned:?} {known:?}"
            );
        }
    }
}

#[test]
fn a_filter_that_forgets_slowly_is_found_from_rest() {
    // It takes a million periods to charge the capacitor through the load alone.
    let deck = "V1 in 0 SIN(0 5 1k)\nD1 in out DM\nR1 out 0 10meg\nC1 out 0 100u\n\
                .model DM D(IS=1e-14)\n.end\n";
    let options = NewtonOptions::default();
    let found = solve(deck, 1e-3, TransientAccuracy::default()).unwrap();
    let thermal = 1.380_649e-23 * 300.15 / 1.602_176_634e-19;
    let out = harmonic(&wave(&found, "out"), 0).re;
    // The mean current of the diode is that of the load: IS (I₀(x) exp(-V / Vt) - 1) = V / R,
    // with the leakage of the options beside the junction.
    let x = 5. / thermal;
    let bessel = x - 0.5 * (TAU * x).ln() + (1. / (8. * x) + 9. / (128. * x * x)).ln_1p();
    let load = |volts: f64| volts * (1e-7 + options.leakage.into_base());
    let mut exact = 4.5;
    for _ in 0..50 {
        exact = thermal * (bessel - (load(exact) / 1e-14 + 1.).ln());
    }
    assert!((out - exact).abs() < 2e-5, "{out} {exact}");
    assert!(found.is_stable && found.floquet_multipliers[0].re > 0.999);
}

#[test]
fn networks_without_state_or_loss_have_their_states() {
    let deck = "V1 in 0 SIN(0 1 1k)\nR1 in out 1k\nR2 out 0 1k\n.end\n";
    let found = solve(deck, 1e-3, TransientAccuracy::LINEAR).unwrap();
    assert!(found.floquet_multipliers.is_empty() && found.is_stable);
    assert!((harmonic(&wave(&found, "out"), 1) - Complex64::new(0., -0.5)).norm() < 1e-12);
    // An oscillator without loss, away from its resonance, with multipliers on the circle.
    let deck = "V1 in 0 SIN(0 1 1k)\nL1 in out 1m\nC1 out 0 1u\n.end\n";
    let found = solve(deck, 1e-3, TransientAccuracy::LINEAR).unwrap();
    let gain = 1. / (1. - (TAU * 1e3).powi(2) * 1e-9);
    let out = harmonic(&wave(&found, "out"), 1);
    assert!((out - Complex64::new(0., -gain)).norm() < 1e-7);
    let turn = Complex64::from_polar(1., 1e-3 / 1e-9_f64.sqrt());
    for multiplier in &found.floquet_multipliers {
        let known = Complex64::new(turn.re, turn.im.abs().copysign(multiplier.im));
        assert!(
            (multiplier - known).norm() < 1e-5,
            "{multiplier:?} {known:?}"
        );
    }
    // A capacitor between two nodes has one state, and charges in series or in a loop with
    // a source none of their own.
    let deck = "V1 in 0 SIN(0 1 1meg)\nC0 in 0 1n\nR1 in a 1k\nC1 a b 200p\nC2 b c 200p\n\
                R2 c 0 1k\nR3 b 0 1g\n.end\n";
    let found = solve(deck, 1e-6, TransientAccuracy::LINEAR).unwrap();
    let live = found.floquet_multipliers.iter().filter(|m| m.norm() > 1e-9);
    assert_eq!(live.count(), 2);
    let out = harmonic(&wave(&found, "c"), 1);
    let exact = Complex64::new(0., -1e3) / Complex64::new(2e3, -1. / (TAU * 1e6 * 100e-12));
    assert!((out - exact).norm() < 1e-6, "{out:?} {exact:?}");
}

#[test]
fn sources_that_do_not_repeat_are_errors() {
    for (source, part) in [
        ("SIN(0 1 0.7meg)", "period"),
        ("SIN(0 1 1meg 0 1k)", "decays"),
        ("PULSE(0 1 0 1n 1n 0.1u 0.3u)", "period"),
        ("PULSE(0 1 0 1n 1n 0.1u 2u)", "period"),
        ("EXP(0 1 0 1u 2u 1u)", "repeat"),
        ("PWL(0 0 0.5u 1 2u 0)", "period"),
        ("SFFM(0 1 10meg 2 0.5meg)", "period"),
        ("AM(1 1 0.5meg 10meg)", "period"),
    ] {
        let error = solve(&low_pass(source), 1e-6, TransientAccuracy::default()).unwrap_err();
        let message = error.to_string();
        assert!(
            message.contains("V1") && message.contains(part),
            "{source}: {message}"
        );
    }
    for source in [
        "SIN(1 0 0.7meg 0 1k)",
        "EXP(1 1)",
        "PWL(0 1)",
        "SFFM(0 1 10meg 2 1meg)",
        "AM(1 1 1meg 10meg 3.3u)",
        "5",
    ] {
        solve(&low_pass(source), 1e-6, TransientAccuracy::default()).unwrap();
    }
}

#[test]
fn an_unstable_state_is_found_and_marked() {
    // The source feeds 1.5 mS into a node that has a load of 1 mS.
    let deck = "V1 in 0 SIN(0 1 1meg)\nR1 in out 1k\nC1 out 0 1n\nB1 0 out I=1.5m*V(out)\n.end\n";
    let found = solve(deck, 1e-6, TransientAccuracy::LINEAR).unwrap();
    let out = harmonic(&wave(&found, "out"), 1);
    let exact = Complex64::new(0., -1e-3) / Complex64::new(-0.5e-3, TAU * 1e-3);
    assert!((out - exact).norm() < 1e-7, "{out:?} {exact:?}");
    let multiplier = found.floquet_multipliers[0];
    assert!((multiplier.re - 0.5_f64.exp()).abs() < 1e-6 && !found.is_stable);
}

#[test]
fn outputs_at_a_jump_have_the_values_at_the_jump() {
    let options = NewtonOptions::default();
    let accuracy = TransientAccuracy::default();
    // Time constants down to 1e-7 of the period. At 0.5 µs the capacitor is full
    // and at 1 µs empty, and the current has just jumped to 1 mA.
    for farads in [1e-11, 1e-12, 1e-13, 1e-15, 1e-16] {
        let deck = format!(
            "V1 in 0 PULSE(0 1 0 0 0 0.5u 1u)\nR1 in out 1k\nC1 out 0 {farads:e}\n.tran 0.5u 2u\n.end\n"
        );
        let found = solve(&deck, 1e-6, accuracy).unwrap();
        let deck = parse_nonlinear(&deck).unwrap();
        let run = deck.transient(options, accuracy).unwrap();
        let samples = found.waveform.samples.iter().step_by(32);
        for sample in samples.chain(&run.samples[1..]) {
            let time = sample.time.into_base();
            let high = (time * 2e6).round() % 2.;
            let volts = |node: &str| {
                let mut volts = sample.volts.iter();
                volts.find(|(name, _)| name.as_ref() == node).unwrap().1
            };
            let ampere = |part: &str| {
                let mut amperes = sample.amperes.iter();
                amperes.find(|(name, _)| name.as_ref() == part).unwrap().1
            };
            let out = volts("out").into_base();
            assert!((out - high).abs() < 2e-4, "{farads} {time} {out}");
            assert!((volts("in").into_base() - (1. - high)).abs() < 1e-9);
            let current = ampere("V1").into_base();
            let exact = 1e-3 * (2. * high - 1.);
            assert!((current - exact).abs() < 1e-6, "{farads} {time} {current}");
        }
        assert!(found.waveform_error_volts.into_base() < 2e-4);
    }
    // An impulse of the source charges the first capacitor, and the second one shares it.
    let deck = "V1 in 0 PULSE(0 1 0 0 0 0.5u 1u)\nC1 in mid 1n\nC2 mid 0 1n\nR1 mid 0 1k\n.end\n";
    let found = solve(deck, 1e-6, accuracy).unwrap();
    let mid = wave(&found, "mid");
    // The node jumps by half a volt and falls with 2 µs.
    let left = (-0.25_f64).exp();
    let start = 0.5 / (1. + left);
    assert!((mid[0].1 - start).abs() < 1e-4, "{} {start}", mid[0].1);
    assert!((mid[32].1 + start).abs() < 1e-4, "{} {start}", mid[32].1);
}

#[test]
fn a_switch_that_forgets_everything_has_a_state() {
    // The multipliers are below the smallest square of a number.
    let deck = "VCC vcc 0 5\nV1 in 0 PULSE(0 4.6 0 0 0 0.5u 1u)\nR1 in b 160\nR2 vcc out 680\n\
                Q1 out b 0 QM\nC1 out 0 0.6p\n\
                .model QM NPN(IS=1e-14 BF=100 CJE=5p CJC=2p TF=400p TR=5n)\n.end\n";
    let accuracy = TransientAccuracy::default();
    let found = solve(deck, 1e-6, accuracy).unwrap();
    let fine = TransientAccuracy {
        relative: Dimensionless::from_base(1e-6),
        ..accuracy
    };
    let fine = solve(deck, 1e-6, fine).unwrap();
    for (node, allowed) in [("b", 1.5e-4), ("out", 7.5e-4)] {
        for ((t, a), (_, b)) in wave(&found, node).iter().zip(wave(&fine, node)) {
            assert!((a - b).abs() < allowed, "{node} {t} {a} {b}");
        }
    }
    assert!(found.is_stable && found.floquet_multipliers[0].norm() < 1e-9);
}

#[test]
fn issue_316_switched_bridge_converges_across_sample_counts() {
    // Switched bridge at 2 MHz (500 ns period) with behavioral channels, voltage-dependent
    // diode junction capacitance, 0.6 ns PWL gate edges, and 1-2 nH stray inductance.
    let deck = "\
* 2 MHz behavioral switched half-bridge with stray inductance and junction charge
VBUS vbus 0 12
VG1 g1 0 PWL(0 0 10n 0 10.6n 5 240n 5 240.6n 0 500n 0)
VG2 g2 0 PWL(0 0 260n 0 260.6n 5 490n 5 490.6n 0 500n 0)
Lbus vbus drain1 1.5n
Lgnd src2 0 1.2n
Rsnub1 drain1 sw 100
Rsnub2 sw src2 100
B1 drain1 sw I=V(drain1,sw)*(1e-4 + 0.5*(1 + tanh((V(g1)-2.5)/0.3)))
B2 sw src2 I=V(sw,src2)*(1e-4 + 0.5*(1 + tanh((V(g2)-2.5)/0.3)))
D1 sw drain1 DM
D2 src2 sw DM
Lout sw out 1u
Cout out 0 100n
Rload out 0 10
.model DM D(IS=1e-11 N=1.4 CJO=5p VJ=0.7 M=0.5 TT=2n)
.end
";
    let accuracy = TransientAccuracy {
        relative: Dimensionless::from_base(1e-3),
        voltage_absolute: ElectricPotential::from_base(1e-3),
        current_absolute: electra_circuit::ElectricCurrent::from_base(1e-6),
    };
    let mut dc_outs = Vec::new();
    for samples_per_period in [32, 48, 64, 80, 100] {
        let spec = ShootingSpec {
            period: Time::from_base(500e-9),
            samples_per_period,
            pre_cycles: 3,
            max_iterations: 200,
            tolerance: Dimensionless::from_base(1e-6),
        };
        let parsed = parse_nonlinear(deck).unwrap();
        let res = parsed
            .shooting_pss(&spec, NewtonOptions::default(), accuracy)
            .unwrap_or_else(|e| panic!("samples_per_period={samples_per_period} failed: {e}"));
        assert!(res.is_stable, "samples={samples_per_period} unstable");
        let dc_out = harmonic(&wave(&res, "out"), 0).re;
        dc_outs.push((samples_per_period, dc_out));
    }
    let ref_dc = dc_outs[0].1;
    for (n, dc) in &dc_outs {
        assert!(
            (dc - ref_dc).abs() < 2e-2,
            "samples={n}: dc={dc} vs ref={ref_dc} (all={dc_outs:?})"
        );
    }

    // Also verify a 6-MOSFET 2 MHz bridge with body diodes and stray inductances across
    // sample counts, and verify loose waveform accuracy does not inflate periodicity error.
    let mos_deck = "\
* 6-MOSFET 2 MHz full-bridge with sync rectifiers
VBUS vbus 0 12
VG_A ga 0 PWL(0 0 10n 0 10.6n 5 240n 5 240.6n 0 500n 0)
VG_B gb 0 PWL(0 0 260n 0 260.6n 5 490n 5 490.6n 0 500n 0)
Lbus vbus rail 1.5n
Lgnd gnd_sw 0 1.2n
M1 rail ga swa rail PMOS_SW W=20u L=1u
M2 swa gb gnd_sw gnd_sw NMOS_SW W=20u L=1u
M3 rail gb swb rail PMOS_SW W=20u L=1u
M4 swb ga gnd_sw gnd_sw NMOS_SW W=20u L=1u
M5 swa ga out gnd_sw NMOS_SW W=20u L=1u
M6 swb gb out gnd_sw NMOS_SW W=20u L=1u
D1 swa rail DBODY
D2 gnd_sw swa DBODY
D3 swb rail DBODY
D4 gnd_sw swb DBODY
Lout out load 2u
Cout load 0 200n
Rload load 0 10
Rdump1 swa 0 10k
Rdump2 swb 0 10k
.model NMOS_SW NMOS(VTO=1.0 KP=0.5 LAMBDA=0.01)
.model PMOS_SW PMOS(VTO=-1.0 KP=0.5 LAMBDA=0.01)
.model DBODY D(IS=1e-11 N=1.4 CJO=5p VJ=0.7 M=0.5 TT=2n)
.end
";
    for samples_per_period in [32, 64, 100] {
        let spec = ShootingSpec {
            period: Time::from_base(500e-9),
            samples_per_period,
            pre_cycles: 3,
            max_iterations: 200,
            tolerance: Dimensionless::from_base(1e-6),
        };
        let parsed = parse_nonlinear(mos_deck).unwrap();
        let res = parsed
            .shooting_pss(&spec, NewtonOptions::default(), accuracy)
            .unwrap_or_else(|e| panic!("6-MOSFET n={samples_per_period} failed: {e}"));
        assert!(res.is_stable);
        assert!(
            res.periodicity_error_volts.into_base() < 1e-4,
            "6-MOSFET n={samples_per_period}: periodicity_error_volts={}",
            res.periodicity_error_volts.into_base()
        );
    }
}

/// R6-17: Fast synthetic regression exercising tight accuracy (unclamped `stall_floor`) and
/// the `extrapolated_grid == false` adaptive fallback path without mixing un-extrapolated
/// and Richardson-extrapolated grids.
#[test]
fn r6_17_tight_accuracy_and_sharp_switch_fallback_refinement() {
    // 1. Tight accuracy test: unclamped `stall_floor` (`0.05 * 1e-5 = 5e-7 < 1e-5`) allows
    // periodicity_error_volts well below the old 1e-5 clamp floor.
    let tight_deck = "\
* Fast diode clamp with tight accuracy
V1 in 0 SIN(0 3 1e6)
R1 in mid 100
D1 mid out DFAST
C1 out 0 1n
R2 out 0 1k
.model DFAST D(IS=1e-12 N=1.0 CJO=2p VJ=0.7 M=0.5 TT=0.5n)
.end
";
    let parsed = parse_nonlinear(tight_deck).unwrap();
    let spec = ShootingSpec {
        period: Time::from_base(1e-6),
        samples_per_period: 32,
        pre_cycles: 2,
        max_iterations: 60,
        tolerance: Dimensionless::from_base(1e-8),
    };
    let tight = TransientAccuracy {
        relative: Dimensionless::from_base(1e-5),
        voltage_absolute: ElectricPotential::from_base(1e-7),
        current_absolute: electra_circuit::ElectricCurrent::from_base(1e-10),
    };
    let res = parsed
        .shooting_pss(&spec, NewtonOptions::default(), tight)
        .expect("tight-accuracy PSS must converge");
    assert!(res.is_stable);
    assert!(
        res.periodicity_error_volts.into_base() < 1e-6,
        "unclamped stall_floor should allow periodicity_error_volts < 1e-6, got {}",
        res.periodicity_error_volts.into_base()
    );

    // 2. Steep diode cliff driven via RC delay: halving shifts the turn-on instant across a
    // fixed-grid boundary so the halved fixed grid fails and falls back to a fresh adaptive grid.
    let fallback_deck = "\
* Sharp algebraic-coupled hysteretic snap exercising extrapolated_grid == false fallback
V1 in 0 SIN(0 5 1e6)
R1 in c 1k
C1 c 0 100p
B1 drv 0 V=2.5*(1 + tanh((V(c) + 0.45*V(mid) - 2.0)/5e-4))
Rdrv drv mid 10
C2 mid 0 0.5p
Rmid mid 0 1k
.end
";
    let parsed_fb = parse_nonlinear(fallback_deck).unwrap();
    let fb_spec = ShootingSpec {
        period: Time::from_base(1e-6),
        samples_per_period: 16,
        pre_cycles: 1,
        max_iterations: 60,
        tolerance: Dimensionless::from_base(1e-6),
    };
    let fb_acc = TransientAccuracy {
        relative: Dimensionless::from_base(1e-3),
        voltage_absolute: ElectricPotential::from_base(1e-3),
        current_absolute: electra_circuit::ElectricCurrent::from_base(1e-6),
    };
    let fb_res = parsed_fb
        .shooting_pss(&fb_spec, NewtonOptions::default(), fb_acc)
        .expect("steep diode cliff PSS must converge");
    assert!(fb_res.is_stable);
    assert!(fb_res.waveform_error_volts.into_base().is_finite());
}

/// Current of a part at each instant.
fn current(found: &ShootingResult, name: &str) -> Vec<f64> {
    let samples = found.waveform.samples.iter();
    let amperes = samples.map(|sample| {
        let mut amperes = sample.amperes.iter();
        let (_, amperes) = amperes.find(|(part, _)| part.as_ref() == name).unwrap();
        amperes.into_base()
    });
    amperes.collect()
}

/// Parallel inductors and an inductor at an ideal source keep the flux of the start, which the
/// periodic state alone cannot tell.
#[test]
fn loops_of_inductors_keep_their_flux() {
    let accuracy = TransientAccuracy::LINEAR;
    // Two inductors in parallel share the current by the inverse of their inductances.
    let solve = |parts: &str| {
        let deck = format!("V1 in 0 SIN(0 1 1meg)\n{parts}\n.tran 10n 1u\n.end\n");
        solve(&deck, 1e-6, accuracy)
    };
    let found = solve("R1 in a 10\nL1 a 0 1u\nL2 a 0 3u").unwrap();
    let joint = solve("R1 in a 10\nL1 a 0 0.75u").unwrap();
    for (name, share) in [("L1", 0.75), ("L2", 0.25)] {
        for (one, all) in current(&found, name).iter().zip(current(&joint, "L1")) {
            assert!((one - share * all).abs() < 2e-7, "{name} {one} {all}");
        }
    }
    // The current starts at zero, and the sine adds `(1 - cos ωt) / ωL`.
    let found = solve("L1 in 0 1u\nR1 in out 1k\nC1 out 0 100p").unwrap();
    let count = (found.waveform.samples.len() - 1) as f64;
    for (n, i) in current(&found, "L1").iter().enumerate() {
        let expected = (1. - (TAU * n as f64 / count).cos()) / TAU;
        assert!((i - expected).abs() < 1e-6, "{n} {i} {expected}");
    }
    let unit = found.floquet_multipliers[0];
    assert!((unit - Complex64::new(1., 0.)).norm() < 1e-9 && found.is_stable);
}

#[test]
fn a_mean_voltage_in_a_loop_of_inductors_has_no_periodic_state() {
    for source in [
        "PULSE(0 1 0.1u 10n 10n 0.3u 1u)\nL1 in 0 1u",
        // A high voltage elsewhere does not hide it, nor does its small size.
        "SIN(3 1 1meg)\nL1 in 0 1u\nVb hv 0 400\nRh hv 0 1k\n.ic I(L1)=0",
        "SIN(1u 1 1meg)\nL1 in 0 1u\n.ic I(L1)=0",
    ] {
        let deck = format!("V1 in 0 {source}\nR1 in 0 50\n.tran 10n 1u\n.end\n");
        let error = solve(&deck, 1e-6, TransientAccuracy::default()).unwrap_err();
        let text = error.to_string();
        assert!(text.contains("L1: the sources in a loop"), "{text}");
    }
}

#[test]
fn sources_without_a_mean_are_taken_at_any_accuracy() {
    let deck = "V1 a 0 SIN(0 1 1meg)\nV2 b 0 SIN(0 1 2meg)\nL1 a b 1u\nL2 a b 2u\nK1 L1 L2 0.5\n\
                R1 a 0 50\n.tran 10n 1u\n.end\n";
    for accuracy in [TransientAccuracy::default(), TransientAccuracy::FINEST] {
        let found = solve(deck, 1e-6, accuracy).unwrap();
        assert!(found.is_stable);
    }
}

/// A source that is not at zero at the start leaves the flux open. `.ic` gives it.
#[test]
fn an_initial_current_chooses_the_flux_of_a_loop() {
    let deck = |ic: &str| {
        format!("V1 in 0 SIN(0 1 1meg 0.25u)\nL1 in 0 1u\nR1 in 0 50\n{ic}\n.tran 10n 1u\n.end\n")
    };
    let accuracy = TransientAccuracy::LINEAR;
    let error = solve(&deck(""), 1e-6, accuracy).unwrap_err();
    assert!(error.to_string().contains(".ic I(L1)"), "{error}");
    for start in [0., 0.2] {
        let found = solve(&deck(&format!(".ic I(L1)={start}")), 1e-6, accuracy).unwrap();
        let currents = current(&found, "L1");
        let count = (currents.len() - 1) as f64;
        for (n, i) in currents.iter().enumerate() {
            let expected = start - (TAU * n as f64 / count).sin() / TAU;
            assert!((i - expected).abs() < 1e-6, "{n} {i} {expected}");
        }
    }
}

/// A winding whose load is another inductor alone.
#[test]
fn coupled_inductors_in_loops_have_a_periodic_state() {
    let deck = "V1 in 0 SIN(0 1 1meg)\nR1 in a 50\nL1 a 0 2u\nL2 b 0 1u\nL3 b 0 1u\nK1 L1 L2 0.9\n\
                R2 b 0 1meg\n.tran 10n 1u\n.end\n";
    let found = solve(deck, 1e-6, TransientAccuracy::LINEAR).unwrap();
    // The square of the mutual inductance over that of the loop comes off the first winding.
    let henries = 2e-6 - 0.81 * 2e-12 / 2e-6;
    let reactance = Complex64::new(0., TAU * 1e6 * henries);
    let expected = reactance / (reactance + 50.) * Complex64::new(0., -1.);
    let out = harmonic(&wave(&found, "a"), 1);
    assert!((out - expected).norm() < 1e-5, "{out} {expected}");
}
