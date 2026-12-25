//! Burst response against ngspice, closed forms and the AC port.
use electra_ac::{
    Capacitance, Frequency, Inductance, PortImpedance,
    piezo::{
        BvdLoad, MotionalBranch,
        burst::{BurstEnvelope, BurstTiming, EnvelopeShape, PulseTrain},
    },
};
use electra_circuit::{
    ElectricPotential, ElectricalImpedance,
    transient::{BurstResponse, BurstSource, ModeError, Time},
};

fn seconds(value: f64) -> Time {
    Time::from_base(value)
}
fn source(burst: f64, prf: f64, shape: EnvelopeShape, carrier: f64, ohms: f64) -> BurstSource {
    let train = PulseTrain::from_burst_and_prf(seconds(burst), Frequency::from_base(prf)).unwrap();
    BurstSource {
        envelope: BurstEnvelope::new(BurstTiming::Pulsed(train), shape).unwrap(),
        carrier: Frequency::from_base(carrier),
        peak: ElectricPotential::from_base(50.),
        resistance: ElectricalImpedance::from_base(ohms),
    }
}
fn hann(ramp: f64) -> EnvelopeShape {
    EnvelopeShape::RaisedCosine {
        ramp: seconds(ramp),
    }
}
/// 2 MHz element with the given motional resistance.
fn element(ohms: f64) -> BvdLoad {
    BvdLoad::new(
        ElectricalImpedance::from_base(ohms),
        Inductance::from_base(76e-6),
        Capacitance::from_base(83e-12),
        Capacitance::from_base(250e-12),
    )
    .unwrap()
}

/// ngspice 42 waveforms at 1 ns and 0.5 ns steps, extrapolated to zero step.
#[test]
fn waveforms_match_ngspice() {
    let check = |response: &BurstResponse<1, 9>, points: &[(f64, f64, f64)]| {
        for &(time, volts, amperes) in points {
            let time = seconds(time);
            let electrode = response.electrode_at(time).unwrap().into_base();
            let current = response.motional_at(0, time).unwrap().into_base();
            assert!((electrode - volts).abs() < 2e-4, "{electrode} {volts}");
            assert!((current - amperes).abs() < 1e-5, "{current} {amperes}");
        }
    };
    let first =
        BurstResponse::first(&element(318.), &source(5e-6, 2e4, hann(1e-6), 2e6, 50.)).unwrap();
    check(
        &first,
        &[
            (0.33e-6, -7.094_532_000, -5.993_245_000e-3),
            (1.21e-6, -35.388_170_00, -8.572_898_667e-2),
            (2.6e-6, 18.679_813_33, 5.660_116_000e-2),
            (4.71e-6, -4.874_467_667, -7.249_971_000e-2),
            (5.4e-6, 2.330_270_000e-3, 2.816_978_333e-3),
            (7.1e-6, -1.153_977_333e-2, 1.953_192_000e-4),
        ],
    );
    // Thirteenth burst of a train whose bursts meet the ringing of the last ones. The
    // carrier has turned by a quarter cycle per period, twelve times.
    let period = 40.25 / 2e6;
    let settled = BurstResponse::settled(
        &element(20.),
        &source(8e-6, 1. / period, hann(2e-6), 2e6, 10.),
    )
    .unwrap();
    check(
        &settled,
        &[
            (0.4e-6, 0.807_355_666_7, 5.311_183_667e-2),
            (3.3e-6, -36.092_710_00, -0.512_733_366_7),
            (7.7e-6, 6.334_536_333, -0.869_691_433_3),
            (9.1e-6, -1.854_985_333, 0.161_574_666_7),
            (16.3e-6, 1.196_271_333, -0.114_994_066_7),
        ],
    );
}

/// Delivered figures of ngspice 47 and Xyce 7.10 from issue 208: mean square relative to
/// the commanded one, peak relative to the continuous carrier, and ring-down.
#[test]
fn delivered_figures_match_two_engines() {
    let half = EnvelopeShape::RaisedCosine {
        ramp: seconds(0.5e-3),
    };
    for (burst, shape, square, peak, ring) in [
        (1e-2, EnvelopeShape::Rectangular, 0.69, 0.95, 7.2e-3),
        (
            1e-2,
            EnvelopeShape::LinearRamp {
                ramp: seconds(2e-3),
            },
            0.68,
            0.89,
            6.1e-3,
        ),
        (1e-2, hann(2e-3), 0.67, 0.90, 6.1e-3),
        (1e-2, hann(5e-3), 0.60, 0.68, 4.2e-3),
        (1e-3, half, 0.098, 0.137, 1.0e-3),
    ] {
        // A tenth of a picofarad stands for no clamped capacitance.
        let load = BvdLoad::new(
            ElectricalImpedance::from_base(636.62),
            Inductance::from_base(1.013212),
            Capacitance::from_base(1e-9),
            Capacitance::from_base(1e-13),
        )
        .unwrap();
        let source = source(burst, 5., shape, 5e3, 2.);
        let response: BurstResponse<1, 9> = BurstResponse::first(&load, &source).unwrap();
        let current = response.motional(0).unwrap();
        let relative = (current.mean_square / source.envelope.mean_square()).into_base();
        assert!((relative / square - 1.).abs() < 0.02, "{relative} {square}");
        let top = (current.peak / current.steady).into_base();
        assert!((top - peak).abs() < 0.01, "{top} {peak}");
        let ring_down = current.ring_down.unwrap().into_base();
        assert!((ring_down - ring).abs() < 1.5e-4, "{ring_down} {ring}");
    }
}

/// A burst that fills its period is a continuous carrier, so the settled response is the
/// phasor of the AC port.
#[test]
fn a_full_period_gives_the_phasor() {
    let load = element(318.);
    let source = source(10e-6, 1e5, EnvelopeShape::Rectangular, 2.03e6, 50.);
    let response: BurstResponse<1, 9> = BurstResponse::settled(&load, &source).unwrap();
    let PortImpedance::Finite(port) = load.at(source.carrier).unwrap() else {
        panic!("the carrier is not zero")
    };
    let port = port.into_base();
    let volts = 50. * port.norm() / (port + 50.).norm();
    let electrode = response.electrode().unwrap();
    assert!((electrode.steady.into_base() / volts - 1.).abs() < 1e-12);
    assert!((electrode.peak.into_base() / volts - 1.).abs() < 1e-10);
    assert!((electrode.mean_square.into_base() - 1.).abs() < 1e-10);
    assert!(electrode.ring_down.is_none());
    for time in [0., 1.7e-6, 9.3e-6] {
        let current = response.motional_envelope(0, seconds(time)).unwrap();
        let want = response.motional(0).unwrap().steady;
        assert!(((current / want).into_base() - 1.).abs() < 1e-10);
    }
}

/// Two half-strength modes that are equal answer as one, and both carry its motion.
#[test]
fn split_mode_answers_as_one() {
    let one = element(100.);
    let mode = one.modes()[0];
    let half = MotionalBranch {
        resistance: mode.resistance * 2.,
        inductance: mode.inductance * 2.,
        capacitance: mode.capacitance / 2.,
    };
    let two = BvdLoad::with_modes(one.clamped(), [half; 2]).unwrap();
    let source = source(
        6e-6,
        5e4,
        EnvelopeShape::LinearRamp {
            ramp: seconds(2e-6),
        },
        1.98e6,
        30.,
    );
    let one: BurstResponse<1, 9> = BurstResponse::first(&one, &source).unwrap();
    let two: BurstResponse<2, 11> = BurstResponse::first(&two, &source).unwrap();
    for time in [0.7e-6, 3e-6, 5.1e-6, 9e-6] {
        let time = seconds(time);
        let whole = one.motional_at(0, time).unwrap().into_base();
        let part = two.motional_at(1, time).unwrap().into_base();
        assert!((whole - 2. * part).abs() < 1e-12, "{whole} {part}");
    }
}

/// Series branch with a resonance, a quality factor and a capacitance.
fn branch(resonance: f64, quality: f64, farads: f64) -> MotionalBranch {
    let angular = std::f64::consts::TAU * resonance;
    MotionalBranch {
        resistance: ElectricalImpedance::from_base((angular * farads * quality).recip()),
        inductance: Inductance::from_base((angular * angular * farads).recip()),
        capacitance: Capacitance::from_base(farads),
    }
}
/// Largest amplitude of the first motional current at `count` even times in a range.
fn largest<const M: usize, const S: usize>(
    response: &BurstResponse<M, S>,
    from: f64,
    to: f64,
    count: u32,
) -> f64 {
    (0..=count)
        .map(|k| seconds(from + (to - from) * f64::from(k) / f64::from(count)))
        .map(|time| response.motional_envelope(0, time).unwrap().into_base())
        .fold(0., f64::max)
}

/// The states of a period with two modes close on themselves, though the modes lie far
/// apart and one of them is slow.
#[test]
fn a_settled_train_with_two_modes_repeats() {
    let mode = |ohms, henries, farads| MotionalBranch {
        resistance: ElectricalImpedance::from_base(ohms),
        inductance: Inductance::from_base(henries),
        capacitance: Capacitance::from_base(farads),
    };
    let load = BvdLoad::with_modes(
        Capacitance::from_base(250e-12),
        [mode(141., 338e-6, 75e-12), mode(849., 13.5e-3, 7.5e-12)],
    )
    .unwrap();
    let source = source(5e-6, 1e4, hann(1e-6), 2e6, 20.);
    let response: BurstResponse<2, 11> = BurstResponse::settled(&load, &source).unwrap();
    // The period holds 200 carrier cycles, so the waveforms repeat as well.
    let (start, end) = (seconds(0.), seconds(1e-4));
    for mode in 0..2 {
        let at = |time| response.motional_at(mode, time).unwrap().into_base();
        let peak = response.motional(mode).unwrap().peak.into_base();
        assert!((at(start) - at(end)).abs() < 1e-12 * peak);
    }
    let at = |time| response.electrode_at(time).unwrap().into_base();
    assert!((at(start) - at(end)).abs() < 1e-10);
}

/// A mode at ten times the carrier beats with it, so the crest is much narrower than the
/// carrier and the main mode suggest.
#[test]
fn the_peak_includes_a_fast_beat() {
    let load = BvdLoad::with_modes(
        Capacitance::from_base(250e-12),
        [branch(20e6, 300., 25e-12), branch(2e6, 50., 82.5e-12)],
    )
    .unwrap();
    let source = source(5e-6, 1. / 33e-6, EnvelopeShape::Rectangular, 2.1e6, 20.);
    let response: BurstResponse<2, 11> = BurstResponse::settled(&load, &source).unwrap();
    let peak = response.motional(0).unwrap().peak.into_base();
    let sampled = largest(&response, 0., 5.2e-6, 20_000);
    assert!(peak >= sampled * (1. - 1e-12), "{peak} {sampled}");
    assert!(peak <= sampled * (1. + 1e-4), "{peak} {sampled}");
}

/// The crest lies in the last nanosecond of the ramp, where its end bends the envelope.
#[test]
fn the_peak_includes_a_crest_before_an_edge() {
    let load = BvdLoad::with_modes(
        Capacitance::from_base(175.417e-12),
        [
            branch(9.666_885e6, 52.9877, 42.629_61e-12),
            branch(3.166_31e6, 123.1493, 3.299_032e-12),
        ],
    )
    .unwrap();
    let ramp = 0.234_071e-6;
    let source = source(
        1.041_058e-6,
        1. / 6.336_69e-6,
        hann(ramp),
        1.032_555e6,
        1.382_936,
    );
    let response: BurstResponse<2, 11> = BurstResponse::first(&load, &source).unwrap();
    let near = largest(&response, ramp - 3e-9, ramp, 300);
    assert!(near > 1.000_1 * largest(&response, ramp, ramp + 1e-12, 1));
    let peak = response.motional(0).unwrap().peak.into_base();
    assert!(peak >= near * (1. - 1e-12), "{peak} {near}");
}

/// Far below resonance the current is small, so the ringing at the resonance stays above a
/// tenth of it for long.
#[test]
fn ring_down_follows_the_resonance_and_not_the_carrier() {
    let load = BvdLoad::with_modes(
        Capacitance::from_base(250e-12),
        [branch(2e6, 50., 82.5e-12)],
    )
    .unwrap();
    let source = source(20e-6, 5e3, EnvelopeShape::Rectangular, 1e5, 5.);
    let response: BurstResponse<1, 9> = BurstResponse::first(&load, &source).unwrap();
    let current = response.motional(0).unwrap();
    let last = 20e-6 + current.ring_down.unwrap().into_base();
    let level = current.steady.into_base() / 10.;
    let at = |time| {
        response
            .motional_envelope(0, seconds(time))
            .unwrap()
            .into_base()
    };
    assert!((at(last) / level - 1.).abs() < 1e-9);
    assert!(largest(&response, last + 1e-12, 200e-6, 10_000) <= level);
    assert!((last - 53.1e-6).abs() < 0.1e-6, "{last}");
}

/// Three branches given by resistance, inductance and capacitance.
fn three_modes(clamped: f64, modes: [[f64; 3]; 3]) -> BvdLoad<3> {
    let modes = modes.map(|[ohms, henries, farads]| MotionalBranch {
        resistance: ElectricalImpedance::from_base(ohms),
        inductance: Inductance::from_base(henries),
        capacitance: Capacitance::from_base(farads),
    });
    BvdLoad::with_modes(Capacitance::from_base(clamped), modes).unwrap()
}

/// Two crests of nearly the same size, of which an estimate alone picks the wrong one.
#[test]
fn close_crests_are_compared_exactly() {
    let load = three_modes(
        1.072_394_714_102_902_3e-12,
        [
            [
                17.570_399_577_789_25,
                6.232_852_015_126_632e-4,
                7.264_032_559_667_679e-12,
            ],
            [
                9.308_878_157_320_944,
                1.210_507_739_747_017_3e-3,
                4.725_826_230_770_18e-12,
            ],
            [
                55.066_803_640_864_165,
                1.036_904_876_714_762_8e-3,
                7.753_719_530_668_103e-12,
            ],
        ],
    );
    let burst = 1.048_808_680_193_361_2e-5;
    let source = source(
        burst,
        1. / 2.097_617_360_386_722_4e-5,
        hann(1.048_808_680_193_361_3e-9),
        2_564_053.989_960_975,
        408_602.304_038_699_2,
    );
    let response: BurstResponse<3, 13> = BurstResponse::first(&load, &source).unwrap();
    let peak = response.electrode().unwrap().peak.into_base();
    let near = (0..=400)
        .map(|k| seconds(burst + 1e-10 * f64::from(k)))
        .map(|time| response.electrode_envelope(time).unwrap().into_base())
        .fold(0., f64::max);
    assert!(peak >= near * (1. - 1e-12), "{peak} {near}");
    // The stated amplitude belongs to a source of one volt.
    assert!((peak / 50. - 0.041_551_61).abs() < 1e-8, "{peak}");
}

/// The last crest passes the level by less than a ten-thousandth, between two samples.
#[test]
fn ring_down_includes_a_crest_that_barely_passes() {
    let load = three_modes(
        1.026_548_475_166_189_6e-13,
        [
            [
                287.975_981_044_841_6,
                6.831_986_514_108_401e-4,
                8.294_004_826_440_007e-12,
            ],
            [
                146.457_129_771_888_05,
                6.960_232_729_839_562e-4,
                8.427_356_278_996_163e-12,
            ],
            [
                252.138_845_414_437_01,
                9.567_789_883_026_19e-4,
                5.937_619_506_066_272e-12,
            ],
        ],
    );
    let source = source(
        1.427_160_724_820_258e-6,
        1. / 1.141_728_579_856_206_3e-5,
        EnvelopeShape::Rectangular,
        2_097_342.044_612_407_7,
        537_258.839_774_050_7,
    );
    let response: BurstResponse<3, 13> = BurstResponse::first(&load, &source).unwrap();
    let ring_down = response.motional(2).unwrap().ring_down.unwrap().into_base();
    assert!((ring_down - 320.208e-9).abs() < 1e-12, "{ring_down}");
}

/// A branch without loss is damped by the source alone, also at its resonance.
#[test]
fn a_lossless_branch_settles_through_the_source() {
    let load = BvdLoad::with_modes(
        Capacitance::from_base(250e-12),
        [MotionalBranch {
            resistance: ElectricalImpedance::from_base(0.),
            ..branch(2e6, 50., 82.5e-12)
        }],
    )
    .unwrap();
    let source = source(5e-6, 2e4, hann(1e-6), 2e6, 50.);
    let response: BurstResponse<1, 9> = BurstResponse::settled(&load, &source).unwrap();
    let current = response.motional(0).unwrap();
    // The branch is a short at resonance, so the source resistance sets the current.
    assert!((current.steady.into_base() - 1.).abs() < 1e-9);
    assert!(current.peak.into_base() < 1.);
}

/// Two million carrier cycles of pause cost no more than the ringing.
#[test]
fn a_long_pause_is_not_sampled() {
    let source = source(5e-6, 1., hann(1e-6), 2e6, 50.);
    let load = element(318.);
    let short = BurstSource {
        envelope: self::source(5e-6, 1e4, hann(1e-6), 2e6, 50.).envelope,
        ..source
    };
    let of = |source| {
        let response: BurstResponse<1, 9> = BurstResponse::first(&load, source).unwrap();
        response.motional(0).unwrap()
    };
    let (long, short) = (of(&source), of(&short));
    assert_eq!(long.peak, short.peak);
    let difference = long.ring_down.unwrap() - short.ring_down.unwrap();
    assert!(difference.into_base().abs() < 1e-15);
}

#[test]
fn invalid_requests_are_rejected() {
    let load = element(318.);
    let good = source(5e-6, 2e4, EnvelopeShape::Rectangular, 2e6, 50.);
    let build = |source: &BurstSource| BurstResponse::<1, 9>::first(&load, source).err();
    let continuous = BurstSource {
        envelope: BurstEnvelope::continuous(),
        ..good
    };
    let ideal = BurstSource {
        resistance: ElectricalImpedance::from_base(0.),
        ..good
    };
    let silent = BurstSource {
        peak: ElectricPotential::from_base(0.),
        ..good
    };
    for source in [continuous, ideal, silent] {
        assert_eq!(build(&source), Some(ModeError::Input));
    }
    let response = BurstResponse::<1, 9>::first(&load, &good).unwrap();
    assert_eq!(
        response.electrode_at(seconds(1.)).err(),
        Some(ModeError::Interval)
    );
    assert_eq!(response.motional(1).err(), Some(ModeError::Input));
    // The period holds the start of the pause and its end.
    assert!(response.electrode_at(seconds(5e-5)).is_ok());
}
