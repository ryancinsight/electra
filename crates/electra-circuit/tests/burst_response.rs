//! Burst response against ngspice, closed forms and the AC port.
use electra_ac::{
    Capacitance, Frequency, Inductance, PortImpedance,
    piezo::{
        BvdLoad,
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
        let relative = current.mean_square / source.envelope.mean_square();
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
    assert!((electrode.mean_square - 1.).abs() < 1e-10);
    assert!(electrode.ring_down.is_none());
    for time in [0., 1.7e-6, 9.3e-6] {
        let current = response.motional_envelope(0, seconds(time)).unwrap();
        let want = response.motional(0).unwrap().steady;
        assert!((current / want).into_base() - 1. < 1e-10);
    }
}

/// Two half-strength modes that are equal answer as one, and both carry its motion.
#[test]
fn split_mode_answers_as_one() {
    let one = element(100.);
    let mode = one.modes()[0];
    let half = electra_ac::piezo::MotionalBranch {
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
