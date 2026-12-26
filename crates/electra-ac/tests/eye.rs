//! Eye diagrams against enumeration of all bit patterns, closed forms and Laplace inversion.
use electra_ac::{
    Capacitance, Complex64, Dimensionless, ElectricConductance, ElectricPotential,
    ElectricalImpedance, Frequency, Inductance, Time,
    eye::{
        EyeError, EyeSpec, analyze_line_channel, analyze_pulse_response, analyze_rational_channel,
    },
    interconnect::Line,
    vector_fit::RationalModel,
};
use eunomia::FloatElement;

fn spec(noise: f64, target: f64, samples_per_ui: usize, cursors: [usize; 2]) -> EyeSpec {
    EyeSpec {
        bit_rate: Frequency::from_base(1e9),
        swing: ElectricPotential::from_base(1.),
        rms_noise: ElectricPotential::from_base(noise),
        target_ber: Dimensionless::from_base(target),
        samples_per_ui,
        pre_cursors: cursors[0],
        post_cursors: cursors[1],
    }
}

/// Four samples per bit, of which only the first is not zero.
fn sparse(cursors: &[f64]) -> Vec<f64> {
    cursors.iter().flat_map(|&h| [h, 0., 0., 0.]).collect()
}

/// Mean of the error rates of all patterns of the neighbouring bits.
fn enumerated(main: f64, taps: &[f64], sigma: f64, threshold: f64) -> f64 {
    let patterns = 1_u32 << taps.len();
    let rate = |pattern: u32| {
        let sign = |k: usize| if pattern >> k & 1 == 0 { 1. } else { -1. };
        let sum: f64 = taps.iter().enumerate().map(|(k, tap)| sign(k) * tap).sum();
        let distance = 0.5 * (main + sum) - threshold;
        0.5 * FloatElement::erfc(distance / (sigma * 2_f64.sqrt()))
    };
    (0..patterns).map(rate).sum::<f64>() / f64::from(patterns)
}

#[test]
fn the_bathtub_is_the_mean_over_all_patterns() {
    let taps = [
        0.03, -0.11, 0.0701, -0.05, 0.043, 0.031, -0.0223, 0.0171, 0.011, -0.0087, 0.0061, 0.0043,
        0.0029, -0.0017,
    ];
    let mut cursors = taps.to_vec();
    cursors.insert(1, -0.8);
    for sigma in [0.002, 0.01, 0.05] {
        for target in [1e-3, 1e-12, 1e-30] {
            let spec = spec(sigma, target, 4, [1, 13]);
            let dt = Time::from_base(0.25e-9);
            let eye = analyze_pulse_response(&sparse(&cursors), dt, &spec).unwrap();
            assert!((eye.main_cursor.into_base() - 0.8).abs() < 1e-15);
            let half = 0.5 * eye.statistical_height.into_base();
            if half > 0. {
                let found = enumerated(0.8, &taps, sigma, half);
                assert!(
                    (found / target - 1.).abs() < 2e-3,
                    "{sigma} {target} {found}"
                );
            } else {
                assert!(enumerated(0.8, &taps, sigma, 0.) > target);
            }
            for &(threshold, rate) in &eye.vertical_bathtub {
                let threshold = threshold.into_base();
                let [one, zero] = [threshold, -threshold].map(|v| enumerated(0.8, &taps, sigma, v));
                let exact = 0.5 * (one + zero);
                assert!(
                    (rate - exact).abs() <= 2e-3 * exact,
                    "{sigma} {threshold} {rate} {exact}"
                );
            }
        }
    }
}

#[test]
fn noise_alone_has_the_quantile_of_the_normal_distribution() {
    let spec = spec(0.05, 1e-12, 4, [1, 1]);
    let dt = Time::from_base(0.25e-9);
    let eye = analyze_pulse_response(&sparse(&[0., 1., 0.]), dt, &spec).unwrap();
    // The one-sided quantile of 1e-12.
    let exact = 1. - 0.1 * 7.034_483_825_301_132;
    assert!((eye.statistical_height.into_base() - exact).abs() < 1e-11);
    assert!((eye.worst_case_height.into_base() - 1.).abs() < 1e-15);
}

#[test]
fn interference_beyond_the_cursors_is_reported() {
    let dt = Time::from_base(0.25e-9);
    let pulse = sparse(&[0.02, 0.05, 1., -0.2, 0.1, 0.03, -0.01]);
    let eye = analyze_pulse_response(&pulse, dt, &spec(0., 1e-9, 4, [1, 2])).unwrap();
    assert!((eye.omitted_interference.into_base() - 0.06).abs() < 1e-15);
    assert!((eye.worst_case_height.into_base() - 0.65).abs() < 1e-15);
    // Without noise the rarest pattern sets the height.
    assert!((eye.statistical_height.into_base() - 0.65).abs() < 1e-4);
    // One in eight patterns has all three neighbours against the bit.
    let eye = analyze_pulse_response(&pulse, dt, &spec(0., 0.13, 4, [1, 2])).unwrap();
    assert!((eye.statistical_height.into_base() - 0.75).abs() < 1e-4);
}

fn single_pole(rate: f64) -> RationalModel {
    let pole = Complex64::new(-rate, 0.);
    RationalModel {
        poles: vec![pole],
        residues: vec![-pole],
        constant: 0.,
        proportional: 0.,
        rms_error: 0.,
        max_error: 0.,
    }
}

#[test]
fn a_single_pole_has_its_closed_form() {
    for rate in [0.8e9, 2e9, 10e9] {
        let eye = analyze_rational_channel(&single_pole(rate), &spec(0., 1e-30, 64, [2, 60]));
        let eye = eye.unwrap();
        let left = (-rate * 1e-9_f64).exp();
        assert!((eye.main_cursor.into_base() - (1. - left)).abs() < 1e-14);
        assert!((eye.worst_case_height.into_base() - (1. - 2. * left).max(0.)).abs() < 1e-14);
        // The contours meet at ln 2 / a after the start and ln(2 - 2 exp(-a T)) / a after the end.
        let width = if left < 0.5 {
            1e-9 + (1. - left).ln() / rate
        } else {
            0.
        };
        let error = (eye.eye_width.into_base() - width).abs();
        assert!(error < 1e-13, "{rate} {error} {width}");
    }
}

#[test]
fn a_late_resonance_is_found() {
    // The response of this pair is largest long after the first eight bits.
    let pole = Complex64::new(-2e6, std::f64::consts::TAU * 0.5e9);
    let model = RationalModel {
        poles: vec![pole, pole.conj()],
        residues: vec![Complex64::new(1e8, 0.), Complex64::new(1e8, 0.)],
        ..single_pole(1.)
    };
    let eye = analyze_rational_channel(&model, &spec(0.01, 1e-9, 16, [2, 20])).unwrap();
    assert!(eye.omitted_interference.into_base() > 0.);
    assert_eq!(eye.statistical_height.into_base(), 0.);
}

#[test]
fn channels_that_do_not_settle_are_errors() {
    let spec = spec(0.01, 1e-9, 16, [2, 4]);
    let mut model = single_pole(1e9);
    model.proportional = 1e-12;
    let error = |model: &RationalModel| analyze_rational_channel(model, &spec).unwrap_err();
    assert_eq!(error(&model), EyeError::UnsettledChannel);
    for rate in [0., -1e6] {
        assert_eq!(error(&single_pole(rate)), EyeError::UnsettledChannel);
    }
    let dt = Time::from_base(1e-9 / 16.);
    let pulse =
        |last: f64, dt| analyze_pulse_response(&[vec![1.; 16], vec![last]].concat(), dt, &spec);
    assert!(pulse(0., dt).is_ok());
    assert_eq!(pulse(f64::NAN, dt), Err(EyeError::NonFinitePulse));
    // Sixteen samples must take one bit.
    assert_eq!(
        pulse(0., Time::from_base(1e-10)),
        Err(EyeError::InvalidSpec)
    );
}

fn line(r: f64, l: f64, g: f64, c: f64) -> Line {
    Line::new(
        ElectricalImpedance::from_base(r),
        Inductance::from_base(l),
        ElectricConductance::from_base(g),
        Capacitance::from_base(c),
    )
    .unwrap()
}

#[test]
fn lines_match_their_laplace_inversion() {
    // Six million points of the Bromwich integral in numpy, with seven samples per bit.
    let known = [
        (
            [2.5, 25e-9, 5e-4, 10e-12],
            50.,
            0.963_267_467,
            0.963_267_108,
        ),
        ([40., 25e-9, 0., 10e-12], 75., 0.760_779_003, 0.732_084_547),
        (
            [400., 25e-9, 1e-3, 10e-12],
            20.,
            0.076_973_439,
            0.069_896_479,
        ),
    ];
    for ([r, l, g, c], load, main, height) in known {
        let load = ElectricalImpedance::from_base(load);
        let eye = analyze_line_channel(line(r, l, g, c), load, &spec(0., 1e-9, 7, [2, 4]));
        let eye = eye.unwrap();
        for (found, exact) in [(eye.main_cursor, main), (eye.worst_case_height, height)] {
            assert!(
                (found.into_base() - exact).abs() < 3e-9,
                "{found:?} {exact}"
            );
        }
    }
}

#[test]
fn short_lines_leave_nothing_behind() {
    // Long after the flight, only the resistance is left: 2 Z / (2 Z + R).
    for ([r, l, c], load) in [
        ([50., 0.25e-9, 0.1e-12], 200.),
        ([10., 0.25e-9, 40e-15], 50.),
        ([1., 2.5e-12, 1e-15], 20.),
        ([0., 1e-9, 1e-30], 50.),
        ([0., 1e-15, 1e-27], 1e-3),
    ] {
        let reference = ElectricalImpedance::from_base(load);
        let eye = analyze_line_channel(line(r, l, 0., c), reference, &spec(0., 1e-9, 16, [2, 4]));
        let eye = eye.unwrap();
        let exact = 2. * load / (2. * load + r);
        // Within twelve digits of the voltage before the end of the bit.
        assert!(
            (eye.main_cursor.into_base() - exact).abs() < 1e-6,
            "{r} {eye:?} {exact}"
        );
        assert!(eye.omitted_interference.into_base() < 1e-9, "{r} {eye:?}");
    }
}

#[test]
fn a_line_that_only_diffuses_is_quick() {
    let start = std::time::Instant::now();
    let line = line(10e3, 25e-9, 0., 10e-12);
    let mut spec = spec(0., 1e-9, 4, [1, 1]);
    spec.bit_rate = Frequency::from_base(10e9);
    let eye = analyze_line_channel(line, ElectricalImpedance::from_base(50.), &spec).unwrap();
    assert_eq!(eye.statistical_height.into_base(), 0.);
    assert!(eye.omitted_interference.into_base() > eye.main_cursor.into_base());
    assert!(start.elapsed().as_secs() < 20);
}

#[test]
fn a_long_tail_is_reported() {
    // Coupling with a corner far below the bit rate: each bit leaves an undershoot, whose sum
    // is the bit itself.
    let mut model = single_pole(1e6);
    model.residues[0] = -model.residues[0];
    model.constant = 1.;
    let eye = analyze_rational_channel(&model, &spec(0.01, 1e-12, 16, [2, 4])).unwrap();
    let (rate, bit) = (1e6, 1e-9_f64);
    // The peak is at the start of the bit, and the four bits after it are in the eye.
    let left = (-4. * rate * bit).exp();
    let omitted = eye.omitted_interference.into_base();
    assert!((omitted - left).abs() < 1e-9, "{omitted} {left}");
    let sum = eye.main_cursor.into_base() - eye.worst_case_height.into_base() + omitted;
    assert!((sum - 1.).abs() < 1e-9, "{sum}");
}

#[test]
fn many_cursors_and_absurd_sizes_end_soon() {
    let start = std::time::Instant::now();
    let model = single_pole(2e7);
    let eye = analyze_rational_channel(&model, &spec(0.001, 1e-12, 64, [2, 1000])).unwrap();
    assert!(eye.main_cursor.into_base() < 0.03);
    assert!(start.elapsed().as_secs() < 20);
    for (samples, post) in [(1 << 40, 4), (16, usize::MAX)] {
        let spec = spec(0.001, 1e-12, samples, [2, post]);
        assert!(analyze_rational_channel(&model, &spec).is_err());
        let load = ElectricalImpedance::from_base(50.);
        assert!(analyze_line_channel(line(1., 1e-9, 0., 1e-12), load, &spec).is_err());
    }
}

#[test]
fn thousands_of_cursors_approach_a_normal_distribution() {
    // The tail of 4000 bits of a high pass is a sum of many small parts.
    let mut model = single_pole(1e6);
    model.residues[0] = -model.residues[0];
    model.constant = 1.;
    let height = |post| {
        let spec = spec(0.01, 1e-12, 16, [2, post]);
        let eye = analyze_rational_channel(&model, &spec).unwrap();
        eye.statistical_height.into_base()
    };
    for post in [1000, 1100, 4000] {
        // Each cursor is half of 1e-3 exp(-1e-3 k), so their variance sums to this.
        let variance: f64 = (0..post)
            .map(|k| (5e-4 * (-1e-3 * k as f64).exp()).powi(2))
            .sum();
        let sigma = (variance + 1e-4).sqrt();
        let exact = 1. - 2. * 7.034_483_825_301_132 * sigma;
        assert!(
            (height(post) - exact).abs() < 2e-3,
            "{post} {} {exact}",
            height(post)
        );
    }
}

#[test]
fn zeros_around_the_samples_change_nothing() {
    let dt = Time::from_base(0.25e-9);
    let spec = spec(0., 1e-9, 4, [1, 1]);
    let width = |pulse: &[f64]| {
        let eye = analyze_pulse_response(pulse, dt, &spec).unwrap();
        eye.eye_width.into_base()
    };
    assert!((width(&[1.; 4]) - 1e-9).abs() < 1e-18);
    let padded = [[0.; 4], [1.; 4], [0.; 4]].concat();
    assert_eq!(width(&padded), width(&[1.; 4]));
}

#[test]
fn the_delay_of_a_line_does_not_matter() {
    // A lossless line that matches its loads passes the bit, after 0.1 to 300 bits.
    for bits in [0.1, 1.3, 7.9, 300.] {
        let line = line(0., 50e-9 * bits, 0., 20e-12 * bits);
        let spec = spec(0.02, 1e-12, 16, [2, 5]);
        let eye = analyze_line_channel(line, ElectricalImpedance::from_base(50.), &spec).unwrap();
        assert!(
            (eye.main_cursor.into_base() - 1.).abs() < 1e-9,
            "{bits} {eye:?}"
        );
        assert!(
            (eye.worst_case_height.into_base() - 1.).abs() < 1e-9,
            "{bits} {eye:?}"
        );
        assert!(eye.eye_width.into_base() > 0.93e-9, "{bits} {eye:?}");
    }
}
