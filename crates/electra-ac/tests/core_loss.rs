//! Steinmetz law and its extension to arbitrary flux waveforms.
use aequitas::systems::si::quantities::{
    Area, MagneticFluxDensity, Volume, VolumetricPowerDensity,
};
use electra_ac::{
    Dimensionless, Frequency, Time,
    magnetics::{CoreLossError, CoreShape, LossPoint, Steinmetz},
};
use std::f64::consts::TAU;

fn hz(v: f64) -> Frequency {
    Frequency::from_base(v)
}
fn tesla(v: f64) -> MagneticFluxDensity {
    MagneticFluxDensity::from_base(v)
}
fn point(f: f64, b: f64, p: f64) -> LossPoint {
    LossPoint {
        frequency: hz(f),
        flux: tesla(b),
        loss: VolumetricPowerDensity::from_base(p),
    }
}
/// Material with a loss of one at one hertz and one tesla.
fn unit(alpha: f64, beta: f64) -> Steinmetz {
    Steinmetz::new(
        point(1., 1., 1.),
        Dimensionless::from_base(alpha),
        Dimensionless::from_base(beta),
    )
    .unwrap()
}
fn periodic(law: &Steinmetz, corners: &[(f64, f64)], period: f64) -> Result<f64, CoreLossError> {
    let corners: Vec<_> = corners
        .iter()
        .map(|&(t, b)| (Time::from_base(t), tesla(b)))
        .collect();
    law.periodic(&corners, Time::from_base(period))
        .map(VolumetricPowerDensity::into_base)
}

#[test]
fn a_sampled_sine_has_the_steinmetz_loss() {
    let law = Steinmetz::new(
        point(100e3, 0.1, 60e3),
        Dimensionless::from_base(1.46),
        Dimensionless::from_base(2.75),
    )
    .unwrap();
    let (f, b) = (250e3, 0.07);
    let sine = law.sinusoidal(hz(f), tesla(b)).unwrap().into_base();
    let expected = 60e3 * 2.5_f64.powf(1.46) * 0.7_f64.powf(2.75);
    assert!((sine / expected - 1.).abs() < 1e-14);
    let count = 2000;
    let corners: Vec<_> = (0..count)
        .map(|i| {
            let phase = f64::from(i) / f64::from(count);
            (phase / f, b * (TAU * phase).sin())
        })
        .collect();
    let sampled = periodic(&law, &corners, 1. / f).unwrap();
    assert!((sampled / expected - 1.).abs() < 3e-6, "{sampled}");
}

/// A triangle with the duty `d` has `k_i (2 B)^beta f^alpha [d^(1-a) + (1-d)^(1-a)]`.
#[test]
fn a_triangle_has_its_closed_form() {
    // For an exponent of two the integral of |cos|^2 over a turn is pi.
    let law = unit(2., 2.6);
    let coefficient = 1. / (TAU * 0.6_f64.exp2() * std::f64::consts::PI);
    for duty in [0.5_f64, 0.2, 0.9] {
        let expected = coefficient * 2.6_f64.exp2() * (1. / duty + 1. / (1. - duty));
        for offset in [0., 3.7] {
            let flux = [(0., offset - 1.), (duty, offset + 1.)];
            let loss = periodic(&law, &flux, 1.).unwrap();
            assert!((loss / expected - 1.).abs() < 1e-13, "{duty} {offset}");
        }
    }
    // Reference from the integral of |cos|^1.4, independent of the beta function.
    let loss = periodic(&unit(1.4, 2.5), &[(0., -1.), (0.3, 1.)], 1.).unwrap();
    assert!((loss / 0.9790978431844163 - 1.).abs() < 1e-13, "{loss}");
}

/// A minor loop adds its own loss, whatever the bias and wherever it lies.
#[test]
fn minor_loops_add_to_the_major_loop() {
    let law = unit(1.4, 2.5);
    // Rise of the major loop interrupted at 0.2 for a triangle of 0.3 in 0.1 + 0.1.
    let major = periodic(&law, &[(0., -1.), (0.5, 1.)], 1.).unwrap();
    let minor = periodic(&law, &[(0., 0.), (0.1, 0.3)], 0.2).unwrap();
    let both = [(0., -1.), (0.3, 0.2), (0.4, -0.1), (0.5, 0.2), (0.7, 1.)];
    let total = periodic(&law, &both, 1.2).unwrap() * 1.2;
    assert!(
        (total / (major + 0.2 * minor) - 1.).abs() < 1e-13,
        "{total}"
    );
}

/// Corners over a unit period and the loss from a separate recursive splitting in
/// Python after Venkatachalam et al., with the coefficient by numerical integration.
#[test]
fn irregular_waveforms_match_recursive_splitting() {
    let law = unit(1.4, 2.5);
    let corners = [
        (0., -1.),
        (0.2, 0.5),
        (0.3, 0.1),
        (0.6, 1.),
        (0.7, 0.3),
        (0.75, 0.6),
        (0.8, -0.2),
    ];
    let loss = periodic(&law, &corners, 1.).unwrap();
    assert!((loss / 1.2019884043372362 - 1.).abs() < 1e-13, "{loss}");
    let law = unit(1.63, 2.41);
    let corners = [
        (0.017, 0.782),
        (0.025, -0.439),
        (0.034, -0.018),
        (0.055, 0.343),
        (0.089, -0.876),
        (0.16, 0.599),
        (0.173, -0.105),
        (0.309, 0.492),
        (0.317, -0.522),
        (0.339, 1.086),
        (0.46, 0.605),
        (0.588, -0.178),
        (0.691, 0.632),
        (0.697, 1.26),
        (0.846, 1.791),
        (0.906, -1.574),
        (0.996, 0.883),
    ];
    let loss = periodic(&law, &corners, 1.).unwrap();
    assert!((loss / 17.82632691873634 - 1.).abs() < 1e-13, "{loss}");
    // A pause at a corner adds no loss, and any corner may come first.
    let mut turned: Vec<_> = corners.to_vec();
    turned.rotate_left(5);
    for (i, corner) in turned.iter_mut().enumerate() {
        corner.0 += if i >= 12 { 1. } else { 0. };
    }
    let again = periodic(&law, &turned, 1.).unwrap();
    assert!((again / loss - 1.).abs() < 1e-13);
}

#[test]
fn fit_recovers_the_law_and_the_resistance_takes_the_loss() {
    let law = Steinmetz::new(
        point(1e5, 0.1, 5e4),
        Dimensionless::from_base(1.5),
        Dimensionless::from_base(2.7),
    )
    .unwrap();
    let measured = [(5e4, 0.05), (3e5, 0.08), (2e5, 0.2)].map(|(f, b)| LossPoint {
        frequency: hz(f),
        flux: tesla(b),
        loss: law.sinusoidal(hz(f), tesla(b)).unwrap(),
    });
    let [alpha, beta] = Steinmetz::fit(measured).unwrap().exponents();
    assert!((alpha.into_base() - 1.5).abs() < 1e-13);
    assert!((beta.into_base() - 2.7).abs() < 1e-13);

    let core = CoreShape {
        area: Area::from_base(1e-4),
        volume: Volume::from_base(6e-6),
        turns: 12,
    };
    let (f, b) = (2e5, 0.08);
    let resistance = law.resistance(core, hz(f), tesla(b)).unwrap().into_base();
    let volts = TAU * f * 12. * 1e-4 * b / 2_f64.sqrt();
    let loss = 5e4 * 2_f64.powf(1.5) * 0.8_f64.powf(2.7) * 6e-6;
    assert!((volts * volts / resistance / loss - 1.).abs() < 1e-13);
}

#[test]
fn invalid_materials_and_waveforms_are_rejected() {
    let one = Dimensionless::from_base(1.);
    for bad in [
        point(0., 1., 1.),
        point(1., f64::NAN, 1.),
        point(1., 1., -1.),
    ] {
        assert_eq!(
            Steinmetz::new(bad, one, one).unwrap_err(),
            CoreLossError::Material
        );
    }
    let half = Dimensionless::from_base(0.5);
    assert_eq!(
        Steinmetz::new(point(1., 1., 1.), half, one).unwrap_err(),
        CoreLossError::Material
    );
    // Three points on one line of the loss chart.
    let line = [point(1., 1., 1.), point(2., 2., 4.), point(4., 4., 16.)];
    assert_eq!(Steinmetz::fit(line).unwrap_err(), CoreLossError::Material);
    let law = unit(1.4, 2.5);
    let fails = |corners: &[(f64, f64)], period| periodic(&law, corners, period).unwrap_err();
    assert_eq!(fails(&[], 1.), CoreLossError::Waveform);
    assert_eq!(fails(&[(0., 0.), (0.5, 1.)], 0.4), CoreLossError::Waveform);
    assert_eq!(fails(&[(0.5, 0.), (0.5, 1.)], 1.), CoreLossError::Waveform);
    assert_eq!(
        fails(&[(0., 0.), (0.5, f64::NAN)], 1.),
        CoreLossError::Waveform
    );
    assert_eq!(periodic(&law, &[(0., 0.2), (0.5, 0.2)], 1.).unwrap(), 0.);
}
