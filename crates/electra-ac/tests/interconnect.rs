//! Independent field and distributed-line references.
use electra_ac::{interconnect::*, *};
use std::f64::consts::{PI, TAU};

#[test]
fn annular_flux_converges_to_gauss_and_ampere_solutions() {
    let (a, b, eps, mu) = (0.00025_f64, 0.001, 2.1 * 8.8541878128e-12, 4e-7 * PI);
    let log = (b / a).ln();
    let exact = [TAU * eps / log, mu * log / TAU];
    let mut previous = exact;
    for shells in [8, 16, 32] {
        let section = CoaxSection::extract(
            Length::from_base(a),
            Length::from_base(b),
            Permittivity::from_base(eps),
            MagneticPermeability::from_base(mu),
            shells,
        )
        .unwrap();
        let actual = [
            section.capacitance_per_length.into_base(),
            section.inductance_per_length.into_base(),
        ];
        for i in 0..2 {
            assert!((actual[i] / exact[i] - 1.).abs() < 0.02);
            if shells == 32 {
                assert!((actual[i] / previous[i] - 1.).abs() < 0.01);
            }
        }
        previous = actual;
    }
    assert!(
        CoaxSection::extract(
            Length::from_base(b),
            Length::from_base(a),
            Permittivity::from_base(eps),
            MagneticPermeability::from_base(mu),
            8
        )
        .is_none()
    );
}

#[test]
fn reflected_load_and_phase_slope_for_one_metre_line() {
    let line = Line::new(
        ElectricalImpedance::default(),
        Inductance::from_base(250e-9),
        ElectricConductance::default(),
        Capacitance::from_base(100e-12),
    )
    .unwrap();
    let z0 = ElectricalImpedance::from_base(50.);
    let expected_delay = 5e-9;
    let mut previous: Option<Complex64> = None;
    for mhz in 1..=200 {
        let f = f64::from(mhz) * 1e6;
        let s = line.at(Frequency::from_base(f), z0).unwrap();
        // Independent travelling-wave phase and boundary conditions, both directions.
        for load in [-1., 0., 1.] {
            let normalized = s.terminated(Complex64::from(load)).unwrap()
                * Complex64::cis(2. * TAU * f * expected_delay);
            assert!((normalized - load).norm() < 0.01);
        }
        assert!((s.transmission - Complex64::cis(-TAU * f * expected_delay)).norm() < 1e-10);
        assert!((s.maximum_gain() - 1.).abs() < 1e-12);
        if let Some(last) = previous {
            let delay = -(s.transmission / last).arg() / (TAU * 1e6);
            assert!((delay / expected_delay - 1.).abs() < 0.01);
        }
        previous = Some(s.transmission);
    }
    assert!((line.flight_time().into_base() / expected_delay - 1.).abs() < 1e-12);
}

#[test]
fn lossy_line_matches_independent_chain_matrix() {
    let line = Line::new(
        ElectricalImpedance::from_base(3.),
        Inductance::from_base(250e-9),
        ElectricConductance::from_base(0.001),
        Capacitance::from_base(100e-12),
    )
    .unwrap();
    for mhz in 1..=200 {
        let w = TAU * f64::from(mhz) * 1e6;
        let s = line
            .at(
                Frequency::from_base(w / TAU),
                ElectricalImpedance::from_base(75.),
            )
            .unwrap();
        let z = Complex64::new(3., w * 250e-9);
        let y = Complex64::new(0.001, w * 100e-12);
        let g = (z * y).sqrt();
        let forward = g.exp();
        let backward = (-g).exp();
        let a = (forward + backward) * 0.5;
        let sinh = (forward - backward) * 0.5;
        let b = z / g * sinh;
        let c = y / g * sinh;
        let den = a * 2. + b / 75. + c * 75.;
        assert!((s.transmission - Complex64::from(2.) / den).norm() < 1e-10);
        assert!((s.transmission - (a * a - b * c) * 2. / den).norm() < 1e-10);
        assert!((s.reflection - (b / 75. - c * 75.) / den).norm() < 1e-10);
        assert!(s.maximum_gain() <= 1. + 1e-12);
    }
}

/// R, L, G, C and frequency of a route, then its reflection and transmission in
/// a 50 Ω system from the chain matrix in 60-digit arithmetic. The first three
/// are electrically short, with a characteristic impedance far from 50 Ω for the
/// second. The last attenuates by about 78 dB.
#[test]
fn short_and_attenuating_routes_keep_both_coefficients() {
    let references: [([f64; 5], [f64; 4]); 5] = [
        (
            [0.0, 1.23e-10, 3.56e-10, 1.05e-11, 0.0508],
            [
                -8.899999920797022e-09,
                -8.339367602911027e-11,
                0.9999999911,
                -8.41788731305779e-11,
            ],
        ),
        (
            [0.5, 2.5e-07, 0.0, 1e-10, 0.001],
            [
                0.004975124378109453,
                -1.5603894107085394e-13,
                0.9950248756218906,
                -3.125988759482708e-11,
            ],
        ),
        (
            [0.001, 1e-09, 1e-09, 1e-12, 50.0],
            [
                9.974900001572344e-06,
                -4.712451418857237e-09,
                0.9999899750999995,
                -1.0995511063690976e-08,
            ],
        ),
        (
            [3.0, 2.5e-07, 0.001, 1e-10, 37000000.0],
            [
                0.0015651587912655215,
                -0.0033956279902411083,
                0.37589134691225146,
                -0.86865039632272,
            ],
        ),
        (
            [400.0, 2.5e-07, 0.2, 1e-10, 10000000.0],
            [
                -0.05565920960427525,
                0.001954962563888437,
                0.00012363369676997906,
                -4.04085352535442e-05,
            ],
        ),
    ];
    for ([r, l, g, c, f], [re, im, forward_re, forward_im]) in references {
        let s = Line::new(
            ElectricalImpedance::from_base(r),
            Inductance::from_base(l),
            ElectricConductance::from_base(g),
            Capacitance::from_base(c),
        )
        .unwrap()
        .at(Frequency::from_base(f), ElectricalImpedance::from_base(50.))
        .unwrap();
        for (actual, expected) in [
            (s.reflection, Complex64::new(re, im)),
            (s.transmission, Complex64::new(forward_re, forward_im)),
        ] {
            let error = (actual - expected).norm() / expected.norm();
            assert!(error < 2e-14, "{f} Hz: {actual:?} for {expected:?}");
        }
        assert!(s.maximum_gain() <= 1. + 1e-12);
    }
}

/// A loss angle near 1e-9 must still attenuate, at any mismatch.
#[test]
fn weakly_lossy_and_lossless_routes_stay_passive() {
    for r in [0., 1e-6, 1e-5] {
        let line = Line::new(
            ElectricalImpedance::from_base(r),
            Inductance::from_base(250e-9),
            ElectricConductance::default(),
            Capacitance::from_base(100e-12),
        )
        .unwrap();
        for step in 1..=100 {
            let f = f64::from(step) * 61e6;
            for reference in [5., 75., 900.] {
                let s = line
                    .at(
                        Frequency::from_base(f),
                        ElectricalImpedance::from_base(reference),
                    )
                    .unwrap();
                let loss = 1. - s.maximum_gain();
                assert!(
                    loss > -1e-14,
                    "{r} ohm, {f} Hz: gain above one by {}",
                    -loss
                );
                if r > 0. {
                    assert!(loss > 0., "{r} ohm, {f} Hz: no attenuation");
                }
            }
        }
    }
}

/// The closed form is the limit of the shells, also for a gap far thinner than the radius.
#[test]
fn coax_closed_form_is_the_limit_of_the_shells() {
    let section = |b: f64| {
        let (inner, outer) = (Length::from_base(1e-3), Length::from_base(b));
        let (eps, mu) = (
            Permittivity::from_base(2e-11),
            MagneticPermeability::from_base(4e-7 * std::f64::consts::PI),
        );
        (
            CoaxSection::new(inner, outer, eps, mu).unwrap(),
            CoaxSection::extract(inner, outer, eps, mu, 2000).unwrap(),
        )
    };
    for outer in [3.5e-3, 1.000_001e-3] {
        let (exact, shells) = section(outer);
        let ratio = exact.capacitance_per_length / shells.capacitance_per_length;
        assert!((ratio.into_base() - 1.).abs() < 1e-6);
        let ratio = exact.inductance_per_length / shells.inductance_per_length;
        assert!((ratio.into_base() - 1.).abs() < 1e-6);
    }
    let (eps, mu) = (
        Permittivity::from_base(1.),
        MagneticPermeability::from_base(1.),
    );
    let same = Length::from_base(1e-3);
    assert!(CoaxSection::new(same, same, eps, mu).is_none());
}
