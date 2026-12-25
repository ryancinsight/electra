//! Causal dielectric loss against Debye relaxations and 40-digit references.
use electra_ac::{
    Capacitance, Complex64, Dimensionless, ElectricalImpedance, Frequency, Inductance,
    PortImpedance,
    dielectric::{DielectricError, DielectricLoss},
    pdn::{CapacitorBank, CapacitorBranch, DissipativeCapacitor, SeriesCapacitor},
};
use std::f64::consts::TAU;

fn hz(f: f64) -> Frequency {
    Frequency::from_base(f)
}
fn loss(tangent: f64, at: f64, band: [f64; 2]) -> Result<DielectricLoss, DielectricError> {
    DielectricLoss::new(Dimensionless::from_base(tangent), hz(at), band.map(hz))
}
fn capacitor(c: f64, r: f64, l: f64) -> SeriesCapacitor {
    SeriesCapacitor::new(
        Capacitance::from_base(c),
        ElectricalImpedance::from_base(r),
        Inductance::from_base(l),
    )
    .unwrap()
}

/// Loss tangent, reference frequency, corners and frequency, then the factor from
/// mpmath with 40 digits.
#[test]
fn factors_match_high_precision_logarithms() {
    let cases = [
        ([0.02, 1e9, 1e3, 1e12, 1e6], [1.0880083429936134, -0.02]),
        (
            [0.02, 1e9, 1e3, 1e12, 1e3],
            [1.1716011792737977, -0.010006376612602728],
        ),
        (
            [0.02, 1e9, 1e3, 1e12, 1e11],
            [0.9413911426405337, -0.018742923219105295],
        ),
        (
            [0.02, 1e9, 1e3, 1e12, 3e13],
            [0.9119987120298626, -0.00042452662801425214],
        ),
        (
            [0.0005, 1e3, 1., 1e10, 2e6],
            [0.9975790163690712, -0.0005002546826318969],
        ),
        (
            [0.0005, 1e3, 1., 1e10, 1e-3],
            [1.0022002076319227, -3.185125716591435e-7],
        ),
    ];
    for ([tangent, at, low, high, f], [re, im]) in cases {
        let k = loss(tangent, at, [low, high]).unwrap();
        let k = k.factor(hz(f)).unwrap().into_base();
        assert!((k.re / re - 1.).abs() < 4e-16, "{f} Hz: {k:?}");
        assert!((k.im / im - 1.).abs() < 2e-14, "{f} Hz: {k:?}");
    }
}

/// The factor is a sum of Debye relaxations of equal positive strength per decade,
/// which is what makes it causal and passive.
#[test]
fn the_factor_is_a_flat_distribution_of_relaxations() {
    let band = [1e4, 1e10];
    let k = loss(0.03, 1e6, band).unwrap();
    let at = |f: f64| k.factor(hz(f)).unwrap().into_base();
    let limit = at(1e30).re;
    let total = at(0.).re - limit;
    let count = 4000;
    let span = (band[1] / band[0]).ln();
    for f in [0., 1e3, 1e4, 1e6, 3e8, 1e10, 1e12] {
        let mut sum = Complex64::from(limit);
        for i in 0..count {
            let corner = band[0] * (span * (f64::from(i) + 0.5) / f64::from(count)).exp();
            sum += Complex64::from(total / f64::from(count)) / Complex64::new(1., f / corner);
        }
        assert!((sum - at(f)).norm() < 1e-8, "{f} Hz: {sum:?} {:?}", at(f));
    }
    assert_eq!(at(0.).im, 0.);
}

#[test]
fn capacitor_resistance_falls_from_the_dielectric_to_the_electrodes() {
    let (c, r, l, tangent) = (100e-9, 0.01, 0.5e-9, 0.015);
    let series = capacitor(c, r, l);
    let k = loss(tangent, 1e3, [1., 1e10]).unwrap();
    let part = DissipativeCapacitor::new(series, k);
    for f in [1e2, 1e3, 1e5, 1e7, 2.25e7, 1e9] {
        let z = part.impedance(hz(f)).unwrap().into_base();
        let w = TAU * f;
        let factor = k.factor(hz(f)).unwrap().into_base();
        let expected = Complex64::new(r, w * l) + 1. / (Complex64::new(0., w * c) * factor);
        assert!((z - expected).norm() < 1e-13 * (w * l + 1. / (w * c)));
        let dielectric = -factor.im / factor.norm_sqr() / (w * c);
        assert!((z.re / (r + dielectric) - 1.).abs() < 1e-14);
    }
    // ESR and dissipation factor at the reference frequency.
    let z = part.impedance(hz(1e3)).unwrap().into_base();
    let capacitive = -z.im + TAU * 1e3 * l;
    assert!(((z.re - r) / capacitive / tangent - 1.).abs() < 1e-13);

    // Without loss the bank and the plain capacitor agree bit for bit.
    let lossless = [DissipativeCapacitor::new(series, DielectricLoss::default()); 3];
    let plain = [series; 3];
    for f in [1e2, 2.25e7, 1e9] {
        let bits = |z: PortImpedance| match z {
            PortImpedance::Finite(z) => {
                let z = z.into_base();
                [z.re.to_bits(), z.im.to_bits()]
            }
            PortImpedance::Open => panic!("closed bank"),
        };
        assert_eq!(
            bits(CapacitorBank::of(&lossless).at(hz(f)).unwrap()),
            bits(CapacitorBank::new(&plain).at(hz(f)).unwrap())
        );
    }
}

#[test]
fn invalid_losses_are_rejected() {
    let band = [1e3, 1e9];
    assert_eq!(
        loss(-0.01, 1e6, band).unwrap_err(),
        DielectricError::LossTangent
    );
    assert_eq!(
        loss(f64::NAN, 1e6, band).unwrap_err(),
        DielectricError::LossTangent
    );
    assert_eq!(
        loss(0.01, 0., band).unwrap_err(),
        DielectricError::Frequency
    );
    assert_eq!(
        loss(0.01, 1e6, [1e9, 1e3]).unwrap_err(),
        DielectricError::Frequency
    );
    // 0.3 at the lower end of six decades leaves a negative permittivity above them.
    assert_eq!(
        loss(0.3, 1e3, band).unwrap_err(),
        DielectricError::Passivity
    );
    let k = loss(0.01, 1e6, band).unwrap();
    assert_eq!(k.factor(hz(-1.)).unwrap_err(), DielectricError::Frequency);
    assert_eq!(
        DielectricLoss::default()
            .factor(hz(5.))
            .unwrap()
            .into_base(),
        Complex64::from(1.)
    );
}
