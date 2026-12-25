//! Round and tubular conductors against 50-digit Bessel functions and limits.
use aequitas::systems::si::{constants::VACUUM_PERMEABILITY, quantities::ElectricalConductivity};
use electra_ac::{
    Complex64, Frequency, Length, MagneticPermeability,
    conductor::{ConductorError, Metal, RoundWire, Tube},
};
use std::f64::consts::PI;

fn metal(sigma: f64, relative: f64) -> Metal {
    Metal::magnetic(
        ElectricalConductivity::from_base(sigma),
        MagneticPermeability::from_base(VACUUM_PERMEABILITY.into_base() * relative),
    )
    .unwrap()
}
fn wire(radius: f64, sigma: f64, relative: f64) -> RoundWire {
    RoundWire::new(Length::from_base(radius), metal(sigma, relative)).unwrap()
}
fn tube(inner: f64, wall: f64) -> Tube {
    Tube::new(
        Length::from_base(inner),
        Length::from_base(wall),
        metal(5.8e7, 1.),
    )
    .unwrap()
}
fn hz(f: f64) -> Frequency {
    Frequency::from_base(f)
}
/// Largest relative error of the two components.
fn error(actual: Complex64, [re, im]: [f64; 2]) -> f64 {
    (actual.re / re - 1.).abs().max((actual.im / im - 1.).abs())
}

/// Radius, conductivity, frequency, relative permeability, then the internal
/// impedance in ohm/m and the transverse impedance in ohm m. mpmath, 50 digits:
/// I0 and I1, and the boundary conditions of the cylinder in a uniform field.
type WireCase = ([f64; 4], [f64; 2], [f64; 2]);
const WIRES: [WireCase; 6] = [
    (
        [0.5e-3, 5.8e7, 50., 1.],
        [0.021952409690300954, 1.5707961925445226e-5],
        [4.4372812630338416e-13, -4.233440220913763e-16],
    ),
    (
        [0.5e-3, 5.8e7, 1e5, 1.],
        [0.03182661802041218, 0.02464297985370824],
        [4.1410800818167106e-7, -7.054270533196999e-7],
    ),
    (
        [0.5e-3, 5.8e7, 1e6, 1.],
        [0.08880174329938594, 0.08273452481873536],
        [1.5291624205622384e-6, -1.0761209302868986e-5],
    ),
    (
        [0.5e-3, 5.8e7, 2e8, 1.],
        [1.1799477735354453, 1.1744210238704547],
        [2.307406772175937e-5, -0.0024573194812987885],
    ),
    (
        [20e-6, 6.3e7, 2e6, 1.],
        [12.64175592966557, 0.6280596027288226],
        [1.9652807970872137e-9, -1.3032328165560107e-10],
    ),
    (
        [1e-3, 1e7, 1e3, 200.],
        [0.05309717533739632, 0.04337285796965658],
        [1.3206920749358368e-9, 4.8446649708706214e-8],
    ),
];

#[test]
fn wires_match_bessel_functions() {
    for ([a, sigma, f, relative], internal, transverse) in WIRES {
        let wire = wire(a, sigma, relative);
        let z = wire.impedance(hz(f)).unwrap().into_base();
        assert!(error(z, internal) < 1e-14, "{a} m, {f} Hz: {z:?}");
        let t = wire.transverse(hz(f)).unwrap().into_base();
        assert!(error(t, transverse) < 2e-14, "{a} m, {f} Hz: {t:?}");
    }
}

/// Bore, wall and frequency in copper, then the impedance for a return inside
/// and outside. mpmath, 50 digits: Schelkunoff's cross products of I and K.
type TubeCase = ([f64; 3], [f64; 2], [f64; 2]);
const TUBES: [TubeCase; 7] = [
    (
        [1.475e-3, 0.1e-3, 50.],
        [0.017993775385351483, 1.4193081714133644e-6],
        [0.017993775383976972, 1.3292121199316074e-6],
    ),
    (
        [1.475e-3, 0.1e-3, 1e6],
        [0.0252318856794263, 0.025267726809608572],
        [0.024772458140844292, 0.023663740105165407],
    ),
    (
        [1.475e-3, 0.1e-3, 1e8],
        [0.2808805256758278, 0.28150904635888263],
        [0.2641904108779183, 0.26363557002338517],
    ),
    (
        [0.25e-3, 1e-3, 1e5],
        [0.03637529102178117, 0.04910352858636784],
        [0.011435275466833227, 0.010437998978508155],
    ),
    (
        [1e-6, 1e-3, 3e5],
        [0.29543381644384226, 1.7201498090736653],
        [0.024150671636522625, 0.0226502966770633],
    ),
    (
        [0.05, 1e-5, 1e4],
        [0.005487552756231092, 8.37758036380627e-7],
        [0.005487552756225977, 8.375905182773066e-7],
    ),
    // The reactance is 3e-9 of the resistance and keeps its digits.
    (
        [2.5e-6, 2.7e-6, 2.],
        [263.9779454510546, 8.509444697395313e-7],
        [263.9779454510546, 4.168906432808229e-7],
    ),
];

#[test]
fn tubes_match_bessel_cross_products() {
    for ([bore, wall, f], inside, outside) in TUBES {
        let tube = tube(bore, wall);
        let z = tube.inner_impedance(hz(f)).unwrap().into_base();
        assert!(error(z, inside) < 1e-14, "{bore} m, {f} Hz: {z:?}");
        let z = tube.outer_impedance(hz(f)).unwrap().into_base();
        assert!(error(z, outside) < 1e-14, "{bore} m, {f} Hz: {z:?}");
    }
}

/// A tube with a vanishing bore is a solid wire, by an independent algorithm.
#[test]
fn a_tube_without_a_bore_is_a_wire() {
    let (radius, solid) = (0.5e-3, wire(0.5e-3, 5.8e7, 1.));
    let hollow = tube(1e-9, radius - 1e-9);
    for step in 0..60 {
        let f = hz(10_f64.powf(1. + 0.15 * f64::from(step)));
        let a = solid.impedance(f).unwrap().into_base();
        let b = hollow.outer_impedance(f).unwrap().into_base();
        assert!((a - b).norm() < 1e-11 * a.norm(), "{f:?}: {a:?} {b:?}");
    }
}

/// A bore far below the rounding of the wall ends the march like no bore at all.
#[test]
fn a_vanishing_bore_terminates() {
    let solid = wire(1e-3, 5.8e7, 1.);
    for bore in [1e-19, 1e-20, 1e-200] {
        let tube = tube(bore, 1e-3);
        for f in [1., 1e3, 1e6, 1e9] {
            let a = solid.impedance(hz(f)).unwrap().into_base();
            let b = tube.outer_impedance(hz(f)).unwrap().into_base();
            assert!(
                error(b, [a.re, a.im]) < 1e-13,
                "{bore} m, {f} Hz: {a:?} {b:?}"
            );
            // The current crowds at the bore, so the impedance grows without limit.
            let inner = tube.inner_impedance(hz(f)).unwrap().into_base();
            assert!(inner.im > a.im, "{bore} m, {f} Hz: {inner:?}");
        }
    }
}

/// Radius, conductivity, frequency and relative permeability at up to 7e5 skin depths,
/// then the transverse impedance from mpmath with 50 digits. The loss is what the
/// dipole lacks to full expulsion.
#[test]
fn transverse_loss_keeps_its_digits_at_great_depth() {
    for ([a, sigma, f, relative], transverse) in [
        (
            [1e-2, 5.8e7, 2e11, 1.],
            [0.014661807883522875, -992.1861917223765],
        ),
        (
            [1e-2, 1e7, 2e11, 200.],
            [0.49911623599862737, -991.7014868293255],
        ),
        (
            [1e-3, 5.8e7, 1e8, 1.],
            [3.267662106931136e-5, -0.004928219136773812],
        ),
        (
            [1e-3, 1e7, 1e5, 50.],
            [1.6432682645317934e-6, 2.481017653637975e-6],
        ),
    ] {
        let t = wire(a, sigma, relative).transverse(hz(f)).unwrap();
        assert!(
            error(t.into_base(), transverse) < 1e-14,
            "{a} m, {f} Hz: {t:?}"
        );
    }
}

/// Copper at 20 and 100 °C, and the same metal from a resistivity.
#[test]
fn copper_follows_its_linear_law() {
    use aequitas::systems::si::quantities::ThermodynamicTemperature;
    use electra_ac::conductor::{ANNEALED_COPPER_RESISTIVITY, Resistivity};
    let at = |kelvin| Metal::annealed_copper(ThermodynamicTemperature::from_base(kelvin));
    let cold = at(293.15).unwrap();
    assert_eq!(
        cold,
        Metal::from_resistivity(ANNEALED_COPPER_RESISTIVITY).unwrap()
    );
    let hot = at(373.15).unwrap().conductivity().into_base();
    assert!((1.7241e-8 * 1.3144 * hot - 1.).abs() < 1e-14);
    for kelvin in [0., -1., f64::NAN] {
        assert_eq!(at(kelvin).unwrap_err(), ConductorError::Metal);
    }
    assert_eq!(
        Metal::from_resistivity(Resistivity::from_base(0.)).unwrap_err(),
        ConductorError::Metal
    );
}

/// Both sides of the switch from the continued fraction to the asymptotic series.
#[test]
fn the_wire_impedance_is_smooth_across_the_series() {
    let wire = wire(0.5e-3, 5.8e7, 1.);
    let scale = 20. * wire.metal().skin_depth(hz(1.)).unwrap().into_base() / 0.5e-3;
    let at = |k: f64| {
        let z = wire.impedance(hz(scale * scale * k)).unwrap();
        z.into_base()
    };
    let slope = (at(1. - 1e-9) - at(1. + 1e-9)).norm() / at(1.).norm();
    // The impedance follows the square root of the frequency here.
    assert!((slope - 1e-9).abs() < 3e-11, "{slope:e}");
}

#[test]
fn limits_at_dc_and_high_frequency() {
    let round = wire(0.5e-3, 5.8e7, 1.);
    let dc = 1. / (PI * 0.25e-6 * 5.8e7);
    let z = round.impedance(hz(0.)).unwrap().into_base();
    assert!((z.re / dc - 1.).abs() < 1e-15 && z.im == 0.);
    assert_eq!(
        round.transverse(hz(0.)).unwrap().into_base(),
        Complex64::default()
    );
    let depth = round.metal().skin_depth(hz(0.)).unwrap();
    assert_eq!(depth.into_base(), f64::INFINITY);
    // The inductance of the internal field is mu0 / (8 pi) at DC.
    let slow = round.impedance(hz(1e-3)).unwrap().into_base();
    let inductance = slow.im / (2. * PI * 1e-3);
    assert!((inductance * 8. * PI / VACUUM_PERMEABILITY.into_base() - 1.).abs() < 1e-14);
    // A thin eddy-current loss: pi w^2 mu0^2 sigma a^4 / 4 for an RMS field.
    let w = 2. * PI * 1e-3 * VACUUM_PERMEABILITY.into_base();
    let loss = PI * w * w * 5.8e7 * 0.5e-3_f64.powi(4) / 4.;
    let thin = round.transverse(hz(1e-3)).unwrap().into_base();
    assert!((thin.re / loss - 1.).abs() < 1e-13);

    let hollow = tube(1e-3, 0.1e-3);
    let dc = 1. / (PI * 5.8e7 * 1e-4 * 2.1e-3);
    for z in [
        hollow.inner_impedance(hz(0.)),
        hollow.outer_impedance(hz(0.)),
    ] {
        let z = z.unwrap().into_base();
        assert!((z.re / dc - 1.).abs() < 1e-14 && z.im == 0.);
    }
    let slow = hollow.inner_impedance(hz(1e-6)).unwrap().into_base();
    assert!((slow.re / dc - 1.).abs() < 1e-13);
}

#[test]
fn invalid_conductors_are_rejected() {
    let sigma = ElectricalConductivity::from_base;
    assert_eq!(Metal::new(sigma(0.)).unwrap_err(), ConductorError::Metal);
    assert_eq!(
        Metal::new(sigma(f64::NAN)).unwrap_err(),
        ConductorError::Metal
    );
    let copper = Metal::new(sigma(5.8e7)).unwrap();
    for radius in [0., -1., f64::INFINITY] {
        let radius = Length::from_base(radius);
        assert_eq!(
            RoundWire::new(radius, copper).unwrap_err(),
            ConductorError::Radius
        );
        let wall = Length::from_base(1e-3);
        assert_eq!(
            Tube::new(radius, wall, copper).unwrap_err(),
            ConductorError::Radius
        );
    }
    let wire = wire(1e-3, 5.8e7, 1.);
    for f in [-1., f64::NAN, f64::INFINITY] {
        assert_eq!(
            wire.impedance(hz(f)).unwrap_err(),
            ConductorError::Frequency
        );
    }
}
