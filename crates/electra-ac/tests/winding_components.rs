//! Inductor and transformer with loss and capacitance against ngspice 42.
use aequitas::systems::si::quantities::ElectricalConductivity;
use electra_ac::{
    Capacitance, Complex64, Dimensionless, ElectricConductance, ElectricalImpedance, Frequency,
    Inductance, Length, PortImpedance,
    conductor::{Metal, RoundWire},
    magnetics::{
        ComponentError, CoupledInductors, Inductor, SecondaryLoad, Transformer, TransformerSpec,
        WindingCapacitance,
        winding::{SeriesWinding, Winding, WireLayers, WireWinding},
    },
};
use std::f64::consts::TAU;

fn winding(r: f64, l: f64) -> SeriesWinding {
    SeriesWinding::new(ElectricalImpedance::from_base(r), Inductance::from_base(l)).unwrap()
}
fn finite(port: PortImpedance) -> Complex64 {
    match port {
        PortImpedance::Finite(z) => z.into_base(),
        PortImpedance::Open => panic!("open port"),
    }
}
fn close(actual: Complex64, re: f64, im: f64, tolerance: f64) {
    let expected = Complex64::new(re, im);
    let error = (actual - expected).norm() / expected.norm();
    assert!(error < tolerance, "{actual:?} for {expected:?}");
}
fn farads(v: f64) -> Capacitance {
    Capacitance::from_base(v)
}

/// Frequency, V(out) and source current of an ngspice deck with the same parts: two
/// winding branches, magnetizing inductance and core resistance, an ideal transformer
/// from controlled sources, three capacitors and an RC load.
#[test]
fn transformer_matches_ngspice() {
    let transformer = Transformer::new(
        winding(0.35, 120e-9),
        winding(7.5, 2.6e-6),
        TransformerSpec {
            ratio: Dimensionless::from_base(-4.5),
            magnetizing: Inductance::from_base(18e-6),
            core_loss: Some(ElectricalImpedance::from_base(2200.)),
            capacitance: WindingCapacitance {
                primary: farads(22e-12),
                secondary: farads(35e-12),
                between: farads(12e-12),
            },
        },
    )
    .unwrap();
    let rows = [
        (
            1e3,
            [-0.426851116739689, -1.30053130097297e+00],
            [-2.58180242883433e+00, 0.8390453731025238],
        ),
        (
            1e5,
            [-4.38832503041191e+00, -0.108739546643388],
            [-0.0274836650998798, 0.08385271269156025],
        ),
        (
            1e6,
            [-4.55230715116623e+00, 0.2552638844904883],
            [-0.0272739693095692, -0.015944874739426],
        ),
        (
            5e6,
            [-2.29896512472748e+00, 1.541164584505155e+01],
            [-0.445388291032333, 0.02112471315959186],
        ),
        (
            8e6,
            [2.854480173887534e+00, 0.8794438252360189],
            [-0.0236536130523501, 0.1297162979693486],
        ),
        (
            3e7,
            [0.1934874271025369, 0.008148435313305745],
            [-0.000515381781242663, 0.01637514602101025],
        ),
    ];
    for (hz, [gain, gain_im], [current, current_im]) in rows {
        let load = Complex64::new(1. / 800., TAU * hz * 150e-12);
        let point = transformer
            .at(
                Frequency::from_base(hz),
                ElectricConductance::from_base(load),
            )
            .unwrap();
        close(point.gain.into_base(), gain, gain_im, 1e-12);
        // SPICE counts the source current into its positive terminal.
        let input = -Complex64::from(1.) / finite(point.input_impedance);
        close(input, current, current_im, 1e-12);
    }
}

/// Without loss and capacitance the model is a pair of coupled inductors.
#[test]
fn lossless_transformer_is_a_pair_of_coupled_inductors() {
    let (primary, secondary, coupling) = (1e-3_f64, 4e-3_f64, 0.97_f64);
    // Leakage on the primary alone: L1 = Lm + Ll, L2 = n^2 Lm, M = n Lm.
    let magnetizing = primary * coupling * coupling;
    let ratio = (secondary / magnetizing).sqrt();
    let transformer = Transformer::new(
        winding(0., primary - magnetizing),
        winding(0., 0.),
        TransformerSpec {
            ratio: Dimensionless::from_base(ratio),
            magnetizing: Inductance::from_base(magnetizing),
            core_loss: None,
            capacitance: WindingCapacitance::default(),
        },
    )
    .unwrap();
    let pair = CoupledInductors::new(
        Inductance::from_base(primary),
        Inductance::from_base(secondary),
        Dimensionless::from_base(coupling),
        SecondaryLoad::Resistance(ElectricalImpedance::from_base(47.)),
    )
    .unwrap();
    let load = ElectricConductance::from_base(Complex64::from(1. / 47.));
    for hz in [1., 1e3, 1e5, 1e8] {
        let hz = Frequency::from_base(hz);
        let (a, b) = (transformer.at(hz, load).unwrap(), pair.at(hz).unwrap());
        let gain = b.gain.into_base();
        close(a.gain.into_base(), gain.re, gain.im, 1e-13);
        let port = finite(b.input_impedance);
        close(finite(a.input_impedance), port.re, port.im, 1e-13);
    }
}

/// Frequency and terminal impedance from ngspice.
#[test]
fn inductor_matches_ngspice() {
    let coil = Inductor::new(
        Inductance::from_base(10e-6),
        winding(0.42, 90e-9),
        Some(ElectricalImpedance::from_base(20e3)),
        farads(8e-12),
    )
    .unwrap();
    for (hz, re, im) in [
        (1e3, 0.4200002000689154, 0.06339733108401055),
        (1e6, 0.6213438611925499, 6.359937034312096e+01),
        (17.7e6, 2.020734342445525e+04, 5.919670506678883e+02),
        (60e6, 6.481783346345022e+00, -3.63129018911406e+02),
    ] {
        let z = finite(coil.at(Frequency::from_base(hz)).unwrap());
        // At resonance the matrix of ngspice loses a digit.
        close(z, re, im, 1e-11);
    }
}

/// A solved winding brings its eddy loss into the terminal impedance.
#[test]
fn a_solved_winding_sets_the_quality_factor() {
    let copper = Metal::new(ElectricalConductivity::from_base(5.8e7)).unwrap();
    let m = Length::from_base;
    let wire = WireWinding::new(
        RoundWire::new(m(0.25e-3), copper).unwrap(),
        WireLayers {
            layers: 3,
            turns_per_layer: 10,
            turn_length: m(0.04),
            turn_pitch: m(0.55e-3),
            layer_pitch: m(0.6e-3),
            staggered: false,
        },
    )
    .unwrap();
    let coil = Inductor::new(
        Inductance::from_base(100e-6),
        wire.clone(),
        None,
        Capacitance::default(),
    )
    .unwrap();
    // The coil adds nothing to the resistance of its winding.
    let hz = Frequency::from_base(2e5);
    let own = wire.impedance(hz).unwrap().into_base();
    let z = finite(coil.at(hz).unwrap());
    assert!((z.re / own.re - 1.).abs() < 1e-12);
    assert!((z.im - own.im - TAU * 2e5 * 100e-6).abs() < 1e-12 * z.im);
    let dc = wire.impedance(Frequency::default()).unwrap().into_base();
    assert!(own.re > 15. * dc.re);
    assert_eq!(coil.self_resonance().into_base(), f64::INFINITY);
}

#[test]
fn invalid_components_are_rejected() {
    let coil = |l: f64, r: f64, c: f64| {
        Inductor::new(
            Inductance::from_base(l),
            winding(1., 0.),
            Some(ElectricalImpedance::from_base(r)),
            farads(c),
        )
    };
    assert_eq!(coil(0., 1., 0.).unwrap_err(), ComponentError::Inductance);
    assert_eq!(coil(1e-6, 0., 0.).unwrap_err(), ComponentError::CoreLoss);
    assert_eq!(
        coil(1e-6, 1e3, -1.).unwrap_err(),
        ComponentError::Capacitance
    );
    let coil = coil(1e-6, 1e3, 0.).unwrap();
    for hz in [0., -1., f64::NAN] {
        assert_eq!(
            coil.at(Frequency::from_base(hz)).unwrap_err(),
            ComponentError::Frequency
        );
    }
    let spec = TransformerSpec {
        ratio: Dimensionless::from_base(0.),
        magnetizing: Inductance::from_base(1e-6),
        core_loss: None,
        capacitance: WindingCapacitance::default(),
    };
    assert_eq!(
        Transformer::new(winding(1., 0.), winding(1., 0.), spec).unwrap_err(),
        ComponentError::TurnsRatio
    );
    let spec = TransformerSpec {
        ratio: Dimensionless::from_base(2.),
        ..spec
    };
    let transformer = Transformer::new(winding(1., 0.), winding(1., 0.), spec).unwrap();
    assert_eq!(
        transformer
            .at(
                Frequency::from_base(1e3),
                ElectricConductance::from_base(Complex64::from(-1.))
            )
            .unwrap_err(),
        ComponentError::Load
    );
}
