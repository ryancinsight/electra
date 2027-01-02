//! Multimode Butterworth–Van Dyke port against hand-assembled admittances.
use electra_ac::{
    Capacitance, Complex64, ElectricalImpedance, Frequency, Inductance, PortImpedance,
    pdn::BankError,
    piezo::{BvdLoad, MotionalBranch},
};
use std::f64::consts::TAU;

fn branch(r: f64, l: f64, c: f64) -> MotionalBranch {
    MotionalBranch {
        resistance: ElectricalImpedance::from_base(r),
        inductance: Inductance::from_base(l),
        capacitance: Capacitance::from_base(c),
    }
}
/// Resonances at 2, 5.3 and 9.7 MHz.
const MODES: [(f64, f64, f64); 3] = [
    (318., 2e6, 83e-12),
    (90., 5.3e6, 9e-12),
    (400., 9.7e6, 2e-12),
];
fn load() -> BvdLoad<3> {
    let modes = MODES.map(|(r, f, c)| branch(r, 1. / ((TAU * f).powi(2) * c), c));
    BvdLoad::with_modes(Capacitance::from_base(250e-12), modes).unwrap()
}
fn finite(port: PortImpedance) -> Complex64 {
    match port {
        PortImpedance::Finite(z) => z.into_base(),
        PortImpedance::Open => panic!("open port"),
    }
}

#[test]
fn port_admittance_is_the_sum_of_its_branches() {
    let load = load();
    for f in [1e3, 1.9e6, 2e6, 5.3e6, 7e6, 40e6] {
        let w = TAU * f;
        let mut expected = (0., w * 250e-12);
        let motional = load.motional_admittance(Frequency::from_base(f)).unwrap();
        for ((r, f0, c), y) in MODES.into_iter().zip(motional) {
            let x = w / ((TAU * f0).powi(2) * c) - 1. / (w * c);
            let norm = r * r + x * x;
            let y = y.into_base();
            let scale = norm.sqrt().recip();
            assert!((y.re - r / norm).abs() < 1e-11 * scale);
            assert!((y.im + x / norm).abs() < 1e-11 * scale);
            expected.0 += r / norm;
            expected.1 -= x / norm;
        }
        let z = finite(load.at(Frequency::from_base(f)).unwrap());
        let norm = expected.0 * expected.0 + expected.1 * expected.1;
        let scale = norm.sqrt().recip();
        assert!((z.re - expected.0 / norm).abs() < 1e-11 * scale, "{f}");
        assert!((z.im + expected.1 / norm).abs() < 1e-11 * scale, "{f}");
    }
}

#[test]
fn one_mode_constructor_and_dc_limit_are_unchanged() {
    let m = branch(318., 76e-6, 83e-12);
    let c0 = Capacitance::from_base(250e-12);
    let one = BvdLoad::new(m.resistance, m.inductance, m.capacitance, c0).unwrap();
    let array = BvdLoad::with_modes(c0, [m]).unwrap();
    let f = Frequency::from_base(2.3e6);
    assert_eq!(finite(one.at(f).unwrap()), finite(array.at(f).unwrap()));
    let dc = Frequency::from_base(0.);
    assert!(matches!(load().at(dc).unwrap(), PortImpedance::Open));
    for y in load().motional_admittance(dc).unwrap() {
        assert_eq!(y.into_base(), Complex64::new(0., 0.));
    }
}

#[test]
fn invalid_modes_are_rejected() {
    let c0 = Capacitance::from_base(250e-12);
    let good = branch(1., 1e-6, 1e-12);
    for (bad, error) in [
        (branch(-1., 1e-6, 1e-12), BankError::Resistance),
        (branch(1., 0., 1e-12), BankError::Inductance),
        (branch(1., 1e-6, 0.), BankError::Capacitance),
    ] {
        assert_eq!(BvdLoad::with_modes(c0, [good, bad]).unwrap_err(), error);
    }
    assert_eq!(
        load()
            .motional_admittance(Frequency::from_base(-1.))
            .unwrap_err(),
        BankError::Frequency
    );
}

#[test]
fn measured_resonances_return_from_the_port() {
    // A lossless port has zero reactance at fs and no admittance at fp.
    let (c0, fs, fp) = (26.5e-12, 9.6e6, 9.7e6);
    let element = BvdLoad::from_resonances(
        Capacitance::from_base(c0),
        Frequency::from_base(fs),
        Frequency::from_base(fp),
        ElectricalImpedance::from_base(0.),
    )
    .unwrap();
    let [mode] = *element.modes();
    let (l, c) = (mode.inductance.into_base(), mode.capacitance.into_base());
    let susceptance = |f: f64| {
        let w = std::f64::consts::TAU * f;
        w * c0 - 1. / (w * l - 1. / (w * c))
    };
    assert!((std::f64::consts::TAU * fs * (l * c).sqrt() - 1.).abs() < 1e-14);
    let scale = std::f64::consts::TAU * fp * c0;
    assert!(susceptance(fp).abs() < 1e-11 * scale);
    let swapped = BvdLoad::from_resonances(
        Capacitance::from_base(c0),
        Frequency::from_base(fp),
        Frequency::from_base(fs),
        ElectricalImpedance::from_base(1.),
    );
    assert_eq!(swapped.unwrap_err(), BankError::Frequency);
}

#[test]
fn immersion_keeps_the_compliance_and_scales_mass_with_the_square() {
    let air = MotionalBranch::resonant(
        Capacitance::from_base(0.35e-12),
        Frequency::from_base(9.64e6),
        140.,
    )
    .unwrap();
    let wet = air.immersed(Frequency::from_base(6.57e6), 2.).unwrap();
    let ratio = wet.inductance.into_base() / air.inductance.into_base();
    assert!((ratio - (9.64_f64 / 6.57).powi(2)).abs() < 1e-13);
    assert_eq!(wet.capacitance.into_base(), air.capacitance.into_base());
    let w = std::f64::consts::TAU * 6.57e6;
    let quality = w * wet.inductance.into_base() / wet.resistance.into_base();
    assert!((quality - 2.).abs() < 1e-13);
    let still = air.immersed(Frequency::from_base(6.57e6), 0.);
    assert_eq!(still.unwrap_err(), BankError::Resistance);
}

#[test]
fn lossless_bvd_frequencies_and_invalid_components() {
    use electra_ac::piezo::{bvd_anti_resonance, bvd_series_resonance};
    let c = Capacitance::from_base(50e-12);
    let c0 = Capacitance::from_base(250e-12);
    for f in [220e3_f64, 1e6, 2e6, 4e6] {
        let l = Inductance::from_base(1.0 / ((TAU * f).powi(2) * c.into_base()));
        let fs = bvd_series_resonance(l, c).unwrap().into_base();
        let fp = bvd_anti_resonance(l, c, c0).unwrap().into_base();
        assert!((fs / f - 1.0).abs() < 1e-14);
        assert!(((fp / fs).powi(2) - 1.2).abs() < 1e-14);
        assert!(matches!(
            bvd_anti_resonance(l, c, Capacitance::from_base(0.0)),
            Err(BankError::Capacitance)
        ));
    }
    for value in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            bvd_series_resonance(Inductance::from_base(value), c),
            Err(BankError::Inductance)
        ));
    }
}
