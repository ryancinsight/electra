//! Reference decks exercise the operating-temperature API, independent of netlist support.
use aequitas::systems::si::{quantities::Energy, units::ElectronVolt};
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    semiconductor::{JunctionDiode, JunctionTemperatureLaw, Npn, ThermodynamicTemperature},
    transient::{Capacitance, Time, power::HalfWaveRectifier},
};

fn kelvin(t: f64) -> ThermodynamicTemperature {
    ThermodynamicTemperature::from_base(t)
}

fn silicon(t: f64) -> JunctionDiode {
    JunctionDiode::from_nominal(
        ElectricCurrent::from_base(1e-14),
        Dimensionless::from_base(1.),
        JunctionTemperatureLaw::default(),
        kelvin(t),
    )
    .unwrap()
}

// Invert the public point evaluator without assuming its I(V) formula or derivative.
fn at_one_ma(diode: &JunctionDiode) -> f64 {
    let (mut low, mut high) = (0., 1.);
    for _ in 0..55 {
        let v = (low + high) * 0.5;
        if diode
            .at(ElectricPotential::from_base(v))
            .unwrap()
            .current
            .into_base()
            < 1e-3
        {
            low = v;
        } else {
            high = v;
        }
    }
    high
}

// From zero, a 0.5 V endpoint draws 0.5 mA through 1 kΩ and another
// 0.5 mA into 1 µF over 1 ms. Drive the source with ngspice's 1 mA Vf
// plus 0.5 V to exercise the actual Newton consumer at each temperature.
fn check_rectifier(diode: JunctionDiode, vf: f64) {
    let stage = HalfWaveRectifier::new(
        diode,
        Capacitance::from_base(1e-6),
        ElectricalImpedance::from_base(1000.),
    )
    .unwrap();
    let endpoint = stage
        .advance(
            ElectricPotential::from_base(0.),
            ElectricPotential::from_base(0.5 + vf),
            Time::from_base(1e-3),
            ElectricCurrent::from_base(1e-12),
            40,
        )
        .unwrap();
    assert!((endpoint.into_base() - 0.5).abs() < 1e-6);
}

#[test]
fn ngspice_temperature_sweep() {
    let data = include_str!("../../../examples/semiconductor/diode-temperature.dat");
    let mut maxima = [0_f64; 4];
    let mut previous = 1.;
    assert_eq!(data.lines().count(), 9);
    for (index, line) in data.lines().enumerate() {
        let [c, vf, gd, i, g, i_custom, g_custom, ic, ib, ie]: [f64; 10] = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        assert_eq!(c, -35. + 20. * index as f64);
        let t = c + 273.15;
        let diode = silicon(t);
        let custom = JunctionDiode::from_nominal(
            ElectricCurrent::from_base(2e-12),
            Dimensionless::from_base(1.6),
            JunctionTemperatureLaw {
                nominal_temperature: kelvin(313.15),
                activation_energy: Energy::from_unit::<ElectronVolt>(0.69),
                exponent: Dimensionless::from_base(2.),
            },
            kelvin(t),
        )
        .unwrap();
        let q = npn(t)
            .at(
                ElectricPotential::from_base(0.55),
                ElectricPotential::from_base(-0.45),
            )
            .unwrap();
        let v = at_one_ma(&diode);
        assert!(v < previous);
        previous = v;
        let p = diode.at(ElectricPotential::from_base(v)).unwrap();
        let a = diode.at(ElectricPotential::from_base(0.45)).unwrap();
        let b = custom.at(ElectricPotential::from_base(0.45)).unwrap();
        for (kind, actual, reference) in [
            (0, v, vf),
            (2, p.conductance.into_base(), gd),
            (1, a.current.into_base(), i),
            (2, a.conductance.into_base(), g),
            (1, b.current.into_base(), i_custom),
            (2, b.conductance.into_base(), g_custom),
            (3, q.collector.into_base(), ic),
            (3, q.base.into_base(), ib),
            (3, q.emitter.into_base(), ie),
        ] {
            let error = (actual / reference - 1.).abs();
            assert!(
                error < 2e-5,
                "{c} C: {actual:e} vs {reference:e}, relative error {error:e}"
            );
            maxima[kind] = maxima[kind].max(error);
        }
        check_rectifier(diode, vf);
        println!("{c} C: Vf={v:.9} V, ngspice={vf:.9} V");
    }
    println!("max relative errors [Vf, I, dI/dV, NPN] = {maxima:?}");
}

#[test]
fn prepared_conductance_tracks_current_derivative() {
    for t in [238.15, 298.15, 300.15, 358.15, 398.15] {
        let diode = silicon(t);
        let at = |v| diode.at(ElectricPotential::from_base(v)).unwrap();
        for v in [-0.05, 0., 1e-12, 0.45, 0.7] {
            let h = 1e-6;
            let slope = (at(v + h).current.into_base() - at(v - h).current.into_base()) / (2. * h);
            assert!((slope / at(v).conductance.into_base() - 1.).abs() < 2e-9);
        }
    }
}

#[test]
fn fixed_is_and_nominal_identity_are_preserved() {
    let fixed = |t| {
        JunctionDiode::new(
            ElectricCurrent::from_base(1e-14),
            Dimensionless::from_base(1.),
            kelvin(t),
        )
        .unwrap()
    };
    for v in [-1., 0., 0.6] {
        let v = ElectricPotential::from_base(v);
        let a = fixed(300.15).at(v).unwrap();
        let b = silicon(300.15).at(v).unwrap();
        assert_eq!(a.current, b.current);
        assert_eq!(a.conductance, b.conductance);
    }
    assert!((at_one_ma(&fixed(358.15)) - 0.781711).abs() < 1e-6);
    assert!((at_one_ma(&silicon(358.15)) - 0.55086).abs() < 1e-6);
}

fn npn(t: f64) -> Npn {
    let d = Dimensionless::from_base;
    Npn::from_nominal(
        ElectricCurrent::from_base(1e-14),
        d(100.),
        d(2.),
        JunctionTemperatureLaw::default(),
        kelvin(t),
    )
    .unwrap()
}

#[test]
fn npn_scales_both_transport_junctions_once() {
    let npn = npn(358.15);
    let v = ElectricPotential::from_base;
    let vf = at_one_ma(&silicon(358.15));
    let forward = npn.at(v(vf), v(0.)).unwrap();
    let reverse = npn.at(v(0.), v(vf)).unwrap();
    assert!((forward.collector.into_base() - 1e-3).abs() < 1e-16);
    assert!((reverse.emitter.into_base() - 1e-3).abs() < 1e-16);
    assert!((forward.base.into_base() - 1e-5).abs() < 1e-16);
    assert!((reverse.base.into_base() - 5e-4).abs() < 1e-16);
}

#[test]
fn zero_temperature_coefficients_leave_saturation_exact() {
    let law = JunctionTemperatureLaw {
        activation_energy: Energy::from_base(0.),
        exponent: Dimensionless::from_base(0.),
        ..Default::default()
    };
    let diode = JunctionDiode::from_nominal(
        ElectricCurrent::from_base(1e-14),
        Dimensionless::from_base(1.),
        law,
        kelvin(358.15),
    )
    .unwrap();
    let reverse = diode.at(ElectricPotential::from_base(-10.)).unwrap();
    assert_eq!(reverse.current.into_base(), -1e-14);
}

#[test]
fn reject_invalid_and_out_of_range_models_even_at_nominal() {
    let law = JunctionTemperatureLaw::default();
    let make = |i, n, law, t| {
        JunctionDiode::from_nominal(
            ElectricCurrent::from_base(i),
            Dimensionless::from_base(n),
            law,
            kelvin(t),
        )
    };
    for bad in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(make(bad, 1., law, 300.15).is_none());
        assert!(make(1e-14, bad, law, 300.15).is_none());
        assert!(make(1e-14, 1., law, bad).is_none());
        assert!(
            make(
                1e-14,
                1.,
                JunctionTemperatureLaw {
                    nominal_temperature: kelvin(bad),
                    ..law
                },
                300.15
            )
            .is_none()
        );
    }
    assert!(
        make(
            1e-14,
            1.,
            JunctionTemperatureLaw {
                activation_energy: Energy::from_base(-1.),
                ..law
            },
            300.15
        )
        .is_none()
    );
    assert!(
        make(
            1e-14,
            1.,
            JunctionTemperatureLaw {
                exponent: Dimensionless::from_base(f64::NAN),
                ..law
            },
            300.15
        )
        .is_none()
    );
    assert!(make(1e-14, 1., law, 1.).is_none());
    assert!(make(f64::MAX, 1., law, 358.15).is_none());
    // exp(log_scale) overflows, but ISnom * exp(log_scale) fits.
    assert!(make(1e-300, 0.01, law, 358.15).is_some());
}
