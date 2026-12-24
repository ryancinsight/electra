//! Diode with series resistance and charge against ngspice 42.
//! `examples/semiconductor/diode-charge.cir` writes the reference.
use electra_circuit::semiconductor::{
    Depletion, DepletionSpec, DiodeModel, JunctionDiode, SaturationLaw, ThermodynamicTemperature,
};
mod ngspice;
use ngspice::{ampere, error, farad, kelvin, number, ohm, rows, second, volt};

fn layer() -> DepletionSpec {
    DepletionSpec {
        zero_bias: farad(210e-12),
        built_in: volt(0.55),
        grading: number(0.38),
        forward: number(0.5),
    }
}

fn fast(temperature: ThermodynamicTemperature) -> DiodeModel {
    let reference = kelvin(40.);
    let law = SaturationLaw {
        reference,
        ..SaturationLaw::silicon()
    };
    let junction = JunctionDiode::at_temperature(ampere(3e-10), number(1.7), temperature, &law);
    DiodeModel::new(junction.unwrap())
        .with_series(ohm(0.04))
        .unwrap()
        .with_depletion(Depletion::at_temperature(&layer(), temperature, reference).unwrap())
        .with_transit(second(25e-9))
        .unwrap()
}

#[test]
fn current_and_capacitance_follow_ngspice() {
    let reference = include_str!("../../../examples/semiconductor/diode-charge.dat");
    let mut worst = [0_f64; 4];
    for [celsius, terminal, junction, current, slope, capacitance] in rows(reference) {
        let diode = fast(kelvin(celsius));
        let point = diode.at(volt(terminal)).unwrap();
        let across = diode.junction_voltage(volt(terminal)).unwrap();
        // ngspice has a cubic in place of the exponential of a reverse junction.
        let charge = diode.charge(volt(junction)).unwrap();
        let got = [
            across,
            volt(point.current.into_base()),
            volt(point.conductance.into_base()),
        ]
        .map(|v| v.into_base());
        let errors = [
            error(got[0], junction, 0.),
            error(got[1], current, 1e-6),
            error(got[2], slope, 1e-5),
            error(charge.capacitance.into_base(), capacitance, 0.),
        ];
        for (worst, error) in worst.iter_mut().zip(errors) {
            *worst = worst.max(error);
        }
    }
    println!("largest errors {worst:?}");
    assert_eq!(reference.lines().count(), 24);
    assert!(worst.iter().all(|&e| e < 1e-6), "{worst:?}");
}

/// A resistance of any size leaves a junction voltage that satisfies Kirchhoff's law.
#[test]
fn series_resistance_holds_over_the_whole_range() {
    for saturation in [1e-18, 1e-9, 1e-3] {
        for resistance in [1e-6, 1., 1e9] {
            let junction = JunctionDiode::new(ampere(saturation), number(1.), kelvin(27.)).unwrap();
            let ideal = JunctionDiode::new(ampere(saturation), number(1.), kelvin(27.)).unwrap();
            let diode = DiodeModel::new(junction)
                .with_series(ohm(resistance))
                .unwrap();
            for v in [-1e3, -0.5, -1e-9, 0., 1e-12, 0.3, 0.7, 5., 400.] {
                let across = diode.junction_voltage(volt(v)).unwrap();
                let point = diode.at(volt(v)).unwrap();
                let current = ideal.at(across).unwrap().current.into_base();
                assert_eq!(point.current.into_base(), current);
                let sum = across.into_base() + resistance * current;
                // One rounding of the junction voltage moves the current by many.
                let slope = ideal.at(across).unwrap().conductance.into_base();
                let noise = 4e-16 * across.into_base().abs() * (1. + resistance * slope);
                assert!(
                    (sum - v).abs() <= noise + 4e-16 * v.abs(),
                    "{v} {resistance} {sum}"
                );
            }
        }
    }
}

/// A breakdown of the junction works behind the series resistance, and stores no charge.
#[test]
fn breakdown_acts_behind_the_series_resistance() {
    let junction = || JunctionDiode::new(ampere(1e-12), number(1.), kelvin(27.)).unwrap();
    let zener = || {
        let part = junction().with_breakdown(volt(5.1), ampere(5e-3), number(1.2));
        DiodeModel::new(part.unwrap())
            .with_series(ohm(2.))
            .unwrap()
            .with_transit(second(1e-6))
            .unwrap()
    };
    // The data sheet point at the junction has 10 mV more at the terminals.
    let point = zener().at(volt(-5.11)).unwrap();
    assert!((point.current.into_base() + 5e-3).abs() < 1e-9);
    for v in [-1e3, -20., -5.3, -5., -1., 0.6, 2.] {
        let current = zener().at(volt(v)).unwrap().current.into_base();
        let across = zener().junction_voltage(volt(v)).unwrap().into_base();
        assert!((across + 2. * current - v).abs() < 1e-12 * v.abs(), "{v}");
    }
    let stored = zener().charge(volt(-5.2)).unwrap().charge.into_base();
    assert!((stored + 1e-18).abs() < 1e-24);
}

/// Far beyond the breakdown the slope of the ideal current leaves the range of numbers
/// before the current does. The series resistance still sets the current.
#[test]
fn breakdown_with_an_overflowing_slope_keeps_the_resistor_law() {
    for (breakdown, emission, resistance) in [(3.3, 1., 2.), (5.1, 1., 10.), (12., 0.8, 0.5)] {
        let junction = JunctionDiode::new(ampere(1e-14), number(1.), kelvin(27.)).unwrap();
        let zener = junction
            .with_breakdown(volt(breakdown), ampere(5e-3), number(emission))
            .unwrap();
        let diode = DiodeModel::new(zener).with_series(ohm(resistance)).unwrap();
        for step in 0..=40_000 {
            let v = -breakdown - 1e-3 * f64::from(step);
            let current = diode.at(volt(v)).unwrap().current.into_base();
            let across = diode.junction_voltage(volt(v)).unwrap().into_base();
            assert!(
                (across + resistance * current - v).abs() < 1e-9,
                "{v} {current:e}"
            );
        }
    }
}

/// The charge is the integral of the capacitance, also across the bend and for a grading of
/// one, and tiny voltages keep their digits.
#[test]
fn charge_is_the_integral_of_the_capacitance() {
    for grading in [0.33, 0.5, 1.] {
        let spec = DepletionSpec {
            grading: number(grading),
            ..layer()
        };
        let layer = Depletion::new(&spec).unwrap();
        let at = |v: f64| layer.at(volt(v)).unwrap();
        // Simpson's rule from -20 V to 1 V.
        let (low, high, steps) = (-20., 1., 20_000);
        let h = (high - low) / f64::from(steps);
        let sum: f64 = (0..=steps)
            .map(|k| {
                let weight = if k == 0 || k == steps {
                    1.
                } else {
                    f64::from(2 + 2 * (k % 2))
                };
                weight * at(low + h * f64::from(k)).capacitance.into_base()
            })
            .sum();
        let stored = (at(high).charge - at(low).charge).into_base();
        assert!((sum * h / 3. / stored - 1.).abs() < 1e-7, "{grading}");
        let tiny = at(1e-12).charge.into_base();
        assert!((tiny / 210e-24 - 1.).abs() < 1e-11);
        let bend = 0.5 * 0.55;
        let [below, above] = [bend - 1e-12, bend + 1e-12].map(|v| at(v).capacitance.into_base());
        assert!((above / below - 1.).abs() < 1e-10);
    }
}

#[test]
fn unphysical_parameters_are_refused() {
    let make = |spec: DepletionSpec| Depletion::new(&spec).is_some();
    assert!(make(layer()));
    assert!(!make(DepletionSpec {
        zero_bias: farad(-1e-12),
        ..layer()
    }));
    assert!(!make(DepletionSpec {
        built_in: volt(0.),
        ..layer()
    }));
    assert!(!make(DepletionSpec {
        grading: number(1.2),
        ..layer()
    }));
    assert!(!make(DepletionSpec {
        forward: number(1.),
        ..layer()
    }));
    // The built-in potential of 0.55 V is gone at 900 K.
    assert!(Depletion::at_temperature(&layer(), kelvin(627.), kelvin(27.)).is_none());
    let junction = || JunctionDiode::new(ampere(1e-12), number(1.), kelvin(27.)).unwrap();
    assert!(DiodeModel::new(junction()).with_series(ohm(-1.)).is_none());
    assert!(
        DiodeModel::new(junction())
            .with_transit(second(f64::NAN))
            .is_none()
    );
    assert!(fast(kelvin(27.)).at(volt(f64::NAN)).is_none());
}
