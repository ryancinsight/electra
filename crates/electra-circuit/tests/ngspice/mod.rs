//! Reading of ngspice reference rows and short constructors.
#![allow(dead_code)]
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE};
use electra_circuit::{
    Circuit, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, parse,
    semiconductor::{BipolarSpec, Polarity, SaturationLaw, ThermodynamicTemperature},
    transient::{Capacitance, Time},
};

/// Temperature that gives the thermal voltage of ngspice at a Celsius temperature.
///
/// ngspice 42 still uses the CODATA 2014 values of k and q. A temperature scaled by the
/// ratio of k/q removes that difference, so a comparison shows the model alone.
pub fn kelvin(celsius: f64) -> ThermodynamicTemperature {
    let here = BOLTZMANN_CONSTANT.into_base() / ELEMENTARY_CHARGE.into_base();
    let there = 1.380_648_52e-23 / 1.602_176_620_8e-19;
    ThermodynamicTemperature::from_base((celsius + 273.15) * (there / here))
}
/// Rows of a `wrdata` file with one scale.
pub fn rows<const N: usize>(text: &str) -> impl Iterator<Item = [f64; N]> + '_ {
    text.lines().map(|line| {
        let mut values = line.split_whitespace().map(|v| v.parse().unwrap());
        let row = std::array::from_fn(|_| values.next().unwrap());
        assert!(values.next().is_none());
        row
    })
}
/// Difference over the reference, or over `floor` for a smaller reference.
pub fn error(got: f64, want: f64, floor: f64) -> f64 {
    (got - want).abs() / want.abs().max(floor)
}

pub fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
pub fn number(v: f64) -> Dimensionless {
    Dimensionless::from_base(v)
}
pub fn ampere(v: f64) -> ElectricCurrent {
    ElectricCurrent::from_base(v)
}
pub fn ohm(v: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(v)
}
pub fn farad(v: f64) -> Capacitance {
    Capacitance::from_base(v)
}
pub fn second(v: f64) -> Time {
    Time::from_base(v)
}

/// Default transistor whose data hold at the temperature that ngspice sees as 27 °C.
pub fn room() -> BipolarSpec {
    BipolarSpec {
        law: SaturationLaw {
            reference: kelvin(27.),
            ..SaturationLaw::silicon()
        },
        ..Default::default()
    }
}

/// Linear parts of an ngspice deck, with its sweep if it has one.
pub fn linear(deck: &str) -> Circuit {
    let cards = deck.lines().skip(1).take_while(|line| *line != ".control");
    let cards = cards.filter(|line| {
        let kind = line.as_bytes().first().map(u8::to_ascii_uppercase);
        kind.is_some_and(|kind| b"RCLVIE".contains(&kind))
    });
    let sweep = deck.lines().find(|line| line.starts_with("dc "));
    let sweep = sweep.map_or(String::new(), |sweep| format!(".{sweep}"));
    parse(&format!(
        "{}\n{sweep}",
        cards.collect::<Vec<_>>().join("\n")
    ))
    .unwrap()
}

/// Both transistors of `examples/nonlinear/amplifier.cir`.
pub fn amplifier() -> [BipolarSpec; 2] {
    let small = BipolarSpec {
        saturation: ampere(6.7e-15),
        gain: [number(416.), number(0.74)],
        emission: [number(1.01), number(1.)],
        early: [volt(74.), volt(20.)],
        knee: [ampere(67e-3), ampere(0.1)],
        leakage: [ampere(6.7e-15), ampere(2e-12)],
        leakage_emission: [number(1.26), number(1.9)],
        base_resistance: [ohm(30.), ohm(8.)],
        collector_resistance: ohm(1.),
        emitter_resistance: ohm(0.2),
        ..room()
    };
    let large = BipolarSpec {
        polarity: Polarity::P,
        saturation: ampere(1.4e-15),
        gain: [number(200.), number(4.98)],
        early: [volt(116.), volt(30.)],
        knee: [ampere(80e-3), ampere(f64::INFINITY)],
        leakage: [ampere(1e-15), ampere(0.)],
        leakage_emission: [number(1.36), number(2.)],
        base_resistance: [ohm(10.), ohm(3.)],
        crowding: ampere(50e-6),
        collector_resistance: ohm(2.5),
        emitter_resistance: ohm(0.1),
        ..room()
    };
    [small, large]
}
