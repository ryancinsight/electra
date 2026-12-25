//! Reading of ngspice reference rows and short constructors.
#![allow(dead_code)]
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE};
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    semiconductor::ThermodynamicTemperature,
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
