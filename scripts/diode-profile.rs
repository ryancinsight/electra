//! Compiled against both release libraries by qualify-diode.py.
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential,
    semiconductor::{JunctionDiode, ThermodynamicTemperature},
};
use std::{hint::black_box, time::Instant};

#[cfg(candidate)]
fn prepare_sweep() {
    const MODELS: u32 = 2_000_000;
    let start = Instant::now();
    for k in 0..MODELS {
        let t = 238.15 + 20. * f64::from(k % 9);
        let diode = JunctionDiode::from_nominal(
            ElectricCurrent::from_base(1e-14),
            Dimensionless::from_base(1.),
            Default::default(),
            ThermodynamicTemperature::from_base(black_box(t)),
        );
        black_box(diode.unwrap());
    }
    println!(
        "{}",
        start.elapsed().as_secs_f64() * 1e9 / f64::from(MODELS)
    );
}

fn main() {
    #[cfg(candidate)]
    if std::env::args().nth(1).as_deref() == Some("--prepare") {
        return prepare_sweep();
    }
    let t = ThermodynamicTemperature::from_base(358.15);
    let n = Dimensionless::from_base(1.);
    // The base takes an externally corrected IS at 85 C. The candidate
    // prepares the same physical point from its nominal silicon parameters.
    #[cfg(not(candidate))]
    let diode = JunctionDiode::new(ElectricCurrent::from_base(1.7719717919569862e-11), n, t);
    #[cfg(candidate)]
    let diode =
        JunctionDiode::from_nominal(ElectricCurrent::from_base(1e-14), n, Default::default(), t);
    let diode = black_box(diode.unwrap());
    let mut current = 0.;
    let mut slope = 0.;
    let start = Instant::now();
    const POINTS: u32 = 8_000_000;
    for k in 0..POINTS {
        let v = f64::from(k % 801) * 0.001 - 0.1;
        let point = diode
            .at(ElectricPotential::from_base(black_box(v)))
            .unwrap();
        current += point.current.into_base();
        slope += point.conductance.into_base();
    }
    let ns = start.elapsed().as_secs_f64() * 1e9 / f64::from(POINTS);
    println!("{ns} {current} {slope}");
}
