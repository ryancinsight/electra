//! Reverse recovery against a transient analysis of the same charge equations.
//! `examples/semiconductor/recovery.cir` writes the reference with ngspice 42.
use electra_circuit::semiconductor::{CurrentSlope, Recovery};
mod ngspice;
use ngspice::{ampere, number, rows, second};

fn ramp(ampere_per_second: f64) -> CurrentSlope {
    CurrentSlope::from_base(ampere_per_second)
}

#[test]
fn current_follows_the_transient() {
    let diode = Recovery::new(second(120e-9), second(45e-9)).unwrap();
    let off = diode.turn_off(ampere(10.), ramp(200e6)).unwrap();
    let reference = include_str!("../../../examples/semiconductor/recovery.dat");
    let mut worst = 0_f64;
    for [time, current] in rows(reference) {
        let got = off.current(second(time - 50e-9)).into_base();
        worst = worst.max((got - current).abs());
    }
    println!("largest difference {worst:e} A");
    // The diode of the reference drops up to 40 mV of the 2 kV that set the ramp.
    assert!(worst < 5e-4, "{worst:e}");
}

/// The charge is the integral of the current, and the peak has zero junction charge.
#[test]
fn charge_and_peak_satisfy_the_charge_equations() {
    for (lifetime, diffusion) in [(120e-9, 45e-9), (1e-6, 1e-9), (20e-9, 300e-9), (5e-9, 0.)] {
        let diode = Recovery::new(second(lifetime), second(diffusion)).unwrap();
        for (forward, slope) in [(10., 200e6), (0.5, 1e9), (100., 1e7), (0., 1e8)] {
            let off = diode.turn_off(ampere(forward), ramp(slope)).unwrap();
            let (peak, rise) = (off.peak.into_base(), off.rise.into_base());
            assert!((peak / slope - rise).abs() <= 1e-15 * rise);
            // Base charge from the start of the ramp, by its closed form.
            let whole = forward / slope + rise;
            let base = slope
                * lifetime
                * (forward / slope - whole - lifetime * (-whole / lifetime).exp_m1());
            let size = slope * lifetime * lifetime + forward * lifetime;
            assert!(
                (base - diffusion * peak).abs() < 1e-13 * size,
                "{base} {peak}"
            );
            let (steps, end) = (40_000, rise + 40. * off.decay.into_base());
            let h = end / f64::from(steps);
            let sum: f64 = (0..steps)
                .map(|k| -off.current(second(h * (f64::from(k) + 0.5))).into_base() * h)
                .sum();
            let charge = off.charge().into_base();
            assert!((sum - charge).abs() <= 1e-3 * charge, "{sum} {charge}");
        }
    }
}

#[test]
fn fit_returns_the_parameters_that_made_the_data() {
    for (lifetime, diffusion) in [(120e-9, 45e-9), (1e-6, 1e-9), (20e-9, 300e-9)] {
        let diode = Recovery::new(second(lifetime), second(diffusion)).unwrap();
        let (forward, slope) = (ampere(8.), ramp(100e6));
        let off = diode.turn_off(forward, slope).unwrap();
        let time = off.time(number(0.1)).unwrap();
        let fitted = Recovery::fitted(forward, slope, off.peak, time).unwrap();
        assert!((fitted.lifetime().into_base() / lifetime - 1.).abs() < 1e-9);
        assert!((fitted.diffusion().into_base() / diffusion - 1.).abs() < 1e-9);
    }
}

#[test]
fn impossible_data_are_refused() {
    let fit = |peak: f64, time: f64| {
        Recovery::fitted(ampere(8.), ramp(100e6), ampere(peak), second(time)).is_some()
    };
    assert!(fit(4., 70e-9));
    // The ramp alone takes 40 ns to reach 4 A.
    assert!(!fit(4., 39e-9));
    assert!(!fit(-4., 70e-9) && !fit(4., f64::NAN));
    assert!(Recovery::new(second(0.), second(1e-9)).is_none());
    let diode = Recovery::new(second(1e-7), second(1e-8)).unwrap();
    assert!(diode.turn_off(ampere(1.), ramp(0.)).is_none());
    assert!(diode.turn_off(ampere(-1.), ramp(1e8)).is_none());
    let off = diode.turn_off(ampere(1.), ramp(1e8)).unwrap();
    assert!(off.time(number(0.)).is_none() && off.time(number(1.)) == Some(off.rise));
}
