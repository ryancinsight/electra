//! Time-domain piezo port against the frequency-domain port and energy balance.
use electra_ac::{
    Complex64, Frequency, PortImpedance,
    piezo::{BvdLoad, MotionalBranch},
};
use electra_circuit::{
    ElectricPotential, ElectricalImpedance,
    transient::{
        Capacitance, Inductance, LinearMode, ModeError, Periodicity, PortDrive, Time, piezo_mode,
    },
};
use std::f64::consts::{PI, TAU};

fn load() -> BvdLoad<2> {
    let mode = |r: f64, f: f64, c: f64| MotionalBranch {
        resistance: ElectricalImpedance::from_base(r),
        inductance: Inductance::from_base(1. / ((TAU * f).powi(2) * c)),
        capacitance: Capacitance::from_base(c),
    };
    BvdLoad::with_modes(
        Capacitance::from_base(250e-12),
        [mode(318., 2e6, 83e-12), mode(90., 6.1e6, 9e-12)],
    )
    .unwrap()
}
fn source(volts: f64, ohms: f64) -> PortDrive {
    PortDrive::Source {
        voltage: ElectricPotential::from_base(volts),
        resistance: ElectricalImpedance::from_base(ohms),
    }
}

#[test]
fn square_wave_harmonics_match_the_ac_port() {
    // A square wave of 10 V behind 50 ohm. Harmonic n of the source is 40 / (n pi).
    let (load, volts, ohms, f) = (load(), 10., 50., 2.1e6);
    let half = 0.5 / f;
    let mode: LinearMode<5> = piezo_mode(&load, source(volts, ohms)).unwrap();
    let start = mode
        .over(Time::from_base(half))
        .unwrap()
        .periodic_state(Periodicity::HalfWave)
        .unwrap();
    let n = 20_000;
    let step = mode.over(Time::from_base(half / f64::from(n))).unwrap();
    for harmonic in [1., 3.] {
        // Sine and cosine integrals of each state over half a period, by Simpson's rule.
        let mut sums = [Complex64::new(0., 0.); 5];
        let mut x = start;
        for k in 0..=n {
            let weight = if k == 0 || k == n {
                1.
            } else {
                f64::from(2 + 2 * (k % 2))
            };
            let angle = harmonic * PI * f64::from(k) / f64::from(n);
            for (sum, x) in sums.iter_mut().zip(x) {
                sum.re += weight * x * angle.sin();
                sum.im += weight * x * angle.cos();
            }
            x = step.apply(&x).unwrap();
        }
        let scale = 2. / (3. * f64::from(n));
        let frequency = Frequency::from_base(harmonic * f);
        let PortImpedance::Finite(z) = load.at(frequency).unwrap() else {
            panic!("open port")
        };
        let z = z.into_base();
        // Node phasor E z / (z + R), then the current of each mode.
        let e = 4. * volts / (harmonic * PI);
        let (dr, di) = (z.re + ohms, z.im);
        let norm = dr * dr + di * di;
        let node = Complex64::new(
            e * (z.re * dr + z.im * di) / norm,
            e * (z.im * dr - z.re * di) / norm,
        );
        let mut expected = vec![(0, node)];
        for (k, y) in load
            .motional_admittance(frequency)
            .unwrap()
            .into_iter()
            .enumerate()
        {
            let y = y.into_base();
            let i = Complex64::new(
                node.re * y.re - node.im * y.im,
                node.re * y.im + node.im * y.re,
            );
            expected.push((2 * k + 1, i));
        }
        for (state, want) in expected {
            let size = want.re.hypot(want.im);
            assert!(
                (sums[state].re * scale - want.re).abs() < 1e-8 * size,
                "{harmonic} {state}"
            );
            assert!(
                (sums[state].im * scale - want.im).abs() < 1e-8 * size,
                "{harmonic} {state}"
            );
        }
    }
}

#[test]
fn open_ring_down_loses_exactly_the_motional_dissipation() {
    let load = load();
    let open: LinearMode<5> = piezo_mode(&load, PortDrive::Open).unwrap();
    let energy = |x: &[f64; 5]| {
        let mut e = 0.5 * load.clamped().into_base() * x[0] * x[0];
        for (k, m) in load.modes().iter().enumerate() {
            e += 0.5 * m.inductance.into_base() * x[2 * k + 1].powi(2);
            e += 0.5 * m.capacitance.into_base() * x[2 * k + 2].powi(2);
        }
        e
    };
    let start = [100., 0.05, -20., -0.01, 5.];
    for t in [30e-9, 1e-6] {
        let t = Time::from_base(t);
        let end = open.over(t).unwrap().apply(&start).unwrap();
        let mut lost = 0.;
        for (k, m) in load.modes().iter().enumerate() {
            let mut weight = [0.; 5];
            weight[2 * k + 1] = 1.;
            lost +=
                m.resistance.into_base() * open.square_integral(&start, &weight, 0., t).unwrap();
        }
        let drop = energy(&start) - energy(&end);
        assert!((lost - drop).abs() < 1e-11 * energy(&start));
    }
}

#[test]
fn source_resistance_must_be_positive() {
    for ohms in [0., -1., f64::NAN] {
        let result: Result<LinearMode<5>, _> = piezo_mode(&load(), source(1., ohms));
        assert_eq!(result.unwrap_err(), ModeError::Input);
    }
}
