//! Plate resonator against a direct solution of its boundary-value problem, and
//! its equivalent circuit against the exact impedance.
use aequitas::systems::si::quantities::{AcousticImpedance, Area, MassDensity, Velocity};
use electra_ac::{
    Capacitance, Complex64, Dimensionless, Frequency, Length, Permittivity, PortImpedance,
    piezo::{Faces, Plate, PlateError, PlateSpec},
};
use std::f64::consts::FRAC_PI_2;

fn spec(k: f64, q: f64) -> PlateSpec {
    PlateSpec {
        area: Area::from_base(1e-4),
        thickness: Length::from_base(1e-3),
        density: MassDensity::from_base(7750.),
        velocity: Velocity::from_base(4350.),
        permittivity: Permittivity::from_base(7.35e-9),
        coupling: Dimensionless::from_base(k),
        quality: Dimensionless::from_base(q),
    }
}
fn faces(front: f64, back: f64) -> Faces {
    Faces {
        front: AcousticImpedance::from_base(front),
        back: AcousticImpedance::from_base(back),
    }
}
fn ohms(z: PortImpedance) -> Complex64 {
    match z {
        PortImpedance::Finite(z) => z.into_base(),
        PortImpedance::Open => panic!("open port"),
    }
}
fn far(a: Complex64, b: Complex64) -> f64 {
    (a.re - b.re).hypot(a.im - b.im) / b.re.hypot(b.im)
}

/// Frequency and loads, then the impedance from mpmath with 50 digits. Far below
/// resonance `1 - cos(theta)` loses every digit: at 1 mHz the plate used to show the
/// reactance of its clamped capacitance, 32 % more than that of the free plate.
#[test]
fn low_frequency_impedance_keeps_the_free_capacitance() {
    let plate = Plate::new(spec(0.49, 75.)).unwrap();
    for (f, front, back, re, im) in [
        (1e-3, 0., 0., 693084981.4702161, -164555963929.72745),
        (1e-3, 1.48e6, 3e6, 693084983.6766857, -164555963929.7863),
        (1., 0., 0., 693084.981470457, -164555963.92971842),
        (1., 1.48e6, 3e6, 693087.1879401139, -164555963.98856503),
        (1e3, 0., 0., 693.0852224271317, -164555.95489545044),
        (1e3, 1.48e6, 3e6, 695.2918063956204, -164556.01072012228),
        (2e6, 1.48e6, 3e6, 62.83516032325742, -4.708502199383883),
    ] {
        let z = plate.impedance(Frequency::from_base(f), faces(front, back));
        let z = ohms(z.unwrap());
        assert!((z.re / re - 1.).abs() < 1e-13, "{f:e} Hz: {z:?} for {re}");
        assert!((z.im / im - 1.).abs() < 1e-13, "{f:e} Hz: {z:?} for {im}");
    }
}

/// References: NumPy solution of T = c u' - h D, E = -h u' + D / eps with
/// c = c0 (1 + j/Q) and T = -Z du/dt on each face, for unit current.
#[test]
fn exact_impedance_solves_the_boundary_value_problem() {
    let plate = Plate::new(spec(0.49, 75.)).unwrap();
    for (f, front, back, re, im) in [
        (1e5, 0., 0., 6.955021100582552, -1.644654323966462e3),
        (1.9e6, 1.48e6, 0., 1.574475692128092e1, -1.741257167851968e1),
        (
            2.175e6,
            1.48e6,
            6e6,
            1.253895832310585e2,
            -9.952215118789726e1,
        ),
        (6.4e6, 2e7, 3e6, 4.505030397654362, -3.280237611983699e1),
    ] {
        let z = ohms(
            plate
                .impedance(Frequency::from_base(f), faces(front, back))
                .unwrap(),
        );
        assert!(far(z, Complex64::new(re, im)) < 1e-11, "{f:e}: {z:?}");
    }
    assert!(matches!(
        plate.impedance(Frequency::default(), Faces::default()),
        Ok(PortImpedance::Open)
    ));
}

#[test]
fn free_modes_expand_the_exact_impedance() {
    // Nearly lossless: the circuit is the partial-fraction expansion of the plate.
    for k in [0.05, 0.3, 0.49, 0.7, 0.95] {
        let plate = Plate::new(spec(k, 1e9)).unwrap();
        let c0 = plate.clamped().into_base();
        let modes: Vec<f64> = (0..20_000)
            .map(|n| {
                plate
                    .mode(n, Faces::default())
                    .unwrap()
                    .branch
                    .capacitance
                    .into_base()
            })
            .collect();
        // Every mode together makes the free capacitance.
        let sum: f64 = modes.iter().sum();
        let tail = 8. * k * k * c0 / (4. * FRAC_PI_2 * FRAC_PI_2) / (4. * 20_000.);
        assert!(
            ((c0 + sum + tail) * (1. - k * k) / c0 - 1.).abs() < 1e-8,
            "k = {k}"
        );
        // Weak coupling: C_n = 8 k^2 C0 / (n pi)^2.
        if k == 0.05 {
            assert!((modes[1] * 9. / modes[0] - 1.).abs() < 2. * k * k);
        }
        // Below, between and above the first resonances.
        let element = plate.bvd::<6>(Faces::default()).unwrap();
        for part in [0.3, 0.8, 1.1, 1.7, 2.4] {
            let f = Frequency::from_base(part * plate.parallel_resonance().into_base());
            let exact = ohms(plate.impedance(f, Faces::default()).unwrap());
            let circuit = ohms(element.at(f).unwrap());
            assert!(
                far(circuit, exact) < 5e-3,
                "k = {k}, {part}: {}",
                far(circuit, exact)
            );
        }
    }
}

#[test]
fn loaded_mode_approaches_the_exact_plate_as_the_load_softens() {
    let plate = Plate::new(spec(0.49, 400.)).unwrap();
    let miss = |z: f64| {
        let load = faces(z, 0.);
        let f = plate.series_resonance(0);
        let element = plate.bvd::<4>(load).unwrap();
        far(
            ohms(element.at(f).unwrap()),
            ohms(plate.impedance(f, load).unwrap()),
        )
    };
    // Water on ceramic, then half and a quarter of its impedance.
    assert!(miss(1.48e6) < 0.03);
    assert!(miss(0.74e6) < 0.55 * miss(1.48e6));
    assert!(miss(0.37e6) < 0.55 * miss(0.74e6));
}

#[test]
fn front_pressure_and_power_agree_with_the_exact_plate() {
    let plate = Plate::new(spec(0.49, 75.)).unwrap();
    let mode = plate.mode(0, faces(1.48e6, 0.)).unwrap();
    // Exact: 3.947857096870e5 Pa per ampere of total current at 1.9 MHz.
    let f = Frequency::from_base(1.9e6);
    let element = plate.bvd::<4>(faces(1.48e6, 0.)).unwrap();
    let y = element.motional_admittance(f).unwrap()[0].into_base();
    let z = ohms(element.at(f).unwrap());
    let motional = (y * z).re.hypot((y * z).im);
    let pressure = mode.front_pressure.into_base() * motional;
    assert!(
        (pressure / 3.947857096870e5 - 1.).abs() < 0.03,
        "{pressure:e}"
    );
    // I^2 R share / 2 = p^2 A / (2 Z).
    let share = mode.front_share.into_base();
    let p = mode.front_pressure.into_base();
    let ratio = p * p * 1e-4 / 1.48e6 / (mode.branch.resistance.into_base() * share);
    assert!((ratio - 1.).abs() < 1e-12);
    // The exact plate radiates p^2 A / 2 Z of the electrical input at 1.9 MHz.
    let exact = 3.947857096870e5_f64.powi(2) * 1e-4 / 1.48e6 / 1.574475692128092e1;
    assert!((share / exact - 1.).abs() < 0.01, "{share} {exact}");
}

#[test]
fn resonances_and_input_checks() {
    let plate = Plate::new(spec(0.49, 75.)).unwrap();
    assert!((plate.parallel_resonance().into_base() / 2.175e6 - 1.).abs() < 1e-15);
    // k^2 = (pi/2) (fs/fp) tan((pi/2) (1 - fs/fp)), IEEE Std 176.
    // High modes approach the odd harmonics, up to the largest index.
    let top = plate.series_resonance(u32::MAX).into_base() / 2.175e6;
    assert!((top / (2. * f64::from(u32::MAX) + 1.) - 1.).abs() < 1e-9);
    let ratio = plate.series_resonance(0).into_base() / 2.175e6;
    let k2 = FRAC_PI_2 * ratio * (FRAC_PI_2 * (1. - ratio)).tan();
    assert!((k2 / 0.49_f64.powi(2) - 1.).abs() < 1e-13);
    let c = plate.clamped();
    assert_eq!(c, Capacitance::from_base(7.35e-9 * 1e-4 / 1e-3));
    assert_eq!(Plate::new(spec(1., 75.)).unwrap_err(), PlateError::Coupling);
    assert_eq!(Plate::new(spec(0.5, 0.)).unwrap_err(), PlateError::Material);
    assert_eq!(plate.mode(0, faces(-1., 0.)).unwrap_err(), PlateError::Load);
}
