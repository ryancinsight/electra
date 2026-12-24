//! Startup from zero energy, followed by streaming mean and peak-to-peak readback.
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    semiconductor::{JunctionDiode, ThermodynamicTemperature},
    transient::{
        Capacitance, Inductance, RlcState, Time,
        power::{HalfWaveRectifier, PowerError, SynchronousBuck},
    },
};

fn compare(samples: impl Iterator<Item = f64>, mean_ref: f64, ripple_ref: f64) {
    let (mut sum, mut low, mut high, mut count) = (0., f64::INFINITY, f64::NEG_INFINITY, 0);
    for v in samples {
        sum += v;
        low = low.min(v);
        high = high.max(v);
        count += 1;
    }
    let mean = sum / f64::from(count);
    let ripple = high - low;
    println!("mean {mean} ripple {ripple}");
    assert!((mean / mean_ref - 1.).abs() < 0.02 && (ripple / ripple_ref - 1.).abs() < 0.02);
}
fn rectifier() -> HalfWaveRectifier {
    let diode = JunctionDiode::new(
        ElectricCurrent::from_base(1e-12),
        Dimensionless::from_base(1.),
        ThermodynamicTemperature::from_base(300.15),
    )
    .unwrap();
    HalfWaveRectifier::new(
        diode,
        Capacitance::from_base(10e-6),
        ElectricalImpedance::from_base(100.),
    )
    .unwrap()
}
#[test]
fn half_wave_matches_ngspice_final_cycle() {
    let stage = rectifier();
    let mut state = ElectricPotential::default();
    let samples = (1..=100000).map(|k| {
        let vs = 2. * (std::f64::consts::TAU * 1e3 * f64::from(k) * 1e-7).sin();
        state = stage
            .advance(
                state,
                ElectricPotential::from_base(vs),
                Time::from_base(1e-7),
                ElectricCurrent::from_base(1e-12),
                64,
            )
            .unwrap();
        state.into_base()
    });
    compare(samples.skip(90000), 0.9807686, 0.7770946);
}
#[test]
fn synchronous_buck_matches_ngspice_final_ten_cycles() {
    let stage = SynchronousBuck::new(
        Inductance::from_base(100e-6),
        Capacitance::from_base(10e-6),
        ElectricalImpedance::from_base(5.),
    )
    .unwrap();
    let mut state = RlcState {
        voltage: ElectricPotential::default(),
        current: ElectricCurrent::default(),
    };
    let samples = (0..20000).map(|k| {
        state = stage
            .advance(
                state,
                ElectricPotential::from_base(5.),
                k % 1000 < 400,
                Time::from_base(1e-7),
            )
            .unwrap();
        state.voltage.into_base()
    });
    compare(samples.skip(10000), 1.999998, 1.876973);
}
#[test]
fn exhausted_step_and_newton_limit_are_distinct() {
    let stage = rectifier();
    let trial = |dt| {
        stage.advance(
            ElectricPotential::default(),
            ElectricPotential::from_base(2.),
            Time::from_base(dt),
            ElectricCurrent::from_base(1e-12),
            1,
        )
    };
    assert_eq!(trial(0.), Err(PowerError::TimestepExhausted));
    assert_eq!(trial(1e-6), Err(PowerError::NewtonLimit));
}

/// Steps deep into reverse breakdown and into forward conduction end within a budget that
/// one thermal voltage per step would exceed. The current out of range at the first trial
/// voltage is no error.
#[test]
fn rectifier_steps_into_breakdown() {
    let (farads, ohms, dt, tolerance) = (1e-6, 1e3, 1e-5, 1e-9);
    let diode = |breakdown: Option<(f64, f64)>| {
        let plain = JunctionDiode::new(
            ElectricCurrent::from_base(1e-14),
            Dimensionless::from_base(1.),
            ThermodynamicTemperature::from_base(300.),
        )
        .unwrap();
        match breakdown {
            Some((volts, amperes)) => plain
                .with_breakdown(
                    ElectricPotential::from_base(volts),
                    ElectricCurrent::from_base(amperes),
                    Dimensionless::from_base(1.),
                )
                .unwrap(),
            None => plain,
        }
    };
    let zener = Some((5.1, 5e-3));
    for (breakdown, old, source, want) in [
        (zener, 12., -12., Some(-6.746_69)),
        (zener, 12., -10., Some(-4.749_62)),
        (zener, 0., -24., None),
        (zener, 0., 12., None),
        (Some((50., 1e-3)), 40., -40., None),
        (None, 0., 12., None),
    ] {
        let stage = HalfWaveRectifier::new(
            diode(breakdown),
            Capacitance::from_base(farads),
            ElectricalImpedance::from_base(ohms),
        )
        .unwrap();
        let output = stage
            .advance(
                ElectricPotential::from_base(old),
                ElectricPotential::from_base(source),
                Time::from_base(dt),
                ElectricCurrent::from_base(tolerance),
                50,
            )
            .unwrap()
            .into_base();
        if let Some(want) = want {
            assert!((output - want).abs() < 1e-5, "{output} {want}");
        }
        let junction = diode(breakdown)
            .at(ElectricPotential::from_base(source - output))
            .unwrap();
        let sum = farads / dt * (output - old) + output / ohms - junction.current.into_base();
        assert!(sum.abs() <= 1.01 * tolerance, "{old} {source} {sum}");
    }
}
