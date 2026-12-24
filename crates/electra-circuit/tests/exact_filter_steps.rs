//! Exact steps of the series RLC branch and of the buck output filter.
use electra_circuit::{
    ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{
        Capacitance, Inductance, RlcState, SeriesRlc, StepError, Time,
        power::{PowerError, SynchronousBuck},
    },
};

fn state(voltage: f64, current: f64) -> RlcState {
    RlcState {
        voltage: ElectricPotential::from_base(voltage),
        current: ElectricCurrent::from_base(current),
    }
}
fn volts(value: f64) -> ElectricPotential {
    ElectricPotential::from_base(value)
}
fn close(got: RlcState, voltage: f64, current: f64, scale: f64) {
    let (v, i) = (got.voltage.into_base(), got.current.into_base());
    assert!((v - voltage).abs() < 1e-12 * scale, "{v} {voltage}");
    assert!((i - current).abs() < 1e-12 * scale, "{i} {current}");
}

/// Under-damped branch of 2 Ω, 0.1 H and 1 mF charged to 5 V.
#[test]
fn series_branch_follows_the_closed_form() {
    let (r, l, c, u) = (2., 0.1, 1e-3, 5.);
    let model = SeriesRlc::new(
        ElectricalImpedance::from_base(r),
        Inductance::from_base(l),
        Capacitance::from_base(c),
    )
    .unwrap();
    let decay = r / (2. * l);
    let ring = (1. / (l * c) - decay * decay).sqrt();
    for t in [1e-6_f64, 3e-3, 0.0628, 0.4] {
        let envelope = (-decay * t).exp();
        let (sin, cos) = (ring * t).sin_cos();
        let voltage = u * (1. - envelope * (cos + decay / ring * sin));
        let current = u / (ring * l) * envelope * sin;
        let whole = model
            .relax(state(0., 0.), volts(u), Time::from_base(t))
            .unwrap();
        close(whole, voltage, current, u);
        let part = |start, t| model.relax(start, volts(u), Time::from_base(t)).unwrap();
        close(
            part(part(state(0., 0.), 0.3 * t), 0.7 * t),
            voltage,
            current,
            u,
        );
    }
    let backwards = model.relax(state(0., 0.), volts(1.), Time::from_base(-1.));
    assert_eq!(backwards, Err(StepError::Interval));
}

/// The midpoint step converges to the exact one with the square of its length.
#[test]
fn midpoint_steps_converge_to_the_exact_ones() {
    let stage = SynchronousBuck::new(
        Inductance::from_base(10e-6),
        Capacitance::from_base(47e-6),
        ElectricalImpedance::from_base(1.5),
    )
    .unwrap();
    let (start, bus, dt) = (state(3., 2.), volts(12.), 20e-6);
    for high in [true, false] {
        let exact = stage.relax(start, bus, high, Time::from_base(dt)).unwrap();
        let error = |steps: i32| {
            let mut now = start;
            for _ in 0..steps {
                let h = Time::from_base(dt / f64::from(steps));
                now = stage.advance(now, bus, high, h).unwrap();
            }
            (now.voltage.into_base() - exact.voltage.into_base()).abs()
        };
        let ratio = error(200) / error(400);
        assert!((ratio - 4.).abs() < 0.01, "{ratio}");
        assert!(error(400) < 1e-4);
    }
    let still = stage.relax(start, bus, true, Time::from_base(0.));
    assert_eq!(still, Err(PowerError::TimestepExhausted));
}
