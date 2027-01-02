//! Independent radiation probes.
use aequitas::systems::si::quantities::{
    Acceleration, AngularFrequency, Area, Capacitance, Dimensionless, ElectricPotential, Force,
    Mass, Time, Velocity,
};
use electra_ac::piezo::ForceFactor;
use electra_circuit::piezo::{
    AcousticLoadChannel, CouplingConfig, ElementAcceleration, ElementDrive, ElementModalForce,
    ModalElement, ModalModeEntry, ModalPiezoArray, ModalTable, RadiationImpedanceChannel,
};
fn instant(t: Time) -> electra_circuit::Instant {
    electra_circuit::Instant::new(t).unwrap()
}

fn sample(a: f64, v: &[f64]) -> ElementAcceleration {
    ElementAcceleration {
        element: 0,
        modal_velocities: v.iter().copied().map(Velocity::from_base).collect(),
        surface_velocity: Velocity::from_base(v.iter().sum()),
        modal_accelerations: vec![Acceleration::from_base(a)],
        surface_acceleration: Acceleration::from_base(a),
    }
}
fn channel() -> RadiationImpedanceChannel {
    RadiationImpedanceChannel::new(1, 1, vec![Mass::from_base(0.)], vec![1.], vec![0.]).unwrap()
}

#[test]
fn strictly_increasing_ticks() {
    let mut ch = channel();
    let mut out = [ElementModalForce::zero(0, 1)];
    let h = 2f64.powi(-60);
    let d = Time::from_base(h);
    ch.evaluate_loads(instant(d), d, &[sample(1. / h, &[])], &mut out);
    assert_eq!(out[0].modal_forces[0].into_base(), 0.5);
    ch.evaluate_loads(
        instant(Time::from_base(2. * h)),
        d,
        &[sample(1. / h, &[])],
        &mut out,
    );
    assert_eq!(
        (out[0].modal_forces[0].into_base(), ch.committed_time()),
        (1.5, Some(instant(d)))
    );
}

#[test]
fn retry_same_and_restore() {
    let mut ch = channel();
    let mut out = [ElementModalForce::zero(0, 1)];
    let dt = Time::from_base(0.25);
    ch.evaluate_loads(instant(dt), dt, &[sample(2., &[4.])], &mut out);
    ch.commit_step(instant(dt), dt);
    ch.evaluate_loads(
        instant(Time::from_base(0.75)),
        Time::from_base(0.5),
        &[sample(-3., &[-2.])],
        &mut out,
    );
    ch.rollback_step();
    assert_eq!(ch.committed_time(), Some(instant(dt)));
    for a in [6., 10.] {
        ch.evaluate_loads(
            instant(Time::from_base(0.5)),
            dt,
            &[sample(a, &[])],
            &mut out,
        );
        assert_eq!(out[0].modal_forces[0].into_base(), 4. + 0.125 * (2. + a));
    }
    ch.evaluate_loads(
        instant(Time::from_base(0.75)),
        dt,
        &[sample(2., &[])],
        &mut out,
    );
    assert_eq!(out[0].modal_forces[0].into_base(), 7.);
    assert_eq!(ch.committed_time(), Some(instant(Time::from_base(0.5))));
}
fn mode(w: f64, z: f64) -> ModalModeEntry {
    ModalModeEntry {
        mode_shape_id: "real".into(),
        angular_frequency: AngularFrequency::from_base(w),
        damping_ratio: Dimensionless::from_base(z),
        modal_mass: Mass::from_base(1.),
        force_factor: ForceFactor::from_base(1.),
        effective_area: Area::from_base(1.),
    }
}

#[test]
fn undamped_velocity() {
    let el = ModalElement::new(
        ModalTable::new(Capacitance::from_base(1.), vec![mode(2., 0.), mode(8., 0.)])
            .unwrap()
            .into_shared(),
    );
    for dt in [
        0.001,
        0.125,
        1.,
        std::f64::consts::PI,
        std::f64::consts::PI.next_up(),
    ] {
        let (_, out) = el
            .trial_step(
                Time::from_base(dt),
                ElectricPotential::from_base(1.),
                &[Force::from_base(0.); 2],
                None,
            )
            .unwrap();
        let mut sum = 0.;
        for (m, w) in [2., 8.].into_iter().enumerate() {
            let v = 2. * (0.5_f64 * w * dt).sin().powi(2) / (dt * w * w);
            assert!((out.modal_velocities[m].into_base() - v).abs() <= 32. * f64::EPSILON * v);
            sum += v;
        }
        assert!((out.surface_velocity.into_base() - sum).abs() <= 32. * f64::EPSILON * sum);
    }
}
// From rest, integrate (exp(-a t)-exp(-b t))/(b-a) over the step and divide by h.
// Decimal references use 80-digit arithmetic.
#[test]
fn near_critical_ramp() {
    let el = ModalElement::new(
        ModalTable::new(Capacitance::from_base(1.), vec![mode(1., 1.00000009)])
            .unwrap()
            .into_shared(),
    );
    let dt = 0.05;
    let (state, _) = el
        .trial_step(
            Time::from_base(dt),
            ElectricPotential::from_base(1.),
            &[Force::from_base(0.)],
            None,
        )
        .unwrap();
    let v = state.q_dot[0];
    let critical = (1. - (1. + dt) * (-dt).exp()) / dt;
    assert!(
        v < critical && (v - 0.024182085413663602).abs() <= 48. * f64::EPSILON * v,
        "overdamped v={v} exceeds critical {critical}"
    );
}

#[test]
fn radiation_overdamped_ramp() {
    let table = ModalTable::new(Capacitance::from_base(1.), vec![mode(1., 1e8)])
        .unwrap()
        .into_shared();
    let mut array = ModalPiezoArray::new(
        table,
        vec![ElementDrive::Constant(ElectricPotential::from_base(1.))],
    )
    .unwrap()
    .with_coupling(CouplingConfig {
        max_subiterations: 1,
        ..CouplingConfig::default()
    })
    .unwrap();
    let mut ch = channel();
    let snap = array.step(Time::from_base(1e-9), &mut ch).unwrap();
    let f = snap.loads[0].modal_forces[0].into_base();
    assert!(
        (f - 4.682688269495465e-10).abs() <= 48. * f64::EPSILON * f,
        "damper force {f}, acceleration {:?}",
        snap.accelerations[0].surface_acceleration
    );
}

// Solve v=alpha*(eta V-R v) at the first endpoint, then compare dE/dt
// to input power minus damping over one drive and three ring-down periods.
#[test]
fn coarse_step_power_balance() {
    let f0 = 2.0e6_f64;
    let omega0 = std::f64::consts::TAU * f0;
    let m = 1.0e-9_f64;
    let q_mech = 20.0_f64;
    let zeta_mech = 0.5 / q_mech;
    let b_mech = 2.0 * zeta_mech * omega0 * m;
    let eta = 1.0e-4_f64;
    let r_rad = 1.5 * b_mech;
    let v_step = 10.0_f64;

    let table = std::sync::Arc::new(
        ModalTable::new(
            Capacitance::from_base(20.0e-12),
            vec![ModalModeEntry {
                mode_shape_id: "fundamental".to_string(),
                angular_frequency: AngularFrequency::from_base(omega0),
                damping_ratio: Dimensionless::from_base(zeta_mech),
                modal_mass: Mass::from_base(m),
                force_factor: ForceFactor::from_base(eta),
                effective_area: Area::from_base(1.0e-8),
            }],
        )
        .unwrap(),
    );
    let h = 1. / (8. * f0);
    let k = m * omega0.powi(2);
    let gamma = b_mech / (2. * m);
    let wd = (omega0 * omega0 - gamma * gamma).sqrt();
    let alpha =
        (1. - (-gamma * h).exp() * ((wd * h).cos() + gamma / wd * (wd * h).sin())) / (k * h);
    let expected = alpha * eta * v_step / (1. + alpha * r_rad);
    let mut ch =
        RadiationImpedanceChannel::new(1, 1, vec![Mass::from_base(0.)], vec![r_rad], vec![0.])
            .unwrap();
    let mut arr = ModalPiezoArray::new(
        table,
        vec![ElementDrive::Constant(ElectricPotential::from_base(v_step))],
    )
    .unwrap()
    .with_coupling(CouplingConfig {
        max_subiterations: 32,
        relative_tolerance: 1e-12,
        absolute_tolerance_n: 1e-18,
        relaxation: 0.7,
    })
    .unwrap();

    for n in 0..32 {
        let voltage = if n < 8 { v_step } else { 0. };
        arr.drives_mut()[0] = ElementDrive::Constant(ElectricPotential::from_base(voltage));
        let snap = arr.step(Time::from_base(h), &mut ch).unwrap();
        let q = arr.elements()[0].state().q[0];
        let v = snap.elements[0].modal_velocities[0].into_base();
        let a = snap.elements[0].modal_accelerations[0].into_base();
        let f = snap.loads[0].modal_forces[0].into_base();
        assert_eq!(f, r_rad * v);
        if n == 0 {
            assert!(
                (v - expected).abs() <= alpha * 1e-12 * f.abs() + 64. * f64::EPSILON * expected
            );
        }
        let lhs = m * v * a + k * q * v;
        let rhs = eta * voltage * v - (b_mech + r_rad) * v * v;
        let budget = (1e-12 * f.abs()).max(1e-18) * v.abs()
            + 32.
                * f64::EPSILON
                * (m * a.abs() + k * q.abs() + eta * voltage.abs() + (b_mech + r_rad) * v.abs())
                * v.abs();
        let frac = (lhs - rhs).abs() / budget;

        assert!(frac <= 1., "sample {n}, power error/budget={frac}");
    }
}

#[test]
fn next_representable_time_commits_the_latest_trial() {
    let mut ch = channel();
    let mut out = [ElementModalForce::zero(0, 1)];
    let t = 1e-8_f64;
    let d = Time::from_base(t);
    ch.evaluate_loads(instant(d), d, &[sample(0., &[-1.])], &mut out);
    ch.evaluate_loads(instant(d), d, &[sample(0., &[2.])], &mut out);
    assert_eq!(ch.committed_time(), None);
    ch.evaluate_loads(
        instant(Time::from_base(t.next_up())),
        Time::from_base(t.next_up() - t),
        &[sample(0., &[])],
        &mut out,
    );
    assert_eq!(ch.committed_time(), Some(instant(d)));
    assert_eq!(out[0].modal_forces[0].into_base(), 2.);
}

#[test]
fn separated_poles_preserve_triangular_drive_signs() {
    let mut element = ModalElement::new(
        ModalTable::new(Capacitance::from_base(1.), vec![mode(1., 1e16)])
            .unwrap()
            .into_shared(),
    );
    let h = Time::from_base(1.5);
    let force = [Force::from_base(0.)];
    let up = element
        .step_forces(h, ElectricPotential::from_base(1.), &force, None)
        .unwrap();
    let down = element
        .step_forces(h, ElectricPotential::from_base(0.), &force, None)
        .unwrap();
    // For positive decay rates a,b and g=(exp(-at)-exp(-bt))/(b-a),
    // acceleration at h is g(h)/h. At 2h subtract twice the first ramp
    // response from the continued ramp. Integrate g for velocity.
    // 100-digit references. The final velocity subtracts contributions
    // with sum of magnitudes below 4 times its magnitude. Allow gamma_64
    // per contribution, including pole, moment and state propagation.
    for (actual, expected) in [
        (up.surface_velocity.into_base(), 5e-17),
        (up.surface_acceleration.into_base(), 3.333333333333333e-17),
        (down.surface_velocity.into_base(), -2.083333333333333e-33),
        (
            down.surface_acceleration.into_base(),
            -3.3333333333333335e-17,
        ),
    ] {
        assert!(
            (actual - expected).abs() <= 128. * f64::EPSILON * expected.abs(),
            "{actual} vs {expected}"
        );
    }
}

#[test]
fn short_undamped_falling_ramp_preserves_restoring_force() {
    let mut element = ModalElement::new(
        ModalTable::new(Capacitance::from_base(1.), vec![mode(1., 0.)])
            .unwrap()
            .into_shared(),
    );
    let h = Time::from_base(1e-9);
    let force = [Force::from_base(0.)];
    element
        .step_forces(h, ElectricPotential::from_base(1.), &force, None)
        .unwrap();
    let down = element
        .step_forces(h, ElectricPotential::from_base(0.), &force, None)
        .unwrap();
    let a = down.surface_acceleration.into_base();
    let q = element.state().displacement(0).into_base();
    // At zero drive with m=k=1 and b=0, a=-q. The triangular
    // convolution has q=h²+O(h⁴), with h² smaller than one ulp at 1.
    assert!(
        q > 0. && (a + q).abs() <= 16. * f64::EPSILON * q,
        "a={a} q={q}"
    );
}

#[test]
fn contiguous_loads_commit_only_on_strict_time_advance() {
    let mut ch = channel();
    let t = 1e-8_f64;
    let mut forces = [Force::default()];
    for (at, v, committed) in [
        (t, -1., None),
        (t, 2., None),
        (t.next_up(), 3., Some(instant(Time::from_base(t)))),
    ] {
        ch.evaluate_loads_contiguous(
            instant(Time::from_base(at)),
            Time::from_base(at - t.next_down()),
            1,
            1,
            &[Velocity::from_base(v)],
            &[Acceleration::default()],
            &mut [Default::default()],
            &mut forces,
        );
        assert_eq!(ch.committed_time(), committed);
        assert_eq!(forces[0].into_base(), v);
    }
}

#[test]
fn fixed_and_contiguous_paths_retain_stiff_and_short_ramp_terms() {
    use electra_circuit::piezo::{FixedModalElement, UnloadedChannel};
    for (z, h) in [(1e16, 1.5), (0., 1e-9), (1., 0.125)] {
        let table = ModalTable::new(Capacitance::from_base(1.), vec![mode(1., z)])
            .unwrap()
            .into_shared();
        let mut fixed = FixedModalElement::<1>::from_table(&table).unwrap();
        let mut single = ModalElement::new(table.clone());
        let mut array = ModalPiezoArray::new(
            table,
            vec![ElementDrive::Constant(ElectricPotential::default())],
        )
        .unwrap()
        .with_coupling(CouplingConfig {
            max_subiterations: 1,
            ..Default::default()
        })
        .unwrap();
        let mut ws = array.workspace();
        let dt = Time::from_base(h);
        for voltage in [1., 0., -1., 0.] {
            let drive = ElectricPotential::from_base(voltage);
            let forces = [Force::default()];
            let reference = single.step_forces(dt, drive, &forces, None).unwrap();
            let stepped = fixed.step_forces(dt, drive, &forces, None).unwrap();
            array.drives_mut()[0] = ElementDrive::Constant(drive);
            array.step_into(dt, &mut UnloadedChannel, &mut ws).unwrap();
            assert_eq!(
                stepped.modal_velocities.as_slice(),
                reference.modal_velocities
            );
            assert_eq!(
                stepped.modal_accelerations.as_slice(),
                reference.modal_accelerations
            );
            assert_eq!(ws.velocities(), reference.modal_velocities);
            assert_eq!(ws.accelerations(), reference.modal_accelerations);
            assert_eq!(ws.displacements()[0], single.state().displacement(0));
        }
    }
}
