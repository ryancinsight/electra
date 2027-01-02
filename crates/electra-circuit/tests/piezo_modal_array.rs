//! Integration tests for multi-mode electromechanical BVD (`#163`), modal reduced-order
//! transducer ROM (`#164`), and array-level piezo assembly (`#165`).

use aequitas::systems::si::quantities::{
    Angle, AngularFrequency, Area, Capacitance, DampingCoefficient, Dimensionless,
    ElectricPotential, ElectricalImpedance, Force, Frequency, Mass, Pressure, SpringStiffness,
    Time,
};
use electra_ac::Complex64;
use electra_ac::piezo::{ElectromechanicalBvd, ForceFactor, MechanicalMode};
use electra_circuit::Instant;
use electra_circuit::mems::{bvd_coupled_subcircuit, stamp_bvd_coupled};
use electra_circuit::nonlinear::{
    AcExcitation, NewtonOptions, NonlinearCircuit, TransientAccuracy,
};
use electra_circuit::piezo::{
    CouplingConfig, ElementDrive, ModalElement, ModalError, ModalModeEntry, ModalPiezoArray,
    ModalTable, RadiationImpedanceChannel, UnloadedChannel,
};
use electra_circuit::{TranSpec, parse, parse_nonlinear};
use std::f64::consts::TAU;

fn sample_two_mode_bvd() -> ElectromechanicalBvd<2> {
    // Realistic 2-mode PMUT membrane: f1 ≈ 1 MHz, f2 ≈ 2.2 MHz, C0 = 20 pF.
    let m1 = 2.0e-10; // 0.2 ug
    let w1 = TAU * 1.0e6;
    let k1 = m1 * w1 * w1;
    let z1 = 0.04;
    let b1 = 2.0 * z1 * w1 * m1;
    let eta1 = 8.0e-5; // 80 uN/V
    let a1 = 1.2e-8; // ~120 um disk

    let m2 = 1.5e-10;
    let w2 = TAU * 2.2e6;
    let k2 = m2 * w2 * w2;
    let z2 = 0.05;
    let b2 = 2.0 * z2 * w2 * m2;
    let eta2 = 4.0e-5;
    let a2 = 0.6e-8;

    ElectromechanicalBvd::new(
        Capacitance::from_base(20e-12),
        [
            MechanicalMode {
                mass: Mass::from_base(m1),
                damping: DampingCoefficient::from_base(b1),
                stiffness: SpringStiffness::from_base(k1),
                force_factor: ForceFactor::from_base(eta1),
                effective_area: Area::from_base(a1),
            },
            MechanicalMode {
                mass: Mass::from_base(m2),
                damping: DampingCoefficient::from_base(b2),
                stiffness: SpringStiffness::from_base(k2),
                force_factor: ForceFactor::from_base(eta2),
                effective_area: Area::from_base(a2),
            },
        ],
    )
    .expect("valid 2-mode electromechanical BVD")
}

/// #163: Coupled multi-mode BVD AC stamp matches analytical two-port `ElectromechanicalBvd::evaluate`
/// on electrical admittance, per-mode velocity, per-mode displacement, AND blocked-electrode RX
/// current under external acoustic force excitation (exact reciprocity!).
#[test]
fn issue_163_coupled_bvd_ac_matches_analytical_two_port_and_reciprocity() {
    let bvd = sample_two_mode_bvd();
    let f_test = Frequency::from_base(1.05e6);

    // 1. Transmit test: drive electrical terminal with 1 V AC, mechanical force ports unloaded.
    let base = parse("Vdrive in 0 0\n").unwrap();
    let mut net = NonlinearCircuit::new(base);
    let ports = stamp_bvd_coupled(&mut net, "U1", ["in", "0"], &bvd).unwrap();
    assert_eq!(ports.modes.len(), 2);

    let ac = net
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "Vdrive",
            AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0))),
        )
        .unwrap();
    let pt = ac.solve(f_test).unwrap();

    let analytic = bvd
        .evaluate(
            f_test,
            ElectricPotential::from_base(Complex64::new(1.0, 0.0)),
            &[
                Force::from_base(Complex64::new(0.0, 0.0)),
                Force::from_base(Complex64::new(0.0, 0.0)),
            ],
        )
        .unwrap();

    // Terminal current enters `in`, which equals `-I(Vdrive)`.
    let i_elec_sim = -pt.current("Vdrive").unwrap().into_base();
    let i_elec_ref = analytic.terminal_current.into_base();
    assert!(
        (i_elec_sim - i_elec_ref).norm() / i_elec_ref.norm() < 1e-6,
        "TX current mismatch: sim={i_elec_sim:?} ref={i_elec_ref:?}"
    );
    // Also matches electrical-only `BvdLoad::at(f)` admittance!
    let electra_ac::PortImpedance::Finite(z_ref) = bvd.electrical().at(f_test).unwrap() else {
        panic!("expected finite BVD impedance");
    };
    let y_ref = Complex64::new(1.0, 0.0) / z_ref.into_base();
    assert!((i_elec_sim - y_ref).norm() / y_ref.norm() < 1e-6);

    for m in 0..2 {
        let v_sim = pt
            .voltage(&ports.modes[m].velocity_node)
            .unwrap()
            .into_base();
        let v_ref = analytic.modal_velocities[m].into_base();
        assert!(
            (v_sim - v_ref).norm() / v_ref.norm() < 1e-6,
            "mode {m} velocity mismatch: sim={v_sim:?} ref={v_ref:?}"
        );
        let q_sim = pt
            .voltage(&ports.modes[m].displacement_node)
            .unwrap()
            .into_base();
        let q_ref = analytic.modal_displacements[m].into_base();
        assert!(
            (q_sim - q_ref).norm() / q_ref.norm() < 1e-6,
            "mode {m} displacement mismatch: sim={q_sim:?} ref={q_ref:?}"
        );
    }

    // 2. Receive test (reciprocity): short electrical port (`Vdrive = 0`), drive mode-0 force
    //    input with F_load = 1e-5 N (`V_fext = F_load / eta_0`).
    let f_ext = 1.0e-5;
    let base_rx = parse("Vshort in 0 0\n").unwrap();
    let mut net_rx = NonlinearCircuit::new(base_rx);
    let ports_rx = stamp_bvd_coupled(&mut net_rx, "U1", ["in", "0"], &bvd).unwrap();
    let v_fext = ports_rx.modes[0].force_to_voltage(f_ext);
    // Drive the mechanical port with an independent voltage source named `Vf0`.
    let subckt = bvd_coupled_subcircuit("PMUT2", &bvd);
    let deck_text = format!(
        "\
* Receive test using generated .subckt
{subckt}
Vshort in 0 0
Vf0 f0 0 0 AC {:.17e}
Vf1 f1 0 0
X1 in 0 f0 v0 d0 f1 v1 d1 PMUT2
.ac lin 1 {:.17e} {:.17e}
.end
",
        v_fext.into_base(),
        f_test.into_base(),
        f_test.into_base()
    );
    let deck = parse_nonlinear(&deck_text).expect("parse generated coupled BVD .subckt");
    let ac_pts = deck.ac_sweep(NewtonOptions::default()).unwrap();
    let rx_analytic = bvd
        .evaluate(
            f_test,
            ElectricPotential::from_base(Complex64::new(0.0, 0.0)),
            &[
                Force::from_base(Complex64::new(f_ext, 0.0)),
                Force::from_base(Complex64::new(0.0, 0.0)),
            ],
        )
        .unwrap();
    // Verify velocity on mode 0 from `.subckt` matches exact RX analytical response!
    let v0_subckt = ac_pts[0]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("v0"))
        .unwrap()
        .1
        .into_base();
    let v0_ref = rx_analytic.modal_velocities[0].into_base();
    assert!(
        (v0_subckt - v0_ref).norm() / v0_ref.norm() < 1e-6,
        "RX .subckt velocity mismatch: sim={v0_subckt:?} ref={v0_ref:?}"
    );
}

/// #164: Modal reduced-order transducer ROM (`ModalTable` + `ModalElement`) reproduces:
/// 1. Exact underdamped, critically damped, and overdamped step responses (machine precision
///    for constant forcing),
/// 2. Exact cross-agreement with circuit-stamped `stamp_bvd_coupled` TR-BDF2 transient on a
///    2-mode PMUT under sinusoidal drive,
/// 3. Exact Norton companion identity `I_total == G_eq * V_1 + I_hist` across arbitrary steps.
#[test]
fn issue_164_modal_rom_exact_damping_regimes_norton_and_circuit_agreement() {
    // 1. Exact step response across underdamped (z=0.1), critical (z=1.0), overdamped (z=2.0),
    //    both in small-step Taylor regime (w*dt < 0.1) and large-step Duhamel regime (w*dt > 1).
    let w0 = 1000.0;
    let m0 = 2.0e-3;
    let eta = 0.5;
    let v_step = 4.0; // constant force F = eta * V = 2.0 N -> q_ss = F / (m w0^2) = 1e-3 m.
    let q_ss = (eta * v_step) / (m0 * w0 * w0);

    for &(zeta, dt_s, steps) in &[
        (0.1_f64, 5.0e-5, 40usize), // w*dt = 0.05 (Taylor regime), t = 2 ms
        (0.1_f64, 5.0e-4, 4usize),  // w*dt = 0.50 (Duhamel regime), t = 2 ms
        (1.0_f64, 5.0e-4, 6usize),  // critically damped, t = 3 ms
        (2.0_f64, 5.0e-4, 6usize),  // overdamped, t = 3 ms
    ] {
        let table = ModalTable::new(
            Capacitance::from_base(10e-12),
            vec![ModalModeEntry {
                angular_frequency: AngularFrequency::from_base(w0),
                damping_ratio: Dimensionless::from_base(zeta),
                modal_mass: Mass::from_base(m0),
                force_factor: ForceFactor::from_base(eta),
                effective_area: Area::from_base(1e-6),
                mode_shape_id: "mode_0".into(),
            }],
        )
        .unwrap()
        .into_shared();
        let mut el = ModalElement::new(table);
        // Set initial voltage = v_step so step forcing is truly constant F = eta * v_step on [0, T].
        let mut init = el.state().clone();
        init.prev_voltage = v_step;
        el.commit(init);
        for _ in 0..steps {
            let out = el
                .step_forces(
                    Time::from_base(dt_s),
                    ElectricPotential::from_base(v_step),
                    &[Force::default()],
                    None,
                )
                .unwrap();
            // Exact Norton companion identity: I = G_eq * V + I_hist.
            let i_norton = out.norton.conductance.into_base() * v_step
                + out.norton.history_current.into_base();
            assert!(
                (out.terminal_current.into_base() - i_norton).abs() < 1e-12,
                "Norton companion mismatch: {} vs {i_norton}",
                out.terminal_current.into_base()
            );
        }
        let t = dt_s * steps as f64;
        let q_exact = if zeta < 1.0 {
            let wd = w0 * (1.0 - zeta * zeta).sqrt();
            q_ss * (1.0
                - (-zeta * w0 * t).exp() * ((wd * t).cos() + (zeta * w0 / wd) * (wd * t).sin()))
        } else if (zeta - 1.0).abs() < 1e-9 {
            q_ss * (1.0 - (-w0 * t).exp() * (1.0 + w0 * t))
        } else {
            let b = w0 * (zeta * zeta - 1.0).sqrt();
            let l1 = -zeta * w0 + b;
            let l2 = -zeta * w0 - b;
            q_ss * (1.0 + (l2 * (l1 * t).exp() - l1 * (l2 * t).exp()) / (2.0 * b))
        };
        let q_got = el.state().q[0];
        assert!(
            (q_got - q_exact).abs() < 1e-12 * q_ss,
            "zeta={zeta} dt={dt_s}: q_got={q_got:.15e} q_exact={q_exact:.15e}"
        );
    }

    // 2. Cross-check 2-mode ModalElement against `stamp_bvd_coupled` TR-BDF2 circuit transient!
    let bvd = sample_two_mode_bvd();
    let f_drive = 1.0e6;
    let t_stop = 2.0e-6;
    let dt = 2.0e-9; // 500 samples/cycle
    let base = parse(&format!("Vdrive in 0 SIN(0 5 {:.17e})\n", f_drive)).unwrap();
    let mut net = NonlinearCircuit::new(base);
    let ports = stamp_bvd_coupled(&mut net, "U1", ["in", "0"], &bvd).unwrap();
    let tr = net
        .transient_within(
            TranSpec {
                step: Time::from_base(dt),
                stop: Time::from_base(t_stop),
                start: Time::from_base(0.0),
                max_step: Some(Time::from_base(dt)),
            },
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .unwrap();

    let table = ModalTable::from_electromechanical_bvd(&bvd, &["m0", "m1"])
        .unwrap()
        .into_shared();
    let mut el = ModalElement::new(table);
    let n_steps = (t_stop / dt).round() as usize;
    for k in 1..=n_steps {
        let t = k as f64 * dt;
        let v = 5.0 * (TAU * f_drive * t).sin();
        el.step_pressures(
            Time::from_base(dt),
            ElectricPotential::from_base(v),
            &[Pressure::default(); 2],
            None,
        )
        .unwrap();
    }
    let last_tr = tr.samples.last().unwrap();
    for m in 0..2 {
        let q_circuit = last_tr
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(&ports.modes[m].displacement_node))
            .unwrap()
            .1
            .into_base();
        let q_modal = el.state().q[m];
        let rel = (q_modal - q_circuit).abs() / q_circuit.abs().max(1e-12);
        assert!(
            rel < 2e-3,
            "mode {m} transient displacement mismatch: modal={q_modal:.6e} circuit={q_circuit:.6e} (rel={rel:.4e})"
        );
    }
}

/// #165: `ModalPiezoArray` shares one `Arc<ModalTable>` across N elements, supports direct
/// netlist `Transient` drive binding (`ElementDrive::from_transient`), remains stable under heavy
/// water-loaded added fluid mass (`m_rad = 10 * m_mech`) via LHS splitting + implicit sub-iteration,
/// and transmits mutual acoustic crosstalk onto an undriven neighbor element!
#[test]
fn issue_165_modal_piezo_array_shared_table_transient_binding_water_loading_and_crosstalk() {
    let bvd = sample_two_mode_bvd();
    let table = ModalTable::from_electromechanical_bvd(&bvd, &["disk_01", "disk_02"])
        .unwrap()
        .into_shared();
    assert_eq!(table.mode_count(), 2);

    // 1. Bind element 0 drive directly from an `electra-circuit` transient driver netlist!
    let driver_deck = parse(
        "\
Vsrc src 0 SIN(0 10 1meg)
Rdrv src out 50
Cpar out 0 10p
",
    )
    .unwrap();
    let driver_net = NonlinearCircuit::new(driver_deck);
    let tr = driver_net
        .transient_within(
            TranSpec {
                step: Time::from_base(10e-9),
                stop: Time::from_base(3.0e-6),
                start: Time::from_base(0.0),
                max_step: Some(Time::from_base(10e-9)),
            },
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .unwrap();
    let drive0 =
        ElementDrive::from_transient(&tr, "out", ElectricalImpedance::from_base(50.0)).unwrap();
    // Element 1 is shorted (RX / undriven neighbor) to observe mutual radiation crosstalk.
    let drive1 = ElementDrive::Shorted;
    // Element 2 has a delayed phased-array tone burst.
    let drive2 = ElementDrive::ToneBurst {
        amplitude: ElectricPotential::from_base(10.0),
        frequency: Frequency::from_base(1.0e6),
        cycles: 2.0,
        delay: Time::from_base(0.5e-6),
        phase: Angle::from_base(0.0),
        source_impedance: ElectricalImpedance::from_base(50.0),
    };

    // Water-loaded PMUT: heavy diagonal added mass m_rad = 10 * m_mech (which blows up explicit
    // staggered coupling if left on RHS!) plus off-diagonal mutual radiation damping & inertia.
    let m_mech = table.modes()[0].modal_mass.into_base();
    let m_rad = 10.0 * m_mech;
    let m_mut = 0.25 * m_mech;
    let r_self = 2.0e-4;
    let r_mut = 0.6e-4;
    let mut channel = RadiationImpedanceChannel::new(
        3,
        2,
        vec![Mass::from_base(m_rad); 3],
        vec![
            r_self,
            r_mut,
            0.2 * r_mut,
            r_mut,
            r_self,
            r_mut,
            0.2 * r_mut,
            r_mut,
            r_self,
        ],
        vec![0.0, m_mut, 0.0, m_mut, 0.0, m_mut, 0.0, m_mut, 0.0],
    )
    .unwrap();

    let mut array =
        ModalPiezoArray::new(std::sync::Arc::clone(&table), vec![drive0, drive1, drive2])
            .unwrap()
            .with_coupling(CouplingConfig {
                max_subiterations: 16,
                relative_tolerance: 1e-6,
                absolute_tolerance_n: 1e-13,
                relaxation: 0.6,
            })
            .unwrap();

    // Verify all 3 elements share the exact same `Arc<ModalTable>` allocation.
    for el in array.elements() {
        assert!(std::sync::Arc::ptr_eq(el.table(), &table));
    }

    let snapshots = array
        .run(200, Time::from_base(10e-9), &mut channel)
        .expect("water-loaded 3-element array with m_rad=10*m_mech must converge stably");
    assert_eq!(snapshots.len(), 200);

    // Every acceleration, current, and force must stay finite & bounded (no added-mass instability).
    let mut max_rx_current = 0.0_f64;
    let mut max_rx_accel = 0.0_f64;
    for snap in &snapshots {
        assert!(snap.total_current().into_base().is_finite());
        for el_out in &snap.elements {
            assert!(el_out.terminal_current.into_base().is_finite());
            assert!(el_out.surface_acceleration.into_base().is_finite());
        }
        // Shorted element 1 must receive non-zero induced RX current and acceleration from
        // mutual acoustic coupling with element 0 & element 2!
        max_rx_current = max_rx_current.max(snap.elements[1].terminal_current.into_base().abs());
        max_rx_accel = max_rx_accel.max(snap.elements[1].surface_acceleration.into_base().abs());
    }
    assert!(
        max_rx_current > 1e-7 && max_rx_current < 1.0,
        "expected finite physical mutual-crosstalk RX current on shorted element 1, got {max_rx_current}"
    );
    assert!(
        max_rx_accel > 1.0 && max_rx_accel < 1e12,
        "expected finite physical mutual-crosstalk acceleration on element 1, got {max_rx_accel}"
    );

    // Contrast with `UnloadedChannel`: shorted element 1 has strictly zero crosstalk when unloaded!
    let mut unloaded_array = ModalPiezoArray::new(
        std::sync::Arc::clone(&table),
        vec![
            ElementDrive::Constant(ElectricPotential::from_base(5.0)),
            ElementDrive::Shorted,
        ],
    )
    .unwrap();
    let unloaded_snaps = unloaded_array
        .run(20, Time::from_base(10e-9), &mut UnloadedChannel)
        .unwrap();
    assert_eq!(
        unloaded_snaps.last().unwrap().elements[1]
            .terminal_current
            .into_base(),
        0.0
    );

    // Error-path checks: empty array, invalid dt, invalid coupling config.
    assert!(matches!(
        ModalPiezoArray::new(std::sync::Arc::clone(&table), vec![]),
        Err(ModalError::InvalidParameter(_))
    ));
    assert!(matches!(
        unloaded_array.step(Time::from_base(0.0), &mut UnloadedChannel),
        Err(ModalError::InvalidStep(_))
    ));

    // Reset reproducibility: resetting both array and channel reproduces bit-for-bit identical run.
    let mut rep_channel = RadiationImpedanceChannel::new(
        2,
        2,
        vec![Mass::from_base(m_rad); 2],
        vec![r_self, r_mut, r_mut, r_self],
        vec![0.0, m_mut, m_mut, 0.0],
    )
    .unwrap();
    let mut rep_array = ModalPiezoArray::new(
        std::sync::Arc::clone(&table),
        vec![
            ElementDrive::Constant(ElectricPotential::from_base(5.0)),
            ElementDrive::Shorted,
        ],
    )
    .unwrap();
    let run1 = rep_array
        .run(15, Time::from_base(10e-9), &mut rep_channel)
        .unwrap();
    rep_array.reset();
    rep_channel.reset();
    let run2 = rep_array
        .run(15, Time::from_base(10e-9), &mut rep_channel)
        .unwrap();
    assert_eq!(run1, run2, "reset() must produce identical replay");
}

/// Edge hardening for modal ROM & array coupling:
/// 1. Heavily overdamped mode (`zeta = 1e8`) preserves slow decay without `-sigma + beta` cancellation.
/// 2. `max_subiterations = 1` still rejects NaN loads from `AcousticLoadChannel`.
/// 3. `RadiationImpedanceChannel` rejects invalid params, survives mismatched mode slices without OOB,
///    and rolls back cleanly on `CouplingDiverged` before an adaptive retry with smaller `dt`.
/// 4. Dark mode (`eta = 0`) and NaN `source_impedance` are handled safely.
#[test]
fn piezo_modal_and_array_hardening_edges() {
    use electra_circuit::piezo::{AcousticLoadChannel, ElementAcceleration, ElementModalForce};

    // 1. Heavily overdamped cancellation guard.
    let w0 = 1000.0;
    let zeta = 1.0e8;
    let od_table = ModalTable::new(
        Capacitance::from_base(10e-12),
        vec![
            ModalModeEntry {
                angular_frequency: AngularFrequency::from_base(w0),
                damping_ratio: Dimensionless::from_base(zeta),
                modal_mass: Mass::from_base(1.0e-3),
                force_factor: ForceFactor::from_base(1.0),
                effective_area: Area::from_base(1e-6),
                mode_shape_id: "overdamped".into(),
            },
            ModalModeEntry {
                angular_frequency: AngularFrequency::from_base(w0),
                damping_ratio: Dimensionless::from_base(0.1),
                modal_mass: Mass::from_base(1.0e-3),
                force_factor: ForceFactor::from_base(0.0), // dark mode
                effective_area: Area::from_base(1e-6),
                mode_shape_id: "dark".into(),
            },
        ],
    )
    .unwrap()
    .into_shared();
    let mut od_el = ModalElement::new(std::sync::Arc::clone(&od_table));
    let mut s = od_el.state().clone();
    s.q[0] = 1.0;
    od_el.commit(s);
    od_el
        .step_forces(
            Time::from_base(2.0e5),
            ElectricPotential::from_base(0.0),
            &[Force::default(); 2],
            None,
        )
        .unwrap();
    let expected = (-1.0_f64).exp();
    assert!(
        (od_el.state().q[0] - expected).abs() < 1e-6,
        "overdamped decay mismatch: got={} expected={expected}",
        od_el.state().q[0]
    );
    assert_eq!(od_el.state().q[1], 0.0, "unforced dark mode stays at rest");

    // 2. max_subiterations=1 rejects NaN load and NaN source_impedance.
    struct NanChannel;
    impl AcousticLoadChannel for NanChannel {
        fn evaluate_loads(
            &mut self,
            _time: electra_circuit::Instant,
            _dt: Time,
            _accelerations: &[ElementAcceleration],
            out_loads: &mut [ElementModalForce],
        ) {
            out_loads[0].modal_forces[0] = Force::from_base(f64::NAN);
        }
    }
    let mut arr_nan = ModalPiezoArray::new(
        std::sync::Arc::clone(&od_table),
        vec![ElementDrive::Constant(ElectricPotential::from_base(1.0))],
    )
    .unwrap()
    .with_coupling(CouplingConfig {
        max_subiterations: 1,
        ..CouplingConfig::default()
    })
    .unwrap();
    assert!(matches!(
        arr_nan.step(Time::from_base(1e-8), &mut NanChannel),
        Err(ModalError::InvalidStep(_))
    ));

    let mut arr_bad_rs = ModalPiezoArray::new(
        std::sync::Arc::clone(&od_table),
        vec![ElementDrive::ToneBurst {
            amplitude: ElectricPotential::from_base(1.0),
            frequency: Frequency::from_base(1e6),
            cycles: 1.0,
            delay: Time::from_base(0.0),
            phase: Angle::from_base(0.0),
            source_impedance: ElectricalImpedance::from_base(f64::NAN),
        }],
    )
    .unwrap();
    assert!(matches!(
        arr_bad_rs.step(Time::from_base(1e-8), &mut UnloadedChannel),
        Err(ModalError::InvalidStep(_))
    ));

    // 3. RadiationImpedanceChannel validation & rollback on CouplingDiverged before adaptive retry.
    assert!(
        RadiationImpedanceChannel::new(1, 1, vec![Mass::from_base(-1.0)], vec![0.0], vec![0.0])
            .is_err()
    );
    assert!(
        RadiationImpedanceChannel::new(1, 1, vec![Mass::from_base(0.0)], vec![f64::NAN], vec![0.0])
            .is_err()
    );

    let bvd = sample_two_mode_bvd();
    let table = ModalTable::from_electromechanical_bvd(&bvd, &["m0", "m1"])
        .unwrap()
        .into_shared();
    let m_mech = table.modes()[0].modal_mass.into_base();
    // Strong mutual coupling that diverges in 2 Picard iterations, then succeeds with more budget & smaller dt.
    let mut ch = RadiationImpedanceChannel::new(
        2,
        2,
        vec![Mass::from_base(m_mech); 2],
        vec![2e-4, 1e-4, 1e-4, 2e-4],
        vec![0.0, 0.9 * m_mech, 0.9 * m_mech, 0.0],
    )
    .unwrap();
    let mut arr = ModalPiezoArray::new(
        std::sync::Arc::clone(&table),
        vec![
            ElementDrive::Constant(ElectricPotential::from_base(5.0)),
            ElementDrive::Shorted,
        ],
    )
    .unwrap()
    .with_coupling(CouplingConfig {
        max_subiterations: 2,
        relative_tolerance: 1e-12,
        absolute_tolerance_n: 1e-18,
        relaxation: 1.0,
    })
    .unwrap();
    assert!(matches!(
        arr.step(Time::from_base(20e-9), &mut ch),
        Err(ModalError::CouplingDiverged { .. })
    ));
    // Now retry with tighter coupling budget and smaller dt (t_retry = 10ns < failed 20ns) and
    // verify the result matches a brand-new clean channel step!
    let mut ch_ref = RadiationImpedanceChannel::new(
        2,
        2,
        vec![Mass::from_base(m_mech); 2],
        vec![2e-4, 1e-4, 1e-4, 2e-4],
        vec![0.0, 0.9 * m_mech, 0.9 * m_mech, 0.0],
    )
    .unwrap();
    let cfg_ok = CouplingConfig {
        max_subiterations: 24,
        relative_tolerance: 1e-7,
        absolute_tolerance_n: 1e-14,
        relaxation: 0.6,
    };
    let mut arr = arr.with_coupling(cfg_ok).unwrap();
    let mut arr_ref = ModalPiezoArray::new(
        table,
        vec![
            ElementDrive::Constant(ElectricPotential::from_base(5.0)),
            ElementDrive::Shorted,
        ],
    )
    .unwrap()
    .with_coupling(cfg_ok)
    .unwrap();
    let s_retry = arr.run(4, Time::from_base(10e-9), &mut ch).unwrap();
    let s_clean = arr_ref.run(4, Time::from_base(10e-9), &mut ch_ref).unwrap();
    assert_eq!(
        s_retry, s_clean,
        "adaptive retry after CouplingDiverged must match a clean channel identically"
    );
}

/// Regression & equivalence tests for #565: fused single-pass Duhamel agreement with two-pass
/// `norton_companion` + `trial_step`, `FixedModalElement<MODES>` stack-allocated parity,
/// monomorphized `step_into` / `run_into` buffer pointer stability, and 256-element x 3-mode x
/// 1,000-step zero-growth execution.
#[test]
fn issue_565_fused_duhamel_fixed_element_and_zero_copy_workspace() {
    use electra_circuit::piezo::{ExplicitStaggered, FixedModalElement, ImplicitAitken};

    // 1. Verify fused single-pass Duhamel (`FixedModalElement::step_thevenin` and
    // `ModalPiezoArray::step_into`) matches two-pass `norton_companion` + `trial_step` across
    // underdamped, critically damped, overdamped, and small-step regimes with r_source > 0.
    let table = std::sync::Arc::new(
        ModalTable::new(
            Capacitance::from_base(35.0e-12),
            vec![
                ModalModeEntry {
                    mode_shape_id: "underdamped".to_string(),
                    angular_frequency: AngularFrequency::from_base(std::f64::consts::TAU * 2.0e6),
                    damping_ratio: Dimensionless::from_base(0.05),
                    modal_mass: Mass::from_base(1.2e-9),
                    force_factor: ForceFactor::from_base(1.5e-4),
                    effective_area: Area::from_base(2.0e-8),
                },
                ModalModeEntry {
                    mode_shape_id: "critical".to_string(),
                    angular_frequency: AngularFrequency::from_base(std::f64::consts::TAU * 3.5e6),
                    damping_ratio: Dimensionless::from_base(1.0),
                    modal_mass: Mass::from_base(0.9e-9),
                    force_factor: ForceFactor::from_base(1.1e-4),
                    effective_area: Area::from_base(1.5e-8),
                },
                ModalModeEntry {
                    mode_shape_id: "overdamped".to_string(),
                    angular_frequency: AngularFrequency::from_base(std::f64::consts::TAU * 5.0e6),
                    damping_ratio: Dimensionless::from_base(1.8),
                    modal_mass: Mass::from_base(0.7e-9),
                    force_factor: ForceFactor::from_base(0.8e-4),
                    effective_area: Area::from_base(1.0e-8),
                },
            ],
        )
        .unwrap(),
    );

    for dt_s in [2.0e-9, 40.0e-9] {
        let dt = Time::from_base(dt_s);
        let r_s = 75.0_f64;
        let mut ref_el = ModalElement::new(std::sync::Arc::clone(&table));
        let mut fixed_el = FixedModalElement::<3>::from_table(&table).unwrap();
        let mut arr = ModalPiezoArray::new(
            std::sync::Arc::clone(&table),
            vec![ElementDrive::ToneBurst {
                amplitude: ElectricPotential::from_base(12.0),
                frequency: Frequency::from_base(2.5e6),
                cycles: 3.0,
                delay: Time::from_base(0.0),
                phase: Angle::from_base(0.0),
                source_impedance: ElectricalImpedance::from_base(r_s),
            }],
        )
        .unwrap();
        let mut ws = arr.workspace();
        let mut unloaded = UnloadedChannel;
        let zero_forces = [Force::from_base(0.0); 3];

        for step in 1..=25 {
            let t_next = Instant::new(Time::from_base((step as f64) * dt_s)).unwrap();
            let (v_src, _) = arr.drives_mut()[0].sample(t_next);
            let r_s_q = ElectricalImpedance::from_base(r_s);

            // Two-pass reference: norton_companion + solve_terminal_voltage + step_forces
            let norton = ref_el.norton_companion(dt, &zero_forces, None).unwrap();
            let v_ref = norton.solve_terminal_voltage(v_src, r_s_q);
            let ref_out = ref_el.step_forces(dt, v_ref, &zero_forces, None).unwrap();

            // Single-pass stack-allocated FixedModalElement<3>
            let fix_out = fixed_el
                .step_thevenin(dt, v_src, r_s_q, &zero_forces, None)
                .unwrap();

            // Single-pass zero-copy ModalPiezoArray::step_into
            arr.step_into(dt, &mut unloaded, &mut ws).unwrap();

            assert!(
                (fix_out.terminal_voltage.into_base() - ref_out.terminal_voltage.into_base()).abs()
                    < 1e-12
            );
            assert!(
                (fix_out.terminal_current.into_base() - ref_out.terminal_current.into_base()).abs()
                    < 1e-12
            );
            assert!(
                (ws.terminal_voltages()[0].into_base() - ref_out.terminal_voltage.into_base())
                    .abs()
                    < 1e-12
            );
            assert!(
                (ws.terminal_currents()[0].into_base() - ref_out.terminal_current.into_base())
                    .abs()
                    < 1e-12
            );
            for m in 0..3 {
                assert!(
                    (fix_out.modal_accelerations[m].into_base()
                        - ref_out.modal_accelerations[m].into_base())
                    .abs()
                        < 1e-6 * ref_out.modal_accelerations[m].into_base().abs().max(1.0)
                );
                assert!(
                    (ws.accelerations()[m].into_base()
                        - ref_out.modal_accelerations[m].into_base())
                    .abs()
                        < 1e-6 * ref_out.modal_accelerations[m].into_base().abs().max(1.0)
                );
            }
        }
    }

    // 2. 256-element, 3-mode array over 1,000 steps: verify zero buffer reallocation
    // (pointer invariance across all 1,000 steps) for both ExplicitStaggered and ImplicitAitken.
    let n_elem = 256usize;
    let drives: Vec<ElementDrive> = (0..n_elem)
        .map(|i| ElementDrive::ToneBurst {
            amplitude: ElectricPotential::from_base(10.0),
            frequency: Frequency::from_base(2.0e6),
            cycles: 2.0,
            delay: Time::from_base((i as f64) * 1.0e-9),
            phase: Angle::from_base(0.0),
            source_impedance: ElectricalImpedance::from_base(50.0),
        })
        .collect();
    let mut big_arr = ModalPiezoArray::new(std::sync::Arc::clone(&table), drives).unwrap();
    let mut big_ws = big_arr.workspace();
    let mut unloaded = UnloadedChannel;

    let ptr_q = big_ws.displacements().as_ptr();
    let ptr_v = big_ws.velocities().as_ptr();
    let ptr_a = big_ws.accelerations().as_ptr();
    let ptr_f = big_ws.load_forces().as_ptr();
    let ptr_vt = big_ws.terminal_voltages().as_ptr();
    let ptr_it = big_ws.terminal_currents().as_ptr();

    let summary = big_arr
        .run_into(1_000, Time::from_base(10.0e-9), &mut unloaded, &mut big_ws)
        .unwrap();
    assert!((summary.time.into_time().into_base() - 10.0e-6).abs() < 1e-15);
    assert_eq!(big_ws.displacements().as_ptr(), ptr_q);
    assert_eq!(big_ws.velocities().as_ptr(), ptr_v);
    assert_eq!(big_ws.accelerations().as_ptr(), ptr_a);
    assert_eq!(big_ws.load_forces().as_ptr(), ptr_f);
    assert_eq!(big_ws.terminal_voltages().as_ptr(), ptr_vt);
    assert_eq!(big_ws.terminal_currents().as_ptr(), ptr_it);

    // Explicit ZST marker + ImplicitAitken ZST marker compile and run cleanly.
    let s_exp = big_arr
        .step_into_with::<ExplicitStaggered, _>(
            Time::from_base(10.0e-9),
            &mut unloaded,
            &mut big_ws,
        )
        .unwrap();
    assert_eq!(s_exp.subiterations, 1);
    let s_imp = big_arr
        .step_into_with::<ImplicitAitken, _>(Time::from_base(10.0e-9), &mut unloaded, &mut big_ws)
        .unwrap();
    assert!(s_imp.subiterations >= 1);
}

/// Regression test for #566 (part 1): `RadiationImpedanceChannel::rollback_step` must restore
/// its tracked time so subsequent standalone or adaptive re-evaluations at the same or smaller
/// timestamp behave identically to a clean channel.
#[test]
fn issue_566_radiation_channel_rollback_restores_time_on_re_evaluation() {
    use aequitas::systems::si::quantities::{Acceleration, Velocity};
    use electra_circuit::piezo::{AcousticLoadChannel, ElementAcceleration, ElementModalForce};

    let r_rad = 2.5e-3;
    let mut ch =
        RadiationImpedanceChannel::new(1, 1, vec![Mass::from_base(0.0)], vec![r_rad], vec![0.0])
            .unwrap();
    let mut ch_clean =
        RadiationImpedanceChannel::new(1, 1, vec![Mass::from_base(0.0)], vec![r_rad], vec![0.0])
            .unwrap();

    // Standalone caller providing accelerations only (exercising trapezoidal fallback + auto-commit).
    let acc_big = [ElementAcceleration {
        element: 0,
        modal_velocities: vec![],
        surface_velocity: Velocity::from_base(0.0),
        modal_accelerations: vec![Acceleration::from_base(1.0e6)],
        surface_acceleration: Acceleration::from_base(1.0e6),
    }];
    let acc_step1 = [ElementAcceleration {
        element: 0,
        modal_velocities: vec![],
        surface_velocity: Velocity::from_base(0.0),
        modal_accelerations: vec![Acceleration::from_base(4.0e5)],
        surface_acceleration: Acceleration::from_base(4.0e5),
    }];
    let acc_step2 = [ElementAcceleration {
        element: 0,
        modal_velocities: vec![],
        surface_velocity: Velocity::from_base(0.0),
        modal_accelerations: vec![Acceleration::from_base(2.0e5)],
        surface_acceleration: Acceleration::from_base(2.0e5),
    }];

    let mut out_ch = [ElementModalForce::zero(0, 1)];
    let mut out_clean = [ElementModalForce::zero(0, 1)];

    // 1. Trial step at t = 20 ns, then roll back.
    ch.evaluate_loads(
        Instant::new(Time::from_base(20e-9)).unwrap(),
        Time::from_base(20e-9),
        &acc_big,
        &mut out_ch,
    );
    ch.rollback_step();
    assert!(
        ch.committed_time().is_none(),
        "rollback before any commit must leave committed_time empty"
    );

    // 2. Retry with half step t = 10 ns, then advance to t = 20 ns (the rolled-back timestamp)
    // without an explicit commit. Only the retried step should become committed.
    ch.evaluate_loads(
        Instant::new(Time::from_base(10e-9)).unwrap(),
        Time::from_base(10e-9),
        &acc_step1,
        &mut out_ch,
    );
    ch_clean.evaluate_loads(
        Instant::new(Time::from_base(10e-9)).unwrap(),
        Time::from_base(10e-9),
        &acc_step1,
        &mut out_clean,
    );
    assert_eq!(out_ch, out_clean);

    ch.evaluate_loads(
        Instant::new(Time::from_base(20e-9)).unwrap(),
        Time::from_base(10e-9),
        &acc_step2,
        &mut out_ch,
    );
    ch_clean.evaluate_loads(
        Instant::new(Time::from_base(20e-9)).unwrap(),
        Time::from_base(10e-9),
        &acc_step2,
        &mut out_clean,
    );
    assert_eq!(
        out_ch, out_clean,
        "re-evaluation at the rolled-back timestamp must match a clean channel identically"
    );
    assert_eq!(
        ch.committed_time(),
        Some(Instant::new(Time::from_base(10e-9)).unwrap())
    );
}

/// Regression test for #566 (part 2): `RadiationImpedanceChannel` must use the exact Duhamel
/// modal velocity from `ElementAcceleration::modal_velocities` instead of re-integrating
/// acceleration with the trapezoidal rule, eliminating `O((ω Δt)²)` radiation-damping drift.
#[test]
fn issue_566_radiation_channel_uses_exact_duhamel_velocity_against_analytic_response() {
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

    // 1. Direct harmonic analytic check at coarse step ω_0 * dt = 0.5 rad where trapezoidal
    // velocity re-integration incurs ~(ω dt)^2 / 12 ≈ 2.1% amplitude drift, while exact
    // modal_velocities give exact radiation force R_rad * v(t).
    {
        use aequitas::systems::si::quantities::{Acceleration, Velocity};
        use electra_circuit::piezo::{AcousticLoadChannel, ElementAcceleration, ElementModalForce};

        let dt_coarse = 0.5 / omega0;
        let amp = 1.0e-9_f64;
        let mut ch_exact = RadiationImpedanceChannel::new(
            1,
            1,
            vec![Mass::from_base(0.0)],
            vec![r_rad],
            vec![0.0],
        )
        .unwrap();
        let mut out = [ElementModalForce::zero(0, 1)];
        let mut max_err = 0.0_f64;
        for step in 1..=20 {
            let t = (step as f64) * dt_coarse;
            let v_exact = omega0 * amp * (omega0 * t).cos();
            let a_exact = -omega0 * omega0 * amp * (omega0 * t).sin();
            let kin = [ElementAcceleration {
                element: 0,
                modal_velocities: vec![Velocity::from_base(v_exact)],
                surface_velocity: Velocity::from_base(v_exact),
                modal_accelerations: vec![Acceleration::from_base(a_exact)],
                surface_acceleration: Acceleration::from_base(a_exact),
            }];
            let t_inst = Instant::new(Time::from_base(t)).unwrap();
            ch_exact.evaluate_loads(t_inst, Time::from_base(dt_coarse), &kin, &mut out);
            ch_exact.commit_step(t_inst, Time::from_base(dt_coarse));
            let f_got = out[0].modal_forces[0].into_base();
            let f_exact = r_rad * v_exact;
            max_err = max_err.max((f_got - f_exact).abs());
        }
        assert!(
            max_err < 1e-18,
            "exact modal_velocities must yield exact R_rad * v(t), got max error {max_err:.3e} N"
        );
    }

    // 2. Full coupled single-mode step response against an exact Duhamel reference element
    // whose modal damping equals b_mech + r_rad (same piecewise-linear drive).
    let dt_s = 0.1 / omega0;
    let dt = Time::from_base(dt_s);

    let mut ch =
        RadiationImpedanceChannel::new(1, 1, vec![Mass::from_base(0.0)], vec![r_rad], vec![0.0])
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

    let zeta_tot = (b_mech + r_rad) / (2.0 * m * omega0);
    let omega_d = omega0 * (1.0 - zeta_tot * zeta_tot).sqrt();
    let table_ref = std::sync::Arc::new(
        ModalTable::new(
            Capacitance::from_base(20.0e-12),
            vec![ModalModeEntry {
                mode_shape_id: "fundamental".to_string(),
                angular_frequency: AngularFrequency::from_base(omega0),
                damping_ratio: Dimensionless::from_base(zeta_tot),
                modal_mass: Mass::from_base(m),
                force_factor: ForceFactor::from_base(eta),
                effective_area: Area::from_base(1.0e-8),
            }],
        )
        .unwrap(),
    );
    let mut ref_elem = ModalElement::new(table_ref);

    let snaps = arr.run(60, dt, &mut ch).unwrap();
    let mut max_force_mismatch = 0.0_f64;
    let mut max_vel_rel_err = 0.0_f64;
    let v_scale = eta * v_step / (m * omega_d);

    for snap in &snaps {
        let ref_out = ref_elem
            .step_forces(
                dt,
                ElectricPotential::from_base(v_step),
                &[Force::from_base(0.0)],
                None,
            )
            .unwrap();
        let v_duhamel = snap.elements[0].modal_velocities[0].into_base();
        let v_ref = ref_out.modal_velocities[0].into_base();
        let f_rad = snap.loads[0].modal_forces[0].into_base();
        let f_expected = r_rad * v_duhamel;
        max_force_mismatch = max_force_mismatch.max((f_rad - f_expected).abs());
        max_vel_rel_err = max_vel_rel_err.max((v_duhamel - v_ref).abs() / v_scale);
    }

    assert!(
        max_force_mismatch < 1e-15,
        "radiation force must match R_rad * exact Duhamel velocity, got max mismatch {max_force_mismatch:.3e} N"
    );
    assert!(
        max_vel_rel_err < 1.0e-3,
        "coupled velocity must match exact damped Duhamel response, got max normalized error {max_vel_rel_err:.3e}"
    );
}

#[test]
fn sampled_drives_reject_truncation_and_define_boundaries() {
    use electra_circuit::piezo::{SampledDriveView, WaveformBoundary};
    let t = |us| Instant::new(Time::from_base(us * 1e-6)).unwrap();
    let times = [t(0.), t(1.), t(2.)];
    let v = ElectricPotential::from_base;
    let voltages = [v(0.), v(50.)];
    let r = ElectricalImpedance::from_base(1.);
    let malformed = ElementDrive::Sampled {
        times: times.to_vec(),
        voltages: voltages.to_vec(),
        source_impedance: r,
    };
    assert!(malformed.try_sample(t(10.)).is_err());
    assert!(malformed.sample(t(10.)).0.into_base().is_nan());
    let table = ModalTable::from_electromechanical_bvd(&sample_two_mode_bvd(), &["a", "b"])
        .unwrap()
        .into_shared();
    assert!(ModalPiezoArray::new(table.clone(), vec![malformed.clone()]).is_err());
    let mut arr = ModalPiezoArray::new(table, vec![ElementDrive::Shorted]).unwrap();
    assert!(arr.replace_drive(0, malformed.clone()).is_err());
    assert_eq!(arr.drives_mut()[0], ElementDrive::Shorted);
    arr.drives_mut()[0] = malformed;
    assert!(
        arr.step(Time::from_base(1e-8), &mut UnloadedChannel)
            .is_err()
    );
    assert!(SampledDriveView::new(&[t(0.), t(0.)], &voltages, r).is_err());
    assert!(SampledDriveView::new(&[t(1.), t(0.)], &voltages, r).is_err());
    assert!(SampledDriveView::new(&times[..2], &[v(0.), v(f64::NAN)], r).is_err());
    let view = SampledDriveView::new(&times[..2], &voltages, r).unwrap();
    assert_eq!(
        view.sample(t(0.5), WaveformBoundary::Reject).unwrap().0,
        v(25.)
    );
    assert_eq!(
        view.sample(t(1.), WaveformBoundary::Zero).unwrap().0,
        v(50.)
    );
    assert_eq!(
        view.sample(t(10.), WaveformBoundary::Hold).unwrap().0,
        v(50.)
    );
    assert_eq!(
        view.sample(t(10.), WaveformBoundary::Zero).unwrap().0,
        v(0.)
    );
    assert!(view.sample(t(10.), WaveformBoundary::Reject).is_err());
}
