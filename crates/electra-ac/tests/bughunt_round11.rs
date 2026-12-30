//! Round-11 bug-hunt regression tests for `electra-ac` (#409):
//! - R11-9: `LorentzMagnetometer::thermal_noise_t_per_rt_hz` uses `|I_drive * L|` and `NaN`
//!   propagates cleanly across all inertial/acoustic MEMS models in `inertial.rs`.
//! - R11-10: `PmutMembrane::impedance(0 Hz, invalid_fluid)` validates `fluid` before returning
//!   `PortImpedance::Open`.

use aequitas::systems::si::quantities::{
    Capacitance, DampingCoefficient, Dimensionless, ElasticModulus, ElectricCurrent, Frequency,
    Length, Mass, MassDensity, Permittivity, Pressure, SpringStiffness, Stress,
    ThermodynamicTemperature, Velocity,
};
use electra_ac::PortImpedance;
use electra_ac::mems::inertial::{
    AccelerometerKind, CoriolisGyroscope, GyroscopeKind, LorentzMagnetometer, MemsAccelerometer,
    MemsMicroSpeaker, MemsMicrophone,
};
use electra_ac::mems::pmut::{
    BimorphWiring, PiezoLayerSpec, PmutError, PmutFluidLoad, PmutGeometry, PmutLayer, PmutMembrane,
};

#[test]
fn r11_9_mems_inertial_negative_drive_and_nan_propagation() {
    let t_room = ThermodynamicTemperature::from_base(300.0);
    let t_nan = ThermodynamicTemperature::from_base(f64::NAN);

    // 1. LorentzMagnetometer: negative drive current must match positive drive current (not 1e24x
    //    blowup), and NaN in any input must return NaN.
    let mag_pos = LorentzMagnetometer {
        drive_current: ElectricCurrent::from_base(1e-3),
        beam_length: Length::from_base(1e-3),
        stiffness: SpringStiffness::from_base(10.0),
        damping: DampingCoefficient::from_base(1e-7),
        quality_factor: Dimensionless::from_base(100.0),
    };
    let mag_neg = LorentzMagnetometer {
        drive_current: ElectricCurrent::from_base(-1e-3),
        ..mag_pos
    };
    let n_pos = mag_pos.thermal_noise_t_per_rt_hz(t_room);
    let n_neg = mag_neg.thermal_noise_t_per_rt_hz(t_room);
    assert!(
        (n_pos - n_neg).abs() < 1e-20 * n_pos,
        "negative drive current blew up noise: pos={n_pos}, neg={n_neg}"
    );
    assert!(mag_pos.thermal_noise_t_per_rt_hz(t_nan).is_nan());
    assert!(
        (LorentzMagnetometer {
            drive_current: ElectricCurrent::from_base(f64::NAN),
            ..mag_pos
        })
        .thermal_noise_t_per_rt_hz(t_room)
        .is_nan()
    );
    assert!(
        (LorentzMagnetometer {
            beam_length: Length::from_base(f64::NAN),
            ..mag_pos
        })
        .thermal_noise_t_per_rt_hz(t_room)
        .is_nan()
    );

    // 2. MemsAccelerometer: NaN temperature must propagate as NaN.
    let accel = MemsAccelerometer {
        kind: AccelerometerKind::Capacitive,
        proof_mass: Mass::from_base(1e-9),
        stiffness: SpringStiffness::from_base(1.0),
        damping: DampingCoefficient::from_base(1e-6),
        nominal_capacitance: Capacitance::from_base(1e-12),
        gap: Length::from_base(2e-6),
    }
    .new()
    .unwrap();
    assert!(accel.brownian_noise_g_per_rt_hz(t_nan).is_nan());

    // 3. CoriolisGyroscope: NaN temperature must propagate as NaN.
    let gyro = CoriolisGyroscope {
        kind: GyroscopeKind::TuningFork,
        sense_mass: Mass::from_base(1e-9),
        drive_frequency: Frequency::from_base(20_000.0),
        sense_frequency: Frequency::from_base(20_500.0),
        sense_q: Dimensionless::from_base(1000.0),
        drive_amplitude: Length::from_base(5e-6),
        angular_gain: Dimensionless::from_base(1.0),
    }
    .new()
    .unwrap();
    assert!(gyro.angle_random_walk_deg_per_rt_hr(t_nan).is_nan());

    // 4. MemsMicrophone: NaN fields must propagate as NaN across all three dB methods.
    let mic_nan = MemsMicrophone {
        sensitivity_v_per_pa: f64::NAN,
        noise_floor_pa: Pressure::from_base(f64::NAN),
        overload_pressure_pa: Pressure::from_base(f64::NAN),
    };
    assert!(mic_nan.sensitivity_dbv().is_nan());
    assert!(mic_nan.snr_db().is_nan());
    assert!(mic_nan.aop_db_spl().is_nan());

    // 5. MemsMicroSpeaker: NaN distance, frequency, area, or displacement must propagate as NaN.
    let spk = MemsMicroSpeaker {
        diaphragm_area_m2: 1e-6,
        peak_displacement: Length::from_base(10e-6),
    };
    assert!(
        spk.spl_db_at(Frequency::from_base(1000.0), Length::from_base(f64::NAN))
            .is_nan()
    );
    assert!(
        spk.spl_db_at(Frequency::from_base(f64::NAN), Length::from_base(0.1))
            .is_nan()
    );
    let spk_nan_area = MemsMicroSpeaker {
        diaphragm_area_m2: f64::NAN,
        ..spk
    };
    assert!(
        spk_nan_area
            .spl_db_at(Frequency::from_base(1000.0), Length::from_base(0.1))
            .is_nan()
    );
}

#[test]
fn r11_10_pmut_impedance_zero_hz_validates_fluid() {
    let layers = [
        PmutLayer {
            thickness: Length::from_base(5e-6),
            youngs_modulus: ElasticModulus::from_base(169e9),
            poisson_ratio: Dimensionless::from_base(0.28),
            density: MassDensity::from_base(2329.0),
            residual_stress: Stress::from_base(0.0),
            piezo: None,
        },
        PmutLayer {
            thickness: Length::from_base(1e-6),
            youngs_modulus: ElasticModulus::from_base(344e9),
            poisson_ratio: Dimensionless::from_base(0.24),
            density: MassDensity::from_base(3260.0),
            residual_stress: Stress::from_base(0.0),
            piezo: Some(PiezoLayerSpec {
                e31_f_c_per_m2: -1.05,
                permittivity: Permittivity::from_base(9.5 * 8.854_187_817e-12),
            }),
        },
    ];
    let pmut = PmutMembrane::new(
        PmutGeometry::Circular {
            radius: Length::from_base(150e-6),
        },
        &layers,
        Dimensionless::from_base(0.7),
        Dimensionless::from_base(100.0),
        BimorphWiring::Parallel,
    )
    .unwrap();
    let dc = Frequency::from_base(0.0);

    // Invalid fluid loads must be rejected with `InvalidFluid` even at DC (0 Hz).
    let invalid_fluids = [
        PmutFluidLoad {
            density: MassDensity::from_base(-1.0),
            sound_speed: Velocity::from_base(1500.0),
            double_sided: false,
        },
        PmutFluidLoad {
            density: MassDensity::from_base(f64::NAN),
            sound_speed: Velocity::from_base(1500.0),
            double_sided: false,
        },
        PmutFluidLoad {
            density: MassDensity::from_base(1000.0),
            sound_speed: Velocity::from_base(0.0),
            double_sided: false,
        },
        PmutFluidLoad {
            density: MassDensity::from_base(1000.0),
            sound_speed: Velocity::from_base(-340.0),
            double_sided: false,
        },
        PmutFluidLoad {
            density: MassDensity::from_base(1000.0),
            sound_speed: Velocity::from_base(f64::NAN),
            double_sided: false,
        },
    ];
    for fluid in invalid_fluids {
        assert!(
            matches!(pmut.impedance(dc, fluid), Err(PmutError::InvalidFluid)),
            "0 Hz impedance must validate fluid {fluid:?}"
        );
    }

    // Valid fluids (vacuum and water) still return `Ok(PortImpedance::Open)` at 0 Hz.
    assert!(matches!(
        pmut.impedance(dc, PmutFluidLoad::vacuum()),
        Ok(PortImpedance::Open)
    ));
    assert!(matches!(
        pmut.impedance(dc, PmutFluidLoad::water()),
        Ok(PortImpedance::Open)
    ));
}
