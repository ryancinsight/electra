//! Integration tests for `electra-ac` realistic capacitors, supercapacitors, EMI/RF magnetics,
//! and expanded inertial, acoustic, RF, optical, environmental, and energy-harvesting MEMS.
use aequitas::systems::si::levels::{Decibel, PowerLevel};
use aequitas::systems::si::quantities::{
    Acceleration, Angle, Area, Capacitance, DampingCoefficient, Dimensionless, ElasticModulus,
    ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency, Inductance, Length,
    MagneticFluxDensity, Mass, MomentOfInertia, Power, Pressure, SpringStiffness,
    TemperatureDifference, ThermalConductivity, ThermodynamicTemperature, Time, Torque,
};
use aequitas::systems::si::units::Degree;
use electra_ac::components::{
    BalunTopology, CapacitorSpec, CapacitorTechnology, ChokeSpec, CommonModeChoke, FerriteBead,
    FerriteBeadSpec, RealCapacitor, RfBalun, Supercapacitor, SupercapacitorKind,
    SupercapacitorSpec,
};
use electra_ac::mems::{
    AccelerometerKind, AcousticResonator, AcousticResonatorKind, CoriolisGyroscope, FabryPerotMems,
    GyroscopeKind, LadderAcousticFilter, LorentzMagnetometer, MemsAccelerometer, MemsMicroSpeaker,
    MemsMicrophone, MemsPressureSensor, MicroHotplate, MicroTeg, MicrofluidicActuator,
    PressureMode, RfMemsSwitch, RfMemsSwitchKind, ScanningMicromirror, TorsionalDamping,
    TorsionalStiffness, TunableMemsCapacitor, VibrationHarvester,
};
use electra_ac::pdn::{CapacitorBranch, PortImpedance};
use std::f64::consts::TAU;

#[test]
fn real_capacitor_technologies_dc_bias_charge_and_energy() {
    let all_techs = [
        CapacitorTechnology::C0gNp0,
        CapacitorTechnology::X7r,
        CapacitorTechnology::X5r,
        CapacitorTechnology::Y5v,
        CapacitorTechnology::Polyester,
        CapacitorTechnology::Polypropylene,
        CapacitorTechnology::Polystyrene,
        CapacitorTechnology::Polycarbonate,
        CapacitorTechnology::Ptfe,
        CapacitorTechnology::Pps,
        CapacitorTechnology::SilverMica,
        CapacitorTechnology::Glass,
        CapacitorTechnology::VacuumGas,
        CapacitorTechnology::WetAluminum,
        CapacitorTechnology::PolymerAluminum,
        CapacitorTechnology::HybridAluminum,
        CapacitorTechnology::TantalumMnO2,
        CapacitorTechnology::TantalumPolymer,
        CapacitorTechnology::WetTantalum,
        CapacitorTechnology::NiobiumOxide,
        CapacitorTechnology::Varactor,
    ];
    let t_ref = ThermodynamicTemperature::from_base(298.15);
    for tech in all_techs {
        let spec = CapacitorSpec::preset(
            tech,
            Capacitance::from_base(10e-6),
            ElectricalImpedance::from_base(0.01),
            Inductance::from_base(1e-9),
            ElectricPotential::from_base(16.0),
        );
        let c0 = RealCapacitor::new(spec, ElectricPotential::from_base(0.0), t_ref).unwrap();
        let cb = RealCapacitor::new(spec, ElectricPotential::from_base(10.0), t_ref).unwrap();
        assert!(
            cb.effective_capacitance().into_base()
                <= c0.effective_capacitance().into_base() * 1.001
        );
        assert!(c0.self_resonant_frequency().into_base() > 1e5);
        let z = c0.impedance(Frequency::from_base(1e6)).unwrap().into_base();
        assert!(z.re > 0.0 && z.norm().is_finite());
    }

    // X7R vs C0G DC-bias derating & GL16 stored charge dQ/dV == C(V) check.
    let c0g_spec = CapacitorSpec::preset(
        CapacitorTechnology::C0gNp0,
        Capacitance::from_base(10e-6),
        ElectricalImpedance::from_base(0.01),
        Inductance::from_base(1e-9),
        ElectricPotential::from_base(16.0),
    );
    let x7r_spec = CapacitorSpec::preset(
        CapacitorTechnology::X7r,
        Capacitance::from_base(10e-6),
        ElectricalImpedance::from_base(0.01),
        Inductance::from_base(1e-9),
        ElectricPotential::from_base(16.0),
    );
    let c0g_b = RealCapacitor::new(c0g_spec, ElectricPotential::from_base(12.0), t_ref).unwrap();
    let x7r_b = RealCapacitor::new(x7r_spec, ElectricPotential::from_base(12.0), t_ref).unwrap();
    assert!((c0g_b.retention_ratio().into_base() - 1.0).abs() < 1e-12);
    assert!(x7r_b.retention_ratio().into_base() < 0.8);

    // Check dQ/dV ≈ C(V) and dE/dV ≈ V * C(V) via central finite difference.
    let dv = 1e-4;
    let v = 8.0;
    let q_p = x7r_b
        .stored_charge(ElectricPotential::from_base(v + dv))
        .into_base();
    let q_m = x7r_b
        .stored_charge(ElectricPotential::from_base(v - dv))
        .into_base();
    let c_v = RealCapacitor::new(x7r_spec, ElectricPotential::from_base(v), t_ref)
        .unwrap()
        .effective_capacitance()
        .into_base();
    assert!(((q_p - q_m) / (2.0 * dv) - c_v).abs() / c_v < 1e-5);

    let e_p = x7r_b
        .stored_energy(ElectricPotential::from_base(v + dv))
        .into_base();
    let e_m = x7r_b
        .stored_energy(ElectricPotential::from_base(v - dv))
        .into_base();
    assert!(((e_p - e_m) / (2.0 * dv) - v * c_v).abs() / (v * c_v) < 1e-5);

    // Wet aluminum Arrhenius ESR increases sharply at cold temperature.
    let wet_spec = CapacitorSpec::preset(
        CapacitorTechnology::WetAluminum,
        Capacitance::from_base(100e-6),
        ElectricalImpedance::from_base(0.2),
        Inductance::from_base(10e-9),
        ElectricPotential::from_base(25.0),
    );
    let wet_warm = RealCapacitor::new(wet_spec, ElectricPotential::from_base(5.0), t_ref).unwrap();
    let wet_cold = RealCapacitor::new(
        wet_spec,
        ElectricPotential::from_base(5.0),
        ThermodynamicTemperature::from_base(253.15),
    )
    .unwrap();
    assert!(wet_cold.effective_esr().into_base() > wet_warm.effective_esr().into_base() * 1.5);
    assert!(
        wet_warm
            .ripple_temperature_rise(ElectricCurrent::from_base(1.0))
            .into_base()
            > 0.0
    );
}

#[test]
fn supercapacitor_multi_branch_and_energy() {
    for kind in [
        SupercapacitorKind::Edlc,
        SupercapacitorKind::Pseudocapacitor,
        SupercapacitorKind::LithiumIonHybrid,
        SupercapacitorKind::CompositeHybrid,
    ] {
        let sc = Supercapacitor::new(SupercapacitorSpec {
            kind,
            immediate_c0: Capacitance::from_base(10.0),
            immediate_kv_f_per_v: 1.5,
            immediate_r: ElectricalImpedance::from_base(0.05),
            delayed_r: ElectricalImpedance::from_base(1.2),
            delayed_c: Capacitance::from_base(4.0),
            longterm_r: ElectricalImpedance::from_base(15.0),
            longterm_c: Capacitance::from_base(2.5),
            leakage_r: ElectricalImpedance::from_base(1e4),
            rated_voltage: ElectricPotential::from_base(2.7),
            mass: Mass::from_base(0.015),
        })
        .unwrap();
        let v = ElectricPotential::from_base(2.5);
        assert!(
            sc.total_capacitance(v).into_base()
                > sc.total_capacitance(ElectricPotential::from_base(0.0))
                    .into_base()
        );
        let se = sc.specific_energy();
        let expected_se = sc
            .stored_energy(ElectricPotential::from_base(2.7))
            .into_base()
            / 0.015;
        assert!((se.into_base() - expected_se).abs() < 1e-9);
        let PortImpedance::Finite(z_dc) = sc.impedance(Frequency::from_base(0.0), v).unwrap()
        else {
            panic!("expected finite DC resistance");
        };
        assert!((z_dc.into_base().re - 1e4).abs() < 1e-6);
        let PortImpedance::Finite(z_hf) = sc.impedance(Frequency::from_base(1e3), v).unwrap()
        else {
            panic!("expected finite HF impedance");
        };
        assert!(z_hf.into_base().re < 0.06 && z_hf.into_base().re > 0.04);
        assert!(sc.stored_energy(v).into_base() > 40.0);
    }
}

#[test]
fn ferrite_bead_choke_and_balun_touchstone() {
    let bead = FerriteBead::new(FerriteBeadSpec {
        r_dc: ElectricalImpedance::from_base(0.15),
        parasitic_c: Capacitance::from_base(0.8e-12),
        poles: vec![
            (Inductance::from_base(1.5e-6), Frequency::from_base(40e6)),
            (Inductance::from_base(0.4e-6), Frequency::from_base(200e6)),
        ],
        saturation_current: ElectricCurrent::from_base(0.5),
    })
    .unwrap();
    let z0 = bead
        .impedance(Frequency::from_base(100e6), ElectricCurrent::from_base(0.0))
        .unwrap()
        .into_base();
    let z_bias = bead
        .impedance(Frequency::from_base(100e6), ElectricCurrent::from_base(1.0))
        .unwrap()
        .into_base();
    assert!(z_bias.norm() < z0.norm());
    assert!(z0.re > 10.0);

    let choke = CommonModeChoke::new(ChokeSpec {
        cm_inductance: Inductance::from_base(2e-3),
        leakage_inductance: Inductance::from_base(2e-6),
        r_dc: ElectricalImpedance::from_base(0.2),
        r_core: ElectricalImpedance::from_base(2000.0),
        interwinding_c: Capacitance::from_base(2e-12),
    })
    .unwrap();
    let freqs = [
        Frequency::from_base(1e5),
        Frequency::from_base(1e6),
        Frequency::from_base(1e7),
    ];
    let ts4 = choke
        .to_touchstone_4p(&freqs, ElectricalImpedance::from_base(50.0))
        .unwrap();
    assert_eq!(ts4.ports, 4);
    assert_eq!(ts4.points.len(), 3);
    assert!(
        choke.cm_impedance(freqs[1]).unwrap().into_base().norm()
            > choke.dm_impedance(freqs[1]).unwrap().into_base().norm() * 100.0
    );

    let balun = RfBalun::new(
        BalunTopology::Ratio1To1Guanella,
        PowerLevel::from_unit::<Decibel>(0.5),
        PowerLevel::from_unit::<Decibel>(0.2),
        Angle::from_unit::<Degree>(2.0),
    )
    .unwrap();
    let ts3 = balun
        .to_touchstone_3p(&freqs, ElectricalImpedance::from_base(50.0))
        .unwrap();
    assert_eq!(ts3.ports, 3);
    assert!(balun.cmrr_db() > 25.0);
    assert!((balun.impedance_ratio() - 1.0).abs() < 1e-12);
    let r_balun = RfBalun::new(
        BalunTopology::Ratio1To4Ruthroff,
        PowerLevel::from_unit::<Decibel>(0.0),
        PowerLevel::from_unit::<Decibel>(0.0),
        Angle::from_unit::<Degree>(0.0),
    )
    .unwrap();
    assert!((r_balun.impedance_ratio() - 4.0).abs() < 1e-12);
    assert!(r_balun.cmrr_db().is_infinite());
}

#[test]
fn expanded_mems_inertial_acoustic_rf_optical_env() {
    let t = ThermodynamicTemperature::from_base(300.0);
    let accel = MemsAccelerometer {
        kind: AccelerometerKind::Capacitive,
        proof_mass: Mass::from_base(1e-8),
        stiffness: SpringStiffness::from_base(1.0),
        damping: DampingCoefficient::from_base(1e-6),
        nominal_capacitance: Capacitance::from_base(1e-12),
        gap: Length::from_base(2e-6),
    }
    .new()
    .unwrap();
    assert!(accel.resonant_frequency().into_base() > 1000.0);
    assert!(accel.quality_factor().into_base() > 1.0);
    assert!(accel.displacement_per_g().into_base() > 1e-9);
    assert!(accel.capacitance_sensitivity_f_per_g().into_base() > 0.0);
    assert!(accel.brownian_noise_g_per_rt_hz(t) > 0.0);

    let gyro = CoriolisGyroscope {
        kind: GyroscopeKind::TuningFork,
        sense_mass: Mass::from_base(5e-9),
        drive_frequency: Frequency::from_base(20_000.0),
        sense_frequency: Frequency::from_base(20_200.0),
        sense_q: Dimensionless::from_base(5000.0),
        drive_amplitude: Length::from_base(2e-6),
        angular_gain: Dimensionless::from_base(1.0),
    }
    .new()
    .unwrap();
    assert!((gyro.mode_split().into_base() - 200.0).abs() < 1e-6);
    assert!(gyro.scale_factor_m_per_rad_s() > 0.0);
    assert!(gyro.angle_random_walk_deg_per_rt_hr(t) > 0.0);

    let mag = LorentzMagnetometer {
        drive_current: ElectricCurrent::from_base(2e-3),
        beam_length: Length::from_base(500e-6),
        stiffness: SpringStiffness::from_base(0.5),
        damping: DampingCoefficient::from_base(1e-6),
        quality_factor: Dimensionless::from_base(1000.0),
    };
    assert!(
        mag.deflection_at(MagneticFluxDensity::from_base(50e-6))
            .into_base()
            > 0.0
    );
    assert!(mag.thermal_noise_t_per_rt_hz(t) > 0.0);

    let mic = MemsMicrophone {
        sensitivity_v_per_pa: 0.01,
        noise_floor_pa: Pressure::from_base(5e-4),
        overload_pressure_pa: Pressure::from_base(200.0),
    };
    assert!(mic.sensitivity_dbv() > -45.0 && mic.sensitivity_dbv() < -35.0);
    assert!(mic.snr_db() > 60.0 && mic.aop_db_spl() > 130.0);

    let spk = MemsMicroSpeaker {
        diaphragm_area_m2: 1e-5,
        peak_displacement: Length::from_base(50e-6),
    };
    assert!(
        spk.volume_velocity_rms(Frequency::from_base(1000.0))
            .into_base()
            > 0.0
    );
    assert!(
        spk.spl_db_at(Frequency::from_base(1000.0), Length::from_base(0.1))
            .is_finite()
    );

    // RF MEMS BAW/FBAR resonator & ladder filter Touchstone2P
    let fbar_s = AcousticResonator {
        kind: AcousticResonatorKind::Fbar,
        series_frequency: Frequency::from_base(2.40e9),
        parallel_frequency: Frequency::from_base(2.47e9),
        clamped_capacitance: Capacitance::from_base(1.2e-12),
        quality_factor: Dimensionless::from_base(1800.0),
        electrode_resistance: ElectricalImpedance::from_base(0.5),
    }
    .new()
    .unwrap();
    let fbar_p = AcousticResonator {
        kind: AcousticResonatorKind::Fbar,
        series_frequency: Frequency::from_base(2.33e9),
        parallel_frequency: Frequency::from_base(2.40e9),
        clamped_capacitance: Capacitance::from_base(1.2e-12),
        quality_factor: Dimensionless::from_base(1800.0),
        electrode_resistance: ElectricalImpedance::from_base(0.5),
    }
    .new()
    .unwrap();
    assert!(fbar_s.effective_coupling_sq().into_base() > 0.05);
    assert!(fbar_s.figure_of_merit().into_base() > 80.0);
    let _bvd = fbar_s.to_bvd().unwrap();
    let ladder = LadderAcousticFilter {
        series_resonator: fbar_s,
        shunt_resonator: fbar_p,
        stages: 2,
    };
    let s2p = ladder
        .to_touchstone_2p(
            &[Frequency::from_base(2.2e9), Frequency::from_base(2.40e9)],
            ElectricalImpedance::from_base(50.0),
        )
        .unwrap();
    assert_eq!(s2p.points.len(), 2);
    // Passband insertion loss at 2.40 GHz must beat stopband at 2.20 GHz.
    assert!(s2p.points[1].1[1][0].norm() > s2p.points[0].1[1][0].norm());

    let sw = RfMemsSwitch {
        kind: RfMemsSwitchKind::CapacitiveShunt,
        area: Area::from_base(1e-8),
        air_gap: Length::from_base(2e-6),
        stiffness: SpringStiffness::from_base(15.0),
        mechanical_resonance: Frequency::from_base(50_000.0),
        on_resistance: ElectricalImpedance::from_base(1.0),
        up_capacitance: Capacitance::from_base(40e-15),
        down_capacitance: Capacitance::from_base(2.5e-12),
    };
    assert!(sw.pull_in_voltage().into_base() > 1.0);
    assert!(
        sw.switching_time(ElectricPotential::from_base(40.0))
            .into_base()
            > 0.0
    );
    let s_off = sw.s_parameters(
        Frequency::from_base(10e9),
        ElectricalImpedance::from_base(50.0),
        false,
    );
    let s_on = sw.s_parameters(
        Frequency::from_base(10e9),
        ElectricalImpedance::from_base(50.0),
        true,
    );
    assert!(s_off[1].norm() > s_on[1].norm());

    let tcap = TunableMemsCapacitor {
        c_min: Capacitance::from_base(0.5e-12),
        c_max: Capacitance::from_base(4.25e-12),
        bits: 4,
        series_resistance: ElectricalImpedance::from_base(0.8),
        series_inductance: Inductance::from_base(0.2e-9),
    };
    assert!(tcap.tuning_ratio().into_base() > 5.0);
    assert!(
        tcap.quality_factor(0, Frequency::from_base(2e9))
            .into_base()
            > 20.0
    );

    // Optical & environmental MEMS
    let mirror = ScanningMicromirror {
        inertia: MomentOfInertia::from_base(1e-13),
        torsional_stiffness: TorsionalStiffness::from_base(1e-4),
        torsional_damping: TorsionalDamping::from_base(1e-11),
        diameter: Length::from_base(1e-3),
    };
    assert!((mirror.resonant_frequency().into_base() - (1e9_f64).sqrt() / TAU).abs() < 1.0);
    assert!(
        mirror
            .optical_scan_angle_at_resonance(Torque::from_base(1e-9))
            .into_base()
            > 0.0
    );

    let fp = FabryPerotMems {
        reflectance: Dimensionless::from_base(0.92),
        refractive_index: Dimensionless::from_base(1.0),
    };
    let lam = Length::from_base(1550e-9);
    let t_peak = fp.transmittance(lam, Length::from_base(775e-9)).into_base();
    let t_min = fp
        .transmittance(lam, Length::from_base(775e-9 + 387.5e-9))
        .into_base();
    assert!((t_peak - 1.0).abs() < 1e-9 && t_min < 0.01);
    assert!(
        fp.free_spectral_range(lam, Length::from_base(10e-6))
            .into_base()
            > 0.0
    );

    let psens = MemsPressureSensor {
        mode: PressureMode::Differential,
        radius: Length::from_base(5e-4),
        thickness: Length::from_base(20e-6),
        youngs_modulus: ElasticModulus::from_base(160e9),
        poisson_ratio: Dimensionless::from_base(0.28),
        gap: Length::from_base(5e-6),
        bridge_sensitivity_per_pa: 1e-6,
    };
    assert!(
        psens
            .center_deflection(Pressure::from_base(1e5))
            .into_base()
            > 0.0
    );
    assert!(
        psens.capacitance(Pressure::from_base(1e5)).into_base()
            > psens.capacitance(Pressure::from_base(0.0)).into_base()
    );
    assert!(
        psens
            .bridge_output(Pressure::from_base(1e5), ElectricPotential::from_base(5.0))
            .into_base()
            > 0.0
    );

    let hp = MicroHotplate {
        solid_conductance_w_per_k: 1e-5,
        gas_conductance_w_per_k: 2e-4,
        transition_pressure: Pressure::from_base(100.0),
    };
    assert!(
        hp.temperature_rise(Power::from_base(1e-3), Pressure::from_base(1.0))
            .into_base()
            > hp.temperature_rise(Power::from_base(1e-3), Pressure::from_base(1e5))
                .into_base()
    );

    let mf = MicrofluidicActuator {
        area: Area::from_base(1e-8),
        nozzle_area: Area::from_base(1e-10),
        stroke: Length::from_base(5e-6),
        shape_factor: Dimensionless::from_base(1.0 / 3.0),
    };
    assert!(
        mf.displaced_volume_m3() > 0.0
            && mf.ejection_velocity(Time::from_base(1e-5)).into_base() > 1.0
    );

    let harv = VibrationHarvester {
        mass: Mass::from_base(1e-3),
        stiffness: SpringStiffness::from_base(400.0),
        mechanical_damping: DampingCoefficient::from_base(0.01),
        electrical_damping: DampingCoefficient::from_base(0.01),
    };
    let a_1g = Acceleration::from_base(9.81);
    assert!(harv.harvested_power(a_1g).into_base() > 0.0);
    assert!(
        (harv.harvested_power(a_1g).into_base() - harv.max_power(a_1g).into_base()).abs() < 1e-12
    );

    let teg = MicroTeg {
        couples: 100,
        seebeck_v_per_k: 400e-6,
        internal_resistance: ElectricalImpedance::from_base(50.0),
        thermal_conductivity: ThermalConductivity::from_base(1.5),
    };
    let dt = TemperatureDifference::from_base(10.0);
    assert!(teg.max_power(dt).into_base() > 0.0);
    assert!(teg.figure_of_merit_zt(1e-5, 300.0).into_base() > 0.0);
}

#[test]
fn regression_issue_296_and_298_choke_dc_switch_and_supercap_validation() {
    // Issue #296: CommonModeChoke leakage L_dm must sit outside R_core, and C_iw must affect .s4p DM response.
    let choke = CommonModeChoke::new(ChokeSpec {
        cm_inductance: Inductance::from_base(1e-3),
        leakage_inductance: Inductance::from_base(10e-6),
        r_dc: ElectricalImpedance::from_base(0.5),
        r_core: ElectricalImpedance::from_base(100.0),
        interwinding_c: Capacitance::from_base(100e-12),
    })
    .unwrap();
    let f_hi = Frequency::from_base(10e6);
    let z_cm_hi = choke.cm_impedance(f_hi).unwrap().into_base();
    // At 10 MHz, w * L_dm = 628 Ohm sits in series outside R_core = 100 Ohm.
    assert!(
        z_cm_hi.im > 600.0,
        "expected series leakage reactance outside R_core: {z_cm_hi:?}"
    );

    let choke_no_ciw = CommonModeChoke::new(ChokeSpec {
        interwinding_c: Capacitance::from_base(0.0),
        ..*choke.spec()
    })
    .unwrap();
    let s4_with = choke
        .to_touchstone_4p(&[f_hi], ElectricalImpedance::from_base(50.0))
        .unwrap();
    let s4_without = choke_no_ciw
        .to_touchstone_4p(&[f_hi], ElectricalImpedance::from_base(50.0))
        .unwrap();
    let diff = (s4_with.points[0].1[0] - s4_without.points[0].1[0]).norm();
    assert!(
        diff > 1e-3,
        "interwinding_c must change 4-port S-parameters: diff={diff}"
    );

    // Issue #298: open OhmicSeries RF MEMS switch at DC (0 Hz) must return exact [1, 0, 0, 1] (no NaN).
    let sw_ohmic = RfMemsSwitch {
        kind: RfMemsSwitchKind::OhmicSeries,
        area: Area::from_base(1e-8),
        air_gap: Length::from_base(2e-6),
        stiffness: SpringStiffness::from_base(15.0),
        mechanical_resonance: Frequency::from_base(50_000.0),
        on_resistance: ElectricalImpedance::from_base(1.0),
        up_capacitance: Capacitance::from_base(40e-15),
        down_capacitance: Capacitance::from_base(2.5e-12),
    };
    let s_dc = sw_ohmic.s_parameters(
        Frequency::from_base(0.0),
        ElectricalImpedance::from_base(50.0),
        false,
    );
    assert!((s_dc[0].re - 1.0).abs() < 1e-12 && s_dc[0].im == 0.0);
    assert!(s_dc[1].norm() == 0.0 && s_dc[2].norm() == 0.0);
    assert!((s_dc[3].re - 1.0).abs() < 1e-12 && s_dc[3].im == 0.0);

    // Issue #298: Supercapacitor::impedance must reject non-finite bias voltages.
    let sc = Supercapacitor::new(SupercapacitorSpec {
        kind: SupercapacitorKind::Edlc,
        immediate_c0: Capacitance::from_base(1.0),
        immediate_kv_f_per_v: 0.2,
        immediate_r: ElectricalImpedance::from_base(0.1),
        delayed_r: ElectricalImpedance::from_base(1.0),
        delayed_c: Capacitance::from_base(0.5),
        longterm_r: ElectricalImpedance::from_base(5.0),
        longterm_c: Capacitance::from_base(0.3),
        leakage_r: ElectricalImpedance::from_base(1e4),
        rated_voltage: ElectricPotential::from_base(2.7),
        mass: Mass::from_base(0.01),
    })
    .unwrap();
    assert!(
        sc.impedance(
            Frequency::from_base(10.0),
            ElectricPotential::from_base(f64::NAN)
        )
        .is_err()
    );
    assert!(
        sc.impedance(
            Frequency::from_base(10.0),
            ElectricPotential::from_base(f64::INFINITY)
        )
        .is_err()
    );
}
