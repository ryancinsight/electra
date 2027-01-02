//! Integration tests covering universal passive/nonlinear, capacitor/supercapacitor, magnetic,
//! diode/thyristor, IC/memory, vacuum-tube, and electromechanical/sensor/protection/timing models.
use aequitas::systems::si::quantities::{
    Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency,
    Inductance, MagneticFieldStrength, MagneticFluxDensity, Mass, MomentOfInertia, Power,
    TemperatureDifference, ThermodynamicTemperature, Time, Torque,
};
use aequitas::systems::si::units::DegreeCelsius;
use electra_ac::Complex64;
use electra_ac::components::{
    CapacitorSpec, CapacitorTechnology, ChokeSpec, CommonModeChoke, FerriteBead, FerriteBeadSpec,
    RealCapacitor, Supercapacitor, SupercapacitorKind, SupercapacitorSpec,
};
use electra_circuit::components::{
    ActiveGyrator, AdcArchitecture, AdcModel, AnalogSwitch, ChanHysteresis, ComparatorMacro,
    ComputePowerProfile, ConverterKind, DacModel, DcMotor, DdsModel, DigitalGate,
    ElectromechanicalRelay, ForcePerCurrent, FrequencyReferenceKind, FrequencyStability, Fuse,
    GasDischargeTube, GeigerTube, GunnDiode, HallSensor, ImageSensorPixel, InAmpMacro,
    InductionMotor, LaserDiode, LdoRegulator, Led, LogicFamily, MemoryCell, MemoryTechnology,
    Memristor, MemristorWindow, MicrowaveTube, MicrowaveTubeKind, OpAmpMacro, Pentode, Photodiode,
    PhotodiodeKind, Photomultiplier, PinDiode, PllModel, Potentiometer, PptcPolyfuse,
    PyroelectricSensor, QuartzCrystal, RealResistor, ResistorTechnology, RtdSensor,
    SaturableInductor, SensorResistor, SolarCell, SolidStateRelay, StepperMotor,
    SwitchingRegulator, ThermionicDiode, Thermistor, ThermistorKind, Thermocouple,
    ThermocoupleType, Thyristor, ThyristorKind, TransformerKind, TransformerStamp, Triode,
    TunnelDiode, TvsDiode, Varistor, VoiceCoilActuator, VoltageReference, stamp_common_mode_choke,
    stamp_ferrite_bead, stamp_real_capacitor, stamp_supercapacitor,
};
use electra_circuit::nonlinear::{AcExcitation, NewtonOptions, NonlinearCircuit};
use electra_circuit::{Transient, parse};
use std::f64::consts::TAU;

fn sample_v(run: &Transient, idx: usize, node: &str) -> f64 {
    run.samples[idx]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .unwrap()
        .1
        .into_base()
}

#[test]
fn passive_resistors_pot_thermistor_mov_sensors_and_memristor() {
    let t_ref = ThermodynamicTemperature::from_base(298.15);
    let t_hot = ThermodynamicTemperature::from_base(373.15);
    for tech in [
        ResistorTechnology::CarbonComp,
        ResistorTechnology::CarbonFilm,
        ResistorTechnology::MetalFilm,
        ResistorTechnology::MetalOxide,
        ResistorTechnology::ThickFilmSmd,
        ResistorTechnology::ThinFilmSmd,
        ResistorTechnology::Wirewound,
        ResistorTechnology::MetalFoil,
        ResistorTechnology::Cement,
        ResistorTechnology::Grid,
    ] {
        let r = RealResistor::preset(tech, ElectricalImpedance::from_base(1000.0), 0.5);
        assert!(
            r.resistance_at(t_hot, ElectricPotential::from_base(10.0))
                .into_base()
                > 0.0
        );
    }

    let pot = Potentiometer::digipot(
        ElectricalImpedance::from_base(10_000.0),
        8,
        128,
        ElectricalImpedance::from_base(50.0),
    );
    let mut ckt_p = NonlinearCircuit::new(parse("V1 top 0 5\n").unwrap());
    pot.stamp(&mut ckt_p, "P1", ["top", "wiper", "0"]).unwrap();
    let dc_p = ckt_p.operating_point(NewtonOptions::default()).unwrap();
    let vw = dc_p.voltage("wiper").unwrap().into_base();
    assert!((vw - 2.5).abs() < 0.05, "digipot mid wiper={vw}");

    // NTC self-heating raises thermal node above 0 K rise.
    let ntc = Thermistor {
        kind: ThermistorKind::NtcBeta {
            r0: 1000.0,
            t0: 298.15,
            beta_k: 3950.0,
        },
        dissipation_w_per_k: 5e-3,
        thermal_capacitance_j_per_k: 1e-2,
    };
    let mut ckt_t = NonlinearCircuit::new(parse("V1 a 0 3\n").unwrap());
    let dt_node = ntc
        .stamp_self_heating(&mut ckt_t, "TH1", ["a", "0"], t_ref)
        .unwrap();
    let dc_t = ckt_t.operating_point(NewtonOptions::default()).unwrap();
    assert!(dc_t.voltage(&dt_node).unwrap().into_base() > 0.1);
    assert!(
        Thermistor {
            kind: ThermistorKind::PtcCurie {
                r0: 10.0,
                t_curie_k: 350.0,
                width_k: 5.0,
                max_ratio: 100.0,
            },
            dissipation_w_per_k: 1e-2,
            thermal_capacitance_j_per_k: 1e-2,
        }
        .resistance_at(ThermodynamicTemperature::from_base(380.0))
        .into_base()
            > 500.0
    );
    let sh = Thermistor {
        kind: ThermistorKind::NtcSteinhartHart {
            a: 1.129_148e-3,
            b: 2.341_25e-4,
            c: 8.767_41e-8,
        },
        dissipation_w_per_k: 1e-2,
        thermal_capacitance_j_per_k: 1e-2,
    };
    assert!((sh.resistance_at(t_ref).into_base() - 10_000.0).abs() < 150.0);

    let mov = Varistor {
        nominal_voltage: ElectricPotential::from_base(20.0),
        reference_current: ElectricCurrent::from_base(1e-3),
        exponent: 25.0,
        leakage_resistance: ElectricalImpedance::from_base(1e7),
    };
    assert!(
        mov.current(ElectricPotential::from_base(25.0)).into_base()
            > mov.current(ElectricPotential::from_base(10.0)).into_base() * 1e4
    );

    assert!(
        SensorResistor::Ldr {
            r_at_10_lux: 10_000.0,
            gamma: 0.7
        }
        .resistance_at(100.0)
        .into_base()
            < 3000.0
    );
    assert!(
        SensorResistor::Magnetoresistor {
            r_parallel: 100.0,
            mr_ratio: 1.5
        }
        .resistance_at(std::f64::consts::PI)
        .into_base()
            > 240.0
    );
    assert!(
        SensorResistor::StrainGauge {
            r0: 350.0,
            gauge_factor: 2.0
        }
        .resistance_at(0.001)
        .into_base()
            > 350.6
    );
    assert!(
        SensorResistor::Fsr {
            r_at_1n: 5000.0,
            beta: 1.2
        }
        .resistance_at(10.0)
        .into_base()
            < 500.0
    );
    assert!(
        SensorResistor::Hygristor {
            r0: 1e6,
            decay_per_pct: 0.05
        }
        .resistance_at(80.0)
        .into_base()
            < 2e4
    );

    // Memristor transient pinched I-V hysteresis check
    let mem = Memristor {
        r_on: ElectricalImpedance::from_base(100.0),
        r_off: ElectricalImpedance::from_base(10_000.0),
        mobility_factor_per_a_s: 500.0,
        initial_state: 0.25,
        window: MemristorWindow::Quadratic,
    };
    let deck = "V1 in 0 SIN(0 1.5 1)\n.tran 0.02 1.0\n";
    let mut ckt_m = NonlinearCircuit::new(parse(deck).unwrap());
    let w_node = mem.stamp(&mut ckt_m, "M1", ["in", "0"]).unwrap();
    let tr = ckt_m.transient(NewtonOptions::default()).unwrap();
    let w_start = sample_v(&tr, 0, &w_node);
    let w_max = (0..tr.samples.len())
        .map(|i| sample_v(&tr, i, &w_node))
        .fold(f64::NEG_INFINITY, f64::max);
    assert!(
        w_max > w_start + 0.01,
        "memristor state should evolve: start={w_start} max={w_max}"
    );
    // Verify pinched property: at t = 0 (V = 0), memristance stays bounded in [R_on, R_off].
    let m0 = mem.resistance_at_state(w_start).into_base();
    assert!((100.0..=10_000.0).contains(&m0));
}

#[test]
fn nonlinear_capacitor_supercap_and_magnetics_mna() {
    let t_ref = ThermodynamicTemperature::from_base(298.15);
    let x7r = RealCapacitor::new(
        CapacitorSpec::preset(
            CapacitorTechnology::X7r,
            Capacitance::from_base(10e-6),
            ElectricalImpedance::from_base(0.01),
            Inductance::from_base(1e-9),
            ElectricPotential::from_base(16.0),
        ),
        ElectricPotential::from_base(0.0),
        t_ref,
    )
    .unwrap();
    let mut ckt_c = NonlinearCircuit::new(
        parse("V1 s 0 PULSE(0 10 0 1u 1u 100u 200u)\nR1 s c 10\n.tran 1u 50u\n").unwrap(),
    );
    stamp_real_capacitor(&mut ckt_c, "C1", ["c", "0"], &x7r).unwrap();
    let tr_c = ckt_c.transient(NewtonOptions::default()).unwrap();
    assert!(sample_v(&tr_c, tr_c.samples.len() - 1, "c") > 1.0);

    let sc = Supercapacitor::new(SupercapacitorSpec {
        kind: SupercapacitorKind::Edlc,
        immediate_c0: Capacitance::from_base(1.0),
        immediate_kv_f_per_v: 0.2,
        immediate_r: ElectricalImpedance::from_base(0.1),
        delayed_r: ElectricalImpedance::from_base(1.0),
        delayed_c: Capacitance::from_base(0.5),
        longterm_r: ElectricalImpedance::from_base(5.0),
        longterm_c: Capacitance::from_base(0.3),
        leakage_r: ElectricalImpedance::from_base(1000.0),
        rated_voltage: ElectricPotential::from_base(2.7),
        mass: Mass::from_base(0.01),
    })
    .unwrap();
    let mut ckt_sc =
        NonlinearCircuit::new(parse("V1 s 0 2.5\nR1 s p 1\n.tran 0.05 0.5\n").unwrap());
    stamp_supercapacitor(&mut ckt_sc, "SC1", ["p", "0"], &sc).unwrap();
    let tr_sc = ckt_sc.transient(NewtonOptions::default()).unwrap();
    assert!(sample_v(&tr_sc, tr_sc.samples.len() - 1, "p") > 0.5);

    // Saturable inductor flux FD check & Chan hysteresis
    let sat = SaturableInductor {
        l_zero: Inductance::from_base(10e-6),
        l_sat: Inductance::from_base(1e-6),
        i_sat: ElectricCurrent::from_base(5.0),
        r_dcr: ElectricalImpedance::from_base(0.05),
        r_core: ElectricalImpedance::from_base(f64::INFINITY),
    };
    let di = 1e-4;
    let i_test = 3.0;
    let dphi = (sat
        .flux(ElectricCurrent::from_base(i_test + di))
        .into_base()
        - sat
            .flux(ElectricCurrent::from_base(i_test - di))
            .into_base())
        / (2.0 * di);
    let l_diff = sat
        .differential_inductance(ElectricCurrent::from_base(i_test))
        .into_base();
    assert!((dphi - l_diff).abs() / l_diff < 1e-6);
    assert!(l_diff < sat.l_zero.into_base() && l_diff > sat.l_sat.into_base());
    let chan = ChanHysteresis {
        b_sat: MagneticFluxDensity::from_base(0.4),
        b_rem: MagneticFluxDensity::from_base(0.15),
        h_coercive: MagneticFieldStrength::from_base(20.0),
    };
    let h0 = MagneticFieldStrength::from_base(0.0);
    assert!(chan.flux_density(h0, false) > chan.flux_density(h0, true));

    // Ferrite bead AC impedance matches electra_ac::components::FerriteBead::impedance
    let bead = FerriteBead::new(FerriteBeadSpec {
        r_dc: ElectricalImpedance::from_base(0.2),
        parasitic_c: Capacitance::from_base(0.5e-12),
        poles: vec![(Inductance::from_base(1e-6), Frequency::from_base(50e6))],
        saturation_current: ElectricCurrent::from_base(1.0),
    })
    .unwrap();
    let mut ckt_fb = NonlinearCircuit::new(parse("V1 s 0 0\nR1 s p 50\n").unwrap());
    stamp_ferrite_bead(&mut ckt_fb, "FB1", ["p", "0"], &bead).unwrap();
    let exc = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0)));
    let f_fb = Frequency::from_base(20e6);
    let ss_fb = ckt_fb
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("V1", exc)
        .unwrap();
    let ac_fb = ss_fb.solve(f_fb).unwrap();
    let vp_fb = ac_fb.voltage("p").unwrap().into_base();
    let z_fb_sim = Complex64::new(50.0, 0.0) * vp_fb / (Complex64::new(1.0, 0.0) - vp_fb);
    let z_fb_ref = bead
        .impedance(f_fb, ElectricCurrent::from_base(0.0))
        .unwrap()
        .into_base();
    assert!((z_fb_sim - z_fb_ref).norm() / z_fb_ref.norm() < 1e-6);

    // Common-mode choke: verify BOTH high CM impedance AND low DM impedance in AC MNA!
    let choke = CommonModeChoke::new(ChokeSpec {
        cm_inductance: Inductance::from_base(1e-3),
        leakage_inductance: Inductance::from_base(1e-6),
        r_dc: ElectricalImpedance::from_base(0.2),
        r_core: ElectricalImpedance::from_base(5000.0),
        interwinding_c: Capacitance::from_base(0.0),
    })
    .unwrap();
    let f_cmc = Frequency::from_base(100e3);
    // Common-mode excitation: both inputs driven equally by V1, both outputs loaded by 50 Ohm to GND.
    let mut ckt_cm2 = NonlinearCircuit::new(parse("V1 s 0 0\nR1 o1 0 50\nR2 o2 0 50\n").unwrap());
    stamp_common_mode_choke(&mut ckt_cm2, "CMC", ["s", "o1", "s", "o2"], &choke).unwrap();
    let ss_cm2 = ckt_cm2
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("V1", exc)
        .unwrap();
    let ac_cm = ss_cm2.solve(f_cmc).unwrap();
    let v_o1_cm = ac_cm.voltage("o1").unwrap().into_base().norm();

    // Differential-mode excitation: winding 1 driven +1 V, winding 2 driven with opposite polarity (return path).
    let mut ckt_dm = NonlinearCircuit::new(parse("V1 s1 0 0\nR1 o1 o2 100\n").unwrap());
    stamp_common_mode_choke(&mut ckt_dm, "CMC", ["s1", "o1", "0", "o2"], &choke).unwrap();
    let ss_dm = ckt_dm
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("V1", exc)
        .unwrap();
    let ac_dm = ss_dm.solve(f_cmc).unwrap();
    let v_dm_load = (ac_dm.voltage("o1").unwrap().into_base()
        - ac_dm.voltage("o2").unwrap().into_base())
    .norm();
    // CM must strongly attenuate (~|50 / (50 + j*628)| ≈ 0.08), while DM passes (~1.0)!
    assert!(
        v_o1_cm < 0.15 && v_dm_load > 0.98,
        "CMC modal check failed: v_cm={v_o1_cm} v_dm={v_dm_load}"
    );

    // Transformer step-up 2:1 check in AC
    let xfmr = TransformerStamp {
        kind: TransformerKind::PowerIsolation,
        turns_ratio: 2.0,
        magnetizing_l: Inductance::from_base(10e-3),
        winding_r: ElectricalImpedance::from_base(0.1),
    };
    let mut ckt_xf = NonlinearCircuit::new(parse("V1 p 0 0\nRL s 0 1k\n").unwrap());
    xfmr.stamp(&mut ckt_xf, "T1", ["p", "0"], ["s", "0"])
        .unwrap();
    let ss_xf = ckt_xf
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("V1", exc)
        .unwrap();
    let ac_xf = ss_xf.solve(Frequency::from_base(10e3)).unwrap();
    assert!((ac_xf.voltage("s").unwrap().into_base().norm() - 2.0).abs() < 0.05);

    let gyr = ActiveGyrator {
        r1: ElectricalImpedance::from_base(1000.0),
        r2: ElectricalImpedance::from_base(1000.0),
        r3: ElectricalImpedance::from_base(1000.0),
        c4: Capacitance::from_base(1e-6),
        r5: ElectricalImpedance::from_base(1000.0),
    };
    assert!((gyr.equivalent_inductance().into_base() - 1.0).abs() < 1e-12);
}

#[test]
fn diodes_optoelectronics_solar_and_thyristors() {
    let pin = PinDiode {
        off_capacitance: Capacitance::from_base(0.5e-12),
        r_min: ElectricalImpedance::from_base(1.0),
        charge_factor_ohm_a: 0.01,
    };
    assert!(
        pin.rf_resistance(ElectricCurrent::from_base(10e-3))
            .into_base()
            < pin
                .rf_resistance(ElectricCurrent::from_base(1e-4))
                .into_base()
    );

    let tvs = TvsDiode {
        breakdown_voltage: ElectricPotential::from_base(15.0),
        dynamic_resistance: ElectricalImpedance::from_base(1.0),
        bidirectional: true,
        capacitance: Capacitance::from_base(10e-12),
    };
    let mut ckt_tvs = NonlinearCircuit::new(parse("V1 s 0 30\nR1 s a 10\n").unwrap());
    tvs.stamp(&mut ckt_tvs, "D1", ["a", "0"]).unwrap();
    let dc_tvs = ckt_tvs.operating_point(NewtonOptions::default()).unwrap();
    assert!(dc_tvs.voltage("a").unwrap().into_base() < 17.5);

    // Esaki Tunnel Diode exhibits negative differential resistance (dI/dV < 0) between Vp and Vv.
    let td = TunnelDiode::default();
    let i_peak = td.current(ElectricPotential::from_base(0.065)).into_base();
    let i_mid = td.current(ElectricPotential::from_base(0.20)).into_base();
    assert!(
        i_mid < i_peak,
        "tunnel diode NDR: peak={i_peak} mid={i_mid}"
    );
    let mut ckt_td = NonlinearCircuit::new(parse("V1 s 0 0.05\nR1 s a 10\n").unwrap());
    td.stamp(&mut ckt_td, "TD1", ["a", "0"]).unwrap();
    let _dc_td = ckt_td.operating_point(NewtonOptions::default()).unwrap();

    let gunn = GunnDiode {
        g0: 0.1,
        v_th: 3.0,
        i_sat: 0.05,
    };
    assert!(
        gunn.current(ElectricPotential::from_base(6.0)).into_base()
            < gunn.current(ElectricPotential::from_base(2.5)).into_base()
    );
    assert!(
        Led {
            forward_voltage: ElectricPotential::from_base(2.0),
            wall_plug_efficiency: Dimensionless::from_base(0.4)
        }
        .optical_power_w(ElectricCurrent::from_base(0.02))
            > 0.01
    );
    assert!(
        LaserDiode {
            threshold_current: ElectricCurrent::from_base(0.02),
            slope_efficiency_w_per_a: 0.5
        }
        .optical_power_w(ElectricCurrent::from_base(0.01))
            == 0.0
    );
    let apd = Photodiode::new(
        PhotodiodeKind::Apd,
        0.8,
        ElectricCurrent::from_base(2e-10),
        ElectricCurrent::from_base(1e-9),
        ElectricPotential::from_base(100.0),
        3.0,
    )
    .unwrap();
    assert!(
        apd.photocurrent(
            aequitas::systems::si::quantities::Power::from_base(1e-3),
            ElectricPotential::from_base(90.0),
        )
        .unwrap()
        .into_base()
            > 1e-3
    );

    let pv = SolarCell {
        photocurrent: ElectricCurrent::from_base(5.0),
        i_s: ElectricCurrent::from_base(1e-9),
        v_th_eff: 0.026,
        r_s: ElectricalImpedance::from_base(0.01),
        r_sh: ElectricalImpedance::from_base(100.0),
    };
    let mpp = pv.maximum_power_point();
    assert!(mpp.p_max_w > 1.5 && mpp.fill_factor.into_base() > 0.6);
    let mut ckt_pv = NonlinearCircuit::new(parse("RL p 0 0.1\n").unwrap());
    pv.stamp(&mut ckt_pv, "PV1", ["p", "0"]).unwrap();
    let dc_pv = ckt_pv.operating_point(NewtonOptions::default()).unwrap();
    assert!(dc_pv.voltage("p").unwrap().into_base() > 0.2);

    let scr = Thyristor {
        kind: ThyristorKind::Scr,
        breakover_voltage: ElectricPotential::from_base(400.0),
        gate_trigger_current: ElectricCurrent::from_base(10e-3),
        holding_current: ElectricCurrent::from_base(20e-3),
        r_on: ElectricalImpedance::from_base(0.1),
        r_off: ElectricalImpedance::from_base(1e6),
        v_on: ElectricPotential::from_base(1.0),
    };
    assert!(!scr.is_bidirectional());
    let mut ckt_scr = NonlinearCircuit::new(parse("V1 s 0 12\nVG g 0 2\nRL s a 10\n").unwrap());
    scr.stamp(&mut ckt_scr, "SCR1", ["a", "g", "0"]).unwrap();
    let dc_scr = ckt_scr.operating_point(NewtonOptions::default()).unwrap();
    assert!(dc_scr.voltage("a").unwrap().into_base() < 2.0);
}

#[test]
fn ic_vacuum_tubes_and_electromechanical_models() {
    // Op-Amp non-inverting gain = 11x
    let op = OpAmpMacro::default();
    let mut ckt_op =
        NonlinearCircuit::new(parse("V1 inp 0 0.2\nRF out inn 10k\nRG inn 0 1k\n").unwrap());
    op.stamp(&mut ckt_op, "U1", ["inp", "inn", "out"]).unwrap();
    let dc_op = ckt_op.operating_point(NewtonOptions::default()).unwrap();
    let v_out = dc_op.voltage("out").unwrap().into_base();
    let expected_v = 11.0 * (0.2 - op.v_os.into_base());
    assert!(
        (v_out - expected_v).abs() < 0.01,
        "opamp gain output={v_out} expected={expected_v}"
    );

    // Rail clipping at 2 V input -> ~14 V
    let mut ckt_sat =
        NonlinearCircuit::new(parse("V1 inp 0 2.0\nRF out inn 10k\nRG inn 0 1k\n").unwrap());
    op.stamp(&mut ckt_sat, "U1", ["inp", "inn", "out"]).unwrap();
    let dc_sat = ckt_sat.operating_point(NewtonOptions::default()).unwrap();
    assert!(dc_sat.voltage("out").unwrap().into_base() < 14.1);

    let _ = (
        InAmpMacro {
            gain: 100.0,
            cmrr_db: 100.0,
            core: op,
        },
        ComparatorMacro {
            v_high: ElectricPotential::from_base(5.0),
            v_low: ElectricPotential::from_base(0.0),
            transition_v: 0.01,
            hysteresis_v: 0.05,
        },
        AnalogSwitch {
            r_on: ElectricalImpedance::from_base(5.0),
            r_off: ElectricalImpedance::from_base(1e8),
            c_off: Capacitance::from_base(2e-12),
        },
        VoltageReference {
            v_ref: ElectricPotential::from_base(2.5),
            tempco_ppm_per_k: 5.0,
        },
    );
    assert!(
        LdoRegulator {
            v_out: ElectricPotential::from_base(3.3),
            dropout: ElectricPotential::from_base(0.2),
            i_q: ElectricCurrent::from_base(1e-4),
            psrr_dc_db: 70.0
        }
        .efficiency(
            ElectricPotential::from_base(5.0),
            ElectricCurrent::from_base(0.1)
        )
        .into_base()
            > 0.65
    );

    // Buck averaged converter MNA
    let buck = SwitchingRegulator {
        kind: ConverterKind::Buck,
        duty: Dimensionless::from_base(0.25),
        switching_frequency: Frequency::from_base(500e3),
        r_sw: ElectricalImpedance::from_base(0.05),
        r_l: ElectricalImpedance::from_base(0.05),
    };
    let mut ckt_bk = NonlinearCircuit::new(parse("V1 vin 0 48\nRL vout 0 10\n").unwrap());
    buck.stamp_averaged(&mut ckt_bk, "BK1", ["vin", "vout"])
        .unwrap();
    let dc_bk = ckt_bk.operating_point(NewtonOptions::default()).unwrap();
    assert!((dc_bk.voltage("vout").unwrap().into_base() - 12.0).abs() < 0.2);

    let adc = AdcModel {
        architecture: AdcArchitecture::DeltaSigma,
        bits: 16,
        full_scale_rms: ElectricPotential::from_base(1.0),
        thermal_noise_rms: ElectricPotential::from_base(5e-6),
        jitter_s_rms: 1e-12,
        oversampling_ratio: 64.0,
        modulator_order: 2,
    };
    assert!(adc.sqnr_db() > 100.0 && adc.enob(Frequency::from_base(1e3)) > 14.0);
    assert!(
        DacModel {
            bits: 12,
            full_scale: ElectricPotential::from_base(4.096)
        }
        .lsb()
        .into_base()
            > 0.99e-3
    );
    let pll = PllModel {
        i_cp: ElectricCurrent::from_base(1e-3),
        k_vco_hz_per_v: 10e6,
        divider_n: 100.0,
        r1: ElectricalImpedance::from_base(2000.0),
        c1: Capacitance::from_base(10e-9),
    };
    assert!(pll.loop_bandwidth().into_base() > 10e3 && pll.damping_factor().into_base() > 0.5);
    assert!(
        DdsModel {
            phase_bits: 14,
            dac_bits: 12
        }
        .sfdr_dbc()
            > 80.0
    );
    assert!(
        DigitalGate {
            family: LogicFamily::Cmos,
            v_dd: ElectricPotential::from_base(1.2),
            c_load: Capacitance::from_base(10e-15),
            i_leak: ElectricCurrent::from_base(1e-9)
        }
        .total_power(1e9, 0.2)
        .into_base()
            > 0.0
    );
    assert!(
        ComputePowerProfile {
            static_power: Power::from_base(2.0),
            peak_dynamic_power: Power::from_base(50.0),
            v_core: ElectricPotential::from_base(1.0),
            step_rise_time_s: 1e-7
        }
        .peak_di_dt_a_per_s()
            > 1e8
    );
    let mram = MemoryCell {
        technology: MemoryTechnology::Mram,
        r_low: ElectricalImpedance::from_base(1000.0),
        r_high: ElectricalImpedance::from_base(2800.0),
        capacitance: Capacitance::from_base(1e-15),
        endurance_cycles: 1_000_000_000_000,
    };
    assert!((mram.tmr_ratio().into_base() - 1.8).abs() < 1e-12);

    // Vacuum tubes
    assert!(
        ThermionicDiode { perveance: 1e-3 }
            .plate_current(ElectricPotential::from_base(100.0))
            .into_base()
            > 0.5
    );
    let ax7 = Triode::preset_12ax7();
    let mut ckt_tri =
        NonlinearCircuit::new(parse("VB b 0 250\nVG g 0 -1.5\nRP b p 100k\n").unwrap());
    ax7.stamp(&mut ckt_tri, "V1", ["p", "g", "0"]).unwrap();
    let dc_tri = ckt_tri.operating_point(NewtonOptions::default()).unwrap();
    let vp_tri = dc_tri.voltage("p").unwrap().into_base();
    assert!(vp_tri > 50.0 && vp_tri < 245.0, "12AX7 plate={vp_tri}");

    let el34 = Pentode::preset_el34();
    let mut ckt_pen =
        NonlinearCircuit::new(parse("VB b 0 300\nVS g2 0 250\nVG g 0 -12\nRP b p 2k\n").unwrap());
    el34.stamp(&mut ckt_pen, "V2", ["p", "g2", "g", "0"])
        .unwrap();
    let dc_pen = ckt_pen.operating_point(NewtonOptions::default()).unwrap();
    let vp_pen = dc_pen.voltage("p").unwrap().into_base();
    assert!(vp_pen > 20.0 && vp_pen < 290.0, "EL34 plate={vp_pen}");

    let twt = MicrowaveTube {
        kind: MicrowaveTubeKind::Twt,
        alpha_a: 2.0,
        beta_a: 1.0,
        alpha_phi: 4.0,
        beta_phi: 9.0,
    };
    assert!(twt.transfer(1.0).0 > 0.9 && twt.transfer(1.0).1 > 0.3);
    assert!(
        (Photomultiplier {
            stages: 10,
            secondary_emission: 4.0
        }
        .gain()
            - 1_048_576.0)
            .abs()
            < 1.0
    );
    assert!(
        GeigerTube {
            dead_time_s: 1e-4,
            paralyzable: true
        }
        .observed_rate_hz(1000.0)
            < 1000.0
    );

    // Electromechanical, sensors, protection, and timing
    let relay = ElectromechanicalRelay {
        coil_r: ElectricalImpedance::from_base(100.0),
        coil_l: Inductance::from_base(10e-3),
        pull_in_current: ElectricCurrent::from_base(0.03),
        contact_r_on: ElectricalImpedance::from_base(0.1),
        contact_r_off: ElectricalImpedance::from_base(1e7),
    };
    let mut ckt_r = NonlinearCircuit::new(parse("VC cp 0 5\nVS s 0 12\nRL no 0 10\n").unwrap());
    relay
        .stamp(&mut ckt_r, "K1", ["cp", "0"], ["s", "no"])
        .unwrap();
    let dc_r = ckt_r.operating_point(NewtonOptions::default()).unwrap();
    assert!(dc_r.voltage("no").unwrap().into_base() > 11.5);
    let _ = (
        SolidStateRelay {
            trigger_vf: ElectricPotential::from_base(1.2),
            r_on: ElectricalImpedance::from_base(0.2),
        },
        StepperMotor {
            steps_per_rev: 200,
            holding_torque: Torque::from_base(0.4),
        },
        VoiceCoilActuator {
            force_constant: ForcePerCurrent::from_base(5.0),
            coil_r: ElectricalImpedance::from_base(8.0),
        },
        HallSensor {
            sensitivity_v_per_t: 50.0,
        },
        PyroelectricSensor {
            thermal_tau_s: 0.2,
            electrical_tau_s: 1.5,
        },
        PptcPolyfuse {
            i_hold: ElectricCurrent::from_base(1.0),
            i_trip: ElectricCurrent::from_base(2.0),
            r_cold: ElectricalImpedance::from_base(0.1),
            r_tripped: ElectricalImpedance::from_base(50.0),
        },
    );

    // Coupled DC Motor transient spin-up
    let motor = DcMotor {
        r_a: ElectricalImpedance::from_base(1.0),
        l_a: Inductance::from_base(1e-3),
        k_e_vs_per_rad: 0.1,
        inertia: MomentOfInertia::from_base(1e-4),
        friction_nms_per_rad: 1e-4,
    };
    let mut ckt_mot = NonlinearCircuit::new(parse("V1 p 0 12\n.tran 0.002 0.2\n").unwrap());
    let w_node = motor.stamp(&mut ckt_mot, "M1", ["p", "0"]).unwrap();
    let tr_mot = ckt_mot.transient(NewtonOptions::default()).unwrap();
    let w_end = sample_v(&tr_mot, tr_mot.samples.len() - 1, &w_node);
    assert!(
        w_end > 0.7 * motor.no_load_speed_rad_per_s(ElectricPotential::from_base(12.0)),
        "w_end={w_end}"
    );

    // Induction motor breakdown torque peak
    let ind_m = InductionMotor {
        r1: 0.5,
        x1: 1.2,
        r2_prime: 0.4,
        x2_prime: 1.2,
        sync_omega_rad_per_s: 188.5,
    };
    let sb = ind_m.breakdown_slip();
    let t_max = ind_m.torque_nm(sb, ElectricPotential::from_base(230.0));
    assert!(t_max > ind_m.torque_nm(0.5 * sb, ElectricPotential::from_base(230.0)));
    assert!(t_max > ind_m.torque_nm(2.0 * sb, ElectricPotential::from_base(230.0)));

    // Thermocouple & RTD Callendar-Van Dusen exact inverse round-trip
    let tc = Thermocouple {
        kind: ThermocoupleType::K,
    };
    assert!(
        tc.voltage(
            ThermodynamicTemperature::from_base(398.15),
            ThermodynamicTemperature::from_base(298.15)
        )
        .into_base()
            > 4e-3
    );
    let rtd = RtdSensor {
        r0: ElectricalImpedance::from_base(100.0),
    };
    for t_c in [-150.0, -50.0, 0.0, 100.0, 500.0] {
        let temp = ThermodynamicTemperature::from_affine_unit::<DegreeCelsius>(t_c);
        let r = rtd.resistance_at(temp);
        let t_inv = rtd.temperature_from_r(r).in_affine_unit::<DegreeCelsius>();
        assert!(
            (t_inv - t_c).abs() < 1e-6,
            "RTD round-trip err at {t_c}: {t_inv}"
        );
    }

    assert!(
        ImageSensorPixel {
            full_well_e: 10_000.0,
            read_noise_e: 2.0,
            quantum_efficiency: 0.8
        }
        .dynamic_range_db()
            > 70.0
    );
    assert!(
        Fuse {
            i2t_rating: 1.0,
            rated_current: ElectricCurrent::from_base(2.0)
        }
        .blow_time(ElectricCurrent::from_base(10.0))
        .into_base()
            < 0.02
    );

    let gdt = GasDischargeTube {
        breakdown_voltage: ElectricPotential::from_base(90.0),
        arc_voltage: ElectricPotential::from_base(15.0),
        arc_resistance: ElectricalImpedance::from_base(1.0),
    };
    let mut ckt_gdt = NonlinearCircuit::new(parse("V1 s 0 200\nR1 s a 10\n").unwrap());
    gdt.stamp(&mut ckt_gdt, "G1", ["a", "0"]).unwrap();
    let dc_gdt = ckt_gdt.operating_point(NewtonOptions::default()).unwrap();
    assert!(dc_gdt.voltage("a").unwrap().into_base() < 120.0);

    let xtal = QuartzCrystal {
        kind: FrequencyReferenceKind::QuartzAtCut,
        frequency: Frequency::from_base(10e6),
        c0: Capacitance::from_base(5e-12),
        c1: Capacitance::from_base(20e-15),
        q: 100_000.0,
        turnover_temp: ThermodynamicTemperature::from_base(298.15),
        a3_per_k3: -1.0e-10,
        a1_per_k: 0.0,
    };
    let _bvd = xtal.to_bvd().unwrap();
    assert!(
        xtal.pull_fraction(Capacitance::from_base(15e-12))
            .into_base()
            > 0.0
    );
    assert!(
        xtal.temp_drift_fraction(TemperatureDifference::from_base(20.0))
            .into_base()
            .abs()
            > 0.0
    );
    let ocxo = FrequencyStability::preset(FrequencyReferenceKind::Ocxo);
    let tcxo = FrequencyStability::preset(FrequencyReferenceKind::Tcxo);
    assert!(ocxo.jitter_1s_s().into_base() < tcxo.jitter_1s_s().into_base());
    let _ = (Time::from_base(1.0), TAU);
}

#[test]
fn regression_issues_294_295_296_capacitor_transformer_buck_and_choke() {
    let t_ref = ThermodynamicTemperature::from_base(298.15);
    let exc = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0)));

    // Issue #294: X7R stamped at DC bias must match RealCapacitor::effective_capacitance() (no double derating),
    // and Y5V (p = 0.65 > 0.5) at high bias must keep strictly positive differential capacitance (passive).
    for (tech, v_bias, tol) in [
        (CapacitorTechnology::X7r, 10.0, 0.02),
        (CapacitorTechnology::Y5v, 12.8, 0.05),
    ] {
        let spec = CapacitorSpec::preset(
            tech,
            Capacitance::from_base(10e-6),
            ElectricalImpedance::from_base(0.0),
            Inductance::from_base(0.0),
            ElectricPotential::from_base(16.0),
        );
        let rc = RealCapacitor::new(spec, ElectricPotential::from_base(v_bias), t_ref).unwrap();
        let c_ref = rc.effective_capacitance().into_base();
        let deck = format!("V1 s 0 {v_bias:.6}\nR1 s c 10\n");
        let mut ckt = NonlinearCircuit::new(parse(&deck).unwrap());
        stamp_real_capacitor(&mut ckt, "C1", ["c", "0"], &rc).unwrap();
        let ss = ckt
            .small_signal(NewtonOptions::default())
            .unwrap()
            .with_source("V1", exc)
            .unwrap();
        let f = Frequency::from_base(10e3);
        let ac = ss.solve(f).unwrap();
        let vc = ac.voltage("c").unwrap().into_base();
        let z_c = Complex64::new(10.0, 0.0) * vc / (Complex64::new(1.0, 0.0) - vc);
        let y_c = Complex64::new(1.0, 0.0) / z_c;
        let c_sim = y_c.im / (TAU * f.into_base());
        assert!(
            c_sim > 0.0,
            "{tech:?} must stay passive (dQ/dV > 0): c_sim={c_sim}"
        );
        let rel = (c_sim - c_ref).abs() / c_ref;
        assert!(
            rel < tol,
            "{tech:?} biased C mismatch: sim={c_sim} ref={c_ref} rel={rel}"
        );
    }

    // Issue #295: TransformerStamp & SwitchingRegulator (Buck/Boost/BuckBoost) must present POSITIVE Z_in.
    let xfmr = TransformerStamp {
        kind: TransformerKind::PowerIsolation,
        turns_ratio: 2.0,
        magnetizing_l: Inductance::from_base(1.0),
        winding_r: ElectricalImpedance::from_base(1e-3),
    };
    let mut ckt_xf = NonlinearCircuit::new(parse("V1 s 0 0\nRS s p 25\nRL sec 0 100\n").unwrap());
    xfmr.stamp(&mut ckt_xf, "T1", ["p", "0"], ["sec", "0"])
        .unwrap();
    let ss_xf = ckt_xf
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("V1", exc)
        .unwrap();
    let ac_xf = ss_xf.solve(Frequency::from_base(10e3)).unwrap();
    let vp_xf = ac_xf.voltage("p").unwrap().into_base();
    // Reflected R_L / n^2 = 25 Ohm -> divider with RS=25 gives V(p) ≈ 0.5 V (NOT negative Z_in!).
    assert!(
        (vp_xf.re - 0.5).abs() < 0.02,
        "transformer input divider must be passive: vp={vp_xf:?}"
    );

    for (kind, duty, expected_m) in [
        (ConverterKind::Buck, 0.5, 0.5),
        (ConverterKind::Boost, 0.5, 2.0),
        (ConverterKind::BuckBoost, 0.5, -1.0),
    ] {
        let reg = SwitchingRegulator {
            kind,
            duty: Dimensionless::from_base(duty),
            switching_frequency: Frequency::from_base(500e3),
            r_sw: ElectricalImpedance::from_base(1e-4),
            r_l: ElectricalImpedance::from_base(0.0),
        };
        let mut ckt =
            NonlinearCircuit::new(parse("V1 src 0 12\nRS src vin 1\nRL vout 0 10\n").unwrap());
        reg.stamp_averaged(&mut ckt, "CV", ["vin", "vout"]).unwrap();
        let dc = ckt.operating_point(NewtonOptions::default()).unwrap();
        let vin = dc.voltage("vin").unwrap().into_base();
        let vout = dc.voltage("vout").unwrap().into_base();
        let r_in_expected = 10.0 / (expected_m * expected_m);
        let vin_expected = 12.0 * r_in_expected / (1.0 + r_in_expected);
        assert!(
            vin < 12.0 && (vin - vin_expected).abs() < 1e-3,
            "{kind:?} must draw positive input current: vin={vin} expected={vin_expected}"
        );
        assert!((vout - expected_m * vin).abs() < 1e-3);
    }

    // Issue #296: stamp_common_mode_choke with non-zero C_iw matches CommonModeChoke::to_touchstone_4p.
    let choke = CommonModeChoke::new(ChokeSpec {
        cm_inductance: Inductance::from_base(1e-3),
        leakage_inductance: Inductance::from_base(5e-6),
        r_dc: ElectricalImpedance::from_base(0.5),
        r_core: ElectricalImpedance::from_base(200.0),
        interwinding_c: Capacitance::from_base(50e-12),
    })
    .unwrap();
    let f_t = Frequency::from_base(5e6);
    let ts4 = choke
        .to_touchstone_4p(&[f_t], ElectricalImpedance::from_base(50.0))
        .unwrap();
    let s11_ref = ts4.points[0].1[0];
    let s21_ref = ts4.points[0].1[1];
    // Measure port 0 input reflection S11 and thru S21 with 50 Ohm terminations on all 4 ports.
    let mut ckt_s = NonlinearCircuit::new(
        parse("V1 s 0 0\nR0 s p0 50\nR1 p1 0 50\nR2 p2 0 50\nR3 p3 0 50\n").unwrap(),
    );
    stamp_common_mode_choke(&mut ckt_s, "CMC", ["p0", "p1", "p2", "p3"], &choke).unwrap();
    let ss_s = ckt_s
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("V1", exc)
        .unwrap();
    let ac_s = ss_s.solve(f_t).unwrap();
    let s11_sim = Complex64::new(2.0, 0.0) * ac_s.voltage("p0").unwrap().into_base()
        - Complex64::new(1.0, 0.0);
    let s21_sim = Complex64::new(2.0, 0.0) * ac_s.voltage("p1").unwrap().into_base();
    assert!(
        (s11_sim - s11_ref).norm() < 1e-6 && (s21_sim - s21_ref).norm() < 1e-6,
        "CMC stamp vs Touchstone4P mismatch: s11=({s11_sim:?} vs {s11_ref:?}), s21=({s21_sim:?} vs {s21_ref:?})"
    );
}

#[test]
fn regression_issue_297_nonlinear_component_edge_cases() {
    // 1. Memristor Joglekar window near w = 0.05 stays strictly bounded with suppressed drift.
    let mem_j = Memristor {
        r_on: ElectricalImpedance::from_base(100.0),
        r_off: ElectricalImpedance::from_base(10_000.0),
        mobility_factor_per_a_s: 5000.0,
        initial_state: 0.05,
        window: MemristorWindow::Joglekar { order: 1 },
    };
    let mut ckt_mj =
        NonlinearCircuit::new(parse("V1 in 0 SIN(0 -1.5 1)\n.tran 0.01 0.5\n").unwrap());
    let wj = mem_j.stamp(&mut ckt_mj, "MJ", ["in", "0"]).unwrap();
    let tr_mj = ckt_mj.transient(NewtonOptions::default()).unwrap();
    for i in 0..tr_mj.samples.len() {
        let w = sample_v(&tr_mj, i, &wj);
        assert!(
            (0.0..=1.0).contains(&w),
            "Joglekar state escaped [0,1]: {w}"
        );
    }

    // 2. Thermistor Steinhart-Hart with c == 0.0 exact formula + self-heating temperature rise.
    let t_ref = ThermodynamicTemperature::from_base(298.15);
    let sh0 = Thermistor {
        kind: ThermistorKind::NtcSteinhartHart {
            a: 1.0 / 298.15 - 2.5e-4 * 1000.0_f64.ln(),
            b: 2.5e-4,
            c: 0.0,
        },
        dissipation_w_per_k: 5e-3,
        thermal_capacitance_j_per_k: 1e-2,
    };
    assert!((sh0.resistance_at(t_ref).into_base() - 1000.0).abs() < 1e-6);
    let mut ckt_sh = NonlinearCircuit::new(parse("V1 a 0 3\n").unwrap());
    let dt_sh = sh0
        .stamp_self_heating(&mut ckt_sh, "SH1", ["a", "0"], t_ref)
        .unwrap();
    let dc_sh = ckt_sh.operating_point(NewtonOptions::default()).unwrap();
    assert!(dc_sh.voltage(&dt_sh).unwrap().into_base() > 0.5);

    // 3. Varistor 50 kV surge DC convergence with high exponent.
    let mov = Varistor {
        nominal_voltage: ElectricPotential::from_base(20.0),
        reference_current: ElectricCurrent::from_base(1e-3),
        exponent: 35.0,
        leakage_resistance: ElectricalImpedance::from_base(1e7),
    };
    let mut ckt_mov = NonlinearCircuit::new(parse("V1 s 0 50000\nR1 s a 100\n").unwrap());
    mov.stamp(&mut ckt_mov, "MV1", ["a", "0"]).unwrap();
    let dc_mov = ckt_mov.operating_point(NewtonOptions::default()).unwrap();
    assert!(dc_mov.voltage("a").unwrap().into_base().is_finite());

    // 4. Thyristor SCR triggered by a current source (no singular floating gate).
    let scr = Thyristor {
        kind: ThyristorKind::Scr,
        breakover_voltage: ElectricPotential::from_base(400.0),
        gate_trigger_current: ElectricCurrent::from_base(10e-3),
        holding_current: ElectricCurrent::from_base(20e-3),
        r_on: ElectricalImpedance::from_base(0.1),
        r_off: ElectricalImpedance::from_base(1e6),
        v_on: ElectricPotential::from_base(1.0),
    };
    let mut ckt_scr = NonlinearCircuit::new(parse("V1 s 0 12\nRL s a 10\nIG 0 g 0.02\n").unwrap());
    scr.stamp(&mut ckt_scr, "SCR2", ["a", "g", "0"]).unwrap();
    let dc_scr = ckt_scr.operating_point(NewtonOptions::default()).unwrap();
    assert!(dc_scr.voltage("a").unwrap().into_base() < 2.0);

    // 5. SolarCell finite R_sh V_oc accuracy & I_ph == 0 handling.
    let pv_sh = SolarCell {
        photocurrent: ElectricCurrent::from_base(1.0),
        i_s: ElectricCurrent::from_base(1e-9),
        v_th_eff: 0.026,
        r_s: ElectricalImpedance::from_base(0.05),
        r_sh: ElectricalImpedance::from_base(2.0),
    };
    let mpp_sh = pv_sh.maximum_power_point();
    assert!(
        pv_sh.current_at(mpp_sh.v_oc).into_base().abs() < 1e-6,
        "V_oc must satisfy I(V_oc) == 0"
    );
    let pv_dark = SolarCell {
        photocurrent: ElectricCurrent::from_base(0.0),
        ..pv_sh
    };
    assert!(pv_dark.maximum_power_point().p_max_w == 0.0);

    // 6. Triode & Pentode positive grid drive (arg > 40) match plate_current() exactly.
    let tri = Triode::preset_12ax7();
    let mut ckt_tri = NonlinearCircuit::new(parse("VP s 0 200\nRS s p 100\nVG g 0 15\n").unwrap());
    tri.stamp(&mut ckt_tri, "V1", ["p", "g", "0"]).unwrap();
    let dc_tri = ckt_tri.operating_point(NewtonOptions::default()).unwrap();
    let vp_sim = dc_tri.voltage("p").unwrap().into_base();
    let ip_sim = (200.0 - vp_sim) / 100.0;
    let ip_ref = tri
        .plate_current(
            ElectricPotential::from_base(vp_sim),
            ElectricPotential::from_base(15.0),
        )
        .into_base();
    assert!(
        (ip_sim - ip_ref).abs() / ip_ref < 1e-3,
        "high-overdrive triode mismatch: sim={ip_sim} ref={ip_ref}"
    );

    // 7. RtdSensor::temperature_from_r extreme inputs stay finite and clamped.
    let rtd = RtdSensor {
        r0: ElectricalImpedance::from_base(100.0),
    };
    assert!(
        rtd.temperature_from_r(ElectricalImpedance::from_base(0.0))
            .into_base()
            .is_finite()
    );
    assert!(
        rtd.temperature_from_r(ElectricalImpedance::from_base(10_000.0))
            .into_base()
            .is_finite()
    );
    assert!(
        rtd.temperature_from_r(ElectricalImpedance::from_base(f64::NAN))
            .into_base()
            .is_nan()
    );
}

/// Regression tests for #567: `Photodiode` parameter validation, avalanche breakdown error,
/// and APD bulk vs. surface dark-current multiplication.
#[test]
fn issue_567_photodiode_validation_breakdown_and_apd_dark_current() {
    use aequitas::systems::si::quantities::Power;
    use electra_circuit::components::PhotodiodeError;

    // 1. Non-positive breakdown_voltage and miller_n <= 0 must return typed errors (never M = 1000).
    let zero_vbr = Photodiode::new(
        PhotodiodeKind::Apd,
        0.8,
        ElectricCurrent::from_base(0.0),
        ElectricCurrent::from_base(0.0),
        ElectricPotential::from_base(0.0),
        3.0,
    );
    assert!(matches!(
        zero_vbr,
        Err(PhotodiodeError::InvalidBreakdownVoltage(_))
    ));

    let neg_vbr = Photodiode::new(
        PhotodiodeKind::Apd,
        0.8,
        ElectricCurrent::from_base(0.0),
        ElectricCurrent::from_base(0.0),
        ElectricPotential::from_base(-10.0),
        3.0,
    );
    assert!(matches!(
        neg_vbr,
        Err(PhotodiodeError::InvalidBreakdownVoltage(_))
    ));

    for bad_n in [0.0, -2.0, f64::NAN, f64::INFINITY] {
        let res = Photodiode::new(
            PhotodiodeKind::Apd,
            0.8,
            ElectricCurrent::from_base(0.0),
            ElectricCurrent::from_base(0.0),
            ElectricPotential::from_base(100.0),
            bad_n,
        );
        assert!(matches!(
            res,
            Err(PhotodiodeError::InvalidMillerExponent(_))
        ));

        // Even if constructed directly via struct literal, gain() must reject invalid miller_n.
        let raw = Photodiode {
            kind: PhotodiodeKind::Apd,
            responsivity_a_per_w: 0.8,
            surface_dark_current: ElectricCurrent::from_base(0.0),
            bulk_dark_current: ElectricCurrent::from_base(0.0),
            breakdown_voltage: ElectricPotential::from_base(100.0),
            miller_n: bad_n,
        };
        assert!(matches!(
            raw.gain(ElectricPotential::from_base(50.0)),
            Err(PhotodiodeError::InvalidMillerExponent(_))
        ));
    }

    // Small positive V_br < 1 V must NOT be clamped to 1 V.
    let low_vbr = Photodiode::new(
        PhotodiodeKind::Apd,
        0.5,
        ElectricCurrent::from_base(0.0),
        ElectricCurrent::from_base(0.0),
        ElectricPotential::from_base(0.5),
        2.0,
    )
    .unwrap();
    let m_low = low_vbr.gain(ElectricPotential::from_base(0.25)).unwrap();
    let expected_low = 1.0 / (1.0 - 0.5_f64.powi(2));
    assert!((m_low - expected_low).abs() < 1e-12);

    // 2. v_reverse >= breakdown_voltage returns AvalancheBreakdown error for APD.
    let apd = Photodiode::new(
        PhotodiodeKind::Apd,
        0.8,
        ElectricCurrent::from_base(3.0e-9),
        ElectricCurrent::from_base(1.0e-9),
        ElectricPotential::from_base(100.0),
        3.0,
    )
    .unwrap();
    assert!(matches!(
        apd.gain(ElectricPotential::from_base(100.0)),
        Err(PhotodiodeError::AvalancheBreakdown { .. })
    ));
    assert!(matches!(
        apd.gain(ElectricPotential::from_base(110.0)),
        Err(PhotodiodeError::AvalancheBreakdown { .. })
    ));
    assert!(matches!(
        apd.photocurrent(Power::from_base(1e-6), ElectricPotential::from_base(100.0)),
        Err(PhotodiodeError::AvalancheBreakdown { .. })
    ));

    // Negative optical power is rejected.
    assert!(matches!(
        apd.photocurrent(Power::from_base(-1e-6), ElectricPotential::from_base(50.0)),
        Err(PhotodiodeError::InvalidOpticalPower(_))
    ));

    // 3. APD photocurrent multiplies bulk_dark_current by M(V_rev) and leaves surface_dark_current unmultiplied.
    let v_rev = ElectricPotential::from_base(90.0);
    let m = apd.gain(v_rev).unwrap();
    let expected_m = 1.0 / (1.0 - 0.9_f64.powi(3));
    assert!((m - expected_m).abs() < 1e-12);

    // Dark condition (P_opt = 0): I_dark = M * I_db + I_ds.
    let i_dark = apd
        .photocurrent(Power::from_base(0.0), v_rev)
        .unwrap()
        .into_base();
    let expected_dark = expected_m * 1.0e-9 + 3.0e-9;
    assert!((i_dark - expected_dark).abs() < 1e-20);

    // Illuminated condition: I_total = M * (R * P_opt + I_db) + I_ds.
    let p_opt = 2.0e-6;
    let i_lit = apd
        .photocurrent(Power::from_base(p_opt), v_rev)
        .unwrap()
        .into_base();
    let expected_lit = expected_m * (0.8 * p_opt + 1.0e-9) + 3.0e-9;
    assert!((i_lit - expected_lit).abs() < 1e-18);

    // PIN diode has M = 1: I_total = R * P_opt + I_db + I_ds.
    let pin = Photodiode::new(
        PhotodiodeKind::Pin,
        0.8,
        ElectricCurrent::from_base(3.0e-9),
        ElectricCurrent::from_base(1.0e-9),
        ElectricPotential::from_base(50.0),
        2.0,
    )
    .unwrap();
    assert_eq!(pin.gain(ElectricPotential::from_base(10.0)).unwrap(), 1.0);
    let i_pin = pin
        .photocurrent(Power::from_base(p_opt), ElectricPotential::from_base(10.0))
        .unwrap()
        .into_base();
    assert!((i_pin - (0.8 * p_opt + 4.0e-9)).abs() < 1e-18);
}
