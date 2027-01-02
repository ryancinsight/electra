//! Validation tests for #570: ultrasound HV pulsers, T/R switches, TGC, and LNA noise matching.

use aequitas::systems::si::quantities::{
    Capacitance, Dimensionless, ElectricCharge, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Frequency, Inductance, Power, Pressure, ThermodynamicTemperature, Time,
};
use aequitas::systems::si::spectral::{
    CurrentAmplitudeSpectralDensity, VoltageAmplitudeSpectralDensity,
};
use electra_ac::Complex64;
use electra_circuit::nonlinear::{AcExcitation, NewtonOptions, NonlinearCircuit};
use electra_circuit::receiver::{
    BlankingWindow, Decibel, GainBlankingStage, LinearDbTgc, LnaNoiseModel, PiecewiseLinearTgc,
    PowerLevel, TgcStage,
};
use electra_circuit::ultrasound::{
    Bipolar, DwellPattern, HvPulser, MultiLevel, OutputPath, OutputStage, TrSwitch, Unipolar,
    VoltageRange, class_ab_conduction_efficiency, class_e_series_inductance,
    class_e_shunt_capacitance, compare_drive_topologies, damping_resistor, driver_efficiency,
    dynamic_switching_loss, load_quality_factor, nlevel_dynamic_loss, nlevel_energy_per_cycle,
    nlevel_power_saving, nlevel_rails, reactive_drive_power, ringdown_cycles,
    switching_node_ringing, tuning_inductor,
};
use electra_circuit::{Instant, Transient, parse};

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
fn kwavers_driver_five_level_and_reactive_parity() {
    let c = Capacitance::from_base(100e-12);
    let v_pp = ElectricPotential::from_base(100.0);
    let f = Frequency::from_base(5e6);
    let duty = Dimensionless::from_base(0.1);
    let eta_1 = Dimensionless::from_base(1.0);
    let eta_0 = Dimensionless::from_base(0.0);

    // 2-level: P_2 = duty * f * C * V_pp^2 = 0.1 * 5e6 * 100e-12 * 10000 = 0.5 W
    let p2 = dynamic_switching_loss(c, v_pp, f, duty, 2, eta_0).into_base();
    assert!((p2 - 0.5).abs() < 1e-12, "p2={p2}");

    // 3-level RTZ: P_3 = P_2 / 2 = 0.25 W
    let p3 = dynamic_switching_loss(c, v_pp, f, duty, 3, eta_0).into_base();
    assert!((p3 - 0.25).abs() < 1e-12, "p3={p3}");

    // 5-level ideal charge recovery: P_5 = P_2 / (5 - 1) = P_2 / 4 = 0.125 W
    let p5_ideal = dynamic_switching_loss(c, v_pp, f, duty, 5, eta_1).into_base();
    assert!((p5_ideal - 0.125).abs() < 1e-12, "p5_ideal={p5_ideal}");

    // Relative helpers match five_level.rs
    let p5_rel = nlevel_dynamic_loss(Power::from_base(p3), 5, eta_1).into_base();
    assert!((p5_rel - 0.125).abs() < 1e-12);
    let saving = nlevel_power_saving(Power::from_base(p3), 5, eta_1).into_base();
    assert!((saving - 0.125).abs() < 1e-12);
    let e5 = nlevel_energy_per_cycle(c, v_pp, 5, eta_1).into_base();
    assert!((e5 - 2.5e-7).abs() < 1e-15);

    assert_eq!(nlevel_rails(2), 1);
    assert_eq!(nlevel_rails(3), 1);
    assert_eq!(nlevel_rails(5), 2);
    assert_eq!(nlevel_rails(7), 5);

    let cmp = compare_drive_topologies(c, v_pp, f, duty, Power::from_base(0.5));
    assert_eq!(cmp[0].n_levels, 3);
    assert_eq!(cmp[1].n_levels, 5);
    assert_eq!(cmp[2].additional_rails, 1);
    assert_eq!(cmp[1].cr_efficiency.into_base(), 0.85);
    assert_eq!(cmp[2].cr_efficiency.into_base(), 0.70);
    assert!(cmp[1].dynamic_loss.into_base() < cmp[2].dynamic_loss.into_base());
    assert!(cmp[1].dynamic_loss.into_base() < cmp[0].dynamic_loss.into_base());

    // Reactive tuning formulas match kwavers-driver/src/driver/reactive.rs
    let l_tune = tuning_inductor(c, f).into_base();
    let expected_l = 1.0 / ((2.0 * std::f64::consts::PI * 5e6).powi(2) * 100e-12);
    assert!((l_tune - expected_l).abs() / expected_l < 1e-12);

    let q = load_quality_factor(c, f, ElectricalImpedance::from_base(50.0)).into_base();
    let r_damp = damping_resistor(c, f, Dimensionless::from_base(q)).into_base();
    assert!((r_damp - 50.0).abs() < 1e-9);
    assert!(
        (ringdown_cycles(Dimensionless::from_base(std::f64::consts::PI)).into_base() - 1.0).abs()
            < 1e-12
    );
    assert!(
        (driver_efficiency(Power::from_base(3.0), Power::from_base(1.0)).into_base() - 0.75).abs()
            < 1e-12
    );

    // HV7355 ringing reference from kwavers-driver: 1.5 A * sqrt(10 nH / 25 pF) = 30 V
    let v_ring = switching_node_ringing(
        ElectricCurrent::from_base(1.5),
        Inductance::from_base(10e-9),
        Capacitance::from_base(25e-12),
    )
    .into_base();
    assert!((v_ring - 30.0).abs() < 1e-9, "v_ring={v_ring}");

    // Reactive drive power & Class-AB / Class-E helpers
    let pr = reactive_drive_power(c, v_pp, f, duty).into_base();
    assert!((pr - 0.5).abs() < 1e-12);
    assert!(
        (class_ab_conduction_efficiency(v_pp, v_pp).into_base() - std::f64::consts::FRAC_PI_4)
            .abs()
            < 1e-12
    );
    assert!(class_e_shunt_capacitance(f, ElectricalImpedance::from_base(50.0)).into_base() > 0.0);
    assert!(
        class_e_series_inductance(
            f,
            ElectricalImpedance::from_base(50.0),
            Dimensionless::from_base(5.0)
        )
        .into_base()
            > 0.0
    );
}

#[test]
fn pulser_typestate_dissipation_matches_kwavers_driver() {
    let stage = OutputStage {
        source: OutputPath::new(
            ElectricalImpedance::from_base(10.0),
            ElectricCurrent::from_base(2.0),
        ),
        sink: OutputPath::new(
            ElectricalImpedance::from_base(10.0),
            ElectricCurrent::from_base(2.0),
        ),
        zero_clamp: Some(OutputPath::new(
            ElectricalImpedance::from_base(15.0),
            ElectricCurrent::from_base(1.5),
        )),
    };
    let pulser = HvPulser::<Bipolar>::builder()
        .rails(VoltageRange::bipolar(ElectricPotential::from_base(50.0)).unwrap())
        .output_stage(stage)
        .gate_charge(
            ElectricCharge::from_base(5e-9),
            ElectricPotential::from_base(10.0),
        )
        .reverse_recovery(ElectricCharge::from_base(1e-9))
        .build()
        .unwrap();

    let diss = pulser.dissipation(
        Frequency::from_base(2e6),
        Dimensionless::from_base(0.2),
        Capacitance::from_base(100e-12),
        ElectricPotential::from_base(100.0),
        ElectricalImpedance::from_base(10.0),
        DwellPattern::Equal,
    );

    // 3-level RTZ: dynamic_total = 0.2 * 2e6 * 100e-12 * 100^2 * 0.5 = 0.2 W
    assert!((diss.dynamic_total.into_base() - 0.2).abs() < 1e-12);
    // step = 50 V, r_total = 20 ohm -> demanded = 2.5 A > 2.0 A -> current limited
    assert!(diss.current_limited);
    assert!((diss.peak_edge_current.into_base() - 2.5).abs() < 1e-12);
    // gate = 0.2 * 5e-9 * 10 * 2e6 = 0.02 W
    assert!((diss.gate.into_base() - 0.02).abs() < 1e-12);
    // recovery = 0.2 * 1e-9 * 100 * 2e6 = 0.04 W
    assert!((diss.recovery.into_base() - 0.04).abs() < 1e-12);
    assert!(diss.edges_settle());
}

#[test]
fn multilevel_transient_mna_energy_matches_stepwise_charging_law() {
    // Verify E_N = C * V_pp^2 / (N - 1) directly via NonlinearCircuit transient MNA
    // energy integration integral(i(t)^2 * R_on dt) over one full stepped cycle
    // for N = 2 (Unipolar), N = 3 (Bipolar), and N = 5 (MultiLevel<5>).
    let c_load = 100e-12; // 100 pF
    let r_on = 20.0; // 20 ohm -> RC = 2 ns
    let v_pp = 100.0; // 100 V -> E_2 = C * V_pp^2 = 1.0 uJ
    let step_dwell = 20e-9; // 10 * RC per step so every step settles completely
    let t_edge = 0.02e-9; // sharp edge relative to RC so dissipation approaches ideal 1/2 C dV^2

    fn integrate_mna_energy<T: electra_circuit::ultrasound::PulserTopology>(
        r_on: f64,
        c_load: f64,
        v_pp: f64,
        step_dwell: f64,
        t_edge: f64,
    ) -> f64 {
        let pulser = HvPulser::<T>::builder()
            .rails(VoltageRange::unipolar(ElectricPotential::from_base(v_pp)).unwrap())
            .output_stage(OutputStage::resistive(ElectricalImpedance::from_base(r_on)))
            .build()
            .unwrap();
        let steps = T::LEVELS - 1;
        let t_end = step_dwell * (2 * steps + 2) as f64;
        let dt_step = 0.05e-9;
        let deck = format!("Cload out 0 {c_load:.17e}\n.tran {dt_step:.17e} {t_end:.17e}\n");
        let mut ckt = NonlinearCircuit::new(parse(&deck).unwrap());
        let drv = pulser
            .stamp_multilevel_cycle(
                &mut ckt,
                "P1",
                ["out", "0"],
                ElectricPotential::from_base(0.0),
                ElectricPotential::from_base(v_pp),
                Time::from_base(step_dwell),
                Time::from_base(t_edge),
            )
            .unwrap();
        let run = ckt.transient(NewtonOptions::default()).unwrap();
        let mut energy = 0.0;
        for w in 1..run.samples.len() {
            let t0 = run.samples[w - 1].time.into_base();
            let t1 = run.samples[w].time.into_base();
            let dt = t1 - t0;
            let dv0 = sample_v(&run, w - 1, &drv) - sample_v(&run, w - 1, "out");
            let dv1 = sample_v(&run, w, &drv) - sample_v(&run, w, "out");
            let p0 = dv0 * dv0 / r_on;
            let p1 = dv1 * dv1 / r_on;
            energy += 0.5 * (p0 + p1) * dt;
        }
        energy
    }

    let e2_mna = integrate_mna_energy::<Unipolar>(r_on, c_load, v_pp, step_dwell, t_edge);
    let e3_mna = integrate_mna_energy::<Bipolar>(r_on, c_load, v_pp, step_dwell, t_edge);
    let e5_mna = integrate_mna_energy::<MultiLevel<5>>(r_on, c_load, v_pp, step_dwell, t_edge);

    let e2_exact = c_load * v_pp * v_pp; // 1.0 uJ
    let e3_exact = e2_exact / 2.0; // 0.5 uJ
    let e5_exact = e2_exact / 4.0; // 0.25 uJ

    // Finite edge rise time (0.1 * RC) slightly reduces dissipation by ~3-5%;
    // verify both absolute energy and N-level scaling ratios match closely.
    assert!(
        (e2_mna - e2_exact).abs() / e2_exact < 0.02,
        "e2_mna={e2_mna:.4e} vs e2_exact={e2_exact:.4e}"
    );
    assert!(
        (e3_mna - e3_exact).abs() / e3_exact < 0.02,
        "e3_mna={e3_mna:.4e} vs e3_exact={e3_exact:.4e}"
    );
    assert!(
        (e5_mna - e5_exact).abs() / e5_exact < 0.02,
        "e5_mna={e5_mna:.4e} vs e5_exact={e5_exact:.4e}"
    );
    assert!(
        ((e2_mna / e3_mna) - 2.0).abs() < 0.01,
        "ratio E2/E3={}",
        e2_mna / e3_mna
    );
    assert!(
        ((e2_mna / e5_mna) - 4.0).abs() < 0.02,
        "ratio E2/E5={}",
        e2_mna / e5_mna
    );
}

#[test]
fn tr_switch_analytical_and_mna_stamp() {
    let sw = TrSwitch::max14815();
    // Matches kwavers-driver tr_clamp_dissipation_w & tr_noise_figure_db
    let p_clamp = sw
        .clamp_dissipation(
            ElectricPotential::from_base(80.0),
            Frequency::from_base(10e3),
            Time::from_base(1e-6),
        )
        .into_base();
    let expected_p = ((80.0 - 1.5_f64).powi(2) / 12.0) * 1e-6 * 10e3;
    assert!((p_clamp - expected_p).abs() < 1e-12);

    let nf = sw
        .noise_figure_db(ElectricalImpedance::from_base(50.0))
        .in_unit::<Decibel>();
    let expected_nf = 10.0 * (1.0 + 12.0 / 50.0_f64).log10();
    assert!((nf - expected_nf).abs() < 1e-12);
    assert!(sw.is_adequate(VoltageRange::bipolar(ElectricPotential::from_base(80.0)).unwrap()));
    assert!(!sw.is_adequate(VoltageRange::bipolar(ElectricPotential::from_base(120.0)).unwrap()));
    assert!(
        sw.off_isolation_db(
            Frequency::from_base(5e6),
            ElectricalImpedance::from_base(50.0)
        )
        .in_unit::<Decibel>()
            > 40.0
    );

    // MNA DC HV clamping test: 80 V TX pulse must clamp RX node near V_clamp (1.5 V)
    let mut ckt_hv = NonlinearCircuit::new(parse("Vtx tx 0 80\nRload rx 0 1000\n").unwrap());
    sw.stamp(&mut ckt_hv, "TR1", ["tx", "rx", "0"]).unwrap();
    let dc_hv = ckt_hv.operating_point(NewtonOptions::default()).unwrap();
    let v_rx_hv = dc_hv.voltage("rx").unwrap().into_base();
    assert!(v_rx_hv < 2.0, "HV pulse leaked to RX: v_rx={v_rx_hv}");

    // MNA AC small-signal RX passband test: at Vtx=0 DC, R_on = 12 ohm into Rload = 50 ohm
    // gives transfer ratio 50 / (50 + 12) = 0.80645 at 100 kHz.
    let mut ckt_rx = NonlinearCircuit::new(parse("Vtx tx 0 0\nRload rx 0 50\n").unwrap());
    sw.stamp(&mut ckt_rx, "TR1", ["tx", "rx", "0"]).unwrap();
    let ss = ckt_rx
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "Vtx",
            AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0))),
        )
        .unwrap();
    let pt = ss.solve(Frequency::from_base(100e3)).unwrap();
    let v_rx_ac = pt.voltage("rx").unwrap().into_base();
    let gain = v_rx_ac.re.hypot(v_rx_ac.im);
    let expected_gain = 50.0 / (50.0 + 12.0);
    assert!(
        (gain - expected_gain).abs() < 1e-3,
        "RX AC gain={gain} vs expected={expected_gain}"
    );
}

#[test]
fn tgc_zero_copy_and_lna_noise_matching() {
    let times = [
        Instant::new(Time::from_base(0.0)).unwrap(),
        Instant::new(Time::from_base(5e-6)).unwrap(),
        Instant::new(Time::from_base(20e-6)).unwrap(),
        Instant::new(Time::from_base(60e-6)).unwrap(),
    ];
    let samples = [Pressure::from_base(1.0); 4];
    let blank = vec![
        BlankingWindow::new(
            Instant::new(Time::from_base(0.0)).unwrap(),
            Instant::new(Time::from_base(10e-6)).unwrap(),
        )
        .unwrap(),
    ];

    // Zero-copy GainBlankingStage::apply_into
    let stage =
        GainBlankingStage::from_gain_db(PowerLevel::from_unit::<Decibel>(20.0), blank.clone())
            .unwrap();
    let mut out = [Pressure::from_base(0.0); 4];
    let blanked = stage.apply_into(&times, &samples, &mut out).unwrap();
    assert_eq!(blanked, 2);
    assert_eq!(out[0].into_base(), 0.0);
    assert_eq!(out[1].into_base(), 0.0);
    assert!((out[2].into_base() - 10.0).abs() < 1e-9);

    // Zero-copy TgcStage with LinearDbTgc: 0 dB at t=0, +0.5 dB/us -> +10 dB at 20 us, +30 dB at 60 us
    let curve = LinearDbTgc::new(
        Instant::new(Time::from_base(0.0)).unwrap(),
        PowerLevel::from_unit::<Decibel>(0.0),
        0.5e6,
        PowerLevel::from_unit::<Decibel>(0.0),
        PowerLevel::from_unit::<Decibel>(60.0),
    )
    .unwrap();
    let tgc = TgcStage::new(curve, blank);
    let b2 = tgc.apply_into(&times, &samples, &mut out).unwrap();
    assert_eq!(b2, 2);
    assert!(
        (out[2].into_base()
            - PowerLevel::from_unit::<Decibel>(10.0)
                .linear_amplitude_ratio()
                .into_base())
        .abs()
            < 1e-9
    );
    assert!(
        (out[3].into_base()
            - PowerLevel::from_unit::<Decibel>(30.0)
                .linear_amplitude_ratio()
                .into_base())
        .abs()
            < 1e-9
    );

    // PiecewiseLinearTgc
    let pw = PiecewiseLinearTgc::new([
        (
            Instant::new(Time::from_base(0.0)).unwrap(),
            PowerLevel::from_unit::<Decibel>(0.0),
        ),
        (
            Instant::new(Time::from_base(40e-6)).unwrap(),
            PowerLevel::from_unit::<Decibel>(40.0),
        ),
    ])
    .unwrap();
    let tgc_pw = TgcStage::new(pw, Vec::new());
    tgc_pw.apply_into(&times, &samples, &mut out).unwrap();
    assert!(
        (out[2].into_base()
            - PowerLevel::from_unit::<Decibel>(20.0)
                .linear_amplitude_ratio()
                .into_base())
        .abs()
            < 1e-9
    );

    // LNA noise model: F(Z_opt) == F_min
    let lna = LnaNoiseModel::new(
        VoltageAmplitudeSpectralDensity::from_base(1.0e-9), // 1 nV/rtHz
        CurrentAmplitudeSpectralDensity::from_base(2.0e-12), // 2 pA/rtHz -> |Z_opt| = 500 ohm
        Complex64::new(0.2, 0.3),
        Dimensionless::from_base(10.0),
        ElectricalImpedance::from_base(1000.0),
        Capacitance::from_base(5e-12),
        ElectricPotential::from_base(0.5),
        Time::from_base(50e-9),
    )
    .unwrap();
    let temp = ThermodynamicTemperature::from_base(290.0);
    let z_opt = lna.optimal_source_impedance();
    let f_at_opt = lna.noise_factor(z_opt, temp).unwrap().into_base();
    let f_min = lna.minimum_noise_factor(temp).unwrap().into_base();
    assert!(
        (f_at_opt - f_min).abs() < 1e-12,
        "f_at_opt={f_at_opt} vs f_min={f_min}"
    );
    // Any other source impedance has strictly higher noise factor
    let f_50 = lna
        .noise_factor(Complex64::new(50.0, 0.0), temp)
        .unwrap()
        .into_base();
    assert!(f_50 > f_min);

    // LNA MNA stamp check (small signal gain = 10, large signal saturates near 5 V)
    let mut ckt = NonlinearCircuit::new(parse("Vin in 0 0.01\n").unwrap());
    lna.stamp(&mut ckt, "LNA1", ["in", "out", "0"]).unwrap();
    let dc = ckt.operating_point(NewtonOptions::default()).unwrap();
    assert!((dc.voltage("out").unwrap().into_base() - 0.1).abs() < 5e-4);
}

#[test]
fn pulser_programmed_slew_and_dead_time_are_physical_limits() {
    use electra_circuit::ultrasound::VoltageSlewRate;
    let v = ElectricPotential::from_base;
    let r = ElectricalImpedance::from_base;
    let t = Time::from_base;
    let builder = HvPulser::<Bipolar>::builder()
        .rails(VoltageRange::bipolar(v(50.0)).unwrap())
        .output_stage(OutputStage::resistive(r(1.0)));
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(builder.slew_rate_v_per_s(bad).build().is_err());
    }
    let pulser = builder
        .slew_rate(VoltageSlewRate::from_base(1e8))
        .dead_time(t(100e-9))
        .build()
        .unwrap();
    let estimate = |hz, swing| {
        pulser.try_dissipation(
            Frequency::from_base(hz),
            Dimensionless::from_base(1.0),
            Capacitance::from_base(1e-9),
            v(swing),
            r(0.0),
            DwellPattern::Equal,
        )
    };
    let d = estimate(1e6, 100.0).unwrap();
    assert!(!d.edges_settle());
    assert!((d.edge_time.into_base() - 495e-9).abs() < 1e-19);
    assert!((d.step_time.into_base() - 150e-9).abs() < 1e-19);
    assert!(estimate(220e3, 100.0).unwrap().edges_settle());
    assert!(!estimate(4e6, 100.0).unwrap().edges_settle());
    assert!(estimate(1e6, 101.0).is_err());
    assert!(estimate(0.0, 100.0).is_err());
    let mut ckt = NonlinearCircuit::new(parse("Rload out 0 1000\n.tran 10n 3u\n").unwrap());
    let stamp = |ckt: &mut NonlinearCircuit<'_>, dwell| {
        pulser.stamp_multilevel_cycle(
            ckt,
            "ptest",
            ["out", "0"],
            v(-50.0),
            v(100.0),
            t(dwell),
            t(1e-9),
        )
    };
    assert!(stamp(&mut ckt, 250e-9).is_err());
    let node = stamp(&mut ckt, 1e-6).unwrap();
    let run = ckt.transient(NewtonOptions::default()).unwrap();
    let mut saw_ramp = false;
    for (idx, sample) in run.samples.iter().enumerate() {
        let time = sample.time.into_base();
        if time > 1e-6 && time < 1.6e-6 {
            let expected = -50.0 + (time - 1.1e-6).max(0.0) * 1e8;
            assert!((sample_v(&run, idx, &node) - expected).abs() < 1e-6);
            saw_ramp |= time > 1.1e-6;
        }
    }
    assert!(saw_ramp);
}
