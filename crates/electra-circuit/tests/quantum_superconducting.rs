//! Verification of Track 2 superconducting circuit devices (RCSJ, DC SQUID, nonlinear kinetic
//! inductance) and cryogenic Callen–Welton / dilution-refrigerator noise budgeting.
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, PLANCK_CONSTANT};
use aequitas::systems::si::quantities::{
    Angle, Capacitance, Dimensionless, ElectricCurrent, ElectricalImpedance, Frequency, Inductance,
    MagneticFlux, Power, ThermodynamicTemperature, Time,
};
use aequitas::systems::si::spectral::CurrentAmplitudeSpectralDensity;
use electra_ac::Complex64;
use electra_circuit::nonlinear::{
    AcExcitation, AddedNoise, HarmonicBalanceSpec, HbExcitation, NewtonOptions, NoiseGenerator,
    NoiseSpec, NonlinearCircuit,
};
use electra_circuit::parse;
use electra_circuit::quantum::{
    CallenWeltonNoise, CryoChain, DcSquid, JosephsonJunction, JosephsonSpec, KineticInductor,
    SquidSpec, flux_quantum, reduced_flux_quantum, simulate_rcsj_dc_voltage,
};
use std::f64::consts::TAU;

#[test]
fn rcsj_mna_stamp_matches_dc_supercurrent_and_ac_josephson_inductance() {
    let jj = JosephsonJunction::new(JosephsonSpec {
        critical_current: ElectricCurrent::from_base(1.0e-6), // 1 uA -> L_J ~ 329 pH
        capacitance: Capacitance::from_base(50e-15),
        shunt_resistance: ElectricalImpedance::from_base(1000.0),
    })
    .unwrap();

    // Drive JJ with DC current I_dc = 0.5 * I_c -> superconducting branch: V = 0, phi = asin(0.5) = pi/6!
    let i_dc = 0.5e-6;
    let deck = format!("Ibias 0 node {i_dc:.12e}\n");
    let mut ckt = NonlinearCircuit::new(parse(&deck).unwrap());
    let handles = jj.stamp(&mut ckt, "J1", ["node", "0"]).unwrap();

    let dc = ckt.operating_point(NewtonOptions::default()).unwrap();
    let v_node = dc.voltage("node").unwrap().into_base();
    let phi = dc.voltage(&handles.phase_node).unwrap().into_base();
    assert!(
        v_node.abs() < 1e-12,
        "superconducting state must have V = 0, got {v_node}"
    );
    assert!(
        (phi - 0.5_f64.asin()).abs() < 1e-10,
        "expected phi = pi/6, got {phi}"
    );

    // Small-signal AC around phi = pi/6 must yield exact parallel (L_J(phi) || C_J || R_N) impedance!
    let exc = AcExcitation::Current(ElectricCurrent::from_base(Complex64::new(1.0, 0.0)));
    let ss = ckt
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("Ibias", exc)
        .unwrap();
    let f = Frequency::from_base(5.0e9);
    let ac = ss.solve(f).unwrap();
    // Ibias enters `node` from ground, so V(node) = Z_jj(f) * 1 A!
    let z_sim = ac.voltage("node").unwrap().into_base();
    let omega = TAU * f.into_base();
    let lj_bias = jj.inductance_at_phase(0.5_f64.asin()).into_base();
    let y_ref = Complex64::new(1.0 / 1000.0, omega * 50e-15 - 1.0 / (omega * lj_bias));
    let z_ref = Complex64::new(1.0, 0.0) / y_ref;
    assert!(
        (z_sim - z_ref).norm() / z_ref.norm() < 1e-7,
        "AC Z_jj mismatch: sim={z_sim:?} ref={z_ref:?}"
    );
}

#[test]
fn rcsj_rk4_matches_overdamped_iv_and_shapiro_steps() {
    let ic = 100e-6;
    let rn = 5.0;
    let jj = JosephsonJunction::new(JosephsonSpec {
        critical_current: ElectricCurrent::from_base(ic),
        capacitance: Capacitance::from_base(0.0), // overdamped beta_C = 0
        shunt_resistance: ElectricalImpedance::from_base(rn),
    })
    .unwrap();

    // Analytic overdamped DC I-V: <V> = R_N * sqrt(I^2 - I_c^2) for I > I_c.
    let i_bias = 1.5 * ic;
    let pt = simulate_rcsj_dc_voltage(
        &jj,
        ElectricCurrent::from_base(i_bias),
        ElectricCurrent::from_base(0.0),
        Frequency::from_base(0.0),
        Time::from_base(200e-12),
        Time::from_base(0.05e-12),
    )
    .unwrap();
    let v_ref = rn * (i_bias * i_bias - ic * ic).sqrt();
    assert!(
        (pt.average_voltage.into_base() - v_ref).abs() / v_ref < 5e-3,
        "sim={} ref={}",
        pt.average_voltage.into_base(),
        v_ref
    );

    // RF-driven Shapiro step n = 1 at V_1 = Phi_0 * f_rf!
    let f_rf = 100e9; // 100 GHz -> V_1 ~ 206.78 uV
    let v_shapiro_1 = flux_quantum().into_base() * f_rf;
    let shapiro = simulate_rcsj_dc_voltage(
        &jj,
        ElectricCurrent::from_base(0.95 * ic),
        ElectricCurrent::from_base(0.9 * ic),
        Frequency::from_base(f_rf),
        Time::from_base(1500e-12),
        Time::from_base(0.05e-12),
    )
    .unwrap();
    assert!(
        (shapiro.average_voltage.into_base() - v_shapiro_1).abs() / v_shapiro_1 < 5e-3,
        "expected Shapiro step V_1={v_shapiro_1}, got {}",
        shapiro.average_voltage.into_base()
    );
}

#[test]
fn dc_squid_flux_quantization_and_kinetic_inductor_nonlinearity() {
    let j = JosephsonJunction::new(JosephsonSpec {
        critical_current: ElectricCurrent::from_base(10e-6),
        capacitance: Capacitance::from_base(20e-15),
        shunt_resistance: ElectricalImpedance::from_base(500.0),
    })
    .unwrap();
    let phi0 = flux_quantum().into_base();

    // Zero loop inductance: symmetric SQUID has I_c = 2 I_c0 |cos(pi Phi / Phi_0)|.
    let sq_0 = DcSquid::new(SquidSpec {
        junction_1: j,
        junction_2: j,
        loop_inductance: Inductance::from_base(0.0),
        external_flux: MagneticFlux::from_base(0.0),
    })
    .unwrap();
    let sq_half = DcSquid::new(SquidSpec {
        external_flux: MagneticFlux::from_base(0.5 * phi0),
        ..*sq_0.spec()
    })
    .unwrap();
    let sq_third = DcSquid::new(SquidSpec {
        external_flux: MagneticFlux::from_base(phi0 / 3.0),
        ..*sq_0.spec()
    })
    .unwrap();
    assert!((sq_0.effective_critical_current().into_base() - 20e-6).abs() < 1e-14);
    assert!(sq_half.effective_critical_current().into_base() < 1e-14);
    assert!((sq_third.effective_critical_current().into_base() - 10e-6).abs() < 1e-14);

    // Finite screening beta_L > 0 prevents I_c(Phi_0/2) from vanishing completely!
    let sq_screened = DcSquid::new(SquidSpec {
        junction_1: j,
        junction_2: j,
        loop_inductance: Inductance::from_base(100e-12), // beta_L ~ 1
        external_flux: MagneticFlux::from_base(0.5 * phi0),
    })
    .unwrap();
    let ic_min = sq_screened.effective_critical_current().into_base();
    assert!(
        ic_min > 2e-6 && ic_min < 18e-6,
        "screened I_c min = {ic_min}"
    );

    // Stamp DC SQUID at Phi_0/3 into NonlinearCircuit and verify AC inductance matches phi_0 / I_c(Phi_ext)!
    let mut sq_ckt = NonlinearCircuit::new(parse("Iin 0 a 0\n").unwrap());
    sq_third.stamp(&mut sq_ckt, "SQ1", ["a", "0"]).unwrap();
    let exc = AcExcitation::Current(ElectricCurrent::from_base(Complex64::new(1.0, 0.0)));
    let ss_sq = sq_ckt
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("Iin", exc)
        .unwrap();
    let f_ac = Frequency::from_base(1e9);
    let z_sq = ss_sq.solve(f_ac).unwrap().voltage("a").unwrap().into_base();
    let w = TAU * 1e9;
    let l_eff_ref = reduced_flux_quantum().into_base() / 10e-6; // I_c(Phi_0/3) = 10 uA
    let y_sq_ref = Complex64::new(2.0 / 500.0, w * 40e-15 - 1.0 / (w * l_eff_ref));
    let z_sq_ref = Complex64::new(1.0, 0.0) / y_sq_ref;
    assert!((z_sq - z_sq_ref).norm() / z_sq_ref.norm() < 1e-7);

    // Nonlinear kinetic inductor L(I) = L_0 (1 + (I / I_*)^2):
    // Verify AC differential inductance at DC bias I_0 = 0.5 I_* (1.25 * L_0) AND HB 3rd harmonic!
    let l0 = 10e-9;
    let i_star = 1.0e-3;
    let kin = KineticInductor::new(
        Inductance::from_base(l0),
        ElectricCurrent::from_base(i_star),
    )
    .unwrap();
    let mut k_ckt = NonlinearCircuit::new(parse("Isrc 0 p 0.5m\nRload p 0 50\n").unwrap());
    kin.stamp(&mut k_ckt, "LK1", ["p", "0"]).unwrap();
    let dc_k = k_ckt.operating_point(NewtonOptions::default()).unwrap();
    assert!(dc_k.voltage("p").unwrap().into_base().abs() < 1e-12);
    let ss_k = k_ckt
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "Isrc",
            AcExcitation::Current(ElectricCurrent::from_base(Complex64::new(1.0, 0.0))),
        )
        .unwrap();
    let f_k = Frequency::from_base(1e9);
    let z_k = ss_k.solve(f_k).unwrap().voltage("p").unwrap().into_base();
    let l_diff_ref = l0 * (1.0 + 0.25); // 1.25 * L_0
    let y_k_ref = Complex64::new(1.0 / 50.0, -1.0 / (TAU * 1e9 * l_diff_ref));
    let z_k_ref = Complex64::new(1.0, 0.0) / y_k_ref;
    assert!(
        (z_k - z_k_ref).norm() / z_k_ref.norm() < 1e-7,
        "AC kinetic inductor mismatch: sim={z_k:?} ref={z_k_ref:?}"
    );

    // Harmonic Balance: pure sinusoidal current drive produces 3rd harmonic voltage from cubic flux!
    let hb_k = k_ckt
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(1e9),
                harmonics: 5,
                source: "Isrc".into(),
                excitation: HbExcitation::Current {
                    dc: ElectricCurrent::from_base(0.0),
                    amplitude: ElectricCurrent::from_base(0.5e-3),
                    phase: Angle::from_base(0.0),
                },
                max_iterations: 200,
                tolerance: Dimensionless::from_base(1e-7),
            },
            NewtonOptions::default(),
        )
        .unwrap();
    let v1 = hb_k.harmonic("p", 1).unwrap().into_base().norm();
    let v3 = hb_k.harmonic("p", 3).unwrap().into_base().norm();
    assert!(v1 > 1e-3);
    assert!(
        v3 > 1e-5,
        "expected cubic 3rd-harmonic voltage from kinetic inductor, got {v3}"
    );
}

#[test]
fn callen_welton_quantum_noise_and_dilution_refrigerator_budget() {
    let r = ElectricalImpedance::from_base(50.0);
    let kb = *BOLTZMANN_CONSTANT.as_base();
    let h = *PLANCK_CONSTANT.as_base();

    // Classical Nyquist limit (300 K, 1 MHz): S_V -> 4 k_B T R.
    let sv_cl = CallenWeltonNoise::voltage_psd(
        r,
        Frequency::from_base(1e6),
        ThermodynamicTemperature::from_base(300.0),
    )
    .unwrap()
    .into_base();
    assert!((sv_cl - 4.0 * kb * 300.0 * 50.0).abs() / sv_cl < 1e-10);

    // Quantum zero-point limit (10 mK, 10 GHz: h f / (2 k_B T) ~ 24 >> 1): S_V -> 2 h f R!
    let sv_q = CallenWeltonNoise::voltage_psd(
        r,
        Frequency::from_base(10e9),
        ThermodynamicTemperature::from_base(0.01),
    )
    .unwrap()
    .into_base();
    let sv_zpf = 2.0 * h * 10e9 * 50.0;
    assert!((sv_q - sv_zpf).abs() / sv_zpf < 1e-12);

    // Circuit quantum_noise_sweep on a 50 Ohm resistor at 10 mK, 6 GHz exceeds classical Nyquist!
    let ckt = NonlinearCircuit::new(parse("R1 out 0 50\n").unwrap());
    let ss = ckt.small_signal(NewtonOptions::default()).unwrap();
    let spec = NoiseSpec {
        output_positive: "out".into(),
        output_negative: None,
        input_source: None,
        temperature: ThermodynamicTemperature::from_base(0.01),
    };
    let q_sum = CallenWeltonNoise::quantum_noise_sweep(
        &ss,
        &spec,
        &AddedNoise::default(),
        &[Frequency::from_base(6e9)],
    )
    .unwrap();
    let density = CurrentAmplitudeSpectralDensity::from_base(1e-12);
    let generators = [NoiseGenerator::Current {
        name: "A",
        nodes: ["out", "0"],
        density,
    }];
    let added = AddedNoise {
        flicker: &[],
        generators: &generators,
    };
    let more =
        CallenWeltonNoise::quantum_noise_sweep(&ss, &spec, &added, &[Frequency::from_base(6e9)])
            .unwrap();
    // 1 pA through the resistor, without the factor of the thermal noise.
    let extra = (more.points[0].output - q_sum.points[0].output).into_base();
    let want = (1e-12 * r.into_base()).powi(2);
    assert!((extra / want - 1.).abs() < 1e-9, "{extra} {want}");
    let sv_6g_ref = CallenWeltonNoise::voltage_psd(
        r,
        Frequency::from_base(6e9),
        ThermodynamicTemperature::from_base(0.01),
    )
    .unwrap()
    .into_base();
    assert!((q_sum.points[0].output.into_base() - sv_6g_ref).abs() / sv_6g_ref < 1e-12);

    // Standard 5-stage 60 dB drive line at 6 GHz: suppresses 300 K (~1040 photons) to < 1e-2 photons at MXC!
    let chain = CryoChain::standard_drive_line(20, Power::from_base(1e-5)); // 20 lines, -20 dBm
    let report = chain.evaluate(Frequency::from_base(6e9)).unwrap();
    assert_eq!(report.stages.len(), 5);
    assert!(report.within_cooling_budget);
    assert!(
        report.final_photons.into_base() < 0.01,
        "expected < 0.01 thermal photons at MXC, got {}",
        report.final_photons.into_base()
    );
}

#[test]
fn dc_squid_asymmetric_screening_sign_and_finite_inductance_mna_stamp() {
    let j1 = JosephsonJunction::new(JosephsonSpec {
        critical_current: ElectricCurrent::from_base(15e-6),
        capacitance: Capacitance::from_base(20e-15),
        shunt_resistance: ElectricalImpedance::from_base(500.0),
    })
    .unwrap();
    let j2 = JosephsonJunction::new(JosephsonSpec {
        critical_current: ElectricCurrent::from_base(5e-6),
        capacitance: Capacitance::from_base(20e-15),
        shunt_resistance: ElectricalImpedance::from_base(500.0),
    })
    .unwrap();
    let l_loop = 100e-12; // 100 pH
    // Exact fluxoid quantization: Phi_tot = Phi_ext + (L/2)(I_1 - I_2).
    // At peak critical current I_c = I_c1 + I_c2 = 20 uA (phi_1 = phi_2 = pi/2),
    // I_1 - I_2 = +10 uA creates positive self-flux +0.5 * L * (I_1 - I_2) = +5e-16 Wb,
    // so peak I_c occurs at Phi_ext = -0.5 * L * (I_c1 - I_c2) = -5e-16 Wb!
    let phi_peak = -0.5 * l_loop * (15e-6 - 5e-6);
    let sq_peak = DcSquid::new(SquidSpec {
        junction_1: j1,
        junction_2: j2,
        loop_inductance: Inductance::from_base(l_loop),
        external_flux: MagneticFlux::from_base(phi_peak),
    })
    .unwrap();
    let sq_opp = DcSquid::new(SquidSpec {
        external_flux: MagneticFlux::from_base(-phi_peak),
        ..*sq_peak.spec()
    })
    .unwrap();
    let ic_peak = sq_peak.effective_critical_current().into_base();
    let ic_opp = sq_opp.effective_critical_current().into_base();
    assert!(
        (ic_peak - 20e-6).abs() < 1e-8,
        "expected peak I_c = 20 uA at Phi_ext = -L(Ic1-Ic2)/2, got ic_peak={ic_peak}, ic_opp={ic_opp}"
    );
    assert!(
        ic_peak > ic_opp + 1e-7,
        "peak must be at -L(Ic1-Ic2)/2 ({ic_peak}) > opposite sign ({ic_opp})"
    );

    // Finite-inductance DcSquid::stamp must converge cleanly in DC OP and small-signal AC!
    let sq_sym = DcSquid::new(SquidSpec {
        junction_1: j1,
        junction_2: j1,
        loop_inductance: Inductance::from_base(100e-12),
        external_flux: MagneticFlux::from_base(0.25 * flux_quantum().into_base()),
    })
    .unwrap();
    let mut ckt = NonlinearCircuit::new(parse("Iin 0 a 5u\n").unwrap());
    sq_sym.stamp(&mut ckt, "SQL", ["a", "0"]).unwrap();
    let dc = ckt
        .operating_point(NewtonOptions::default())
        .expect("finite-L DC SQUID stamp must be non-singular at DC");
    assert!(dc.voltage("a").unwrap().into_base().abs() < 1e-12);
    let ss = ckt
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "Iin",
            AcExcitation::Current(ElectricCurrent::from_base(Complex64::new(1.0, 0.0))),
        )
        .unwrap();
    let z = ss
        .solve(Frequency::from_base(1e9))
        .unwrap()
        .voltage("a")
        .unwrap()
        .into_base();
    assert!(z.re.is_finite() && z.im.is_finite() && z.im > 0.0);
}

#[test]
fn cryo_chain_quantum_amplifier_preserves_vacuum_fluctuations_and_friis_identity() {
    use electra_circuit::quantum::CryoStage;
    let f = Frequency::from_base(6e9);
    let t_sql = CallenWeltonNoise::quantum_limit_temperature(f).unwrap();
    let chain = CryoChain {
        input_temperature: ThermodynamicTemperature::from_base(0.015),
        input_rf_power_per_line: Power::from_base(1e-15),
        stages: vec![CryoStage {
            name: "TWPA".into(),
            temperature: ThermodynamicTemperature::from_base(0.015),
            attenuation_db: 0.0,
            gain_db: 20.0, // G = 100
            amplifier_noise_temp: t_sql,
            cooling_capacity: Power::from_base(1e-3),
            passive_heat_load_per_line: Power::from_base(1e-9),
            line_count: 1,
        }],
    };
    let rep = chain.evaluate(f).unwrap();
    // Exact Friis identity: T_out == G * T_sys_in (both include input vacuum 1/2 photon + SQL 1/2 photon = 1 photon -> 100 photons at output)!
    let t_out = rep.stages[0].output_noise_temperature.into_base();
    let t_sys_in = rep.input_referred_noise_temperature.into_base();
    assert!(
        (t_out - 100.0 * t_sys_in).abs() / (100.0 * t_sys_in) < 1e-12,
        "Friis quantum identity broken: t_out={t_out} vs G*t_sys_in={}",
        100.0 * t_sys_in
    );
}

#[test]
fn josephson_junction_mna_transient_plasma_ringdown() {
    use electra_circuit::TranSpec;
    // Underdamped RCSJ junction pulsed by a small current step (0 -> 0.25 * I_c):
    // must ring at plasma frequency f_p = 1 / (2 pi sqrt(L_J C_J)) and settle to phi = asin(0.25)!
    let ic = 1.0e-6; // L_J ~ 329 pH
    let cj = 200e-15; // f_p ~ 19.6 GHz (T_p ~ 51 ps)
    let jj = JosephsonJunction::new(JosephsonSpec {
        critical_current: ElectricCurrent::from_base(ic),
        capacitance: Capacitance::from_base(cj),
        shunt_resistance: ElectricalImpedance::from_base(200.0), // moderately damped
    })
    .unwrap();
    let deck = "Iin 0 node PULSE(0 0.25u 10p 5p 5p 400p 1n)\n";
    let mut ckt = NonlinearCircuit::new(parse(deck).unwrap());
    let handles = jj.stamp(&mut ckt, "JTR", ["node", "0"]).unwrap();
    let tr = ckt
        .transient_with(
            TranSpec {
                step: Time::from_base(1e-12),
                stop: Time::from_base(350e-12),
                start: Time::from_base(0.0),
                max_step: None,
            },
            NewtonOptions::default(),
        )
        .unwrap();
    let phi_wave: Vec<aequitas::systems::si::quantities::ElectricPotential> = tr
        .samples
        .iter()
        .map(|s| {
            s.volts
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case(&handles.phase_node))
                .unwrap()
                .1
        })
        .collect();
    let phi_target = 0.25_f64.asin();
    let phi_peak = phi_wave
        .iter()
        .map(|v| v.into_base())
        .fold(0.0_f64, f64::max);
    let phi_end = phi_wave.last().unwrap().into_base();
    assert!(
        phi_peak > phi_target * 1.05,
        "underdamped JJ must overshoot phi_target={phi_target}, peak={phi_peak}"
    );
    assert!(
        (phi_end - phi_target).abs() / phi_target < 0.05,
        "JJ phase must settle to asin(0.25)={phi_target}, got {phi_end}"
    );
}

#[test]
fn josephson_junction_mna_transient_voltage_state_phase_slips_match_analytic_iv() {
    use electra_circuit::TranSpec;

    let ic = 100e-6;
    let rn = 5.0;
    let jj = JosephsonJunction::new(JosephsonSpec {
        critical_current: ElectricCurrent::from_base(ic),
        capacitance: Capacitance::from_base(0.0), // overdamped beta_C = 0 -> exact <V> = R_N sqrt(I^2 - I_c^2)
        shunt_resistance: ElectricalImpedance::from_base(rn),
    })
    .unwrap();

    let i_bias = 1.5 * ic; // 150 uA > I_c -> continuous 2*pi phase slips!
    let deck = format!("Iin 0 node PULSE(0 {i_bias:.12e} 2p 2p 2p 500p 1n)\n");
    let mut ckt = NonlinearCircuit::new(parse(&deck).unwrap());
    let handles = jj.stamp(&mut ckt, "JVS", ["node", "0"]).unwrap();

    let tr = ckt
        .transient_with(
            TranSpec {
                step: Time::from_base(0.05e-12),
                stop: Time::from_base(80e-12),
                start: Time::from_base(0.0),
                max_step: Some(Time::from_base(0.05e-12)),
            },
            NewtonOptions::default(),
        )
        .expect("voltage-state phase-slip transient must converge cleanly");

    // Extract (t, V(node), phi) in steady voltage state [20 ps, 80 ps] (~16 full 2*pi slips).
    let mut ts = Vec::new();
    let mut vs = Vec::new();
    let mut phis = Vec::new();
    for s in &tr.samples {
        let t = s.time.into_base();
        if t >= 20e-12 {
            let v = s
                .volts
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case("node"))
                .unwrap()
                .1
                .into_base();
            let phi = s
                .volts
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case(&handles.phase_node))
                .unwrap()
                .1
                .into_base();
            ts.push(t);
            vs.push(v);
            phis.push(phi);
        }
    }
    assert!(ts.len() >= 100);

    // Phase must advance continuously by > 10 full 2*pi flux quanta!
    let dphi = phis.last().unwrap() - phis[0];
    let dt = ts.last().unwrap() - ts[0];
    assert!(
        dphi > 10.0 * TAU,
        "expected > 10 phase slips, got dphi={} rad ({} slips)",
        dphi,
        dphi / TAU
    );

    // Trapezoidal time-average of V(t) and Josephson relation phi_0_bar * dphi / dt must both
    // match analytic overdamped <V> = R_N * sqrt(I^2 - I_c^2)!
    let mut v_int = 0.0;
    for i in 1..ts.len() {
        v_int += 0.5 * (vs[i - 1] + vs[i]) * (ts[i] - ts[i - 1]);
    }
    let v_avg = v_int / dt;
    let v_from_phi = reduced_flux_quantum().into_base() * dphi / dt;
    let v_ref = rn * (i_bias * i_bias - ic * ic).sqrt();
    assert!(
        (v_avg - v_ref).abs() / v_ref < 0.03,
        "transient <V>={v_avg} vs analytic R_N*sqrt(I^2-Ic^2)={v_ref}"
    );
    assert!(
        (v_from_phi - v_ref).abs() / v_ref < 0.03,
        "Josephson phi_0*<dphi/dt>={v_from_phi} vs analytic={v_ref}"
    );
}

#[test]
fn finite_inductance_dc_squid_stamp_matches_exact_dc_circulating_current_and_ac_impedance() {
    let ic = 15e-6;
    let cj = 20e-15;
    let rn = 500.0;
    let l_loop = 120e-12; // 120 pH -> screening beta_L = 2 L I_c / Phi_0 ~ 1.74
    let phi_ext_frac = 0.25; // Phi_ext = Phi_0 / 4 -> phi_ext = pi / 2
    let phi_ext_rad = TAU * phi_ext_frac;
    let phi0_bar = reduced_flux_quantum().into_base();

    let j = JosephsonJunction::new(JosephsonSpec {
        critical_current: ElectricCurrent::from_base(ic),
        capacitance: Capacitance::from_base(cj),
        shunt_resistance: ElectricalImpedance::from_base(rn),
    })
    .unwrap();
    let squid = DcSquid::new(SquidSpec {
        junction_1: j,
        junction_2: j,
        loop_inductance: Inductance::from_base(l_loop),
        external_flux: MagneticFlux::from_base(phi_ext_frac * flux_quantum().into_base()),
    })
    .unwrap();

    // 1. Exact analytical DC equilibrium for symmetric SQUID at I_bias = 5 uA:
    //    I_1 = I_c sin(phi_1), I_2 = I_c sin(phi_2), I_1 + I_2 = I_bias,
    //    phi_2 - phi_1 = phi_ext + (L / (2 phi_0_bar)) * (I_1 - I_2).
    let i_bias = 5e-6;
    let mut ckt = NonlinearCircuit::new(parse(&format!("Iin 0 a {i_bias:.12e}\n")).unwrap());
    let handles = squid.stamp(&mut ckt, "SQEX", ["a", "0"]).unwrap();
    let dc = ckt.operating_point(NewtonOptions::default()).unwrap();

    let phi1_sim = dc.voltage(&handles.phase_node).unwrap().into_base();
    let i1_sim = dc.voltage("SQEX_i1").unwrap().into_base();
    let i2_sim = dc.voltage("SQEX_i2").unwrap().into_base();
    let j_circ_sim = 0.5 * (i2_sim - i1_sim);

    // Solve exact 2D nonlinear DC system via Newton to 1e-14 precision for analytical reference.
    // Fluxons in the loop and turns of both phases give more than one equilibrium. Which of them
    // the operating point is depends on the last digits of the iterates, so the reference starts
    // at the phases of the simulation, rounded so far that Newton's method has to find them.
    let k_f = (0.5 * l_loop) / phi0_bar;
    let mut p1 = (phi1_sim * 1e2).round() / 1e2;
    let mut p2 = phi1_sim + phi_ext_rad + k_f * (i1_sim - i2_sim);
    p2 = (p2 * 1e2).round() / 1e2;
    for _ in 0..40 {
        let f1 = ic * p1.sin() + ic * p2.sin() - i_bias;
        let f2 = (p2 - p1) - phi_ext_rad - k_f * ic * (p1.sin() - p2.sin());
        let j11 = ic * p1.cos();
        let j12 = ic * p2.cos();
        let j21 = -1.0 - k_f * ic * p1.cos();
        let j22 = 1.0 + k_f * ic * p2.cos();
        let det = j11 * j22 - j12 * j21;
        let dp1 = -(j22 * f1 - j12 * f2) / det;
        let dp2 = -(-j21 * f1 + j11 * f2) / det;
        p1 += dp1;
        p2 += dp2;
        if dp1.abs().max(dp2.abs()) < 1e-15 {
            break;
        }
    }
    let i1_ref = ic * p1.sin();
    let i2_ref = ic * p2.sin();
    let j_circ_ref = 0.5 * (i2_ref - i1_ref);

    assert!(
        (phi1_sim - p1).abs() < 1e-9,
        "phi1 mismatch: sim={phi1_sim} ref={p1}"
    );
    assert!(
        (i1_sim - i1_ref).abs() < 1e-12 && (i2_sim - i2_ref).abs() < 1e-12,
        "arm currents mismatch: sim=({i1_sim},{i2_sim}) ref=({i1_ref},{i2_ref})"
    );
    assert!(
        (j_circ_sim - j_circ_ref).abs() / j_circ_ref.abs() < 1e-9,
        "DC circulating current mismatch: sim={j_circ_sim} ref={j_circ_ref}"
    );

    // 2. Exact analytical small-signal AC impedance of the two-arm finite-inductance SQUID:
    //    Each arm k in {1, 2} is L_loop/2 in series with (L_Jk || C_J || R_N),
    //    where L_Jk = phi_0_bar / (I_c cos(phi_k)), and the two arms are in parallel!
    let ss = ckt
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "Iin",
            AcExcitation::Current(ElectricCurrent::from_base(Complex64::new(1.0, 0.0))),
        )
        .unwrap();
    let lj1 = phi0_bar / (ic * p1.cos());
    let lj2 = phi0_bar / (ic * p2.cos());
    for f_hz in [1.0e9, 4.0e9, 10.0e9] {
        let w = TAU * f_hz;
        let z_sim = ss
            .solve(Frequency::from_base(f_hz))
            .unwrap()
            .voltage("a")
            .unwrap()
            .into_base();
        let y_j1 = Complex64::new(1.0 / rn, w * cj - 1.0 / (w * lj1));
        let y_j2 = Complex64::new(1.0 / rn, w * cj - 1.0 / (w * lj2));
        let z_arm1 = Complex64::new(0.0, w * 0.5 * l_loop) + Complex64::new(1.0, 0.0) / y_j1;
        let z_arm2 = Complex64::new(0.0, w * 0.5 * l_loop) + Complex64::new(1.0, 0.0) / y_j2;
        let z_ref = Complex64::new(1.0, 0.0)
            / (Complex64::new(1.0, 0.0) / z_arm1 + Complex64::new(1.0, 0.0) / z_arm2);
        let rel = (z_sim - z_ref).norm() / z_ref.norm();
        assert!(
            rel < 1e-7,
            "finite-L SQUID AC impedance mismatch at {f_hz} Hz: sim={z_sim:?} ref={z_ref:?} rel={rel}"
        );
    }
}

#[test]
fn finite_inductance_dc_squid_operating_point_stays_on_near_zero_branch_under_perturbation() {
    let ic_base = 15e-6;
    let cj = 20e-15;
    let rn = 500.0;
    let l_loop = 120e-12; // beta_L ~ 1.74
    let phi_ext_frac = 0.25; // Phi_ext = Phi_0 / 4 -> phi_ext = pi / 2
    let i_bias = 5e-6;

    let mut bad = Vec::new();
    for k in 0..60 {
        let ic = ic_base * (1.0 + (k as f64) * 1e-13);
        let j = JosephsonJunction::new(JosephsonSpec {
            critical_current: ElectricCurrent::from_base(ic),
            capacitance: Capacitance::from_base(cj),
            shunt_resistance: ElectricalImpedance::from_base(rn),
        })
        .unwrap();
        let squid = DcSquid::new(SquidSpec {
            junction_1: j,
            junction_2: j,
            loop_inductance: Inductance::from_base(l_loop),
            external_flux: MagneticFlux::from_base(phi_ext_frac * flux_quantum().into_base()),
        })
        .unwrap();
        let mut ckt = NonlinearCircuit::new(parse(&format!("Iin 0 a {i_bias:.12e}\n")).unwrap());
        let handles = squid.stamp(&mut ckt, "SQEX", ["a", "0"]).unwrap();
        let dc = ckt.operating_point(NewtonOptions::default()).unwrap();
        let phi1 = dc.voltage(&handles.phase_node).unwrap().into_base();
        if (phi1 - (-0.042416)).abs() > 1e-3 {
            bad.push((k, phi1));
        }
    }
    assert!(
        bad.is_empty(),
        "SQUID jumped off near-zero branch in {}/60 cases: {:?}",
        bad.len(),
        &bad[..bad.len().min(10)]
    );

    // Also verify a DC bias sweep on the finite-inductance SQUID stays on the continuous
    // near-zero phase branch monotonically without jumping fluxon branches.
    let j_nom = JosephsonJunction::new(JosephsonSpec {
        critical_current: ElectricCurrent::from_base(ic_base),
        capacitance: Capacitance::from_base(cj),
        shunt_resistance: ElectricalImpedance::from_base(rn),
    })
    .unwrap();
    let squid_nom = DcSquid::new(SquidSpec {
        junction_1: j_nom,
        junction_2: j_nom,
        loop_inductance: Inductance::from_base(l_loop),
        external_flux: MagneticFlux::from_base(phi_ext_frac * flux_quantum().into_base()),
    })
    .unwrap();
    let mut prev_phi1 = f64::NEG_INFINITY;
    for step in -10..=10 {
        let ib = (step as f64) * 1.0e-6;
        let mut ckt = NonlinearCircuit::new(parse(&format!("Iin 0 a {ib:.12e}\n")).unwrap());
        let handles = squid_nom.stamp(&mut ckt, "SQSW", ["a", "0"]).unwrap();
        let dc = ckt.operating_point(NewtonOptions::default()).unwrap();
        let phi1 = dc.voltage(&handles.phase_node).unwrap().into_base();
        assert!(
            phi1.abs() < std::f64::consts::FRAC_PI_2,
            "SQUID bias {ib} A jumped out of near-zero well: phi1={phi1}"
        );
        assert!(
            phi1 > prev_phi1,
            "SQUID phase non-monotone across bias sweep at {ib} A: prev={prev_phi1}, phi1={phi1}"
        );
        prev_phi1 = phi1;
    }

    // Asymmetric higher-beta_L SQUID under 1e-13 perturbations must also stay on a single branch.
    let l_high = 300e-12; // beta_L ~ 4.35
    let mut asym_phis = Vec::new();
    for k in 0..20 {
        let scale = 1.0 + (k as f64) * 1e-13;
        let j1 = JosephsonJunction::new(JosephsonSpec {
            critical_current: ElectricCurrent::from_base(10e-6 * scale),
            capacitance: Capacitance::from_base(cj),
            shunt_resistance: ElectricalImpedance::from_base(rn),
        })
        .unwrap();
        let j2 = JosephsonJunction::new(JosephsonSpec {
            critical_current: ElectricCurrent::from_base(20e-6 * scale),
            capacitance: Capacitance::from_base(cj),
            shunt_resistance: ElectricalImpedance::from_base(rn),
        })
        .unwrap();
        let sq = DcSquid::new(SquidSpec {
            junction_1: j1,
            junction_2: j2,
            loop_inductance: Inductance::from_base(l_high),
            external_flux: MagneticFlux::from_base(0.2 * flux_quantum().into_base()),
        })
        .unwrap();
        let mut ckt = NonlinearCircuit::new(parse("Iin 0 a 4e-6\n").unwrap());
        let handles = sq.stamp(&mut ckt, "SQAS", ["a", "0"]).unwrap();
        let dc = ckt.operating_point(NewtonOptions::default()).unwrap();
        asym_phis.push(dc.voltage(&handles.phase_node).unwrap().into_base());
    }
    let spread = asym_phis.iter().copied().fold(f64::NEG_INFINITY, f64::max)
        - asym_phis.iter().copied().fold(f64::INFINITY, f64::min);
    assert!(
        spread < 1e-9,
        "asymmetric beta_L=4.35 SQUID jumped branches across 1e-13 perturbations: spread={spread}, phis={asym_phis:?}"
    );
}

#[test]
fn periodic_behavioral_step_limit_allows_time_varying_and_discontinuous_arguments() {
    use electra_circuit::{BehavioralExpr, TranSpec};

    // 1. Discontinuous piecewise-constant argument inside sin(...) must still cross and converge.
    let mut ckt = NonlinearCircuit::new(parse("V1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n").unwrap());
    let expr = BehavioralExpr::parse("1e-4 * sin(if(V(out) > 0.2, 100, 0))").unwrap();
    ckt.behavioral_current("B1", ["out", "0"], expr).unwrap();
    let dc = ckt.operating_point(NewtonOptions::default()).unwrap();
    let v_out = dc.voltage("out").unwrap().into_base();
    let expected = 0.5 - 500.0 * 1e-4 * 100.0_f64.sin();
    assert!(
        (v_out - expected).abs() < 1e-9,
        "expected {expected}, got {v_out}"
    );

    // 2. Time-varying periodic argument sin(2*pi*f*time + V(out)) with large phase advance per
    //    timestep must converge cleanly during transient simulation.
    let mut tr_ckt = NonlinearCircuit::new(parse("R1 out 0 100\n").unwrap());
    let tr_expr = BehavioralExpr::parse("1e-3 * sin(6.283185307179586e9 * time + V(out))").unwrap();
    tr_ckt
        .behavioral_current("Bt", ["0", "out"], tr_expr)
        .unwrap();
    let tr = tr_ckt
        .transient_with(
            TranSpec {
                step: Time::from_base(0.4e-9), // 2.51 rad > MAX_PERIODIC_STEP per step!
                stop: Time::from_base(2.0e-9),
                start: Time::from_base(0.0),
                max_step: Some(Time::from_base(0.4e-9)),
            },
            NewtonOptions::default(),
        )
        .expect("time-varying periodic behavioral transient must converge");
    assert!(!tr.samples.is_empty());

    // 3. Control-dependent discontinuous jump inside sin(...) must detect the jump and cross
    //    cleanly instead of creeping at O(1/jump) per Newton iteration.
    let mut disc_ckt =
        NonlinearCircuit::new(parse("V1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n").unwrap());
    let disc_expr =
        BehavioralExpr::parse("1e-4 * sin(if(V(out) > 0.2, 1000 + V(out), V(out)))").unwrap();
    disc_ckt
        .behavioral_current("Bd", ["out", "0"], disc_expr)
        .unwrap();
    let disc_dc = disc_ckt
        .operating_point(NewtonOptions::default())
        .expect("control-dependent discontinuous sin(if(...)) must converge");
    let v_disc = disc_dc.voltage("out").unwrap().into_base();
    let expected_disc = 0.5 - 500.0 * 1e-4 * (1000.0 + v_disc).sin();
    assert!(
        (v_disc - expected_disc).abs() < 1e-9,
        "expected {expected_disc}, got {v_disc}"
    );
    assert!(
        disc_dc.linear.iterations < 20,
        "discontinuous periodic jump took too many iterations: {}",
        disc_dc.linear.iterations
    );

    // 4. Legitimate large-argument periodic operating points (100 rad and 5000 rad) must converge
    //    quickly via monotonic trust-region relaxation rather than exhausting max_iterations.
    let mut large_100 = NonlinearCircuit::new(parse("V1 in 0 100\nR1 in out 1k\n").unwrap());
    large_100
        .behavioral_current(
            "B1",
            ["out", "0"],
            BehavioralExpr::parse("1e-6 * sin(V(out))").unwrap(),
        )
        .unwrap();
    let dc_100 = large_100
        .operating_point(NewtonOptions::default())
        .expect("100 rad periodic circuit must converge");
    let v_100 = dc_100.voltage("out").unwrap().into_base();
    assert!((v_100 - (100.0 - 1e-3 * v_100.sin())).abs() < 1e-9);
    assert!(
        dc_100.linear.iterations < 30,
        "100 rad periodic circuit took too many iterations: {}",
        dc_100.linear.iterations
    );

    // Well-conditioned 5000 rad periodic circuit (f'(V) in [0.5, 1.5]) converges in < 40 iters.
    let mut large_5000_well = NonlinearCircuit::new(parse("V1 in 0 5\nR1 in out 1k\n").unwrap());
    large_5000_well
        .behavioral_current(
            "B2w",
            ["out", "0"],
            BehavioralExpr::parse("5e-7 * sin(1000 * V(out))").unwrap(),
        )
        .unwrap();
    let dc_5000_well = large_5000_well
        .operating_point(NewtonOptions::default())
        .expect("well-conditioned 5000 rad periodic circuit must converge");
    let v_5000_well = dc_5000_well.voltage("out").unwrap().into_base();
    assert!((v_5000_well - (5.0 - 5e-4 * (1000.0 * v_5000_well).sin())).abs() < 1e-9);
    assert!(
        dc_5000_well.linear.iterations <= 60,
        "well-conditioned 5000 rad periodic circuit took too many iterations: {}",
        dc_5000_well.linear.iterations
    );

    // Critically flat 5000 rad periodic circuit (f'(V) = 1 + cos(1000*V) >= 0 touches zero)
    // must still converge cleanly without exhausting NewtonOptions::default().max_iterations.
    let mut large_5000 = NonlinearCircuit::new(parse("V1 in 0 5\nR1 in out 1k\n").unwrap());
    large_5000
        .behavioral_current(
            "B2",
            ["out", "0"],
            BehavioralExpr::parse("1e-6 * sin(1000 * V(out))").unwrap(),
        )
        .unwrap();
    let dc_5000 = large_5000
        .operating_point(NewtonOptions::default())
        .expect("5000 rad periodic circuit must converge");
    let v_5000 = dc_5000.voltage("out").unwrap().into_base();
    assert!((v_5000 - (5.0 - 1e-3 * (1000.0 * v_5000).sin())).abs() < 1e-9);

    // 5. Half-flux-quantum (Phi_ext = 0.5 * Phi_0) finite-inductance SQUID stays on a consistent
    //    near-zero branch across 1e-13 critical-current perturbations.
    let cj = Capacitance::from_base(20e-15);
    let rn = ElectricalImpedance::from_base(500.0);
    let mut half_flux_phis = Vec::new();
    for k in 0..20 {
        let ic = 15e-6 * (1.0 + (k as f64) * 1e-13);
        let j = JosephsonJunction::new(JosephsonSpec {
            critical_current: ElectricCurrent::from_base(ic),
            capacitance: cj,
            shunt_resistance: rn,
        })
        .unwrap();
        let squid = DcSquid::new(SquidSpec {
            junction_1: j,
            junction_2: j,
            loop_inductance: Inductance::from_base(120e-12),
            external_flux: MagneticFlux::from_base(0.5 * flux_quantum().into_base()),
        })
        .unwrap();
        let mut sq_ckt = NonlinearCircuit::new(parse("Iin 0 a 5e-6\n").unwrap());
        let handles = squid.stamp(&mut sq_ckt, "SQHF", ["a", "0"]).unwrap();
        let dc = sq_ckt.operating_point(NewtonOptions::default()).unwrap();
        half_flux_phis.push(dc.voltage(&handles.phase_node).unwrap().into_base());
    }
    let hf_spread = half_flux_phis
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max)
        - half_flux_phis.iter().copied().fold(f64::INFINITY, f64::min);
    assert!(
        hf_spread < 1e-9,
        "half-flux SQUID jumped branches: spread={hf_spread}, phis={half_flux_phis:?}"
    );
}
