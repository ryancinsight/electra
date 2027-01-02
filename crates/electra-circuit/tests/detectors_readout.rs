//! Validation tests for #571: optical & radiation detectors, TIA synthesis, and CSA CR-RC^n shapers.

use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE};
use aequitas::systems::si::quantities::{
    Area, Capacitance, CurrentNoisePsd, Dimensionless, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Frequency, Length, Power, ThermodynamicTemperature, Time,
};
use aequitas::systems::si::spectral::{
    CurrentAmplitudeSpectralDensity, VoltageAmplitudeSpectralDensity,
};
use electra_ac::Complex64;
use electra_circuit::detectors::{
    Apd, ChargeSensitiveAmplifier, DirectSemiconductorDetector, OpticalDetector, PhotonFlux,
    PinPhotodiode, PmtDetector, Responsivity, ScintillatorPulse, SiPmDetector,
    TransimpedanceAmplifier,
};
use electra_circuit::nonlinear::{AcExcitation, NewtonOptions, NonlinearCircuit};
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
fn apd_mcintyre_excess_noise_and_mna_stamp() {
    let apd = OpticalDetector::<Apd>::new(
        Responsivity::from_base(0.5),
        ElectricCurrent::from_base(10e-9),
        ElectricCurrent::from_base(2e-9),
        Capacitance::from_base(10e-12),
        ElectricPotential::from_base(0.7),
        0.5,
        ElectricalImpedance::from_base(10e6),
        ElectricalImpedance::from_base(25.0),
        0.02, // Si APD k_eff
        ElectricPotential::from_base(100.0),
        3.0,
        Area::from_base(1e-6),
    )
    .unwrap();

    // Reverse bias V_rev = 90 V -> r = 0.9, M = 1 / (1 - 0.9^3) = 1 / 0.271
    let v_rev = ElectricPotential::from_base(90.0);
    let m = apd.gain(v_rev).unwrap().into_base();
    let expected_m = 1.0 / (1.0 - 0.9_f64.powi(3));
    assert!((m - expected_m).abs() < 1e-12);

    // McIntyre excess noise factor: F(M) = k M + (1 - k)(2 - 1/M)
    let f_m = apd.excess_noise_factor(v_rev).unwrap().into_base();
    let expected_f = 0.02 * m + 0.98 * (2.0 - 1.0 / m);
    assert!((f_m - expected_f).abs() < 1e-12);

    // Junction capacitance: C_j(90 V) = 10 pF / sqrt(1 + 90 / 0.7)
    let cj = apd.junction_capacitance(v_rev).into_base();
    let expected_cj = 10e-12 / (1.0 + 90.0 / 0.7_f64).sqrt();
    assert!((cj - expected_cj).abs() < 1e-18);

    // Exact shot + Johnson PSD
    let p_opt = Power::from_base(1e-6);
    let temp = ThermodynamicTemperature::from_base(300.0);
    let psd = apd
        .noise_current_psd(p_opt, v_rev, temp)
        .unwrap()
        .into_base();
    let q = *ELEMENTARY_CHARGE.as_base();
    let kb = *BOLTZMANN_CONSTANT.as_base();
    let expected_psd =
        2.0 * q * m * m * f_m * (0.5 * 1e-6 + 10e-9) + 2.0 * q * 2e-9 + 4.0 * kb * 300.0 / 10e6;
    assert!((psd - expected_psd).abs() / expected_psd < 1e-12);

    // Zero-copy slice photon flux ingestion
    let fluxes = [PhotonFlux::from_base(0.0), PhotonFlux::from_base(1e12)];
    let mut currents = [ElectricCurrent::from_base(0.0); 2];
    apd.photocurrent_from_flux_into(&fluxes, Length::from_base(850e-9), v_rev, &mut currents)
        .unwrap();
    assert!(currents[1].into_base() > currents[0].into_base());

    let saved = currents;
    assert!(
        apd.photocurrent_from_flux_into(
            &[fluxes[1], PhotonFlux::from_base(f64::NAN)],
            Length::from_base(850e-9),
            v_rev,
            &mut currents
        )
        .is_err()
    );
    assert_eq!(currents, saved);
    // MNA DC stamp check into a 1 kOhm load resistor
    let mut ckt = NonlinearCircuit::new(parse("Rload out 0 1000\n").unwrap());
    apd.stamp(&mut ckt, "APD1", ["0", "out"], p_opt, v_rev)
        .unwrap();
    let dc = ckt.operating_point(NewtonOptions::default()).unwrap();
    let i_expected = apd.photocurrent(p_opt, v_rev).unwrap().into_base();
    let v_out = dc.voltage("out").unwrap().into_base();
    // V_out ≈ I_ph * (1000 || 10 MOhm) ≈ 1000 * I_ph
    assert!(
        (v_out - 1000.0 * i_expected).abs() / (1000.0 * i_expected) < 1e-3,
        "v_out={v_out} vs expected={}",
        1000.0 * i_expected
    );
}

#[test]
fn tia_butterworth_synthesis_matches_ac_mna_within_one_percent() {
    let c_det = Capacitance::from_base(5e-12); // 5 pF photodiode
    let mut tia = TransimpedanceAmplifier::new(
        ElectricalImpedance::from_base(100e3), // 100 kOhm
        Capacitance::from_base(0.0),
        Frequency::from_base(100e6), // 100 MHz GBW
        1e5,
        Capacitance::from_base(2e-12), // 2 pF op-amp Cin
        VoltageAmplitudeSpectralDensity::from_base(2e-9),
        CurrentAmplitudeSpectralDensity::from_base(10e-15),
        ThermodynamicTemperature::from_base(300.0),
    )
    .unwrap();

    let cf_opt = tia.synthesize_cf_butterworth(c_det);
    tia.c_f = cf_opt;
    let f_3db = tia.closed_loop_bandwidth(c_det);

    // Stamp TIA + detector capacitance into NonlinearCircuit and run AC MNA
    let mut ckt = NonlinearCircuit::new(parse("Iin 0 in 0\nCdet in 0 5e-12\n").unwrap());
    tia.stamp(&mut ckt, "TIA1", ["in", "out", "0"]).unwrap();
    let ss = ckt
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "Iin",
            AcExcitation::Current(ElectricCurrent::from_base(Complex64::new(1.0, 0.0))),
        )
        .unwrap();

    // Check midband (1 kHz) and -3 dB frequency against analytical closed_loop_transimpedance
    for f_hz in [
        1e3,
        f_3db.into_base() * 0.5,
        f_3db.into_base(),
        f_3db.into_base() * 2.0,
    ] {
        let freq = Frequency::from_base(f_hz);
        let pt = ss.solve(freq).unwrap();
        let v_mna = pt.voltage("out").unwrap().into_base();
        let z_ana = tia.closed_loop_transimpedance(c_det, freq);
        let rel_err = (v_mna - z_ana).norm() / z_ana.norm();
        assert!(
            rel_err < 0.01,
            "f={f_hz:.3e} Hz: MNA={v_mna:?}, ana={z_ana:?}, rel_err={rel_err:.4e}"
        );
    }

    // Verify NEP & D*
    let det_noise = CurrentNoisePsd::from_base(1e-26);
    let nep = tia.nep(
        c_det,
        det_noise,
        Responsivity::from_base(0.8),
        Frequency::from_base(1e5),
    );
    let d_star = tia.specific_detectivity(nep, Area::from_base(1e-6));
    assert!(nep.into_base() > 0.0);
    assert!(d_star.in_jones() > 1e10);
}

#[test]
fn csa_cr_rc_n_enc_optimal_tau_and_transient_peaking_time() {
    let c_det = Capacitance::from_base(20e-12);
    let csa = ChargeSensitiveAmplifier::<2>::new(
        Capacitance::from_base(1e-12),
        ElectricalImpedance::from_base(100e6),
        Capacitance::from_base(5e-12),
        VoltageAmplitudeSpectralDensity::from_base(1.5e-9),
        1e-13,
        ElectricCurrent::from_base(10e-9),
        ThermodynamicTemperature::from_base(300.0),
    )
    .unwrap();

    // Analytical tau_opt must minimize ENC(tau_s)
    let tau_opt = csa.optimal_shaping_time(c_det);
    let enc_opt = csa.enc(c_det, tau_opt);
    let enc_lo = csa.enc(c_det, Time::from_base(tau_opt.into_base() * 0.5));
    let enc_hi = csa.enc(c_det, Time::from_base(tau_opt.into_base() * 2.0));
    assert!(enc_opt.total_e < enc_lo.total_e);
    assert!(enc_opt.total_e < enc_hi.total_e);
    // At tau_opt, series white contribution equals parallel contribution!
    assert!(
        (enc_opt.series_white_e - enc_opt.parallel_e).abs() / enc_opt.series_white_e < 1e-12,
        "series={} vs parallel={}",
        enc_opt.series_white_e,
        enc_opt.parallel_e
    );

    // Transient MNA check of CR-RC^2 shaper: step input peaks at t_peak = 2 * tau_s
    let tau_s = Time::from_base(1e-6); // 1 us -> t_peak = 2 us
    let deck = "Vin in 0 PULSE(0 1 0 1n 1n 50u 100u)\n.tran 20n 6u\n";
    let mut ckt = NonlinearCircuit::new(parse(deck).unwrap());
    csa.stamp_shaper(&mut ckt, "SHP", ["in", "out", "0"], tau_s)
        .unwrap();
    let run = ckt.transient(NewtonOptions::default()).unwrap();
    let (mut t_peak_mna, mut v_max) = (0.0, -1e9);
    for i in 0..run.samples.len() {
        let v = sample_v(&run, i, "out");
        if v > v_max {
            v_max = v;
            t_peak_mna = run.samples[i].time.into_base();
        }
    }
    let t_peak_exact = csa.peaking_time(tau_s).into_base();
    assert!(
        (t_peak_mna - t_peak_exact).abs() / t_peak_exact < 0.03,
        "t_peak_mna={t_peak_mna:.3e} vs exact={t_peak_exact:.3e}"
    );
    // Peak amplitude of CR-RC^2 is (2/e)^2 / 2! = 2 / e^2 ≈ 0.27067
    let v_peak_exact = 2.0 / (std::f64::consts::E * std::f64::consts::E);
    assert!(
        (v_max - v_peak_exact).abs() / v_peak_exact < 0.03,
        "v_max={v_max:.4} vs exact={v_peak_exact:.4}"
    );

    assert!(
        csa.ballistic_deficit(Time::from_base(0.1e-6), tau_s)
            .into_base()
            < 0.01
    );
    assert!(
        csa.pileup_probability(Frequency::from_base(1e5), Time::from_base(1e-6))
            .into_base()
            > 0.09
    );
}

#[test]
fn sipm_pmt_czt_hecht_and_scintillator_benchmarks() {
    // SiPM microcell recovery tau_rec = R_q * (C_d + C_q)
    let sipm = SiPmDetector::new(
        10_000,
        ElectricalImpedance::from_base(200e3),
        Capacitance::from_base(50e-15),
        Capacitance::from_base(10e-15),
        ElectricPotential::from_base(27.0),
        ElectricPotential::from_base(3.0),
        Dimensionless::from_base(0.45),
        Frequency::from_base(100e3),
        Dimensionless::from_base(0.05),
        Dimensionless::from_base(0.02),
    )
    .unwrap();
    // tau_rec = 200e3 * 60e-15 = 12 ns
    assert!((sipm.recovery_time().into_base() - 12e-9).abs() < 1e-18);
    assert!(sipm.single_cell_gain().into_base() > 1e6);

    let times = [
        Instant::new(Time::from_base(0.0)).unwrap(),
        Instant::new(Time::from_base(12e-9)).unwrap(),
    ];
    let mut i_cell = [ElectricCurrent::from_base(0.0); 2];
    sipm.cell_recharge_into(&times, times[0], &mut i_cell)
        .unwrap();
    assert!((i_cell[1].into_base() / i_cell[0].into_base() - (-1.0_f64).exp()).abs() < 1e-12);

    // PMT dynode cascade gain & ENF
    let pmt = PmtDetector::new(
        Responsivity::from_base(0.08),
        10,
        4.0,
        ElectricCurrent::from_base(1e-15),
        Capacitance::from_base(5e-12),
        ElectricalImpedance::from_base(1e6),
        Time::from_base(0.5e-9),
    )
    .unwrap();
    assert!((pmt.total_gain().into_base() - 4.0_f64.powi(10)).abs() < 1e-6);
    assert!((pmt.excess_noise_factor().into_base() - 4.0 / 3.0).abs() < 1e-5);

    // Direct-conversion CZT Hecht charge collection efficiency
    let czt = DirectSemiconductorDetector::czt(
        Length::from_base(2e-3),             // 2 mm
        ElectricPotential::from_base(400.0), // 2000 V/cm
        Capacitance::from_base(2e-12),
        ElectricCurrent::from_base(1e-9),
    );
    // Near cathode (x = 0): electrons drift full thickness -> high CCE
    let cce_cathode = czt.hecht_cce(Length::from_base(0.0)).unwrap().into_base();
    // Near anode (x = d): holes drift full thickness -> much lower CCE in CZT (mu_h tau_h << mu_e tau_e)
    let cce_anode = czt.hecht_cce(Length::from_base(2e-3)).unwrap().into_base();
    assert!(cce_cathode > 0.90, "cce_cathode={cce_cathode}");
    assert!(
        cce_anode < cce_cathode,
        "cce_anode={cce_anode} vs cathode={cce_cathode}"
    );

    let mut high_transport = czt;
    high_transport.mu_tau_e = electra_circuit::detectors::MobilityLifetime::from_base(1e16);
    high_transport.mu_tau_h = electra_circuit::detectors::MobilityLifetime::from_base(1e16);
    assert_eq!(
        high_transport
            .hecht_cce(Length::from_base(1e-3))
            .unwrap()
            .into_base(),
        1.0
    );
    // Silicon 5.9 keV Fe-55 X-ray -> ~1639 e-h pairs
    let si = DirectSemiconductorDetector::silicon(
        Length::from_base(300e-6),
        ElectricPotential::from_base(100.0),
        Capacitance::from_base(5e-12),
        ElectricCurrent::from_base(100e-12),
    );
    let q_fe55 = si
        .deposited_charge(DirectSemiconductorDetector::energy_from_ev(5900.0))
        .into_base();
    let pairs = q_fe55 / (*ELEMENTARY_CHARGE.as_base());
    assert!((pairs - 5900.0 / 3.6).abs() < 1e-9);

    // Scintillator bi-exponential light pulse integrates to total emitted optical energy
    let lyso = ScintillatorPulse::new(
        Time::from_base(1e-9),
        Time::from_base(40e-9),
        30_000.0,
        Length::from_base(420e-9),
    )
    .unwrap();
    let dt = 0.5e-9;
    let n_pts = 800;
    let ts: Vec<Instant> = (0..n_pts)
        .map(|k| Instant::new(Time::from_base(k as f64 * dt)).unwrap())
        .collect();
    let mut p_out = vec![Power::from_base(0.0); n_pts];
    let e_511 = DirectSemiconductorDetector::energy_from_ev(511e3);
    lyso.optical_power_into(&ts, ts[0], e_511, &mut p_out)
        .unwrap();
    let integral_j: f64 = p_out
        .windows(2)
        .map(|w| 0.5 * (w[0].into_base() + w[1].into_base()) * dt)
        .sum();
    let expected_photons = 0.511 * 30_000.0;
    let h = *aequitas::systems::si::constants::PLANCK_CONSTANT.as_base();
    let c = *aequitas::systems::si::constants::SPEED_OF_LIGHT.as_base();
    let expected_j = expected_photons * (h * c / 420e-9);
    assert!(
        (integral_j - expected_j).abs() / expected_j < 0.01,
        "integral={integral_j:.4e} vs expected={expected_j:.4e}"
    );

    // Verify PinPhotodiode compiles and has unity gain
    let pin = OpticalDetector::<PinPhotodiode>::new(
        Responsivity::from_base(0.6),
        ElectricCurrent::from_base(1e-9),
        ElectricCurrent::from_base(0.0),
        Capacitance::from_base(5e-12),
        ElectricPotential::from_base(0.7),
        0.5,
        ElectricalImpedance::from_base(1e9),
        ElectricalImpedance::from_base(10.0),
        0.0,
        ElectricPotential::from_base(100.0),
        1.0,
        Area::from_base(1e-6),
    )
    .unwrap();
    assert_eq!(
        pin.gain(ElectricPotential::from_base(10.0))
            .unwrap()
            .into_base(),
        1.0
    );
    assert_eq!(
        pin.excess_noise_factor(ElectricPotential::from_base(10.0))
            .unwrap()
            .into_base(),
        1.0
    );
}

#[test]
fn finite_gain_tia_rejects_infeasible_damping_and_recovers_butterworth_shape() {
    let c = Capacitance::from_base;
    let f = Frequency::from_base;
    let mut tia = TransimpedanceAmplifier::new(
        ElectricalImpedance::from_base(1e6),
        c(0.),
        f(1e8),
        100.,
        c(2e-12),
        VoltageAmplitudeSpectralDensity::from_base(1e-9),
        CurrentAmplitudeSpectralDensity::from_base(1e-12),
        ThermodynamicTemperature::from_base(300.),
    )
    .unwrap();
    let detector = c(98e-12);
    let target = Dimensionless::from_base(std::f64::consts::FRAC_1_SQRT_2);
    assert!(tia.try_synthesize_cf_for_damping(detector, target).is_err());
    assert!(tia.synthesize_cf_butterworth(detector).into_base().is_nan());
    for gain in [250., 500., 1e3, 1e5, 1e8] {
        tia.dc_gain = gain;
        tia.c_f = tia.try_synthesize_cf_for_damping(detector, target).unwrap();
        let dc = tia.closed_loop_transimpedance(detector, f(0.)).norm();
        let bw = tia.closed_loop_bandwidth(detector).into_base();
        for ratio in [0.1_f64, 0.5, 1., 2., 10.] {
            let measured = tia
                .closed_loop_transimpedance(detector, f(ratio * bw))
                .norm()
                / dc;
            let expected = (1. + ratio.powi(4)).sqrt().recip();
            assert!((measured - expected).abs() < 1e-12);
        }
    }
}

#[test]
fn detector_width_and_band_noise_are_dimensionally_distinct() {
    use aequitas::systems::si::quantities::ElectricCharge;
    let si = DirectSemiconductorDetector::silicon(
        Length::from_base(300e-6),
        ElectricPotential::from_base(100.),
        Capacitance::from_base(5e-12),
        ElectricCurrent::from_base(1e-10),
    );
    let ev = DirectSemiconductorDetector::energy_from_ev;
    let depth = Length::from_base(150e-6);
    let fano = Dimensionless::from_base(0.12);
    let width = si
        .energy_fwhm(ev(5900.), depth, fano, ElectricCharge::default())
        .unwrap();
    let reference = 2.3548200450309493 * (0.12_f64 * 5900. * 3.6).sqrt();
    assert!((width.into_base() / ev(1.).into_base() - reference).abs() < 1e-10);
    assert!(
        si.energy_fwhm(ev(5900.), depth, fano, ElectricCharge::from_base(1e-17))
            .unwrap()
            > width
    );

    let tia = TransimpedanceAmplifier::new(
        ElectricalImpedance::from_base(1e5),
        Capacitance::from_base(1e-12),
        Frequency::from_base(1e8),
        1e5,
        Capacitance::from_base(2e-12),
        VoltageAmplitudeSpectralDensity::from_base(2e-9),
        CurrentAmplitudeSpectralDensity::from_base(1e-12),
        ThermodynamicTemperature::from_base(300.),
    )
    .unwrap();
    let noise = CurrentNoisePsd::from_base(1e-22);
    let f = Frequency::from_base;
    let rms = |grid: &[Frequency]| tia.output_noise_rms(si.c_det, noise, grid);
    assert!(rms(&[f(1.), f(1.)]).is_err());
    assert!(rms(&[f(2.), f(1.)]).is_err());
    let low = rms(&[f(0.), f(1.)]).unwrap().into_base();
    let high = rms(&[f(0.), f(4.)]).unwrap().into_base();
    assert!((high / low - 2.).abs() < 1e-8);
    let integrate = |n: usize| {
        rms(&(0..=n)
            .map(|i| f(1e7 * i as f64 / n as f64))
            .collect::<Vec<_>>())
        .unwrap()
        .into_base()
    };
    assert!((integrate(2048) / integrate(4096) - 1.).abs() < 1e-6);
}
