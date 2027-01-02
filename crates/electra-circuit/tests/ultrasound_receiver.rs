//! Ultrasound receiver-chain model tests (#188).
use aequitas::systems::si::constants::BOLTZMANN_CONSTANT;
use aequitas::systems::si::quantities::{
    AcousticImpedance, Area, Pressure, ThermodynamicTemperature,
};
use electra_circuit::receiver::{
    AdcQuantizer, AdcResolution, BackgroundRail, BlankingWindow, Decibel, GainBlankingStage,
    PowerLevel, ReceiveSensitivity, ReceiverError, ReceiverState, ThermalNoiseSpec,
    UltrasoundReceiverChain,
};
use electra_circuit::{Dimensionless, ElectricPotential, Frequency, Instant, Time};

fn inst(s: f64) -> Instant {
    Instant::new(Time::from_base(s)).unwrap()
}

fn rel_close(a: f64, b: f64, tol: f64) {
    assert!(
        (a - b).abs() <= tol * (1.0 + b.abs()),
        "expected {a} ≈ {b} (tol {tol})"
    );
}

#[test]
fn thermal_noise_matches_analytic_kbtzf_df_over_a_and_is_deterministic() {
    // twsim reference: 310.15 K, 1.48 MRayl, 14 dB, 20 MHz, A = 1 mm^2 = 1e-6 m^2.
    let area = Area::from_base(1.0e-6);
    let spec = ThermalNoiseSpec::twsim_reference(area).unwrap();

    let kb = *BOLTZMANN_CONSTANT.as_base();
    let f_lin = 10.0_f64.powf(14.0 / 10.0);
    let expected_psd = kb * 310.15 * 1.48e6 * f_lin / 1.0e-6;
    let expected_var = expected_psd * 20.0e6;
    let expected_rms = expected_var.sqrt();

    rel_close(spec.psd().into_base(), expected_psd, 1e-14);
    rel_close(spec.variance_pa2(), expected_var, 1e-14);
    rel_close(spec.rms_pressure().into_base(), expected_rms, 1e-14);

    // Empirical variance over 20,000 draws converges within 3% of analytic k_B T Z F df / A.
    let draws_a = spec.sample_noise(0x5eed_0188, 0, 20_000).unwrap();
    let draws_b = spec.sample_noise(0x5eed_0188, 0, 20_000).unwrap();
    assert_eq!(draws_a, draws_b, "noise draws must be bit-identical");

    let n = draws_a.len() as f64;
    let mean = draws_a.iter().map(|p| p.into_base()).sum::<f64>() / n;
    let emp_var = draws_a
        .iter()
        .map(|p| {
            let d = p.into_base() - mean;
            d * d
        })
        .sum::<f64>()
        / (n - 1.0);
    assert!(
        (emp_var / expected_var - 1.0).abs() < 0.03,
        "empirical variance {emp_var} vs analytic {expected_var}"
    );
    assert!(
        mean.abs() < 0.05 * expected_rms,
        "mean {mean} should be near 0"
    );
}

#[test]
fn gain_and_blanking_zero_transmit_dead_zone_and_scale_active_samples() {
    let blank = BlankingWindow::new(inst(0.0), inst(5.0e-6)).unwrap();
    let stage =
        GainBlankingStage::from_gain_db(PowerLevel::from_unit::<Decibel>(20.0), vec![blank])
            .unwrap(); // +20 dB = 10x
    rel_close(stage.gain().into_base(), 10.0, 1e-13);

    assert_eq!(stage.state_at(inst(0.0)), ReceiverState::Blanked);
    assert_eq!(stage.state_at(inst(4.99e-6)), ReceiverState::Blanked);
    assert!(matches!(
        stage.state_at(inst(5.0e-6)),
        ReceiverState::Active { .. }
    ));

    let times: Vec<Instant> = (0..10).map(|i| inst(i as f64 / 1.0e6)).collect();
    let input: Vec<Pressure> = (0..10)
        .map(|i| Pressure::from_base((i + 1) as f64 * 2.0))
        .collect();
    let (out, blanked) = stage.apply(&times, &input).unwrap();
    assert_eq!(blanked, 5);
    for sample in &out[..5] {
        assert_eq!(sample.into_base(), 0.0);
    }
    for (idx, sample) in out[5..].iter().enumerate() {
        rel_close(sample.into_base(), ((idx + 6) as f64) * 20.0, 1e-12);
    }
}

#[test]
fn single_rounding_adc_with_background_rail_across_14_16_and_unquantized() {
    // Background gate samples have peak magnitude 50 Pa -> 2x rail = 100 Pa.
    let mut trace = vec![Pressure::from_base(0.0); 16];
    trace[2] = Pressure::from_base(-50.0);
    trace[3] = Pressure::from_base(35.0);
    // Active echo samples inside and outside rail.
    trace[8] = Pressure::from_base(12.3456);
    trace[9] = Pressure::from_base(-12.3456);
    trace[10] = Pressure::from_base(150.0); // clips at +max_code
    trace[11] = Pressure::from_base(-150.0); // clips at -min_code

    let rail = BackgroundRail::from_gate(
        &trace,
        0..6,
        Dimensionless::from_base(BackgroundRail::DEFAULT_HEADROOM),
    )
    .unwrap();
    rel_close(rail.peak_background().into_base(), 50.0, 1e-15);
    rel_close(rail.rail().into_base(), 100.0, 1e-15);

    // Unquantized passes through bit-identically.
    let unq = AdcQuantizer::new(AdcResolution::Unquantized, rail)
        .unwrap()
        .quantize(&trace)
        .unwrap();
    assert_eq!(unq.codes, None);
    assert_eq!(unq.lsb, None);
    assert_eq!(unq.clipped_samples, 0);
    assert_eq!(unq.samples, trace);

    // 14-bit signed: half_levels = 8192, LSB = 100 / 8192 Pa.
    let q14 = AdcQuantizer::new(AdcResolution::BITS_14, rail)
        .unwrap()
        .quantize(&trace)
        .unwrap();
    let lsb14 = 100.0 / 8192.0;
    rel_close(q14.lsb.unwrap().into_base(), lsb14, 1e-15);
    assert_eq!(q14.clipped_samples, 2);
    let codes14 = q14.codes.as_ref().unwrap();
    assert_eq!(codes14[10], 8191);
    assert_eq!(codes14[11], -8192);
    // Unclipped quantization error <= LSB / 2.
    assert!((q14.samples[8].into_base() - 12.3456).abs() <= 0.5 * lsb14 + 1e-15);
    assert!((q14.samples[9].into_base() + 12.3456).abs() <= 0.5 * lsb14 + 1e-15);

    // 16-bit signed: half_levels = 32768, 4x finer LSB than 14-bit.
    let q16 = AdcQuantizer::new(AdcResolution::BITS_16, rail)
        .unwrap()
        .quantize(&trace)
        .unwrap();
    let lsb16 = 100.0 / 32768.0;
    rel_close(q16.lsb.unwrap().into_base(), lsb16, 1e-15);
    assert!(
        (q16.samples[8].into_base() - 12.3456).abs()
            <= (q14.samples[8].into_base() - 12.3456).abs() + lsb16
    );
    assert_eq!(q16.codes.as_ref().unwrap()[10], 32767);
    assert_eq!(q16.codes.as_ref().unwrap()[11], -32768);
}

#[test]
fn full_receiver_chain_integrates_blanking_noise_rail_adc_and_voltage_interface() {
    let area = Area::from_base(1.0e-6);
    let blank = BlankingWindow::new(inst(0.0), inst(2.0e-6)).unwrap();
    let frontend = GainBlankingStage::new(Dimensionless::from_base(2.0), vec![blank]).unwrap();
    let noise = ThermalNoiseSpec::twsim_reference(area).unwrap();
    let chain = UltrasoundReceiverChain::new(
        frontend,
        Some(noise),
        AdcResolution::BITS_14,
        Dimensionless::from_base(2.0),
    )
    .unwrap();

    let times: Vec<Instant> = (0..100).map(|i| inst(i as f64 * 0.5e-6)).collect();
    let mut pressure = vec![Pressure::from_base(0.0); 100];
    // Background region [10..50] has moderate clutter (~20 Pa); target echo at 70 is 60 Pa.
    for (i, p) in pressure.iter_mut().enumerate().take(50).skip(10) {
        *p = Pressure::from_base(20.0 * ((i as f64) * 0.3).sin());
    }
    pressure[70] = Pressure::from_base(60.0);

    let out = chain
        .process_with_background_gate(&times, &pressure, 10..50, 42, 7)
        .unwrap();
    assert_eq!(out.blanked_samples, 4); // t = 0, 0.5, 1.0, 1.5 us
    for s in &out.quantized.samples[..4] {
        assert_eq!(
            s.into_base(),
            0.0,
            "blanked samples must remain zero even with noise"
        );
    }
    // Check background rail is 2x peak of analog_samples[10..50].
    let peak_bg = out.analog_samples[10..50]
        .iter()
        .map(|p| p.into_base().abs())
        .fold(0.0_f64, f64::max);
    rel_close(out.quantized.rail.into_base(), 2.0 * peak_bg, 1e-14);
    assert!(out.quantized.codes.is_some());

    // Convert digitized acoustic pressure to electrical voltage via typed sensitivity (V/Pa).
    let sens: ReceiveSensitivity = ElectricPotential::from_base(1.0e-3) / Pressure::from_base(1.0); // 1 mV/Pa
    let volts = out.to_voltages(sens);
    rel_close(
        volts[70].into_base(),
        out.quantized.samples[70].into_base() * 1.0e-3,
        1e-15,
    );

    // Pre-calibrated rail from a background capture via time gate.
    let bg_rail = BackgroundRail::from_time_gate(
        &times,
        &out.analog_samples,
        inst(5.0e-6),
        inst(24.5e-6),
        Dimensionless::from_base(2.0),
    )
    .unwrap();
    rel_close(
        bg_rail.rail().into_base(),
        out.quantized.rail.into_base(),
        1e-14,
    );
    let out2 = chain
        .process_with_rail(&times, &pressure, bg_rail, 42, 7)
        .unwrap();
    assert_eq!(out2.quantized, out.quantized);
}

#[test]
fn twsim_preset_and_error_paths_fail_closed() {
    let preset =
        UltrasoundReceiverChain::twsim_reference(Area::from_base(0.5e-6), AdcResolution::BITS_16)
            .unwrap();
    assert_eq!(preset.resolution(), AdcResolution::BITS_16);
    assert_eq!(preset.rail_headroom().into_base(), 2.0);

    // Invalid thermal noise parameters.
    assert!(matches!(
        ThermalNoiseSpec::new(
            ThermodynamicTemperature::from_base(0.0),
            AcousticImpedance::from_base(1.48e6),
            Dimensionless::from_base(1.0),
            Frequency::from_base(20e6),
            Area::from_base(1e-6),
        )
        .unwrap_err(),
        ReceiverError::InvalidThermalNoise(_)
    ));
    assert!(matches!(
        ThermalNoiseSpec::new(
            ThermodynamicTemperature::from_base(310.15),
            AcousticImpedance::from_base(1.48e6),
            Dimensionless::from_base(0.5), // F < 1 impossible
            Frequency::from_base(20e6),
            Area::from_base(1e-6),
        )
        .unwrap_err(),
        ReceiverError::InvalidThermalNoise(_)
    ));

    // Invalid ADC bit depths.
    assert_eq!(
        AdcResolution::Bits(0).validate().unwrap_err(),
        ReceiverError::InvalidAdcBits(0)
    );
    assert_eq!(
        AdcResolution::Bits(53).validate().unwrap_err(),
        ReceiverError::InvalidAdcBits(53)
    );

    // Empty gate and zero background rail fail closed.
    let zeros = vec![Pressure::from_base(0.0); 4];
    assert_eq!(
        BackgroundRail::from_gate(&zeros, 2..2, Dimensionless::from_base(2.0)).unwrap_err(),
        ReceiverError::EmptyGate
    );
    assert_eq!(
        BackgroundRail::from_gate(&zeros, 0..4, Dimensionless::from_base(2.0)).unwrap_err(),
        ReceiverError::ZeroBackgroundRail
    );

    // Non-finite sample fails closed.
    let bad = vec![Pressure::from_base(1.0), Pressure::from_base(f64::NAN)];
    let rail = BackgroundRail::explicit(Pressure::from_base(10.0)).unwrap();
    assert_eq!(
        AdcQuantizer::new(AdcResolution::BITS_14, rail)
            .unwrap()
            .quantize(&bad)
            .unwrap_err(),
        ReceiverError::NonFiniteSample { index: 1 }
    );
}

#[test]
fn adc_extreme_bit_depths_ties_to_even_and_underflow_overflow_guards() {
    // Subnormal rail + 52-bit ADC where `step = rail / 2^51` underflows to 0.0 must fail closed.
    let tiny_rail = BackgroundRail::explicit(Pressure::from_base(1e-315)).unwrap();
    assert_eq!(
        AdcQuantizer::new(AdcResolution::Bits(52), tiny_rail).unwrap_err(),
        ReceiverError::ZeroBackgroundRail
    );

    // 1-bit signed ADC (`min_code = -1`, `max_code = 0`, `step = rail`) and half-LSB ties-to-even.
    let rail1 = BackgroundRail::explicit(Pressure::from_base(4.0)).unwrap();
    let q1 = AdcQuantizer::new(AdcResolution::Bits(1), rail1)
        .unwrap()
        .quantize(&[
            Pressure::from_base(-4.0),
            Pressure::from_base(-2.0), // -0.5 LSB -> rounds to even (0)
            Pressure::from_base(2.0),  // +0.5 LSB -> rounds to even (0)
            Pressure::from_base(3.0),  // +0.75 LSB -> rounds to +1 -> clips to max_code 0
        ])
        .unwrap();
    assert_eq!(q1.codes.as_ref().unwrap(), &[-1, 0, 0, 0]);
    assert_eq!(q1.clipped_samples, 1);

    // 52-bit ADC exact codes and half-LSB round-ties-to-even at ±0.5, ±1.5, ±2.5 LSB.
    let rail52 = BackgroundRail::explicit(Pressure::from_base((1u64 << 51) as f64)).unwrap();
    let q52 = AdcQuantizer::new(AdcResolution::Bits(52), rail52)
        .unwrap()
        .quantize(&[
            Pressure::from_base(0.5),  // tie -> 0 (even)
            Pressure::from_base(1.5),  // tie -> 2 (even)
            Pressure::from_base(2.5),  // tie -> 2 (even)
            Pressure::from_base(-0.5), // tie -> 0 (even)
            Pressure::from_base(-1.5), // tie -> -2 (even)
        ])
        .unwrap();
    assert_eq!(q52.codes.as_ref().unwrap(), &[0, 2, 2, 0, -2]);
    assert_eq!(q52.clipped_samples, 0);

    // `Instant::new` rejects NaN timestamps at construction time, and inverted gates fail closed.
    assert!(Instant::new(Time::from_base(f64::NAN)).is_err());
    let times = [inst(0.0), inst(1.0)];
    let bg = [Pressure::from_base(1.0), Pressure::from_base(2.0)];
    assert!(matches!(
        BackgroundRail::from_time_gate(
            &times,
            &bg,
            inst(2.0),
            inst(0.0),
            Dimensionless::from_base(2.0),
        )
        .unwrap_err(),
        ReceiverError::InvalidBlanking(_)
    ));

    // Gain stage overflow (`1e300 * 1e20 = +inf`) must fail closed with NonFiniteSample.
    let stage = GainBlankingStage::new(Dimensionless::from_base(1e20), vec![]).unwrap();
    assert_eq!(
        stage
            .apply(&[inst(0.0)], &[Pressure::from_base(1e300)])
            .unwrap_err(),
        ReceiverError::NonFiniteSample { index: 0 }
    );
}

#[test]
fn adc_reuses_storage_and_borrows_bypass_without_partial_writes() {
    let p = Pressure::from_base;
    let samples = [-2., -1., -0.125, 0.125, 0.375, 0.5, 1., 1.2].map(p);
    let rail = BackgroundRail::explicit(p(1.)).unwrap();
    let bypass = AdcQuantizer::new(AdcResolution::Unquantized, rail).unwrap();
    let view = bypass.quantize_into(&samples, &mut [], &mut []).unwrap();
    assert!(std::ptr::eq(view.samples, &samples[..]));
    let mut out = [p(0.); 8];
    let mut codes = [0; 8];
    let ptr = out.as_ptr();
    for bits in [1, 3, 12, 16, 52] {
        let adc = AdcQuantizer::new(AdcResolution::Bits(bits), rail).unwrap();
        let owned = adc.quantize(&samples).unwrap();
        let record = adc.quantize_into(&samples, &mut out, &mut codes).unwrap();
        assert_eq!(record.samples.as_ptr(), ptr);
        assert_eq!(record.samples, owned.samples);
        assert_eq!(record.codes, owned.codes.as_deref());
        assert_eq!(record.clipped_samples, owned.clipped_samples);
        let saved = (out, codes);
        let mut bad = samples;
        bad[7] = p(f64::NAN);
        assert!(adc.quantize_into(&bad, &mut out, &mut codes).is_err());
        assert!(
            adc.quantize_into(&samples, &mut out, &mut codes[..7])
                .is_err()
        );
        assert_eq!((out, codes), saved);
    }
}
