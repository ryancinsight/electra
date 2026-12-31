//! Round-15 live-verified `electra-ac` regression tests (`R15-2`, `R15-4`, `R15-7`, `R15-8`,
//! `R15-10`, `R15-11`, `R15-12`, `R15-13`, `R15-14`, `R15-15`, `R15-17`, `R15-18`).

use aequitas::systems::si::quantities::{
    AcousticImpedance, Area, Capacitance, Dimensionless, ElasticModulus, ElectricConductance,
    ElectricCurrent, ElectricPotential, ElectricalConductivity, ElectricalImpedance, Frequency,
    Inductance, Length, LengthPerElectricPotential, MagneticFluxDensity, Mass, MassDensity,
    MomentOfInertia, Permittivity, Time, Velocity, VolumetricPowerDensity,
};
use electra_ac::{
    AngularFrequency, Complex64, PortImpedance,
    conductor::{ConductorError, Metal, RoundWire, Tube},
    dielectric::DielectricLoss,
    eye::{EyeError, EyeSpec, analyze_pulse_response, analyze_rational_channel},
    ibis::{IbisCorner, IbisFile, IbisTable, IbisTriple},
    magnetics::{
        CoreLossError, Inductor, LossPoint, Steinmetz, Transformer, TransformerSpec,
        WindingCapacitance,
        winding::{SeriesWinding, Winding, WindingError, WireLayers, WireWinding},
    },
    piezo::{
        Bender, BenderError, BenderSpec, Faces, MechanicalMode, Plate, PlateSpec, TipMass, Wiring,
        beam::{BeamError, Bimorph, BimorphSpec, ElectricalDrive, Taper},
        burst::{BurstDrive, BurstEnvelope, BurstTiming, EnvelopeShape, PulseTrain},
    },
    vector_fit::{RationalMatrixModel, RationalModel},
};
use std::f64::consts::TAU;

fn eye_spec(noise: f64, target: f64, spu: usize, pre: usize, post: usize) -> EyeSpec {
    EyeSpec {
        bit_rate: Frequency::from_base(1e9),
        swing: ElectricPotential::from_base(1.0),
        rms_noise: ElectricPotential::from_base(noise),
        target_ber: Dimensionless::from_base(target),
        samples_per_ui: spu,
        pre_cursors: pre,
        post_cursors: post,
    }
}

#[test]
fn r15_2_and_r15_12_eye_merged_bin_variance_and_non_negative_width() {
    // 25 post-cursors exceed the 512-level bin-merging threshold so merged bins carry variance.
    let spu = 16;
    let mut pulse = vec![0.0; 30 * spu];
    for ui in 0..30 {
        for s in 0..spu {
            let t = ui as f64 + s as f64 / spu as f64;
            // Smooth raised pulse with long exponential tail.
            let shape = if ui == 0 {
                (std::f64::consts::PI * s as f64 / spu as f64).sin()
            } else {
                0.08 * (-0.12 * t).exp()
            };
            pulse[ui * spu + s] = shape;
        }
    }
    let dt = Time::from_base(1e-9 / spu as f64);

    // Sweeping tiny sigma values down to zero must remain continuous (no +80*sigma jump)
    // and never produce negative or non-finite eye_width.
    let mut prev_height: Option<f64> = None;
    for sigma in [1e-3, 1e-4, 1e-5, 1e-6, 1e-8, 0.0] {
        let spec = eye_spec(sigma, 1e-12, spu, 0, 25);
        let eye = analyze_pulse_response(&pulse, dt, &spec).unwrap();
        let h = eye.statistical_height.into_base();
        let w = eye.eye_width.into_base();
        assert!(h.is_finite() && h >= 0.0, "sigma={sigma}: height={h}");
        assert!(
            w.is_finite() && (0.0..=1e-9 + 1e-18).contains(&w),
            "sigma={sigma}: width={w}"
        );
        // Vertical bathtub must be finite and in [0, 1].
        for &(_, ber) in &eye.vertical_bathtub {
            let b = ber.into_base();
            assert!(b.is_finite() && (0.0..=1.0).contains(&b));
        }
        if let Some(prev) = prev_height {
            // Decreasing noise must not cause a massive downward drop or discontinuous jump.
            assert!(
                h >= prev - 2e-3,
                "discontinuous height drop at sigma={sigma}: prev={prev}, h={h}"
            );
        }
        prev_height = Some(h);
    }

    // Direct R15-12 stress: 20 equal taps where merged-bin variance exceeds tiny sigma.
    let mut pulse2 = vec![0.0; 24 * spu];
    for s in 0..spu {
        let phase = (std::f64::consts::PI * (s as f64 + 0.5) / spu as f64).sin();
        pulse2[s] = phase;
        for k in 1..=20 {
            pulse2[k * spu + s] = 0.015 * phase;
        }
    }
    for sigma in [1e-7, 1e-6, 0.0] {
        let spec = eye_spec(sigma, 1e-12, spu, 0, 20);
        let eye = analyze_pulse_response(&pulse2, dt, &spec).unwrap();
        let w = eye.eye_width.into_base();
        assert!(
            w.is_finite() && (0.0..=1e-9 + 1e-18).contains(&w),
            "sigma={sigma}: width={w}"
        );
    }

    // Scaled pulse overflow must return Err(NonFinitePulse), never panic in clamp().
    let mut big_swing_spec = eye_spec(0.01, 1e-12, spu, 0, 2);
    big_swing_spec.swing = ElectricPotential::from_base(10.0);
    let huge_pulse = vec![1e308; 3 * spu];
    assert_eq!(
        analyze_pulse_response(&huge_pulse, dt, &big_swing_spec).unwrap_err(),
        EyeError::NonFinitePulse
    );

    // Merged-bin std-dev accumulation must not overflow gap*gap at 1e160 amplitudes.
    let mut high_amp_spec = eye_spec(0.01, 1e-12, spu, 0, 20);
    high_amp_spec.swing = ElectricPotential::from_base(2.0);
    let mut high_amp_pulse = vec![0.0; 25 * spu];
    for ui in 0..25 {
        high_amp_pulse[ui * spu] = if ui == 0 {
            1e161
        } else {
            1e160 * (1.0 + 0.01 * ui as f64)
        };
    }
    let high_eye = analyze_pulse_response(&high_amp_pulse, dt, &high_amp_spec).unwrap();
    assert!(high_eye.statistical_height.into_base().is_finite());
    assert!(high_eye.eye_width.into_base().is_finite());
}

#[test]
fn r15_13_rational_stability_validation_and_underflow_beyond() {
    let spec = eye_spec(0.01, 1e-9, 16, 2, 4);
    let base_pole = Complex64::new(-1e9, 0.0);
    let valid = RationalModel {
        poles: vec![base_pole],
        residues: vec![-base_pole],
        constant: 0.0,
        proportional: 0.0,
        rms_error: 0.0,
        max_error: 0.0,
    };
    assert!(valid.is_stable());

    // Non-finite poles must not be considered stable.
    for bad_pole in [
        Complex64::new(f64::NEG_INFINITY, 0.0),
        Complex64::new(-1e9, f64::NAN),
        Complex64::new(-1e9, f64::INFINITY),
        Complex64::new(f64::NAN, 0.0),
    ] {
        let mut m = valid.clone();
        m.poles = vec![bad_pole];
        assert!(!m.is_stable(), "pole {bad_pole:?} must be unstable");
        assert_eq!(
            analyze_rational_channel(&m, &spec).unwrap_err(),
            EyeError::UnsettledChannel
        );

        let mat = RationalMatrixModel {
            rows: 1,
            cols: 1,
            poles: vec![AngularFrequency::from_base(bad_pole)],
            residues: vec![vec![Complex64::new(1.0, 0.0)]],
            constant: vec![0.0],
            proportional: vec![0.0],
            rms_error: 0.0,
            max_error: 0.0,
        };
        assert!(
            !mat.is_stable(),
            "matrix pole {bad_pole:?} must be unstable"
        );
    }

    // Mismatched lengths, NaN residue, NaN constant, unpaired complex pole, imaginary real residue.
    let mut mismatched = valid.clone();
    mismatched.residues.clear();
    assert_eq!(
        analyze_rational_channel(&mismatched, &spec).unwrap_err(),
        EyeError::UnsettledChannel
    );

    let mut nan_res = valid.clone();
    nan_res.residues = vec![Complex64::new(f64::NAN, 0.0)];
    assert_eq!(
        analyze_rational_channel(&nan_res, &spec).unwrap_err(),
        EyeError::UnsettledChannel
    );

    let mut nan_const = valid.clone();
    nan_const.constant = f64::NAN;
    assert_eq!(
        analyze_rational_channel(&nan_const, &spec).unwrap_err(),
        EyeError::UnsettledChannel
    );

    let unpaired = RationalModel {
        poles: vec![Complex64::new(-1e9, 1e9)],
        residues: vec![Complex64::new(1e9, 0.0)],
        ..valid.clone()
    };
    assert_eq!(
        analyze_rational_channel(&unpaired, &spec).unwrap_err(),
        EyeError::UnsettledChannel
    );

    let imag_real_res = RationalModel {
        poles: vec![Complex64::new(-1e9, 0.0)],
        residues: vec![Complex64::new(1e9, 1.0)],
        ..valid.clone()
    };
    assert_eq!(
        analyze_rational_channel(&imag_real_res, &spec).unwrap_err(),
        EyeError::UnsettledChannel
    );

    // Subnormal negative real pole (-1e-320) must not produce NaN in omitted_interference.
    let tiny_pole = RationalModel {
        poles: vec![Complex64::new(-1e-320, 0.0)],
        residues: vec![Complex64::new(1e-320, 0.0)],
        constant: 1.0,
        proportional: 0.0,
        rms_error: 0.0,
        max_error: 0.0,
    };
    let eye = analyze_rational_channel(&tiny_pole, &spec).unwrap();
    let omitted = eye.omitted_interference.into_base();
    assert!(
        omitted.is_finite() && (omitted - 1.0).abs() < 1e-12,
        "omitted_interference={omitted}"
    );

    // Complex conjugate pole pair whose real decay underflows -(p.re * ui).exp_m1() == 0
    // while oscillating (fall != 0) must return UnsettledChannel immediately, not spin -> TooLong.
    let non_decaying_osc = RationalModel {
        poles: vec![Complex64::new(-1e-320, 1e9), Complex64::new(-1e-320, -1e9)],
        residues: vec![Complex64::new(1e9, 0.0), Complex64::new(1e9, 0.0)],
        constant: 0.0,
        proportional: 0.0,
        rms_error: 0.0,
        max_error: 0.0,
    };
    assert_eq!(
        analyze_rational_channel(&non_decaying_osc, &spec).unwrap_err(),
        EyeError::UnsettledChannel
    );

    // Subnormal bit_rate whose UI overflows to inf must be rejected as InvalidSpec.
    let mut subnormal_spec = spec;
    subnormal_spec.bit_rate = Frequency::from_base(1e-315);
    assert_eq!(
        analyze_rational_channel(&valid, &subnormal_spec).unwrap_err(),
        EyeError::InvalidSpec
    );
}

#[test]
fn r15_4_inductor_and_transformer_resonance_and_open_ports() {
    // Lossless inductor at exact self-resonance must return Ok(PortImpedance::Open).
    let lossless_winding =
        SeriesWinding::new(ElectricalImpedance::from_base(0.0), Inductance::default()).unwrap();
    let ind = Inductor::new(
        Inductance::from_base(1.0),
        lossless_winding,
        None,
        Capacitance::from_base(1.0),
    )
    .unwrap();
    let f0 = ind.self_resonance();
    assert!(
        matches!(ind.at(f0), Ok(PortImpedance::Open)),
        "expected Open at lossless self-resonance, got {:?}",
        ind.at(f0)
    );

    // Transformer at exact secondary series resonance (1 + zs * shunt == 0) with finite zp.
    let zp_w = SeriesWinding::new(
        ElectricalImpedance::from_base(0.5),
        Inductance::from_base(1e-6),
    )
    .unwrap();
    let zs_w = SeriesWinding::new(
        ElectricalImpedance::from_base(0.0),
        Inductance::from_base(1.0),
    )
    .unwrap();
    let xfmr = Transformer::new(
        zp_w,
        zs_w,
        TransformerSpec {
            ratio: Dimensionless::from_base(2.0),
            magnetizing: Inductance::from_base(10.0),
            core_loss: None,
            capacitance: WindingCapacitance {
                primary: Capacitance::default(),
                secondary: Capacitance::from_base(1.0),
                between: Capacitance::default(),
            },
        },
    )
    .unwrap();
    let f_sec = Frequency::from_base(1.0 / TAU);
    let open_load = ElectricConductance::from_base(Complex64::default());
    let at_res = xfmr.at(f_sec, open_load).unwrap();
    let nearby = xfmr
        .at(
            Frequency::from_base(f_sec.into_base() * (1.0 + 1e-7)),
            open_load,
        )
        .unwrap();
    assert!(at_res.gain.into_base().is_finite());
    assert!((at_res.gain.into_base() - nearby.gain.into_base()).norm() < 1e-5);
    let (PortImpedance::Finite(z_at), PortImpedance::Finite(z_near)) =
        (at_res.input_impedance, nearby.input_impedance)
    else {
        panic!("expected finite input impedance at secondary resonance");
    };
    assert!((z_at.into_base() - z_near.into_base()).norm() < 1e-5);

    // Lossless transformer at exact primary parallel resonance (input == 0) -> Open.
    let ideal_w =
        SeriesWinding::new(ElectricalImpedance::from_base(0.0), Inductance::default()).unwrap();
    let open_xfmr = Transformer::new(
        ideal_w,
        ideal_w,
        TransformerSpec {
            ratio: Dimensionless::from_base(1.0),
            magnetizing: Inductance::from_base(1.0),
            core_loss: None,
            capacitance: WindingCapacitance {
                primary: Capacitance::from_base(1.0),
                secondary: Capacitance::default(),
                between: Capacitance::default(),
            },
        },
    )
    .unwrap();
    let pt = open_xfmr
        .at(Frequency::from_base(1.0 / TAU), open_load)
        .unwrap();
    assert!(
        matches!(pt.input_impedance, PortImpedance::Open),
        "expected Open when input admittance is zero, got {:?}",
        pt.input_impedance
    );
}

#[test]
fn r15_7_lattice_preserves_free_space_inductance_when_multipole_table_is_small() {
    let copper = Metal::new(ElectricalConductivity::from_base(5.8e7)).unwrap();
    let wire = RoundWire::new(Length::from_base(1e-6), copper).unwrap();
    // Large s/a = 1e10, h/a crosses ~1e8 where 1/w^2 drops below 1e-16 while w/s = 0.01 (O(1) log).
    let inductance_at = |h_over_a: f64| {
        let winding = WireWinding::new(
            wire,
            WireLayers {
                layers: 2,
                turns_per_layer: 1,
                turn_length: Length::from_base(1.0),
                turn_pitch: Length::from_base(1e10 * 1e-6),
                layer_pitch: Length::from_base(h_over_a * 1e-6),
                staggered: false,
            },
        )
        .unwrap();
        let f = 1e3;
        let z = winding
            .impedance(Frequency::from_base(f))
            .unwrap()
            .into_base();
        z.im / (TAU * f)
    };
    let l_below = inductance_at(0.95e8);
    let l_above = inductance_at(1.05e8);
    // Must vary smoothly across the 1e8 boundary (previously jumped discontinuously by -3.7%).
    let rel_diff = (l_above - l_below).abs() / l_below;
    assert!(
        rel_diff < 5e-3,
        "discontinuous inductance drop across table<1e-16 boundary: l_below={l_below:e}, l_above={l_above:e}, rel={rel_diff:e}"
    );
}

#[test]
fn r15_8_tube_diffusion_march_does_not_overflow_thick_walls() {
    let copper = Metal::new(ElectricalConductivity::from_base(5.8e7)).unwrap();
    let tube = Tube::new(Length::from_base(1.0), Length::from_base(0.1), copper).unwrap();
    // At f = 1e22 Hz, delta ~ 6.6e-13 m, so b/delta ~ 1.5e12 >> 1.5e9 (where old march overflowed).
    for f_hz in [1e17, 1e20, 1e24] {
        let f = Frequency::from_base(f_hz);
        let delta = copper.skin_depth(f).unwrap().into_base();
        let sigma = copper.conductivity().into_base();
        let inner = tube.inner_impedance(f).unwrap().into_base();
        let outer = tube.outer_impedance(f).unwrap().into_base();
        // Flat high-frequency skin-effect asymptote: (1 + j) / (2 pi r sigma delta).
        let expect_inner = 1.0 / (TAU * 1.0 * sigma * delta);
        let expect_outer = 1.0 / (TAU * 1.1 * sigma * delta);
        assert!(inner.is_finite() && outer.is_finite());
        assert!(
            ((inner.re / expect_inner) - 1.0).abs() < 1e-4,
            "f={f_hz:e}: {inner:?}"
        );
        assert!(
            ((inner.im / expect_inner) - 1.0).abs() < 1e-4,
            "f={f_hz:e}: {inner:?}"
        );
        assert!(
            ((outer.re / expect_outer) - 1.0).abs() < 1e-4,
            "f={f_hz:e}: {outer:?}"
        );
        assert!(
            ((outer.im / expect_outer) - 1.0).abs() < 1e-4,
            "f={f_hz:e}: {outer:?}"
        );
    }
}

#[test]
fn r15_10_ibis_rejects_overflowing_ramp_and_non_finite_eval_on_single_point() {
    let ibs = "\
[IBIS Ver] 5.1
[File Name] bad_ramp.ibs
[Model] M1
Model_type Output
[Ramp]
dV/dt_r 1e300/1e-20 NA NA
dV/dt_f 1.0/1n NA NA
[End]
";
    assert!(IbisFile::parse(ibs).is_err());

    let single = IbisTable {
        entries: vec![(
            ElectricPotential::from_base(1.0),
            IbisTriple {
                typ: Some(ElectricCurrent::from_base(0.05)),
                min: None,
                max: None,
            },
        )],
    };
    assert_eq!(
        single.eval(IbisCorner::Typ, ElectricPotential::from_base(f64::NAN)),
        None
    );
    assert_eq!(
        single.eval(IbisCorner::Typ, ElectricPotential::from_base(f64::INFINITY)),
        None
    );
    assert_eq!(
        single.eval(
            IbisCorner::Typ,
            ElectricPotential::from_base(f64::NEG_INFINITY)
        ),
        None
    );
    assert_eq!(
        single
            .eval(IbisCorner::Typ, ElectricPotential::from_base(1.0))
            .unwrap()
            .into_base(),
        0.05
    );
}

#[test]
fn r15_11_plate_impedance_high_lossy_overtones_do_not_overflow() {
    let plate = Plate::new(PlateSpec {
        area: Area::from_base(1e-4),
        thickness: Length::from_base(1e-3),
        density: MassDensity::from_base(7750.0),
        velocity: Velocity::from_base(4350.0),
        permittivity: Permittivity::from_base(7.35e-9),
        coupling: Dimensionless::from_base(0.49),
        quality: Dimensionless::from_base(10.0),
    })
    .unwrap();
    let water = Faces {
        front: AcousticImpedance::from_base(1.48e6),
        back: AcousticImpedance::from_base(5.0e6),
    };
    // At f = 50 GHz with Q = 10, |half.im| > 1800 (well beyond cosh overflow ~710).
    for f_hz in [1e10, 5e10, 1e12] {
        let port = plate.impedance(Frequency::from_base(f_hz), water).unwrap();
        let PortImpedance::Finite(z) = port else {
            panic!("expected finite impedance at f={f_hz:e}");
        };
        let z = z.into_base();
        assert!(z.is_finite(), "non-finite z at f={f_hz:e}: {z:?}");
        // Must approach clamped capacitive reactance -j / (w C0).
        let x_c = -1.0 / (TAU * f_hz * plate.clamped().into_base());
        assert!(
            (z.im / x_c - 1.0).abs() < 1e-3,
            "f={f_hz:e}: z={z:?}, x_c={x_c:e}"
        );
        assert!(z.re >= 0.0, "passive plate must have Re(Z) >= 0: {z:?}");
    }
}

#[test]
fn r15_14_dielectric_lossless_out_of_band_wide_band_and_max_corners() {
    let hz = Frequency::from_base;
    // Lossless tan delta = 0 at far out-of-band reference frequencies must succeed.
    for at in [1e-300, 1e300] {
        let d =
            DielectricLoss::new(Dimensionless::from_base(0.0), hz(at), [hz(1e3), hz(1e9)]).unwrap();
        assert_eq!(d.factor(hz(1e6)).unwrap().into_base(), Complex64::from(1.0));
    }

    // Wide band at DC must not overflow excess -> inf.
    let wide = DielectricLoss::new(
        Dimensionless::from_base(1e-4),
        hz(1e50),
        [hz(1e-100), hz(1e200)],
    )
    .unwrap();
    let dc = wide.factor(hz(0.0)).unwrap().into_base();
    assert!(dc.is_finite() && dc.re > 1.0 && dc.im == 0.0, "dc={dc:?}");

    // Near-f64::MAX band corners must not overflow f2 + f1 or atan2 denominators.
    let max_band = DielectricLoss::new(
        Dimensionless::from_base(0.01),
        hz(1.2e308),
        [hz(1.0e308), hz(1.5e308)],
    )
    .unwrap();
    let f_at = max_band.factor(hz(1.2e308)).unwrap().into_base();
    assert!(f_at.is_finite());
    assert!((f_at.re - 1.0).abs() < 1e-14);
    assert!((f_at.im + 0.01).abs() < 1e-14);
}

#[test]
fn r15_15_bender_tip_inertia_overflow_and_heavy_tip_mass() {
    let beam = Bimorph::new(BimorphSpec {
        length: Length::from_base(50.8e-3),
        width: Length::from_base(31.8e-3),
        piezo_modulus: ElasticModulus::from_base(66e9),
        substrate_modulus: ElasticModulus::from_base(105e9),
        piezo_strain_coefficient: LengthPerElectricPotential::from_base(190e-12),
        piezo_layer_root: Length::from_base(0.26e-3),
        substrate_root: Length::from_base(0.14e-3),
        piezo_taper: Taper::Uniform,
        substrate_taper: Taper::Uniform,
    })
    .unwrap();

    // Overflowing tip.inertia / h^2 must be rejected in Bender::new.
    let bad_spec = BenderSpec {
        permittivity: Permittivity::from_base(15.66e-9),
        piezo_density: MassDensity::from_base(7800.0),
        substrate_density: MassDensity::from_base(9000.0),
        wiring: Wiring::Series,
        tip: TipMass {
            mass: Mass::from_base(0.0),
            inertia: MomentOfInertia::from_base(1e305),
        },
    };
    assert_eq!(
        Bender::new(beam.clone(), bad_spec).unwrap_err(),
        BenderError::Beam(BeamError::DynamicRange)
    );

    // Very heavy tip mass makes mode 1 tip deflection tiny, yet frequency and BVD remain finite.
    let heavy = Bender::new(
        beam,
        BenderSpec {
            permittivity: Permittivity::from_base(15.66e-9),
            piezo_density: MassDensity::from_base(7800.0),
            substrate_density: MassDensity::from_base(9000.0),
            wiring: Wiring::Series,
            tip: TipMass {
                mass: Mass::from_base(1e160),
                inertia: MomentOfInertia::from_base(0.0),
            },
        },
    )
    .unwrap();
    let mode1 = heavy.mode(1, Dimensionless::from_base(50.0)).unwrap();
    assert!(mode1.frequency.into_base().is_finite() && mode1.frequency.into_base() > 0.0);
    assert!(mode1.branch.capacitance.into_base().is_finite());
    assert!(mode1.branch.inductance.into_base().is_finite());
    assert!(heavy.bvd::<2>(Dimensionless::from_base(50.0)).is_ok());

    // Moderate heavy tip mass still converts cleanly via MechanicalMode::from_bender_mode.
    let mod_heavy = Bender::new(
        heavy.beam().clone(),
        BenderSpec {
            permittivity: Permittivity::from_base(15.66e-9),
            piezo_density: MassDensity::from_base(7800.0),
            substrate_density: MassDensity::from_base(9000.0),
            wiring: Wiring::Series,
            tip: TipMass {
                mass: Mass::from_base(1e3),
                inertia: MomentOfInertia::from_base(0.0),
            },
        },
    )
    .unwrap();
    let m = mod_heavy.mode(1, Dimensionless::from_base(50.0)).unwrap();
    let mech = MechanicalMode::from_bender_mode(&m, Area::from_base(1e-4)).unwrap();
    assert!((mech.resonant_frequency().into_base() / m.frequency.into_base() - 1.0).abs() < 1e-10);
}

#[test]
fn r15_17_burst_drive_waveform_at_non_finite_and_overflow_guards() {
    let train =
        PulseTrain::from_burst_and_prf(Time::from_base(1e-3), Frequency::from_base(100.0)).unwrap();
    let pulsed = BurstDrive::new(
        ElectricalDrive::Off,
        BurstEnvelope::new(BurstTiming::Pulsed(train), EnvelopeShape::Rectangular).unwrap(),
    );
    let cont = BurstDrive::new(ElectricalDrive::Off, BurstEnvelope::continuous());

    // Non-finite times return 0.0, not NaN.
    for t in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(
            pulsed
                .waveform_at(Time::from_base(t), Frequency::from_base(1e6))
                .into_base(),
            0.0
        );
        assert_eq!(
            cont.waveform_at(Time::from_base(t), Frequency::from_base(1e6))
                .into_base(),
            0.0
        );
    }

    // Off-interval with infinite/NaN carrier returns 0.0.
    assert_eq!(
        pulsed
            .waveform_at(Time::from_base(5e-3), Frequency::from_base(f64::INFINITY))
            .into_base(),
        0.0
    );
    assert_eq!(
        pulsed
            .waveform_at(Time::from_base(-1e-3), Frequency::from_base(f64::NAN))
            .into_base(),
        0.0
    );

    // Overflowing carrier * time returns 0.0, not NaN.
    assert_eq!(
        cont.waveform_at(Time::from_base(1e200), Frequency::from_base(1e200))
            .into_base(),
        0.0
    );
}

#[test]
fn r15_18_steinmetz_underflow_and_wire_winding_infinite_pitch() {
    let point = LossPoint {
        frequency: Frequency::from_base(100e3),
        flux: MagneticFluxDensity::from_base(0.1),
        loss: VolumetricPowerDensity::from_base(50e3),
    };
    assert_eq!(
        Steinmetz::new(
            point,
            Dimensionless::from_base(1.0),
            Dimensionless::from_base(2000.0)
        )
        .unwrap_err(),
        CoreLossError::DynamicRange
    );
    assert_eq!(
        Steinmetz::new(
            point,
            Dimensionless::from_base(1000.0),
            Dimensionless::from_base(1.0)
        )
        .unwrap_err(),
        CoreLossError::DynamicRange
    );

    let copper = Metal::new(ElectricalConductivity::from_base(5.8e7)).unwrap();
    let tiny_wire = RoundWire::new(Length::from_base(1e-200), copper).unwrap();
    let res = WireWinding::new(
        tiny_wire,
        WireLayers {
            layers: 2,
            turns_per_layer: 2,
            turn_length: Length::from_base(1.0),
            turn_pitch: Length::from_base(1e200),
            layer_pitch: Length::from_base(1e-199),
            staggered: false,
        },
    );
    assert_eq!(
        res.unwrap_err(),
        WindingError::Conductor(ConductorError::DynamicRange)
    );
}
