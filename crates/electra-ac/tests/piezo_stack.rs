//! Validation tests for multi-layer KLM / Mason acoustic stacks (#568).

use aequitas::systems::si::quantities::{AcousticImpedance, Area, MassDensity, Velocity};
use electra_ac::piezo::{
    AcousticAttenuation, AcousticLayer, AcousticStack, Faces, Plate, PlateSpec, StackError,
    desilets_double_matching, desilets_single_matching, klm_double_matching,
    quarter_wave_impedance,
};
use electra_ac::vector_fit::VectorFitOptions;
use electra_ac::{
    Complex64, Decibel, Dimensionless, ElectricalImpedance, Frequency, Length, Permittivity,
    PortImpedance,
};
use std::f64::consts::FRAC_PI_2;

/// Classic PZT-5H thickness-mode plate (~2.2 MHz parallel resonance, ~33.7 MRayl).
fn pzt5h_plate() -> Plate {
    Plate::new(PlateSpec {
        area: Area::from_base(1e-4),        // 1 cm^2
        thickness: Length::from_base(1e-3), // 1 mm
        density: MassDensity::from_base(7500.0),
        velocity: Velocity::from_base(4560.0),
        permittivity: Permittivity::from_base(1470.0 * 8.854_187_817e-12),
        coupling: Dimensionless::from_base(0.505),
        quality: Dimensionless::from_base(65.0),
    })
    .unwrap()
}

#[test]
fn bare_stack_matches_plate_impedance_to_machine_precision() {
    let plate = pzt5h_plate();
    let faces = Faces {
        front: AcousticImpedance::from_base(1.48e6),
        back: AcousticImpedance::from_base(6.0e6),
    };
    let stack = AcousticStack::bare(plate, faces).unwrap();

    // DC open circuit
    assert!(matches!(
        stack.impedance(Frequency::from_base(0.0)).unwrap(),
        PortImpedance::Open
    ));

    let freqs = [
        1e5,
        plate.series_resonance(0).into_base(),
        plate.parallel_resonance().into_base(),
        plate.series_resonance(1).into_base(),
        10e6,
    ];
    for f_hz in freqs {
        let f = Frequency::from_base(f_hz);
        let PortImpedance::Finite(z_plate) = plate.impedance(f, faces).unwrap() else {
            panic!("expected finite plate impedance");
        };
        let PortImpedance::Finite(z_stack) = stack.impedance(f).unwrap() else {
            panic!("expected finite stack impedance");
        };
        let zp = z_plate.into_base();
        let zs = z_stack.into_base();
        let rel = (zs - zp).norm() / zp.norm();
        assert!(
            rel < 1e-14,
            "bare stack mismatch at {f_hz} Hz: rel={rel:.3e} ({zs:?} vs {zp:?})"
        );
    }
}

#[test]
fn quarter_wave_layer_transforms_impedance_and_preserves_abcd_reciprocity() {
    let z_p = AcousticImpedance::from_base(34.2e6);
    let z_w = AcousticImpedance::from_base(1.48e6);
    let z_m = quarter_wave_impedance(z_p, z_w);
    let f0 = Frequency::from_base(2.5e6);
    let layer = AcousticLayer::quarter_wave(
        z_m,
        Velocity::from_base(2600.0),
        f0,
        AcousticAttenuation::lossless(),
    )
    .unwrap();

    let (z_in, p_ratio) = layer.transform_load(f0, Complex64::new(z_w.into_base(), 0.0));
    // At f0 (d = lambda/4), Z_in = Z_m^2 / Z_w = Z_p exactly.
    let rel_z = (z_in - Complex64::new(z_p.into_base(), 0.0)).norm() / z_p.into_base();
    assert!(rel_z < 1e-13, "quarter-wave Z_in error: {rel_z:.3e}");

    // Pressure ratio = -j * Z_w / Z_m.
    let expected_p = Complex64::new(0.0, -z_w.into_base() / z_m.into_base());
    let rel_p = (p_ratio - expected_p).norm() / expected_p.norm();
    assert!(rel_p < 1e-13, "quarter-wave p_ratio error: {rel_p:.3e}");

    // ABCD matrix determinant = 1 (reciprocity) and matches transform_load.
    let abcd = layer.abcd(f0);
    assert!((abcd.determinant() - Complex64::new(1.0, 0.0)).norm() < 1e-14);
    let z_abcd = abcd.input_impedance(Complex64::new(z_w.into_base(), 0.0));
    assert!((z_abcd - z_in).norm() / z_in.norm() < 1e-13);

    // Check phase of propagation at f0 is pi/2.
    let prop = layer.propagation(f0);
    assert!(prop.re.abs() < 1e-15);
    assert!((prop.im - FRAC_PI_2).abs() < 1e-14);
}

#[test]
fn thick_attenuating_backing_converges_without_overflow() {
    let plate = pzt5h_plate();
    let z_backing = AcousticImpedance::from_base(8.5e6);
    // 10 cm thick tungsten-epoxy backing with 25 dB/(cm·MHz) at 20 MHz -> alpha*d >> 5000 Np!
    let backing = AcousticLayer::new(
        Length::from_base(0.10),
        z_backing,
        Velocity::from_base(2000.0),
        AcousticAttenuation::from_db_per_cm_mhz(25.0, 1.0).unwrap(),
    )
    .unwrap();
    let stack = AcousticStack::new(
        plate,
        Dimensionless::from_base(0.0),
        [],
        [backing],
        Faces {
            front: AcousticImpedance::from_base(1.48e6),
            back: AcousticImpedance::from_base(400.0), // air behind backing
        },
    )
    .unwrap();

    let f_hi = Frequency::from_base(20e6);
    let pt = stack.at(f_hi).unwrap();
    // Must not overflow, and effective back load must equal semi-infinite z_backing.
    assert!(pt.back_load.into_base().re.is_finite() && pt.back_load.into_base().im.is_finite());
    let rel = (pt.back_load.into_base() - Complex64::new(z_backing.into_base(), 0.0)).norm()
        / z_backing.into_base();
    assert!(
        rel < 1e-12,
        "thick backing did not converge to Z_b: {rel:.3e}"
    );
}

#[test]
fn dielectric_loss_adds_expected_low_frequency_conductance() {
    let plate = pzt5h_plate();
    let faces = Faces {
        front: AcousticImpedance::from_base(1.48e6),
        back: AcousticImpedance::from_base(0.0),
    };
    let tan_delta = 0.02;
    let lossless = AcousticStack::bare(plate, faces).unwrap();
    let lossy = lossless
        .with_dielectric_loss(Dimensionless::from_base(tan_delta))
        .unwrap();

    // Well below resonance (f << f_s), Y_in ≈ j ω C_free (1 - j tan_delta) -> Re(Y) increases.
    let f = Frequency::from_base(10e3);
    let PortImpedance::Finite(z0) = lossless.impedance(f).unwrap() else {
        panic!();
    };
    let PortImpedance::Finite(z1) = lossy.impedance(f).unwrap() else {
        panic!();
    };
    let y0 = Complex64::new(1.0, 0.0) / z0.into_base();
    let y1 = Complex64::new(1.0, 0.0) / z1.into_base();
    // Loss tangent of the low-frequency admittance should be very close to tan_delta.
    let measured_td = (y1.re - y0.re) / y1.im;
    assert!(
        (measured_td - tan_delta).abs() < 5e-4,
        "measured tan_delta={measured_td:.6} vs expected {tan_delta}"
    );
}

#[test]
fn reciprocity_and_lossless_zero_db_insertion_loss() {
    // Nearly lossless plate (Q_m = 1e9, tan_delta = 0, air backing) with 1 lossless matching layer.
    let plate = Plate::new(PlateSpec {
        area: Area::from_base(1e-4),
        thickness: Length::from_base(1e-3),
        density: MassDensity::from_base(7500.0),
        velocity: Velocity::from_base(4560.0),
        permittivity: Permittivity::from_base(1470.0 * 8.854_187_817e-12),
        coupling: Dimensionless::from_base(0.505),
        quality: Dimensionless::from_base(1e9),
    })
    .unwrap();
    let z_w = AcousticImpedance::from_base(1.48e6);
    let f0 = plate.parallel_resonance();
    let m1 = AcousticLayer::quarter_wave(
        desilets_single_matching(plate.acoustic_impedance(), z_w),
        Velocity::from_base(2600.0),
        f0,
        AcousticAttenuation::lossless(),
    )
    .unwrap();
    let stack = AcousticStack::new(
        plate,
        Dimensionless::from_base(0.0),
        [m1],
        [],
        Faces {
            front: z_w,
            back: AcousticImpedance::from_base(0.0),
        },
    )
    .unwrap();

    let pt = stack.at(f0).unwrap();
    let PortImpedance::Finite(z_in_q) = pt.impedance else {
        panic!();
    };
    let z_in = z_in_q.into_base();

    // Verify exact reciprocity relation: H_RX,oc = (2 A / Z_f) * H_TX * Z_in.
    let expected_rx = pt.tx_pressure_per_volt.into_base()
        * z_in
        * (2.0 * plate.spec().area.into_base() / z_w.into_base());
    let rec_err =
        (pt.rx_volt_per_pressure_oc.into_base() - expected_rx).norm() / expected_rx.norm();
    assert!(rec_err < 1e-14, "reciprocity error: {rec_err:.3e}");

    // Verify H_PE == H_TX_gen * H_RX_loaded for arbitrary asymmetric Z_s, Z_L.
    let zs = ElectricalImpedance::from_base(Complex64::new(50.0, 25.0));
    let zl = ElectricalImpedance::from_base(Complex64::new(100.0, -40.0));
    let pe = pt.pulse_echo(zs, zl);
    let prod = pt.tx_from_source(zs) * pt.rx_loaded(zl);
    assert!((pe - prod).into_base().norm() < 1e-15);

    // For a lossless 1-face transducer conjugate-matched at both TX and RX (Z_s = Z_L = Z_in^*),
    // the available power ratio |2 * Re(Z_in) / (Z_in + Z_in^*)| -> |2 H_PE(Z_in^*, Z_in^*)| = 1
    // (0.000 dB two-way insertion loss!).
    let z_conj = ElectricalImpedance::from_base(z_in.conj());
    let pe_matched = pt.pulse_echo(z_conj, z_conj);
    // Available-voltage-referred two-way gain is 2 * |H_PE| when Z_s = Z_L^* (here real part matches).
    // Power ratio = |V_rx|^2 / (Re(Z_L) * |V_s|^2 / (4 Re(Z_s))) = 4 * |H_PE|^2 * (Re(Z_s)/Re(Z_L)) = |2 H_PE|^2.
    // P_rx / P_av = (|V_rx|^2 Re(Z_L) / (2 |Z_L|^2)) / (|V_s|^2 / (8 Re(Z_s)))
    let two_way_power_gain =
        (2.0 * pe_matched.into_base().norm()).powi(2) * (z_in.re / z_in.norm()).powi(2);
    assert!(
        (two_way_power_gain - 1.0).abs() < 1e-6,
        "lossless conjugate-matched two-way power gain should be 1.0, got {two_way_power_gain:.8}"
    );
}

#[test]
fn desilets_matching_layers_broaden_bandwidth_and_lower_insertion_loss() {
    let plate = pzt5h_plate();
    let z_w = AcousticImpedance::from_base(1.48e6);
    let z_b = AcousticImpedance::from_base(5.0e6);
    let f0 = plate.parallel_resonance();
    let faces = Faces {
        front: z_w,
        back: z_b,
    };

    let bare = AcousticStack::bare(plate, faces).unwrap();

    let z_m_single = desilets_single_matching(plate.acoustic_impedance(), z_w);
    let layer1 = AcousticLayer::quarter_wave(
        z_m_single,
        Velocity::from_base(2500.0),
        f0,
        AcousticAttenuation::lossless(),
    )
    .unwrap();
    let single =
        AcousticStack::new(plate, Dimensionless::from_base(0.015), [layer1], [], faces).unwrap();

    let [z_d1, z_d2] = desilets_double_matching(plate.acoustic_impedance(), z_w);
    let [z_k1, z_k2] = klm_double_matching(plate.acoustic_impedance(), z_w);
    assert!(z_d1.into_base() > z_d2.into_base() && z_d2.into_base() > z_w.into_base());
    assert!(z_k1.into_base() > z_k2.into_base() && z_k2.into_base() > z_w.into_base());

    let d_layer1 = AcousticLayer::quarter_wave(
        z_d1,
        Velocity::from_base(3000.0),
        f0,
        AcousticAttenuation::lossless(),
    )
    .unwrap();
    let d_layer2 = AcousticLayer::quarter_wave(
        z_d2,
        Velocity::from_base(2200.0),
        f0,
        AcousticAttenuation::lossless(),
    )
    .unwrap();
    let double = AcousticStack::new(
        plate,
        Dimensionless::from_base(0.015),
        [d_layer1, d_layer2],
        [],
        faces,
    )
    .unwrap();

    let r0 = ElectricalImpedance::from_base(50.0);
    let f_start = Frequency::from_base(0.5e6);
    let f_stop = Frequency::from_base(4.5e6);

    let m_bare = bare.pulse_echo_metrics(f_start, f_stop, 401, r0).unwrap();
    let m_single = single.pulse_echo_metrics(f_start, f_stop, 401, r0).unwrap();
    let m_double = double.pulse_echo_metrics(f_start, f_stop, 401, r0).unwrap();

    // Fractional bandwidth improves substantially with matching layers.
    assert!(
        m_single.fractional_bandwidth.into_base() > m_bare.fractional_bandwidth.into_base(),
        "1-layer FBW ({:.3}) should exceed bare ({:.3})",
        m_single.fractional_bandwidth.into_base(),
        m_bare.fractional_bandwidth.into_base()
    );
    assert!(
        m_double.fractional_bandwidth.into_base() > m_single.fractional_bandwidth.into_base(),
        "2-layer FBW ({:.3}) should exceed 1-layer ({:.3})",
        m_double.fractional_bandwidth.into_base(),
        m_single.fractional_bandwidth.into_base()
    );
    // 2-layer Desilets on backed PZT-5H achieves broadband (>55%) pulse-echo FBW.
    assert!(
        m_double.fractional_bandwidth.into_base() > 0.55,
        "expected broadband >55% FBW, got {:.1}%",
        100.0 * m_double.fractional_bandwidth.into_base()
    );
    // Center frequency stays near the plate's fundamental resonance (~2.0-2.4 MHz).
    let fc_mhz = m_double.center_frequency.into_base() / 1e6;
    assert!(
        (1.6..=2.6).contains(&fc_mhz),
        "unexpected center frequency {fc_mhz:.3} MHz"
    );
    // Matching lowers insertion loss vs bare plate.
    assert!(
        m_double.min_insertion_loss.in_unit::<Decibel>()
            < m_bare.min_insertion_loss.in_unit::<Decibel>()
    );
    // Ringdown is resolved and finite.
    let rd = m_double.ringdown_20db.expect("ringdown should resolve");
    assert!(rd.into_base() > 0.0 && rd.into_base() < 10e-6);

    // Zero-allocation sweep into stack buffer works cleanly.
    let mut buf = [(
        Frequency::from_base(0.0),
        Dimensionless::from_base(Complex64::new(0.0, 0.0)),
    ); 16];
    let count = double
        .pulse_echo_sweep(
            f_start,
            f_stop,
            ElectricalImpedance::from_base(Complex64::new(50.0, 0.0)),
            ElectricalImpedance::from_base(Complex64::new(50.0, 0.0)),
            &mut buf,
        )
        .unwrap();
    assert_eq!(count, 16);
    assert!(
        buf.iter()
            .all(|(_, h)| h.into_base().re.is_finite() && h.into_base().im.is_finite())
    );
}

#[test]
fn vector_fit_macromodel_matches_stack_impedance_and_validates_errors() {
    let plate = pzt5h_plate();
    let z_w = AcousticImpedance::from_base(1.48e6);
    let f0 = plate.parallel_resonance();
    let m1 = AcousticLayer::quarter_wave(
        desilets_single_matching(plate.acoustic_impedance(), z_w),
        Velocity::from_base(2500.0),
        f0,
        AcousticAttenuation::from_db_per_cm_mhz(2.0, 1.0).unwrap(),
    )
    .unwrap();
    let stack = AcousticStack::new(
        plate,
        Dimensionless::from_base(0.01),
        [m1],
        [],
        Faces {
            front: z_w,
            back: AcousticImpedance::from_base(7.0e6),
        },
    )
    .unwrap();

    let opts = VectorFitOptions {
        order: 8,
        iterations: 12,
        fit_proportional: true,
        enforce_stability: true,
        ..Default::default()
    };
    let model = stack
        .fit_admittance_macromodel(
            Frequency::from_base(0.5e6),
            Frequency::from_base(4.0e6),
            120,
            opts,
        )
        .unwrap();
    assert!(
        model.is_passive,
        "min_conductance={}",
        model.min_conductance
    );

    // Check impedance match at 3 passband frequencies.
    for f_hz in [1.5e6, 2.1e6, 2.8e6] {
        let f = Frequency::from_base(f_hz);
        let PortImpedance::Finite(z_exact) = stack.impedance(f).unwrap() else {
            panic!();
        };
        let z_fit = model.impedance_at(f);
        let rel = (z_fit - z_exact.into_base()).norm() / z_exact.into_base().norm();
        assert!(rel < 0.02, "fit mismatch at {f_hz} Hz: {rel:.3e}");
    }

    let subckt = model.to_spice_subckt("probe_stack").unwrap();
    assert!(subckt.contains(".subckt probe_stack p n"));
    assert!(subckt.contains("Gport p n y_out n 1"));

    // Validation error checks.
    assert_eq!(
        stack
            .with_dielectric_loss(Dimensionless::from_base(-0.01))
            .unwrap_err(),
        StackError::InvalidDielectricLoss
    );
    assert_eq!(
        AcousticLayer::lossless(Length::from_base(-1e-4), z_w, Velocity::from_base(2000.0))
            .unwrap_err(),
        StackError::InvalidLayer
    );
}
