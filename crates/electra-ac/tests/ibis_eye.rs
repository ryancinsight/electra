//! Tests for IBIS v5/v6 `.ibs` model parsing and statistical eye-diagram / BER analysis.
use electra_ac::{
    Capacitance, Complex64, Dimensionless, ElectricConductance, ElectricPotential,
    ElectricalImpedance, Frequency, Inductance,
    eye::{EyeSpec, analyze_line_channel, analyze_pulse_response, analyze_rational_channel},
    ibis::{IbisCorner, IbisFile},
    interconnect::Line,
    vector_fit::RationalModel,
};
use std::f64::consts::TAU;

const SAMPLE_IBS: &str = r#"
| Sample IBIS 6.1 driver model
[IBIS Ver]      6.1
[Component]     TX_DEMO
[Model]         DRV_50OHM
Model_type      Output
C_comp          1.2p   0.9p   1.6p
[Voltage Range] 3.3    3.0    3.6
[Pulldown]
-1.0   -20m   -16m   -24m
 0.0     0.0    0.0    0.0
 1.0    20m    16m    24m
 3.3    66m    52.8m  79.2m
[Pullup]
-1.0    20m    16m    24m
 0.0     0.0    0.0    0.0
 3.3   -66m   -52.8m -79.2m
[GND Clamp]
-0.7   -10m   NA     NA
 0.0     0.0  0.0    0.0
 1.0     0.0  0.0    0.0
[POWER Clamp]
-0.7    10m   NA     NA
 0.0     0.0  0.0    0.0
 3.3     0.0  0.0    0.0
[Ramp]
dV/dt_r 1.2/0.3n  0.9/0.4n  1.5/0.2n
dV/dt_f 1.2/0.3n  0.9/0.4n  1.5/0.2n
[End]
"#;

#[test]
fn parses_ibis_model_tables_corners_and_output_impedance() {
    let ibs = IbisFile::parse(SAMPLE_IBS).unwrap();
    assert_eq!(ibs.version, "6.1");
    assert_eq!(ibs.components, ["TX_DEMO"]);
    assert_eq!(ibs.models.len(), 1);
    let m = &ibs.models[0];
    assert_eq!(m.name, "DRV_50OHM");
    assert!((m.c_comp.get(IbisCorner::Typ).unwrap() - 1.2e-12).abs() < 1e-18);
    assert!((m.voltage_range.get(IbisCorner::Min).unwrap() - 3.0).abs() < 1e-12);

    // Linear 50 Ohm pulldown at typ corner (20 mA / 1.0 V).
    let i_half = m
        .pulldown_current(IbisCorner::Typ, ElectricPotential::from_base(0.5))
        .unwrap()
        .into_base();
    assert!((i_half - 10e-3).abs() < 1e-12);
    // Extrapolation beyond 3.3 V.
    let i_ext = m
        .pulldown_current(IbisCorner::Typ, ElectricPotential::from_base(4.0))
        .unwrap()
        .into_base();
    assert!((i_ext - 80e-3).abs() < 1e-12);
    // Output impedance = 50 Ohm at typ.
    let z = m
        .output_impedance(IbisCorner::Typ, ElectricPotential::from_base(0.5))
        .unwrap()
        .into_base();
    assert!((z - 50.).abs() < 1e-6);

    // GND clamp Min falls back to Typ when NA.
    let clamp = m
        .clamp_current(IbisCorner::Min, ElectricPotential::from_base(-0.7))
        .unwrap()
        .into_base();
    assert!(clamp.abs() < 1e-12);

    // Ramp slew rate: 1.2 V / 0.3 ns = 4e9 V/s.
    let r = m.ramp.unwrap().dv_dt_r.get(IbisCorner::Typ).unwrap();
    assert!((r - 4e9).abs() < 1.);
}

#[test]
fn eye_analyzer_evaluates_rational_and_line_channels_monotonically() {
    // 1. Wideband single-pole channel: nearly full eye opening and ~1 UI width.
    let bw = 20e9;
    let p = Complex64::new(-TAU * bw, 0.);
    let model = RationalModel {
        poles: vec![p],
        residues: vec![-p],
        constant: 0.,
        proportional: 0.,
        rms_error: 0.,
        max_error: 0.,
    };
    let spec_low = EyeSpec {
        bit_rate: Frequency::from_base(1e9),
        swing: ElectricPotential::from_base(1.0),
        rms_noise: ElectricPotential::from_base(0.01),
        target_ber: Dimensionless::from_base(1e-6),
        samples_per_ui: 32,
        pre_cursors: 2,
        post_cursors: 6,
    };
    let open = analyze_rational_channel(&model, &spec_low).unwrap();
    assert!(open.main_cursor.into_base() > 0.95);
    assert!(open.worst_case_height.into_base() > 0.9);
    assert!(open.statistical_height.into_base() > 0.8);
    assert!(open.statistical_height.into_base() <= open.main_cursor.into_base() + 1e-9);
    assert!(open.eye_width.into_base() > 0.7e-9);
    assert!(!open.vertical_bathtub.is_empty());

    // Higher noise closes statistical eye monotonically while leaving main cursor unchanged.
    let noisy = analyze_rational_channel(
        &model,
        &EyeSpec {
            rms_noise: ElectricPotential::from_base(0.05),
            ..spec_low
        },
    )
    .unwrap();
    assert!(noisy.statistical_height.into_base() < open.statistical_height.into_base());
    assert!((noisy.main_cursor.into_base() - open.main_cursor.into_base()).abs() < 1e-12);

    // 2. Lossy transmission line channel via inverse DFT of S21(f).
    let z0 = ElectricalImpedance::from_base(50.);
    let line = Line::new(
        ElectricalImpedance::from_base(2.5),
        Inductance::from_base(25e-9),
        ElectricConductance::from_base(5e-4),
        Capacitance::from_base(10e-12),
    )
    .unwrap();
    let lm = analyze_line_channel(line, z0, &spec_low).unwrap();
    assert!(lm.main_cursor.into_base() > 0.5, "{lm:?}");
    assert!(lm.statistical_height.into_base() > 0.2, "{lm:?}");

    // 3. Zero-sample pulse fails closed.
    assert!(analyze_pulse_response(&[], electra_ac::Time::from_base(1e-12), &spec_low).is_err());
}
