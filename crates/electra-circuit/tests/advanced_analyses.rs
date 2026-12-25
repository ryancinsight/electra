//! Tests for pole-zero analysis (`.pz`), small-signal adjoint noise (`.noise`),
//! two-tone intermodulation harmonic balance (`IM3`/`IIP3`/`OIP3`), and extended
//! `.raw` / `stats` / HB stress cases.
use electra_ac::Frequency;
use electra_circuit::nonlinear::{NewtonOptions, NoiseSpec, PoleZeroSpec, TwoToneHbSpec};
use electra_circuit::semiconductor::ThermodynamicTemperature;
use electra_circuit::{Dimensionless, ElectricPotential, RawData, RawFile, parse_nonlinear};
use std::f64::consts::TAU;

const K_B: f64 = *aequitas::systems::si::constants::BOLTZMANN_CONSTANT.as_base();
const Q_E: f64 = *aequitas::systems::si::constants::ELEMENTARY_CHARGE.as_base();

#[test]
fn pole_zero_recovers_rc_rlc_highpass_and_bjt_poles() {
    // 1. First-order RC low-pass: single pole at s = -1/(RC) = -1000 rad/s.
    let rc_lp = "V1 in 0 1\nR1 in out 1k\nC1 out 0 1u\n.end\n";
    let res = parse_nonlinear(rc_lp)
        .unwrap()
        .pole_zero(
            &PoleZeroSpec {
                input_source: "V1".into(),
                output_positive: "out".into(),
                output_negative: None,
            },
            NewtonOptions::default(),
        )
        .unwrap();
    assert!(res.is_stable());
    assert_eq!(res.poles.len(), 1);
    assert!((res.poles[0].re + 1000.).abs() < 1e-6, "{:?}", res.poles);
    assert!(res.poles[0].im.abs() < 1e-6);
    assert!(
        res.zeros.is_empty(),
        "expected no finite zeros: {:?}",
        res.zeros
    );
    assert!((res.dc_gain.unwrap() - 1.).abs() < 1e-12);

    // 2. First-order RC high-pass: pole at -1000 rad/s and zero at s = 0.
    let rc_hp = "V1 in 0 1\nC1 in out 1u\nR1 out 0 1k\n.end\n";
    let hp = parse_nonlinear(rc_hp)
        .unwrap()
        .pole_zero(
            &PoleZeroSpec {
                input_source: "V1".into(),
                output_positive: "out".into(),
                output_negative: None,
            },
            NewtonOptions::default(),
        )
        .unwrap();
    assert!(hp.is_stable());
    assert_eq!(hp.poles.len(), 1);
    assert!((hp.poles[0].re + 1000.).abs() < 1e-6, "{:?}", hp.poles);
    assert_eq!(hp.zeros.len(), 1);
    assert!(
        hp.zeros[0].re.abs() < 1e-6 && hp.zeros[0].im.abs() < 1e-6,
        "{:?}",
        hp.zeros
    );
    assert!(hp.dc_gain.unwrap().abs() < 1e-12);

    // 3. Second-order underdamped RLC: s^2 + (R/L) s + 1/(LC) = 0.
    // R = 20, L = 1e-3, C = 1e-6 => sigma = -10000, w0 = 31622.7766, wd = 30000.
    let rlc = "V1 in 0 1\nR1 in a 20\nL1 a out 1m\nC1 out 0 1u\n.end\n";
    let res_rlc = parse_nonlinear(rlc)
        .unwrap()
        .pole_zero(
            &PoleZeroSpec {
                input_source: "V1".into(),
                output_positive: "out".into(),
                output_negative: None,
            },
            NewtonOptions::default(),
        )
        .unwrap();
    assert!(res_rlc.is_stable());
    assert_eq!(res_rlc.poles.len(), 2);
    assert!(
        (res_rlc.poles[0].re + 10_000.).abs() < 1e-3,
        "{:?}",
        res_rlc.poles
    );
    assert!(
        (res_rlc.poles[0].im.abs() - 30_000.).abs() < 1e-2,
        "{:?}",
        res_rlc.poles
    );

    // 4. BJT common-emitter stage with junction capacitances: stable with negative real pole(s) and RHP zero.
    let bjt = r#"
VCC vcc 0 12
VIN in 0 0.72
RB in base 1k
RC vcc out 2k
Q1 out base 0 QMOD
.model QMOD NPN(IS=1e-14 BF=100 CJE=5p CJC=2p TF=100p)
.end
"#;
    let bjt_pz = parse_nonlinear(bjt)
        .unwrap()
        .pole_zero(
            &PoleZeroSpec {
                input_source: "VIN".into(),
                output_positive: "out".into(),
                output_negative: None,
            },
            NewtonOptions::default(),
        )
        .unwrap();
    assert!(bjt_pz.is_stable(), "{:?}", bjt_pz.poles);
    assert!(!bjt_pz.poles.is_empty());
    assert!(
        bjt_pz.dc_gain.unwrap() < -1.,
        "inverting CE stage: {:?}",
        bjt_pz.dc_gain
    );
    // Miller feedthrough CJC creates a right-half-plane zero (Re(z) > 0).
    assert!(
        bjt_pz.zeros.iter().any(|z| z.re > 0.),
        "expected RHP zero from CJC, got {:?}",
        bjt_pz.zeros
    );
}

#[test]
fn adjoint_noise_matches_thermal_equipartition_and_diode_shot_noise() {
    let temp = ThermodynamicTemperature::from_base(300.);

    // 1. Resistor thermal noise PSD = 4 k_B T R (with zero-impedance current source drive).
    let r_val = 1000.;
    let r_deck = "I1 0 out 0\nR1 out 0 1k\n.end\n";
    let res = parse_nonlinear(r_deck)
        .unwrap()
        .noise_sweep(
            &NoiseSpec {
                output_positive: "out".into(),
                output_negative: None,
                input_source: Some("I1".into()),
                temperature: temp,
            },
            &[Frequency::from_base(1e3)],
            NewtonOptions::default(),
        )
        .unwrap();
    let want_v2 = 4. * K_B * 300. * r_val;
    let got_v2 = res.points[0].output_psd_v2_hz;
    assert!(
        ((got_v2 - want_v2) / want_v2).abs() < 1e-12,
        "{got_v2} vs {want_v2}"
    );
    let want_in = 4. * K_B * 300. / r_val;
    let got_in = res.points[0].input_referred_psd_v2_hz.unwrap();
    assert!(((got_in - want_in) / want_in).abs() < 1e-12);

    // 2. RC low-pass integrated noise matches equipartition theorem sqrt(k_B T / C).
    let c_val = 1e-9;
    let rc_deck = "R1 out 0 1k\nC1 out 0 1n\n.end\n";
    let freqs: Vec<Frequency> = (0..400)
        .map(|i| Frequency::from_base(10. * 10_f64.powf(7. * (i as f64) / 399.)))
        .collect();
    let rc_noise = parse_nonlinear(rc_deck)
        .unwrap()
        .noise_sweep(
            &NoiseSpec {
                output_positive: "out".into(),
                output_negative: None,
                input_source: None,
                temperature: temp,
            },
            &freqs,
            NewtonOptions::default(),
        )
        .unwrap();
    let want_rms = (K_B * 300. / c_val).sqrt();
    let got_rms = rc_noise.integrated_rms.into_base();
    assert!(
        ((got_rms - want_rms) / want_rms).abs() < 0.02,
        "equipartition: got {got_rms}, want {want_rms}"
    );

    // 3. Forward-biased diode shot noise 2 q I_d.
    let i_bias = 1e-3;
    let d_deck = "I1 0 a 1m\n.model D1 D(IS=1e-14 N=1)\nD1 a 0 D1\n.end\n";
    let d_noise = parse_nonlinear(d_deck)
        .unwrap()
        .noise_sweep(
            &NoiseSpec {
                output_positive: "a".into(),
                output_negative: None,
                input_source: Some("I1".into()),
                temperature: temp,
            },
            &[Frequency::from_base(1e3)],
            NewtonOptions::default(),
        )
        .unwrap();
    let got_shot = d_noise.points[0].input_referred_psd_v2_hz.unwrap();
    let want_shot = 2. * Q_E * i_bias;
    assert!(
        ((got_shot - want_shot) / want_shot).abs() < 1e-3,
        "shot noise: got {got_shot}, want {want_shot}"
    );
}

#[test]
fn two_tone_hb_matches_analytic_cubic_im3_and_iip3() {
    // Behavioral cubic nonlinearity: V(out) = a1 * V(in) + a3 * V(in)^3
    // With V(in) = A cos(w1 t) + A cos(w2 t):
    //   fundamental amplitude ~ a1 * A + (9/4) a3 * A^3
    //   IM3 (2*f1 - f2) amplitude = (3/4) * |a3| * A^3
    //   IM3/fund ~ (3/4) * (|a3| / a1) * A^2
    let a1 = 1.0_f64;
    let a3 = 0.05_f64;
    let amp = 0.2_f64;
    let deck = format!(
        "V1 in 0 0\nR1 in 0 1k\nB1 out 0 V={a1}*V(in) + {a3}*pwr(V(in),3)\nR2 out 0 1k\n.end\n"
    );
    let pt = parse_nonlinear(&deck)
        .unwrap()
        .two_tone_harmonic_balance(
            &TwoToneHbSpec {
                f1: Frequency::from_base(10e3),
                f2: Frequency::from_base(11e3),
                max_order: 3,
                source: "V1".into(),
                dc: ElectricPotential::from_base(0.),
                amp1: ElectricPotential::from_base(amp),
                amp2: ElectricPotential::from_base(amp),
                max_iterations: 40,
                tolerance: Dimensionless::from_base(1e-11),
            },
            NewtonOptions::default(),
        )
        .unwrap();
    let v10 = pt.tone("out", 1, 0).unwrap().into_base().norm();
    let v2m1 = pt.tone("out", 2, -1).unwrap().into_base().norm();
    let want_v10 = a1 * amp + 2.25 * a3 * amp.powi(3);
    let want_im3 = 0.75 * a3 * amp.powi(3);
    assert!((v10 - want_v10).abs() < 1e-10, "v10={v10} want={want_v10}");
    assert!(
        (v2m1 - want_im3).abs() < 1e-10,
        "v2m1={v2m1} want={want_im3}"
    );

    let want_im3_db = 20. * (want_im3 / want_v10).log10();
    assert!((pt.im3_db("out").unwrap() - want_im3_db).abs() < 1e-4);
    let oip3 = pt.oip3_dbv("out").unwrap();
    let iip3 = pt.iip3_dbv("out").unwrap();
    assert!(oip3.is_finite() && iip3.is_finite());

    // Exact algebraic check: IIP3 (small-signal limit) = sqrt(4/3 * a1 / |a3|).
    let want_iip3_dbv = 20. * ((4. / 3.) * a1 / a3).sqrt().log10();
    assert!(
        (iip3 - want_iip3_dbv).abs() < 0.1,
        "iip3={iip3} want={want_iip3_dbv}"
    );
}

#[test]
fn raw_binary_truncation_and_dc_sweep_round_trip() {
    let raw = RawFile::from_dc_sweep(
        "test",
        "v1",
        "voltage",
        &[
            (
                0.,
                vec![("out".into(), ElectricPotential::from_base(0.))],
                vec![],
            ),
            (
                1.,
                vec![("out".into(), ElectricPotential::from_base(0.5))],
                vec![],
            ),
        ],
    );
    let mut bin = Vec::new();
    raw.write_binary(&mut bin).unwrap();
    let back = RawFile::parse(&bin).unwrap();
    assert_eq!(back.data, RawData::Real(vec![vec![0., 0.], vec![1., 0.5]]));
    // Truncating one byte must fail closed.
    assert!(RawFile::parse(&bin[..bin.len() - 1]).is_err());
    let _ = TAU;
}
