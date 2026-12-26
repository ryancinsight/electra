//! Tests for pole-zero analysis (`.pz`), small-signal adjoint noise (`.noise`),
//! two-tone intermodulation harmonic balance (`IM3`/`IIP3`/`OIP3`), and extended
//! `.raw` / `stats` / HB stress cases.
use electra_ac::Frequency;
use electra_circuit::nonlinear::{
    NewtonOptions, NoiseSpec, PoleZeroSpec, ShootingSpec, TransientAccuracy, TwoToneHbSpec,
};
use electra_circuit::semiconductor::ThermodynamicTemperature;
use electra_circuit::{Dimensionless, ElectricPotential, RawData, RawFile, Time, parse_nonlinear};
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

/// The output is a node, or a pair of nodes with a comma.
fn poles_and_zeros(deck: &str, output: &str) -> [Vec<electra_ac::Complex64>; 2] {
    let (positive, negative) = match output.split_once(',') {
        Some((positive, negative)) => (positive, Some(negative)),
        None => (output, None),
    };
    let spec = PoleZeroSpec {
        input_source: "V1".into(),
        output_positive: positive.into(),
        output_negative: negative.map(Into::into),
    };
    let deck = parse_nonlinear(deck).unwrap();
    let found = deck.pole_zero(&spec, NewtonOptions::default()).unwrap();
    [found.poles, found.zeros]
}

#[test]
fn poles_do_not_depend_on_the_units_of_the_parts() {
    // One henry beside one picofarad: s² + (R1/L + 1/(R2 C)) s + (1 + R1/R2)/(L C) = 0.
    let [poles, zeros] = poles_and_zeros(
        "V1 in 0 0\nR1 in a 1k\nL1 a b 1\nC1 b 0 1p\nR2 b 0 1meg\n.end\n",
        "b",
    );
    let half = 0.5 * (1e3 + 1e6);
    let height = (1.001e12_f64 - half * half).sqrt();
    assert_eq!((poles.len(), zeros.len()), (2, 0));
    assert!((poles[0].re / -half - 1.).abs() < 1e-12, "{poles:?}");
    assert!((poles[0].im / height - 1.).abs() < 1e-12, "{poles:?}");
    assert_eq!(poles[1], poles[0].conj());

    // Poles twelve decades apart keep all their digits. Their product and sum are exact.
    let [poles, zeros] = poles_and_zeros(
        "V1 in 0 0\nR1 in a 1k\nC1 a 0 1\nR2 a b 1k\nC2 b 0 1p\n.end\n",
        "b",
    );
    assert_eq!((poles.len(), zeros.len()), (2, 0));
    let sum = 1e-3 + 1e-3 + 1e9;
    assert!((poles[0].re / -(sum - 1e-3) - 1.).abs() < 1e-12);
    assert!((poles[0].re * poles[1].re / 1e6 - 1.).abs() < 1e-12);
}

#[test]
fn poles_of_loops_of_capacitors_and_zeros_at_the_origin_are_counted() {
    // Three capacitors in a loop hold two charges, and one is across the source.
    let [poles, zeros] = poles_and_zeros(
        "V1 in 0 0\nC0 in 0 1u\nR1 in a 1k\nC1 a b 1n\nC2 b 0 2n\nC3 a 0 3n\nR2 b 0 1k\n.end\n",
        "b",
    );
    assert_eq!((poles.len(), zeros.len()), (2, 1));
    assert_eq!(zeros[0].norm(), 0.);
    // Two equal stages behind an ideal buffer.
    let [poles, _] = poles_and_zeros(
        "V1 in 0 0\nR1 in a 1k\nC1 a 0 1n\nE1 b 0 a 0 1\nR2 b c 1k\nC2 c 0 1n\n.end\n",
        "c",
    );
    assert_eq!(poles.len(), 2);
    assert!(poles.iter().all(|p| (*p / -1e6 - 1.).norm() < 1e-7));
    // A floating tree of capacitors of very different sizes.
    let [poles, zeros] = poles_and_zeros(
        "V1 1 0 0\nR2 2 1 3299\nR3 3 2 112k\nR4 4 2 1139\nR5 5 2 405k\nCx0 5 4 223p\n\
         Cx1 4 3 762.8p\nRx2 5 1 0.2523\nCx3 4 2 206.4u\n.end\n",
        "5",
    );
    assert_eq!((poles.len(), zeros.len()), (3, 3));

    let apart = parse_nonlinear("V1 in 0 0\nR1 in 0 1k\nI1 0 x 1m\nR2 x 0 1k\n.end\n").unwrap();
    let spec = PoleZeroSpec {
        input_source: "V1".into(),
        output_positive: "x".into(),
        output_negative: None,
    };
    let error = apart.pole_zero(&spec, NewtonOptions::default());
    assert!(error.unwrap_err().to_string().contains("does not depend"));
}

fn output_noise(deck: &str, source: &str, output: &str) -> electra_circuit::nonlinear::NoisePoint {
    let spec = NoiseSpec {
        output_positive: output.into(),
        output_negative: None,
        input_source: Some(source.into()),
        temperature: ThermodynamicTemperature::from_base(300.15),
    };
    let deck = parse_nonlinear(deck).unwrap();
    let sweep = deck.noise_sweep(&spec, &[Frequency::from_base(1.)], NewtonOptions::default());
    sweep.unwrap().points.remove(0)
}

#[test]
fn every_device_adds_its_noise() {
    // ngspice 42: 7.244144e-8 V/√Hz at the output and 5.131629e-9 at the input.
    let point = output_noise(
        "VCC vcc 0 12\nVIN in 0 0.75\nRB in base 1k\nRC vcc out 2k\nQ1 out base e QM\n\
         RX e 0 100\nCX e 0 1u\n.model QM NPN(IS=1e-14 BF=100 VAF=50 RB=200 RE=1 RC=10 \
         CJE=5p CJC=2p TF=100p)\n.end\n",
        "VIN",
        "out",
    );
    assert!((point.output_psd_v2_hz.sqrt() / 7.244144e-8 - 1.).abs() < 1e-6);
    let input = point.input_referred_psd_v2_hz.unwrap().sqrt();
    assert!((input / 5.131629e-9 - 1.).abs() < 1e-6);
    let labels: Vec<_> = point
        .contributions
        .iter()
        .map(|(l, _)| l.as_str())
        .collect();
    assert!(labels.contains(&"Q1:ib_shot"), "{labels:?}");

    // The noise of a series resistance does not depend on whether the diode stores charge.
    let diode = |more: &str| {
        let deck = format!(
            "V1 in 0 0.9\nR1 in a 100\nD1 a 0 DM\n.model DM D(IS=1e-14 RS=50 {more})\n.end\n"
        );
        output_noise(&deck, "V1", "a").output_psd_v2_hz
    };
    let [solved, opened] = [diode(""), diode("CJO=1f")];
    let stores = "V1 in 0 0.9\nR1 in a 100\nD1 a 0 DM\n.model DM D(IS=1e-14 RS=50 CJO=1f)\n.end\n";
    let labels = output_noise(stores, "V1", "a").contributions;
    assert!(labels.iter().any(|(label, _)| label == "D1:rs_th"));
    assert!((solved / opened - 1.).abs() < 1e-6, "{solved} {opened}");
}

#[test]
fn a_power_mosfet_has_the_noise_of_its_channel_and_leads() {
    use electra_circuit::nonlinear::NonlinearCircuit;
    use electra_circuit::semiconductor::{
        ChannelGain, DiodeModel, JunctionDiode, PowerMosfet, PowerMosfetSpec,
    };
    let kelvin = ThermodynamicTemperature::from_base(300.15);
    let spec = PowerMosfetSpec {
        threshold: ElectricPotential::from_base(2.),
        gain: ChannelGain::from_base(1.),
        reference: kelvin,
        ..Default::default()
    };
    let body = JunctionDiode::new(
        electra_circuit::ElectricCurrent::from_base(1e-14),
        Dimensionless::from_base(1.),
        kelvin,
    );
    let part = PowerMosfet::new(&spec, DiodeModel::new(body.unwrap()), kelvin).unwrap();
    let linear = electra_circuit::parse("VG g 0 2.1\nVD d 0 10\nR1 d x 100\n").unwrap();
    let mut net = NonlinearCircuit::new(linear);
    net.power_mosfet("M7", ["x", "g", "0"], &part).unwrap();
    let spec = NoiseSpec {
        output_positive: "x".into(),
        output_negative: None,
        input_source: Some("VG".into()),
        temperature: kelvin,
    };
    let lines = net.small_signal(NewtonOptions::default()).unwrap();
    let sweep = lines.noise_sweep(&spec, &[Frequency::from_base(1.)]);
    let point = &sweep.unwrap().points[0];
    let of = |label: &str| {
        let found = point.contributions.iter().find(|(name, _)| name == label);
        found
            .unwrap_or_else(|| panic!("{label}: {:?}", point.contributions))
            .1
    };
    // At the gate, the channel has 8 kT / (3 gm), and gm from the gain to R1 without a slope of
    // the channel.
    let channel = of("M7:ch_th");
    let gain = point.output_psd_v2_hz / point.input_referred_psd_v2_hz.unwrap();
    let gm = gain.sqrt() / 100.;
    let expected = 8. / 3. * K_B * 300.15 / gm * gain;
    assert!(
        (channel / expected - 1.).abs() < 1e-3,
        "{channel} {expected}"
    );
}

/// Networks with large parts beside small ones. The values are exact, from rational arithmetic.
#[test]
fn small_parts_beside_large_ones_keep_their_roots() {
    let check = |deck: &str, output: &str, poles: &[[f64; 2]], zeros: &[[f64; 2]]| {
        let found = poles_and_zeros(deck, output);
        for (found, exact) in found.iter().zip([poles, zeros]) {
            assert_eq!(found.len(), exact.len(), "{found:?}");
            for [re, im] in exact {
                let exact = electra_ac::Complex64::new(*re, *im);
                let near = |v: &electra_ac::Complex64| (*v - exact).norm() <= 1e-5 * exact.norm();
                assert!(found.iter().any(near), "{exact:?} {found:?}");
            }
        }
    };
    check(
        "V1 1 0 0\nR2 2 1 22.1k\nR3 3 1 3045\nR4 4 3 1546k\nLx0 4 0 2.801n\nLx1 2 0 2.957u\n\
         Rx2 2 0 448.2\nCx3 2 0 2.011p\nCx4 1 2 465u\n.end\n",
        "4",
        &[[-5.53033e14, 0.], [-2.44774, 26967.9], [-2.44774, -26967.9]],
        &[[0., 0.], [-2.44774, 26967.9], [-2.44774, -26967.9]],
    );
    check(
        "V1 1 0 0\nR2 2 1 80.04k\nR3 3 2 46.63k\nR4 4 1 9614\nR5 5 3 11.26k\nLx0 0 3 85.59n\n\
         Lx1 2 0 52.18u\nCx2 0 1 494.1n\n.end\n",
        "5",
        &[[-1.48093e12, 0.], [-5.643e8, 0.]],
        &[[0., 0.], [0., 0.]],
    );
    // Newton steps with 16 digits stay at ±4096 rad/s.
    let deck = "V1 0 1 0\nR1 2 1 22\nL2 3 1 6.8n\nC3 4 3 1500u\nL4 4 2 3.3n\nR5 2 0 8.2meg\n\
                R6 3 2 5.6\n.end\n";
    let [poles, zeros] = poles_and_zeros(deck, "4,1");
    let exact = electra_ac::Complex64::new(-30.637_254_97, 313_112.149_7);
    assert_eq!((poles.len(), zeros.len()), (3, 3));
    let near = |v: &electra_ac::Complex64| (*v - exact).norm() < 1e-8 * exact.norm();
    assert!(zeros.iter().any(near), "{zeros:?}");
    // Without losses, the zeros between both ends are on the imaginary axis.
    check(
        "V1 1 0 0\nC1 2 1 17u\nL1 3 2 380n\nR1 3 0 1.1g\n.end\n",
        "1,3",
        &[[-2.89474e15, 0.], [-5.34759e-5, 0.]],
        &[[0., 393_445.], [0., -393_445.]],
    );
    // Ten nearly equal stages behind ideal buffers.
    let mut deck = String::from("V1 b0 0 0\n");
    let mut poles = Vec::new();
    for i in 1..=10 {
        let r = 1000. + f64::from(i);
        poles.push([-1e9 / r, 0.]);
        let card = format!(
            "R{i} b{} a{i} {r}\nC{i} a{i} 0 1n\nE{i} b{i} 0 a{i} 0 1\n",
            i - 1
        );
        deck.push_str(&card);
    }
    let found = poles_and_zeros(&deck, "b10")[0].clone();
    assert_eq!(found.len(), 10);
    for ([exact, _], found) in poles.iter().zip(&found) {
        assert!((found.re / exact - 1.).abs() < 1e-9 && found.im == 0.);
    }
}

#[test]
fn a_long_ladder_has_all_its_poles() {
    // Equal stages have the poles -(2 - 2 cos((2k - 1) π / (2n + 1))) / RC.
    let n = 40;
    let mut deck = String::from("V1 n0 0 0\n");
    for i in 1..=n {
        deck.push_str(&format!("R{i} n{} n{i} 1k\nC{i} n{i} 0 1n\n", i - 1));
    }
    let [poles, zeros] = poles_and_zeros(&deck, &format!("n{n}"));
    assert_eq!((poles.len(), zeros.len()), (n, 0));
    for (k, pole) in poles.iter().rev().enumerate() {
        let angle = (2 * k + 1) as f64 * std::f64::consts::PI / (2 * n + 1) as f64;
        let exact = -1e6 * (2. - 2. * angle.cos());
        assert!((pole.re / exact - 1.).abs() < 1e-9, "{pole:?} {exact}");
    }
}

#[test]
fn initial_conditions_ic_starts_rc_decay_at_prescribed_voltage() {
    let deck = "\
RC discharge with .ic
V1 in 0 0
R1 in out 1k
C1 out 0 1u
.ic V(out)=5.0
.tran 100u 3m
.end
";
    let parsed = parse_nonlinear(deck).unwrap();
    assert_eq!(parsed.initial_conditions().node_voltages.len(), 1);
    let tran = parsed
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .unwrap();
    let v0 = tran.samples[0]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("out"))
        .unwrap()
        .1
        .into_base();
    assert!((v0 - 5.0).abs() < 1e-9, "v0={v0}");
    for s in &tran.samples {
        let t = s.time.into_base();
        let v = s
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("out"))
            .unwrap()
            .1
            .into_base();
        let want = 5.0 * (-t / 1e-3).exp();
        assert!((v - want).abs() < 1e-3, "t={t}: got {v}, want {want}");
    }
}

#[test]
fn shooting_pss_solves_high_q_rlc_and_diode_rectifier_with_floquet_stability() {
    let l = 1e-3_f64;
    let c = 1e-6_f64;
    let r = (l / c).sqrt() / 50.0;
    let f0 = 1.0 / (TAU * (l * c).sqrt());
    let period = 1.0 / f0;
    let rlc_deck = format!(
        "\
High-Q resonant RLC
V1 in 0 SIN(0 1 {f0:.9})
R1 in n1 {r:.9}
L1 n1 out {l:.9}
C1 out 0 {c:.9}
.end
"
    );
    let rlc = parse_nonlinear(&rlc_deck).unwrap();
    let pss_rlc = rlc
        .shooting_pss(
            &ShootingSpec {
                period: Time::from_base(period),
                samples_per_period: 64,
                pre_cycles: 1,
                max_iterations: 20,
                tolerance: Dimensionless::from_base(1e-7),
            },
            NewtonOptions::default(),
            TransientAccuracy {
                relative: Dimensionless::from_base(1e-5),
                ..TransientAccuracy::default()
            },
        )
        .unwrap();
    assert!(
        // Two or three steps on each grid of time steps, as the circuit is linear.
        pss_rlc.iterations <= 15,
        "RLC shooting took {} iterations",
        pss_rlc.iterations
    );
    assert!(pss_rlc.is_stable, "mu={:?}", pss_rlc.floquet_multipliers);
    assert!(
        pss_rlc.periodicity_error_volts.into_base() < 1e-4,
        "err_v={}",
        pss_rlc.periodicity_error_volts.into_base()
    );
    let vcap_peak = pss_rlc
        .waveform
        .samples
        .iter()
        .map(|s| {
            s.volts
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case("out"))
                .unwrap()
                .1
                .into_base()
                .abs()
        })
        .fold(0_f64, f64::max);
    assert!(
        (vcap_peak - 50.0).abs() < 0.5,
        "expected Q=50 capacitor peak ~50 V, got {vcap_peak}"
    );

    let rect_deck = "\
Half-wave rectifier
V1 in 0 SIN(0 5 1000)
D1 in out DMOD
R1 out 0 1k
C1 out 0 100u
.model DMOD D(IS=1e-14 N=1 RS=0.5)
.end
";
    let rect = parse_nonlinear(rect_deck).unwrap();
    let pss_rect = rect
        .shooting_pss(
            &ShootingSpec {
                period: Time::from_base(1e-3),
                samples_per_period: 64,
                pre_cycles: 1,
                max_iterations: 20,
                tolerance: Dimensionless::from_base(1e-6),
            },
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .unwrap();
    assert!(
        pss_rect.iterations < 15,
        "rectifier shooting took {} iterations",
        pss_rect.iterations
    );
    assert!(
        pss_rect.is_stable,
        "rectifier mu={:?}",
        pss_rect.floquet_multipliers
    );
    assert!(
        pss_rect.periodicity_error_volts.into_base() < 1e-4,
        "err_v={}",
        pss_rect.periodicity_error_volts.into_base()
    );
    let v_out_mean: f64 = pss_rect
        .waveform
        .samples
        .iter()
        .map(|s| {
            s.volts
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case("out"))
                .unwrap()
                .1
                .into_base()
        })
        .sum::<f64>()
        / pss_rect.waveform.samples.len() as f64;
    assert!(
        (4.0..4.5).contains(&v_out_mean),
        "expected rectifier DC ~4.3 V, got {v_out_mean}"
    );
}

#[test]
fn flicker_noise_and_spice_noise_pz_directives_plus_cli() {
    use std::process::Command;

    let noise_deck = "\
Diode flicker noise
V1 in 0 5
R1 in out 1k
D1 out 0 DFLK
.model DFLK D(IS=1e-14 N=1 KF=1e-15 AF=1.0)
.noise V(out) V1 DEC 1 10 10Meg
.end
";
    let parsed_noise = parse_nonlinear(noise_deck).unwrap();
    assert!(parsed_noise.noise_spec().is_some());
    let summary = parsed_noise.run_noise(NewtonOptions::default()).unwrap();
    let psd_at = |target_f: f64| {
        summary
            .points
            .iter()
            .min_by(|a, b| {
                (a.frequency.into_base() - target_f)
                    .abs()
                    .total_cmp(&(b.frequency.into_base() - target_f).abs())
            })
            .unwrap()
            .output_psd_v2_hz
    };
    let s10 = psd_at(10.0);
    let s100 = psd_at(100.0);
    let s1m = psd_at(1_000_000.0);
    let s10m = psd_at(10_000_000.0);
    let ratio_10_100 = s10 / s100;
    assert!(
        (ratio_10_100 - 10.0).abs() < 0.5,
        "expected ~10x (-10 dB/dec) ratio, got {ratio_10_100} (s10={s10}, s100={s100})"
    );
    assert!(
        (s1m / s10m - 1.0).abs() < 0.05,
        "expected flat white floor at high freq: s1m={s1m}, s10m={s10m}"
    );

    let pz_deck = "\
RC low-pass pz
V1 in 0 1
R1 in out 1k
C1 out 0 1u
.pz in 0 out 0 vol pz
.end
";
    let parsed_pz = parse_nonlinear(pz_deck).unwrap();
    let pz = parsed_pz.run_pole_zero(NewtonOptions::default()).unwrap();
    assert!(pz.is_stable());
    assert_eq!(pz.poles.len(), 1);
    let want_p = -1.0 / (TAU * 1e3 * 1e-6);
    assert!((pz.poles_hz()[0].re - want_p).abs() < 1e-6 * want_p.abs());

    let bin = env!("CARGO_BIN_EXE_electra");
    let pid = std::process::id();
    let tmp_dir = std::env::temp_dir();
    let pz_path = tmp_dir.join(format!("electra_test_pz_{pid}.cir"));
    let noise_path = tmp_dir.join(format!("electra_test_noise_{pid}.cir"));
    std::fs::write(&pz_path, pz_deck).unwrap();
    std::fs::write(&noise_path, noise_deck).unwrap();

    let pz_out = Command::new(bin)
        .args(["pz", pz_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        pz_out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&pz_out.stderr)
    );
    let pz_stdout = String::from_utf8_lossy(&pz_out.stdout);
    assert!(pz_stdout.contains("stable = true"), "stdout: {pz_stdout}");
    assert!(pz_stdout.contains("pole_0_Hz ="), "stdout: {pz_stdout}");

    let noise_out = Command::new(bin)
        .args(["noise", noise_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        noise_out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&noise_out.stderr)
    );
    let noise_stdout = String::from_utf8_lossy(&noise_out.stdout);
    assert!(
        noise_stdout.contains("freq_Hz,onoise_V2_Hz,inoise_V2_Hz"),
        "stdout: {noise_stdout}"
    );
    assert!(
        noise_stdout.contains("# integrated RMS noise ="),
        "stdout: {noise_stdout}"
    );

    let _ = std::fs::remove_file(&pz_path);
    let _ = std::fs::remove_file(&noise_path);
}
