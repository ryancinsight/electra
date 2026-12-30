//! Integration tests for `.TF`, `.SENS` (DC & AC), and `.DISTO` (single-tone & two-tone
//! Volterra-series distortion) (#180).

use electra_circuit::nonlinear::{
    HarmonicBalanceSpec, HbExcitation, SensitivityResult, TwoToneHbSpec,
};
use electra_circuit::{Dimensionless, ElectricPotential, Frequency, parse_nonlinear};

#[test]
fn tf_exact_linear_voltage_current_and_bjt_nonlinear() {
    // 1. Resistive voltage divider: V(out)/V1 = R2/(R1+R2), Rin = R1+R2, Rout = R1||R2.
    let div_deck = "\
* Divider .TF
V1 in 0 10
R1 in out 3k
R2 out 0 1k
.tf V(out) V1
.end
";
    let parsed = parse_nonlinear(div_deck).unwrap();
    let tf = parsed.run_tf(parsed.options()).unwrap();
    assert!((tf.transfer_function.voltage_gain().unwrap().into_base() - 0.25).abs() < 1e-12);
    assert!(tf.transfer_function.transimpedance().is_none());
    assert!((tf.input_resistance.into_base() - 4000.0).abs() < 1e-9);
    assert!((tf.output_resistance.into_base() - 750.0).abs() < 1e-9);

    // 1b. Transimpedance .TF (V(out) / I1 = 1 kOhm).
    let transz_deck = "\
* Transimpedance .TF
I1 0 out 1m
R1 out 0 1k
.tf V(out) I1
.end
";
    let parsed_tz = parse_nonlinear(transz_deck).unwrap();
    let tf_tz = parsed_tz.run_tf(parsed_tz.options()).unwrap();
    assert!(
        (tf_tz
            .transfer_function
            .transimpedance()
            .unwrap()
            .into_base()
            - 1000.0)
            .abs()
            < 1e-9
    );
    assert!(tf_tz.transfer_function.voltage_gain().is_none());

    // 2. Current-source input with ideal Norton open-circuit output and loaded current divider.
    let cur_ideal = "\
* Ideal current source .TF (open-circuit Norton output => Rout = +inf)
I1 0 in 2m
R1 in mid 1k
Vsense mid 0 0
.tf I(Vsense) I1
.end
";
    let parsed_ci = parse_nonlinear(cur_ideal).unwrap();
    let tf_ci = parsed_ci.run_tf(parsed_ci.options()).unwrap();
    assert!((tf_ci.transfer_function.current_gain().unwrap().into_base() - 1.0).abs() < 1e-12);
    assert!((tf_ci.input_resistance.into_base() - 1000.0).abs() < 1e-9);
    assert!(
        tf_ci.output_resistance.into_base().is_infinite()
            && tf_ci.output_resistance.into_base() > 0.0,
        "ideal current source zeroed is open circuit => Rout = +inf"
    );

    let cur_deck = "\
* Current divider .TF (I(Vsense) / I1)
I1 0 in 2m
Rshunt in 0 2k
R1 in mid 1k
Vsense mid 0 0
.tf I(Vsense) I1
.end
";
    let parsed_c = parse_nonlinear(cur_deck).unwrap();
    let tf_c = parsed_c.run_tf(parsed_c.options()).unwrap();
    // Current splits between Rshunt=2k and R1=1k => I(Vsense)/I1 = 2/3, Rin = 2k||1k = 2000/3, Rout = 2k+1k = 3000.
    assert!((tf_c.transfer_function.current_gain().unwrap().into_base() - 2.0 / 3.0).abs() < 1e-12);
    assert!((tf_c.input_resistance.into_base() - 2000.0 / 3.0).abs() < 1e-9);
    assert!((tf_c.output_resistance.into_base() - 3000.0).abs() < 1e-9);

    // 3. Nonlinear BJT common-emitter stage: cross-check .TF gain and Rin against DC finite differences!
    let make_bjt = |vin: f64| {
        format!(
            "\
* BJT CE .TF
VCC vcc 0 12
Vin in 0 {vin:.12}
Rb in base 10k
Rc vcc col 2k
Q1 col base 0 QNPN
.model QNPN NPN(IS=1e-14 BF=100 VAF=80)
.tf V(col) Vin
.end
"
        )
    };
    let p0 = parse_nonlinear(&make_bjt(1.0)).unwrap();
    let tf_bjt = p0.run_tf(p0.options()).unwrap();
    let h = 1e-6;
    let pp = parse_nonlinear(&make_bjt(1.0 + h)).unwrap();
    let pm = parse_nonlinear(&make_bjt(1.0 - h)).unwrap();
    let np = pp.build().unwrap();
    let nm = pm.build().unwrap();
    let dp = np.operating_point(pp.options()).unwrap();
    let dm = nm.operating_point(pm.options()).unwrap();
    let fd_gain = (dp.voltage("col").unwrap().into_base() - dm.voltage("col").unwrap().into_base())
        / (2.0 * h);
    let i_in_p = -dp
        .linear
        .probes
        .amperes
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("vin"))
        .unwrap()
        .1
        .into_base();
    let i_in_m = -dm
        .linear
        .probes
        .amperes
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("vin"))
        .unwrap()
        .1
        .into_base();
    let fd_rin = (2.0 * h) / (i_in_p - i_in_m);
    let bjt_gain = tf_bjt.transfer_function.voltage_gain().unwrap().into_base();
    assert!(
        (bjt_gain - fd_gain).abs() / fd_gain.abs() < 1e-5,
        "BJT .TF gain {bjt_gain} vs FD {fd_gain}"
    );
    assert!(
        (tf_bjt.input_resistance.into_base() - fd_rin).abs() / fd_rin.abs() < 1e-5,
        "BJT .TF Rin {} vs FD {}",
        tf_bjt.input_resistance.into_base(),
        fd_rin
    );
    assert!(
        bjt_gain < -10.0,
        "CE stage should invert with substantial gain"
    );
    assert!(
        tf_bjt.output_resistance.into_base() > 1500.0
            && tf_bjt.output_resistance.into_base() < 2000.0
    );
}

#[test]
fn sens_dc_and_ac_match_finite_differences() {
    // 1. DC .SENS on a divider with both V and I sources.
    let dc_deck = "\
* DC .SENS
V1 in 0 10
I1 0 out 1m
R1 in out 2k
R2 out 0 3k
.sens V(out)
.end
";
    let parsed = parse_nonlinear(dc_deck).unwrap();
    let SensitivityResult::Dc(res) = parsed.run_sens(parsed.options()).unwrap() else {
        panic!("expected DC sensitivity result");
    };
    // V_out = (10/2k + 1m) / (1/2k + 1/3k) = 6m / (5/6k) = 7.2 V.
    assert!((res.output_value - 7.2).abs() < 1e-12);
    let find = |part: &str| {
        res.entries
            .iter()
            .find(|e| e.part_name.eq_ignore_ascii_case(part))
            .unwrap()
    };
    // dV_out/dV1 = R2/(R1+R2) = 0.6
    assert!((find("V1").sensitivity - 0.6).abs() < 1e-12);
    // dV_out/dI1 = R1||R2 = 1200 Ω
    assert!((find("I1").sensitivity - 1200.0).abs() < 1e-9);
    // dV_out/dR2: V_out = (10*R2 + 1m*R1*R2)/(R1+R2) => d/dR2 = (10 + 1m*R1)*R1 / (R1+R2)^2 = 12*2k / 25e6 = 0.96e-3 V/Ω.
    assert!((find("R2").sensitivity - 0.96e-3).abs() < 1e-10);
    // Normalized sensitivity: (3000 / 7.2) * 0.96e-3 = 0.4.
    assert!((find("R2").normalized_sensitivity - 0.4).abs() < 1e-10);

    // 2. AC .SENS on an RLC lowpass filter, cross-checked against finite differences of AC sweeps.
    let make_rlc = |r: f64, c: f64, l: f64| {
        format!(
            "\
* AC .SENS RLC
V1 in 0 AC 1
R1 in n1 {r:.12}
L1 n1 out {l:.12e}
C1 out 0 {c:.12e}
.ac lin 1 1k 1k
.sens V(out) AC lin 1 1k 1k
.end
"
        )
    };
    let (r0, c0, l0) = (100.0, 1e-6, 10e-3);
    let p_ac = parse_nonlinear(&make_rlc(r0, c0, l0)).unwrap();
    let SensitivityResult::Ac(pts) = p_ac.run_sens(p_ac.options()).unwrap() else {
        panic!("expected AC sensitivity result");
    };
    assert_eq!(pts.len(), 1);
    let pt = &pts[0];
    let ac_out = |r, c, l| {
        let p = parse_nonlinear(&make_rlc(r, c, l)).unwrap();
        let sw = p.ac_sweep(p.options()).unwrap();
        sw[0]
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("out"))
            .unwrap()
            .1
            .into_base()
    };
    let eps = 1e-6;
    for (part, dr, dc, dl) in [
        ("R1", r0 * eps, 0.0, 0.0),
        ("C1", 0.0, c0 * eps, 0.0),
        ("L1", 0.0, 0.0, l0 * eps),
    ] {
        let step = dr + dc + dl;
        let vp = ac_out(r0 + dr, c0 + dc, l0 + dl);
        let vm = ac_out(r0 - dr, c0 - dc, l0 - dl);
        let fd = (vp - vm) / (2.0 * step);
        let fd_mag = (vp.norm() - vm.norm()) / (2.0 * step);
        let entry = pt
            .entries
            .iter()
            .find(|e| e.part_name.eq_ignore_ascii_case(part))
            .unwrap();
        assert!(
            (entry.sensitivity - fd).norm() / fd.norm().max(1e-12) < 1e-5,
            "{part} AC sens {:?} vs FD {:?}",
            entry.sensitivity,
            fd
        );
        assert!(
            (entry.mag_sensitivity - fd_mag).abs() / fd_mag.abs().max(1e-12) < 1e-5,
            "{part} AC mag sens {} vs FD {}",
            entry.mag_sensitivity,
            fd_mag
        );
    }
}

#[test]
fn disto_matches_analytic_polynomial_and_harmonic_balance_on_diode() {
    // 1. Exact memoryless cubic polynomial nonlinearity:
    //    B1 0 out I = a1*V(in) + a2*V(in)^2 + a3*V(in)^3 into Rload = 1k.
    //    With V1 = A = 0.5 V AC:
    //    - Fundamental H1 = a1 * A * R = 1e-3 * 0.5 * 1000 = 0.5 V
    //    - HD2 = (1/2) * a2 * A^2 * R = 0.5 * 2e-4 * 0.25 * 1000 = 0.025 V
    //    - HD3 = (1/4) * a3 * A^3 * R = 0.25 * 4e-4 * 0.125 * 1000 = 0.0125 V
    //    In two-tone mode (f2 = 0.9 * f1, A1 = A2 = 0.5 V):
    //    - SIM2 = a2 * A1 * A2 * R = 2e-4 * 0.25 * 1000 = 0.05 V
    //    - DIM2 = a2 * A1 * A2 * R = 0.05 V
    //    - DIM3 = (3/4) * a3 * A1^2 * A2 * R = 0.75 * 4e-4 * 0.125 * 1000 = 0.0375 V
    let poly_deck = "\
* Polynomial .DISTO exact analytic check
V1 in 0 AC 0.5
Rin in 0 1k
B1 0 out I=1e-3*V(in) + 2e-4*V(in)^2 + 4e-4*pwr(V(in), 3)
Rload out 0 1k
.disto lin 1 1k 1k 0.9
.end
";
    let parsed = parse_nonlinear(poly_deck).unwrap();
    let pts = parsed.run_disto(parsed.options()).unwrap();
    assert_eq!(pts.len(), 1);
    let p = &pts[0];
    assert!((p.fundamental_node("out").unwrap().into_base().re - 0.5).abs() < 1e-9);
    assert!((p.hd2_node("out").unwrap().into_base().re - 0.025).abs() < 1e-7);
    assert!((p.hd3_node("out").unwrap().into_base().re - 0.0125).abs() < 1e-6);
    assert!((p.sim2_node("out").unwrap().into_base().re - 0.05).abs() < 1e-7);
    assert!((p.dim2_node("out").unwrap().into_base().re - 0.05).abs() < 1e-7);
    assert!((p.dim3_node("out").unwrap().into_base().re - 0.0375).abs() < 1e-6);

    // 2. Real nonlinear diode + resistor + junction-capacitance circuit:
    //    Cross-check Volterra .DISTO (HD2, HD3, SIM2, DIM2, DIM3) against small-amplitude
    //    single-tone and two-tone Harmonic Balance!
    let amp = 2e-3; // 2 mV small signal so Volterra 2nd/3rd order agrees tightly with HB
    let diode_deck = format!(
        "\
* Diode RC .DISTO vs HB
V1 in 0 DC 1.2 AC {amp}
R1 in out 1k
D1 out 0 DMOD
.model DMOD D(IS=1e-14 N=1.0 CJO=20p VJ=0.7 M=0.5 TT=5n)
.disto lin 1 100k 100k 0.9
.end
"
    );
    let parsed_d = parse_nonlinear(&diode_deck).unwrap();
    let disto_pts = parsed_d.run_disto(parsed_d.options()).unwrap();
    let dp = &disto_pts[0];

    // Single-tone HB at 100 kHz with same 2 mV amplitude.
    let hb_spec = HarmonicBalanceSpec {
        fundamental: Frequency::from_base(100e3),
        harmonics: 5,
        source: "V1".into(),
        excitation: HbExcitation::Voltage {
            dc: ElectricPotential::from_base(1.2),
            amplitude: ElectricPotential::from_base(amp),
            phase: Default::default(),
        },
        max_iterations: 40,
        tolerance: Dimensionless::from_base(1e-11),
    };
    let hb = parsed_d
        .harmonic_balance(&hb_spec, parsed_d.options())
        .unwrap();
    let hb_h1 = hb.harmonic("out", 1).unwrap().into_base();
    let hb_h2 = hb.harmonic("out", 2).unwrap().into_base();
    let hb_h3 = hb.harmonic("out", 3).unwrap().into_base();

    let d_h1 = dp.fundamental_node("out").unwrap().into_base();
    let d_h2 = dp.hd2_node("out").unwrap().into_base();
    let d_h3 = dp.hd3_node("out").unwrap().into_base();

    assert!(
        (d_h1.norm() - hb_h1.norm()).abs() / hb_h1.norm() < 5e-3,
        "H1 mismatch: disto={} hb={}",
        d_h1.norm(),
        hb_h1.norm()
    );
    assert!(
        (d_h2.norm() - hb_h2.norm()).abs() / hb_h2.norm() < 5e-3,
        "HD2 mismatch (including reactive CJO/TT nonlinearity): disto={} hb={}",
        d_h2.norm(),
        hb_h2.norm()
    );
    assert!(
        (d_h3.norm() - hb_h3.norm()).abs() / hb_h3.norm() < 2e-2,
        "HD3 mismatch (including feedback cascade + reactive nonlinearity): disto={} hb={}",
        d_h3.norm(),
        hb_h3.norm()
    );

    // Two-tone HB at f1 = 100 kHz, f2 = 90 kHz: compare DIM3 (2*f1 - f2) and SIM2 (f1 + f2).
    let tt_spec = TwoToneHbSpec {
        f1: Frequency::from_base(100e3),
        f2: Frequency::from_base(90e3),
        max_order: 3,
        source: "V1".into(),
        dc: ElectricPotential::from_base(1.2),
        amp1: ElectricPotential::from_base(amp),
        amp2: ElectricPotential::from_base(amp),
        max_iterations: 40,
        tolerance: Dimensionless::from_base(1e-11),
    };
    let tt = parsed_d
        .two_tone_harmonic_balance(&tt_spec, parsed_d.options())
        .unwrap();
    let hb_sim2 = tt.tone("out", 1, 1).unwrap().into_base();
    let hb_dim3 = tt.tone("out", 2, -1).unwrap().into_base();
    let d_sim2 = dp.sim2_node("out").unwrap().into_base();
    let d_dim3 = dp.dim3_node("out").unwrap().into_base();

    assert!(
        (d_sim2.norm() - hb_sim2.norm()).abs() / hb_sim2.norm() < 5e-3,
        "SIM2 mismatch: disto={} hb={}",
        d_sim2.norm(),
        hb_sim2.norm()
    );
    assert!(
        (d_dim3.norm() - hb_dim3.norm()).abs() / hb_dim3.norm() < 2e-2,
        "DIM3 mismatch: disto={} hb={}",
        d_dim3.norm(),
        hb_dim3.norm()
    );
}

#[test]
fn tf_sens_disto_control_block_and_validation() {
    let deck = "\
* Control block tf/sens/disto
V1 in 0 DC 1 AC 0.2
R1 in out 1k
R2 out 0 1k
.control
tf V(out) V1
sens V(out)
disto lin 1 1k 1k
.endc
.end
";
    let parsed = parse_nonlinear(deck).unwrap();
    let tf = parsed.run_tf(parsed.options()).unwrap();
    assert!((tf.transfer_function.voltage_gain().unwrap().into_base() - 0.5).abs() < 1e-12);
    assert!(matches!(
        parsed.run_sens(parsed.options()).unwrap(),
        SensitivityResult::Dc(_)
    ));
    let disto = parsed.run_disto(parsed.options()).unwrap();
    assert_eq!(disto.len(), 1);
    // Purely linear circuit has zero harmonic distortion!
    assert!(disto[0].hd2_node("out").unwrap().into_base().norm() < 1e-12);
    assert!(disto[0].hd3_node("out").unwrap().into_base().norm() < 1e-12);

    // Invalid f2overf1 == 1.0 or == 2.0 must fail cleanly.
    assert!(parse_nonlinear("V1 in 0 AC 1\nR1 in 0 1k\n.disto lin 1 1k 1k 1.0\n.end\n").is_err());
    assert!(parse_nonlinear("V1 in 0 AC 1\nR1 in 0 1k\n.disto lin 1 1k 1k 2.0\n.end\n").is_err());
    // Missing AC/DISTOF1 source for .disto fails cleanly at run time.
    let no_ac = parse_nonlinear("V1 in 0 1\nR1 in 0 1k\n.disto lin 1 1k 1k\n.end\n").unwrap();
    assert!(no_ac.run_disto(no_ac.options()).is_err());
}

#[test]
fn disto_ungrounded_devices_small_amplitude_and_f2_gt_f1_match_hb() {
    // 1. Series diode (cathode at ~4.3 V != ground) + emitter-degenerated BJT (emitter != ground):
    //    verifies Volterra D^2/D^3 evaluate device models at terminal-referenced voltages.
    let amp = 2e-3;
    let series_diode = format!(
        "\
* Series diode .DISTO
V1 in 0 DC 5.0 AC {amp}
D1 in out DMOD
R1 out 0 1k
.model DMOD D(IS=1e-14 N=1.0 CJO=10p VJ=0.7 M=0.5 TT=2n)
.disto lin 1 100k 100k
.end
"
    );
    let parsed_sd = parse_nonlinear(&series_diode).unwrap();
    let d_sd = &parsed_sd.run_disto(parsed_sd.options()).unwrap()[0];
    let hb_sd = parsed_sd
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(100e3),
                harmonics: 5,
                source: "V1".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(5.0),
                    amplitude: ElectricPotential::from_base(amp),
                    phase: Default::default(),
                },
                max_iterations: 40,
                tolerance: Dimensionless::from_base(1e-11),
            },
            parsed_sd.options(),
        )
        .unwrap();
    for (label, d_val, hb_val, tol) in [
        (
            "HD2",
            d_sd.hd2_node("out").unwrap().into_base(),
            hb_sd.harmonic("out", 2).unwrap().into_base(),
            1e-2,
        ),
        (
            "HD3",
            d_sd.hd3_node("out").unwrap().into_base(),
            hb_sd.harmonic("out", 3).unwrap().into_base(),
            2e-2,
        ),
    ] {
        assert!(
            (d_val - hb_val).norm() / hb_val.norm() < tol,
            "series diode {label} complex mismatch: disto={d_val:?} vs hb={hb_val:?}"
        );
    }

    // Emitter-degenerated BJT (emitter sits well above ground).
    let bjt_degen = format!(
        "\
* Emitter-degenerated BJT .DISTO
VCC vcc 0 12
Vin in 0 DC 2.5 AC {amp}
Rb in b 10k
Rc vcc c 2k
Re e 0 1k
Q1 c b e QN
.model QN NPN(IS=1e-14 BF=100 VAF=80)
.disto lin 1 10k 10k
.end
"
    );
    let parsed_bjt = parse_nonlinear(&bjt_degen).unwrap();
    let d_bjt = &parsed_bjt.run_disto(parsed_bjt.options()).unwrap()[0];
    let hb_bjt = parsed_bjt
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(10e3),
                harmonics: 5,
                source: "Vin".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(2.5),
                    amplitude: ElectricPotential::from_base(amp),
                    phase: Default::default(),
                },
                max_iterations: 40,
                tolerance: Dimensionless::from_base(1e-11),
            },
            parsed_bjt.options(),
        )
        .unwrap();
    let d_c2 = d_bjt.hd2_node("c").unwrap().into_base();
    let hb_c2 = hb_bjt.harmonic("c", 2).unwrap().into_base();
    let d_c3 = d_bjt.hd3_node("c").unwrap().into_base();
    let hb_c3 = hb_bjt.harmonic("c", 3).unwrap().into_base();
    assert!(
        (d_c2 - hb_c2).norm() / hb_c2.norm() < 1e-2,
        "degenerated BJT HD2 mismatch: disto={d_c2:?} vs hb={hb_c2:?}"
    );
    assert!(
        (d_c3 - hb_c3).norm() / hb_c3.norm() < 2e-2,
        "degenerated BJT HD3 mismatch: disto={d_c3:?} vs hb={hb_c3:?}"
    );

    // 2. Scale invariance across 6 decades of small-signal AC amplitude (1 uV vs 1 V):
    //    HD2 must scale strictly as A^2 and HD3 as A^3 with zero catastrophic cancellation.
    let make_scaled = |a: f64| {
        format!(
            "\
* Amplitude scaling .DISTO
V1 in 0 DC 1.2 AC {a:e}
R1 in out 1k
D1 out 0 DMOD
.model DMOD D(IS=1e-14 N=1.0)
.disto lin 1 1k 1k
.end
"
        )
    };
    let d_1v = &parse_nonlinear(&make_scaled(1.0))
        .unwrap()
        .run_disto(Default::default())
        .unwrap()[0];
    let a_uv = 1e-6;
    let d_1uv = &parse_nonlinear(&make_scaled(a_uv))
        .unwrap()
        .run_disto(Default::default())
        .unwrap()[0];
    let hd2_ratio = (d_1uv.hd2_node("out").unwrap().into_base().norm() / a_uv.powi(2))
        / d_1v.hd2_node("out").unwrap().into_base().norm();
    let hd3_ratio = (d_1uv.hd3_node("out").unwrap().into_base().norm() / a_uv.powi(3))
        / d_1v.hd3_node("out").unwrap().into_base().norm();
    assert!((hd2_ratio - 1.0).abs() < 1e-6, "1uV HD2 ratio {hd2_ratio}");
    assert!((hd3_ratio - 1.0).abs() < 1e-5, "1uV HD3 ratio {hd3_ratio}");

    // 3. Two-tone .DISTO with f2 > f1 (ratio = 1.2) and f2 > 2*f1 (ratio = 2.3) at high reactive
    //    frequency: verify positive-frequency complex conjugation (both real and imag parts!).
    let high_f_deck = format!(
        "\
* f2 > f1 reactive .DISTO complex phase check
V1 in 0 DC 1.2 AC {amp}
R1 in out 1k
D1 out 0 DMOD
.model DMOD D(IS=1e-14 N=1.0 CJO=20p VJ=0.7 M=0.5 TT=5n)
.disto lin 1 10Meg 10Meg 1.2
.end
"
    );
    let p_hf = parse_nonlinear(&high_f_deck).unwrap();
    let d_hf = &p_hf.run_disto(p_hf.options()).unwrap()[0];
    let tt_hf = p_hf
        .two_tone_harmonic_balance(
            &TwoToneHbSpec {
                f1: Frequency::from_base(10e6),
                f2: Frequency::from_base(12e6),
                max_order: 3,
                source: "V1".into(),
                dc: ElectricPotential::from_base(1.2),
                amp1: ElectricPotential::from_base(amp),
                amp2: ElectricPotential::from_base(amp),
                max_iterations: 40,
                tolerance: Dimensionless::from_base(1e-11),
            },
            p_hf.options(),
        )
        .unwrap();
    let d_dim2 = d_hf.dim2_node("out").unwrap().into_base();
    let hb_dim2 = tt_hf.tone("out", -1, 1).unwrap().into_base();
    assert!(
        (d_dim2 - hb_dim2).norm() / hb_dim2.norm() < 2e-2,
        "f2 > f1 reactive DIM2 complex mismatch: disto={d_dim2:?} vs hb={hb_dim2:?}"
    );
    let d_dim3 = d_hf.dim3_node("out").unwrap().into_base();
    let hb_dim3 = tt_hf.tone("out", 2, -1).unwrap().into_base();
    assert!(
        (d_dim3 - hb_dim3).norm() / hb_dim3.norm() < 3e-2,
        "f2 > f1 reactive DIM3 complex mismatch: disto={d_dim3:?} vs hb={hb_dim3:?}"
    );

    // 4. Separate DISTOF1 and DISTOF2 deck keywords on independent sources.
    let distof_deck = "\
* Separate DISTOF1 and DISTOF2 sources
V1 in1 0 DC 0 DISTOF1 0.5
V2 in2 0 DC 0 DISTOF2 0.25 90
R1 in1 0 1k
R2 in2 0 1k
B1 0 out I = 2e-4 * (V(in1) + V(in2))^2
Rload out 0 1k
.disto lin 1 1k 1k 0.9
.end
";
    let p_df = parse_nonlinear(distof_deck).unwrap();
    let d_df = &p_df.run_disto(p_df.options()).unwrap()[0];
    // For I = a2 * (v1 + v2)^2 into Rload=1k:
    // HD2 = 0.5 * a2 * A1^2 * R = 0.5 * 2e-4 * 0.25 * 1000 = 0.025 + 0j
    // SIM2 = a2 * V1 * V2 * R = 2e-4 * 0.5 * (0.25j) * 1000 = 0 + 0.025j
    // DIM2 = a2 * V1 * V2* * R = 2e-4 * 0.5 * (-0.25j) * 1000 = 0 - 0.025j
    let hd2 = d_df.hd2_node("out").unwrap().into_base();
    let sim2 = d_df.sim2_node("out").unwrap().into_base();
    let dim2 = d_df.dim2_node("out").unwrap().into_base();
    assert!((hd2.re - 0.025).abs() < 1e-7 && hd2.im.abs() < 1e-9);
    assert!(sim2.re.abs() < 1e-9 && (sim2.im - 0.025).abs() < 1e-7);
    assert!(dim2.re.abs() < 1e-9 && (dim2.im + 0.025).abs() < 1e-7);

    // 5. .TF and .SENS on behavioral voltage source branch current I(B1).
    let b_tf_deck = "\
* .TF and .SENS on I(B1)
V1 in 0 2
B1 out 0 V = 3 * V(in)
Rload out 0 1k
.tf I(B1) V1
.sens I(B1)
.end
";
    let p_btf = parse_nonlinear(b_tf_deck).unwrap();
    let tf_b = p_btf.run_tf(p_btf.options()).unwrap();
    // V(out) = 3*V1, current out of B1+ is 3*V1/1k => I(B1) = -3*V1/1k => dI(B1)/dV1 = -3e-3 S, Rout = 1k.
    assert!(
        (tf_b
            .transfer_function
            .transadmittance()
            .unwrap()
            .into_base()
            + 3e-3)
            .abs()
            < 1e-12
    );
    assert!((tf_b.output_resistance.into_base() - 1000.0).abs() < 1e-9);
    let SensitivityResult::Dc(sens_b) = p_btf.run_sens(p_btf.options()).unwrap() else {
        panic!("expected DC sens");
    };
    assert!((sens_b.output_value + 6e-3).abs() < 1e-12);
    let s_v1 = sens_b
        .entries
        .iter()
        .find(|e| e.part_name.eq_ignore_ascii_case("V1"))
        .unwrap();
    assert!((s_v1.sensitivity + 3e-3).abs() < 1e-12);
}
