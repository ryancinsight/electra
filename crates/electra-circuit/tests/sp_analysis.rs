//! Integration tests for `.sp` S-parameter analysis and RF port sources (#396).
use electra_ac::Complex64;
use electra_ac::touchstone::{DataFormat, FreqUnit, Touchstone1P, Touchstone2P, TouchstoneNP};
use electra_circuit::{looks_nonlinear, nonlinear::NewtonOptions, parse_nonlinear};
use std::f64::consts::TAU;

fn assert_c_close(actual: Complex64, expected: Complex64, tol: f64, label: &str) {
    let diff = (actual - expected).norm();
    assert!(
        diff <= tol,
        "{label}: got {actual:?}, expected {expected:?} (|diff| = {diff:.3e} > {tol:.3e})"
    );
}

#[test]
fn acceptance_1_one_port_100ohm_on_50ohm_port_returns_one_third_and_round_trips_touchstone() {
    let deck_src = "\
V1 a 0 portnum 1 z0 50
R1 a 0 100
.sp lin 3 1e6 3e6
";
    assert!(looks_nonlinear(deck_src));
    let deck = parse_nonlinear(deck_src).unwrap();
    assert_eq!(deck.sp_ports().len(), 1);
    assert!(deck.sp_spec().is_some());

    let res = deck.sp_sweep(NewtonOptions::default()).unwrap();
    assert_eq!(res.ports, 1);
    assert_eq!(res.points.len(), 3);

    let expected_freqs = [1e6, 2e6, 3e6];
    for (idx, &f_exp) in expected_freqs.iter().enumerate() {
        assert!((res.points[idx].frequency.into_base() - f_exp).abs() < 1e-6);
        let s11 = res.s(idx, 0, 0).unwrap();
        assert_c_close(
            s11,
            Complex64::new(1.0 / 3.0, 0.0),
            1e-12,
            &format!("S11@{f_exp}Hz"),
        );
    }

    // Export Touchstone via electra-ac's writer and parse back with electra-ac's reader.
    let ts_text = res
        .to_touchstone_string(FreqUnit::Hz, DataFormat::Ri)
        .unwrap();
    assert!(
        ts_text.contains("# HZ S RI R 50"),
        "expected Touchstone v1 header, got:\n{ts_text}"
    );
    let parsed_1p = Touchstone1P::parse(&ts_text).unwrap();
    assert_eq!(parsed_1p.points.len(), 3);
    assert!((parsed_1p.reference.into_base() - 50.0).abs() < 1e-12);
    for (idx, &(f, s11)) in parsed_1p.points.iter().enumerate() {
        assert!((f.into_base() - expected_freqs[idx]).abs() < 1e-6);
        assert_c_close(
            s11,
            res.s(idx, 0, 0).unwrap(),
            1e-12,
            "Touchstone1P round-trip",
        );
    }
    let parsed_np = TouchstoneNP::parse(&ts_text, 1).unwrap();
    assert_eq!(parsed_np.ports, 1);
    for (idx, (_, mat)) in parsed_np.points.iter().enumerate() {
        assert_c_close(
            mat[0],
            res.s(idx, 0, 0).unwrap(),
            1e-12,
            "TouchstoneNP(1P) round-trip",
        );
    }
}

#[test]
fn acceptance_2_and_3_two_port_resistive_divider_matches_analytic_abcd_and_round_trips() {
    // Series R1 = 50 Ohm followed by shunt R2 = 100 Ohm between 50 Ohm ports.
    let r1 = 50.0_f64;
    let r2 = 100.0_f64;
    let z0 = 50.0_f64;
    let deck_src = "\
Two-port resistive divider
V2 out 0 portnum 2 z0 50
R1 in out 50
R2 out 0 100
V1 in 0 portnum 1 z0 50
.sp lin 4 1e6 4e6
";
    // Note: V2 is declared before V1 to verify port ordering by `portnum`.
    let deck = parse_nonlinear(deck_src).unwrap();
    assert_eq!(deck.sp_ports().len(), 2);
    assert_eq!(deck.sp_ports()[0].port_number, 1);
    assert_eq!(deck.sp_ports()[1].port_number, 2);

    let res = deck.sp_sweep(NewtonOptions::default()).unwrap();
    assert_eq!(res.ports, 2);
    assert_eq!(res.points.len(), 4);

    // Analytic ABCD matrix of series R1 + shunt R2:
    //   [A B; C D] = [1 R1; 0 1] * [1 0; 1/R2 1] = [1 + R1/R2, R1; 1/R2, 1]
    let a = 1.0 + r1 / r2;
    let b = r1;
    let c = 1.0 / r2;
    let d = 1.0;
    let denom = a + b / z0 + c * z0 + d;
    let s11_exp = (a + b / z0 - c * z0 - d) / denom;
    let s12_exp = 2.0 * (a * d - b * c) / denom;
    let s21_exp = 2.0 / denom;
    let s22_exp = (-a + b / z0 - c * z0 + d) / denom;

    for idx in 0..res.points.len() {
        assert_c_close(
            res.s(idx, 0, 0).unwrap(),
            Complex64::new(s11_exp, 0.0),
            1e-12,
            "S11",
        );
        assert_c_close(
            res.s(idx, 0, 1).unwrap(),
            Complex64::new(s12_exp, 0.0),
            1e-12,
            "S12",
        );
        assert_c_close(
            res.s(idx, 1, 0).unwrap(),
            Complex64::new(s21_exp, 0.0),
            1e-12,
            "S21",
        );
        assert_c_close(
            res.s(idx, 1, 1).unwrap(),
            Complex64::new(s22_exp, 0.0),
            1e-12,
            "S22",
        );
    }

    // Export Touchstone v1 .s2p in RI and MA formats and round-trip through electra-ac.
    for fmt in [DataFormat::Ri, DataFormat::Ma] {
        let ts_text = res.to_touchstone_string(FreqUnit::MHz, fmt).unwrap();
        let parsed = Touchstone2P::parse(&ts_text).unwrap();
        assert!(parsed.is_passive(1e-12));
        assert!(parsed.max_reciprocity_error() < 1e-12);
        assert_eq!(parsed.points.len(), 4);
        for (idx, &(_, mat)) in parsed.points.iter().enumerate() {
            for (r, row) in mat.iter().enumerate() {
                for (c, &val) in row.iter().enumerate() {
                    assert_c_close(
                        val,
                        res.s(idx, r, c).unwrap(),
                        1e-10,
                        &format!("2P {fmt:?} S{}{}", r + 1, c + 1),
                    );
                }
            }
        }
    }
}

#[test]
fn two_port_lc_lowpass_filter_and_touchstone_nport_roundtrip() {
    // Series inductor L = 100 nH + shunt capacitor C = 40 pF between two 50 Ohm ports.
    // Also exercises key=value port syntax (`portnum=1 z0=50`), default z0=50 on port 2,
    // series inductor between two ports (must not cause DC voltage-source/inductor loop!),
    // and `.sp dec` sweep.
    let l = 100e-9_f64;
    let c = 40e-12_f64;
    let z0 = 50.0_f64;
    let deck_src = "\
LC low-pass filter
V1 in 0 portnum=1 z0=50
L1 in out 100n
C1 out 0 40p
V2 out 0 portnum=2
.sp dec 5 1e6 1e8
";
    let deck = parse_nonlinear(deck_src).unwrap();
    let res = deck.sp_sweep(NewtonOptions::default()).unwrap();
    assert!(res.points.len() >= 10);

    for (idx, pt) in res.points.iter().enumerate() {
        let w = TAU * pt.frequency.into_base();
        let zl = Complex64::new(0.0, w * l);
        let yc = Complex64::new(0.0, w * c);
        // ABCD of series Z_L followed by shunt Y_C:
        let a = Complex64::new(1.0, 0.0) + zl * yc;
        let b = zl;
        let c_abcd = yc;
        let d = Complex64::new(1.0, 0.0);
        let denom = a + b / z0 + c_abcd * z0 + d;
        let s11 = (a + b / z0 - c_abcd * z0 - d) / denom;
        let s21 = Complex64::new(2.0, 0.0) / denom;
        let s22 = (-a + b / z0 - c_abcd * z0 + d) / denom;
        assert_c_close(res.s(idx, 0, 0).unwrap(), s11, 1e-11, "LC S11");
        assert_c_close(res.s(idx, 1, 0).unwrap(), s21, 1e-11, "LC S21");
        assert_c_close(res.s(idx, 0, 1).unwrap(), s21, 1e-11, "LC S12");
        assert_c_close(res.s(idx, 1, 1).unwrap(), s22, 1e-11, "LC S22");
    }

    // Bidirectional check with #275 (`S` card Touchstone N-port):
    // Export `.s2p`, stamp it back via `S1`, re-run `.sp`, and verify identical S-matrix!
    let ts_text = res
        .to_touchstone_string(FreqUnit::Hz, DataFormat::Ri)
        .unwrap();
    let tmp_path =
        std::env::temp_dir().join(format!("electra_sp_roundtrip_{}.s2p", std::process::id()));
    std::fs::write(&tmp_path, &ts_text).unwrap();
    let stamped_src = format!(
        "Re-stamped S2P\nV1 in 0 portnum 1 z0 50\nS1 in 0 out 0 file=\"{}\" dc=fit\nV2 out 0 portnum 2 z0 50\n.sp dec 5 1e6 1e8\n",
        tmp_path.display()
    );
    let stamped_deck = parse_nonlinear(&stamped_src).unwrap();
    let stamped_res = stamped_deck.sp_sweep(NewtonOptions::default()).unwrap();
    let _ = std::fs::remove_file(&tmp_path);

    assert_eq!(stamped_res.points.len(), res.points.len());
    for idx in 0..res.points.len() {
        for r in 0..2 {
            for c_idx in 0..2 {
                assert_c_close(
                    stamped_res.s(idx, r, c_idx).unwrap(),
                    res.s(idx, r, c_idx).unwrap(),
                    1e-10,
                    "S-card round-trip",
                );
            }
        }
    }
}

#[test]
fn unequal_z0_direct_thru_and_three_port_splitter_export_touchstone_v2() {
    // 1. Direct thru between 50 Ohm and 75 Ohm ports (unequal Z0 -> Touchstone v2.0).
    let thru_src = "\
Mismatched thru
V1 a 0 portnum 1 z0 50
V2 a 0 portnum 2 z0 75
.sp lin 2 1e6 2e6
";
    let thru = parse_nonlinear(thru_src)
        .unwrap()
        .sp_sweep(NewtonOptions::default())
        .unwrap();
    assert!(thru.to_touchstone_2p().is_none());
    let s11_exp = (75.0_f64 - 50.0) / (75.0 + 50.0);
    let s22_exp = -s11_exp;
    let s21_exp = 2.0 * (50.0_f64 * 75.0).sqrt() / 125.0;
    assert_c_close(
        thru.s(0, 0, 0).unwrap(),
        Complex64::new(s11_exp, 0.0),
        1e-12,
        "thru S11",
    );
    assert_c_close(
        thru.s(0, 1, 1).unwrap(),
        Complex64::new(s22_exp, 0.0),
        1e-12,
        "thru S22",
    );
    assert_c_close(
        thru.s(0, 1, 0).unwrap(),
        Complex64::new(s21_exp, 0.0),
        1e-12,
        "thru S21",
    );
    assert_c_close(
        thru.s(0, 0, 1).unwrap(),
        Complex64::new(s21_exp, 0.0),
        1e-12,
        "thru S12",
    );

    let v2_text = thru
        .to_touchstone_string(FreqUnit::Hz, DataFormat::Ri)
        .unwrap();
    assert!(v2_text.contains("[Version] 2.0"));
    let parsed_thru = TouchstoneNP::parse(&v2_text, 2).unwrap();
    assert_eq!(parsed_thru.ports, 2);
    assert!((parsed_thru.references[0].into_base() - 50.0).abs() < 1e-12);
    assert!((parsed_thru.references[1].into_base() - 75.0).abs() < 1e-12);
    assert_c_close(
        parsed_thru.points[0].1[1],
        Complex64::new(s21_exp, 0.0),
        1e-12,
        "v2 S12",
    );

    // 2. Matched 3-port resistive Y-splitter: R = Z0 / 3 = 50/3 Ohm per leg => S_ii = 0, S_ij = 0.5.
    let r_leg = 50.0_f64 / 3.0;
    let split_src = format!(
        "Three-port resistive splitter\n\
         V1 p1 0 portnum 1 z0 50\n\
         V2 p2 0 portnum 2 z0 50\n\
         V3 p3 0 portnum 3 z0 50\n\
         R1 p1 star {r_leg:.17e}\n\
         R2 p2 star {r_leg:.17e}\n\
         R3 p3 star {r_leg:.17e}\n\
         .sp lin 2 1e6 5e6\n"
    );
    let split = parse_nonlinear(&split_src)
        .unwrap()
        .sp_sweep(NewtonOptions::default())
        .unwrap();
    assert_eq!(split.ports, 3);
    for i in 0..3 {
        for j in 0..3 {
            let exp = if i == j { 0.0 } else { 0.5 };
            assert_c_close(
                split.s(0, i, j).unwrap(),
                Complex64::new(exp, 0.0),
                1e-12,
                &format!("3P S{}{}", i + 1, j + 1),
            );
        }
    }
    let s3p_text = split
        .to_touchstone_string(FreqUnit::MHz, DataFormat::Ri)
        .unwrap();
    let parsed_3p = TouchstoneNP::parse(&s3p_text, 3).unwrap();
    assert_eq!(parsed_3p.ports, 3);
    assert!(parsed_3p.is_passive(1e-12));
    assert!(parsed_3p.max_reciprocity_error() < 1e-12);
}

#[test]
fn floating_port_open_short_and_validation_edge_cases() {
    // Floating differential 100 Ohm port into 200 Ohm load -> S11 = 1/3.
    let diff = parse_nonlinear(
        "Floating port\n\
         V1 p m portnum 1 z0 100\n\
         Rload p m 200\n\
         Rref m 0 10k\n\
         .sp lin 1 1e6 1e6\n",
    )
    .unwrap()
    .sp_sweep(NewtonOptions::default())
    .unwrap();
    assert_c_close(
        diff.s(0, 0, 0).unwrap(),
        Complex64::new(1.0 / 3.0, 0.0),
        1e-12,
        "diff S11",
    );

    // Open circuit (no load on node a) -> S11 = +1.
    let open = parse_nonlinear("V1 a 0 portnum 1 z0 50\n.sp lin 1 1e6 1e6\n")
        .unwrap()
        .sp_sweep(NewtonOptions::default())
        .unwrap();
    assert_c_close(
        open.s(0, 0, 0).unwrap(),
        Complex64::new(1.0, 0.0),
        1e-12,
        "open S11",
    );

    // Shorted load (1e-9 Ohm) -> S11 = -1.
    let short = parse_nonlinear("V1 a 0 portnum 1 z0 50\nR1 a 0 1e-9\n.sp lin 1 1e6 1e6\n")
        .unwrap()
        .sp_sweep(NewtonOptions::default())
        .unwrap();
    assert_c_close(
        short.s(0, 0, 0).unwrap(),
        Complex64::new(-1.0, 0.0),
        1e-9,
        "short S11",
    );

    // Invalid decks must fail closed.
    for bad in [
        // Duplicate portnum
        "V1 a 0 portnum 1 z0 50\nV2 b 0 portnum 1 z0 50\nR1 a b 50\n.sp lin 2 1e6 2e6\n",
        // Non-contiguous portnum (gap at 2)
        "V1 a 0 portnum 1 z0 50\nV2 b 0 portnum 3 z0 50\nR1 a b 50\n.sp lin 2 1e6 2e6\n",
        // portnum 0
        "V1 a 0 portnum 0 z0 50\nR1 a 0 50\n.sp lin 2 1e6 2e6\n",
        // z0 <= 0
        "V1 a 0 portnum 1 z0 0\nR1 a 0 50\n.sp lin 2 1e6 2e6\n",
        "V1 a 0 portnum 1 z0 -50\nR1 a 0 50\n.sp lin 2 1e6 2e6\n",
        // z0 without portnum
        "V1 a 0 z0 50\nR1 a 0 50\n.sp lin 2 1e6 2e6\n",
        // portnum on current source
        "I1 a 0 portnum 1 z0 50\nR1 a 0 50\n.sp lin 2 1e6 2e6\n",
    ] {
        assert!(
            parse_nonlinear(bad).is_err(),
            "expected parse error for invalid deck:\n{bad}"
        );
    }

    // `.sp` with zero RF ports fails cleanly at solve time.
    let no_ports = parse_nonlinear("V1 a 0 1\nR1 a 0 50\n.sp lin 2 1e6 2e6\n").unwrap();
    assert!(no_ports.sp_sweep(NewtonOptions::default()).is_err());
}

#[test]
fn cli_sp_mode_writes_valid_touchstone_stdout() {
    let tmp = std::env::temp_dir().join(format!("electra_sp_cli_{}.cir", std::process::id()));
    std::fs::write(
        &tmp,
        "V1 a 0 portnum 1 z0 50\nR1 a 0 100\n.sp lin 3 1e6 3e6\n",
    )
    .unwrap();
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_electra"))
        .args(["sp", tmp.to_str().unwrap()])
        .output()
        .unwrap();
    let _ = std::fs::remove_file(&tmp);
    assert!(
        out.status.success(),
        "electra sp failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    let parsed = Touchstone1P::parse(&stdout).unwrap();
    assert_eq!(parsed.points.len(), 3);
    assert_c_close(
        parsed.points[0].1,
        Complex64::new(1.0 / 3.0, 0.0),
        1e-12,
        "CLI S11",
    );
}

#[test]
fn parameterized_z0_spaced_eq_and_linear_parser_fail_closed() {
    // `.param` + braced expression for `z0` and spaced `=` syntax (`portnum = 1 z0 = {zref}`).
    let deck = "\
Parameterized port impedance
.param zbase=25
V1 a 0 portnum = 1 z0 = {zbase * 3}
R1 a 0 150
.sp lin 2 1e6 2e6
";
    let res = parse_nonlinear(deck)
        .unwrap()
        .sp_sweep(NewtonOptions::default())
        .unwrap();
    // Z0 = 75 Ohm, Rload = 150 Ohm => S11 = (150 - 75) / (150 + 75) = 1/3.
    assert!((res.references[0].into_base() - 75.0).abs() < 1e-12);
    assert_c_close(
        res.s(0, 0, 0).unwrap(),
        Complex64::new(1.0 / 3.0, 0.0),
        1e-12,
        "param z0 S11",
    );

    // Linear `parse()` must fail closed on RF port sources instead of silently dropping z0.
    let err = electra_circuit::parse("V1 a 0 DC 5 portnum 1 z0 50\nR1 a 0 50\n").unwrap_err();
    assert!(
        err.message.contains("portnum") || err.message.contains("parse_nonlinear"),
        "expected linear parse to reject RF port source, got: {err}"
    );
}

#[test]
fn active_biased_common_emitter_bjt_rf_amplifier_matches_analytic_hybrid_pi_sp() {
    // Biased common-emitter NPN stage with large coupling caps (short at 10 MHz, open at DC)
    // and simple Gummel-Poon model (BF=100, IS=1e-14, VAF=inf, no parasitics) so the
    // small-signal hybrid-pi Y-matrix is exact:
    //   y11 = 1/R_B + 1/r_pi,  y12 = 0,  y21 = g_m,  y22 = 1/R_C
    // where g_m = I_C / V_T and r_pi = BF / g_m.
    let deck_src = "\
Active CE BJT RF amplifier
Vcc vcc 0 10
Rb vcc b 470k
Rc vcc c 1k
Q1 c b 0 npn
.model npn NPN(IS=1e-14 BF=100)
Cin in b 100u
Cout c out 100u
V1 in 0 portnum 1 z0 50
V2 out 0 portnum 2 z0 50
.sp lin 1 10e6 10e6
";
    let deck = parse_nonlinear(deck_src).unwrap();
    let op = deck.operating_point(NewtonOptions::default()).unwrap();
    let v_c = op
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "c")
        .unwrap()
        .1
        .into_base();
    let i_c = (10.0 - v_c) / 1000.0;
    assert!(i_c > 1e-3 && i_c < 5e-3, "unexpected bias Ic = {i_c}");

    // Thermal voltage at default SPICE temperature 27 C = 300.15 K.
    let vt = 1.380649e-23 * 300.15 / 1.602176634e-19;
    let gm = i_c / vt;
    let r_pi = 100.0 / gm;
    let z0 = 50.0_f64;
    let y11 = 1.0 / 470e3 + 1.0 / r_pi;
    let y21 = gm;
    let y22 = 1.0 / 1e3;
    // Standard Y -> S conversion for unilateral (y12 = 0) 2-port with common z0:
    let d1 = 1.0 + y11 * z0;
    let d2 = 1.0 + y22 * z0;
    let s11_exp = (1.0 - y11 * z0) / d1;
    let s22_exp = (1.0 - y22 * z0) / d2;
    let s21_exp = -2.0 * y21 * z0 / (d1 * d2);

    let res = deck.sp_sweep(NewtonOptions::default()).unwrap();
    // Active stage must exhibit |S21| > 1 (forward gain) and near-zero reverse isolation S12.
    assert!(res.s(0, 1, 0).unwrap().norm() > 1.0);
    assert_c_close(
        res.s(0, 0, 0).unwrap(),
        Complex64::new(s11_exp, 0.0),
        1e-3,
        "CE S11",
    );
    assert_c_close(
        res.s(0, 0, 1).unwrap(),
        Complex64::new(0.0, 0.0),
        1e-6,
        "CE S12",
    );
    assert_c_close(
        res.s(0, 1, 0).unwrap(),
        Complex64::new(s21_exp, 0.0),
        1e-2,
        "CE S21",
    );
    assert_c_close(
        res.s(0, 1, 1).unwrap(),
        Complex64::new(s22_exp, 0.0),
        1e-3,
        "CE S22",
    );
}
