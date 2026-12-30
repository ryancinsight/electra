//! Integration tests for `.control` / `.endc` scripting in `electra-circuit` (#397, Increment 1).
use electra_circuit::{
    ControlCommand, ControlError, ControlScript, PrintedData, parse, run_control,
};
use std::f64::consts::TAU;

#[test]
fn acceptance_1_divider_op_and_print_v_out() {
    let deck = "\
Resistive divider
V1 in 0 9
R1 in out 2k
R2 out 0 1k
.control
op
print v(out)
.endc
.end
";
    // Linear deck parser accepts the script and exposes parsed commands.
    let circuit = parse(deck).unwrap();
    assert_eq!(circuit.control_commands().len(), 2);
    assert_eq!(circuit.control_commands()[0], ControlCommand::Op);

    // Script runner executes end-to-end through the library.
    let report = run_control(deck).unwrap();
    assert_eq!(report.op_results.len(), 1);
    assert_eq!(report.output, vec!["v(out) = 3.000000e+00"]);
    assert_eq!(report.prints.len(), 1);
    assert_eq!(report.prints[0].expression, "v(out)");
    match report.prints[0].data {
        PrintedData::Scalar(v) => assert!((v - 3.0).abs() < 1e-12, "got {v}"),
        ref other => panic!("expected scalar, got {other:?}"),
    }
}

#[test]
fn acceptance_2_alter_and_alterparam_re_solve_operating_points() {
    // 1. Device `alter` across multiple ngspice forms (positional, @dev[param]=val, voltage source).
    let deck = "\
Divider alter test
V1 in 0 9
R1 in out 2k
R2 out 0 1k
.control
echo initial run
op
print v(out) v(in, out) i(v1)
alter R2 2k
op
print v(out)
alter @R2[resistance] = 6k
op
print v(out)
alter V1 dc = 12
op
print v(out)
.endc
";
    let report = run_control(deck).unwrap();
    assert_eq!(report.op_results.len(), 4);
    assert_eq!(report.output[0], "initial run");
    assert_eq!(report.output[1], "v(out) = 3.000000e+00");
    assert_eq!(report.output[2], "v(in, out) = 6.000000e+00");
    // Current through V1 leaves + terminal -> negative passive branch current = -9V / 3k = -3 mA.
    assert_eq!(report.output[3], "i(v1) = -3.000000e-03");
    // After R2 = 2k: 9 * 2k / (2k + 2k) = 4.5 V.
    assert_eq!(report.output[4], "v(out) = 4.500000e+00");
    // After R2 = 6k: 9 * 6k / (2k + 6k) = 6.75 V.
    assert_eq!(report.output[5], "v(out) = 6.750000e+00");
    // After V1 = 12 V, R2 = 6k: 12 * 6k / (2k + 6k) = 9.0 V.
    assert_eq!(report.output[6], "v(out) = 9.000000e+00");

    // 2. Parameter `alterparam` updates braced expressions across re-elaboration.
    let param_deck = "\
Parameterized divider
.param rload=1k
V1 in 0 9
R1 in out 2k
R2 out 0 {rload}
.control
op
print v(out)
alterparam rload = 4k
echo rload is now $rload
op
print v(out) v(out) / v(in)
.endc
";
    let rep = run_control(param_deck).unwrap();
    assert_eq!(rep.op_results.len(), 2);
    assert_eq!(rep.output[0], "v(out) = 3.000000e+00");
    assert_eq!(rep.output[1], "rload is now 4.000000e+03");
    // 9 * 4k / (2k + 4k) = 6.0 V, ratio = 2/3.
    assert_eq!(rep.output[2], "v(out) = 6.000000e+00");
    match rep.prints[2].data {
        PrintedData::Scalar(ratio) => assert!((ratio - 2.0 / 3.0).abs() < 1e-12),
        ref other => panic!("expected scalar ratio, got {other:?}"),
    }
}

#[test]
fn acceptance_3_unsupported_control_verbs_fail_by_name() {
    for verb in ["foreach", "while", "if", "let", "bogusverb"] {
        let deck =
            format!("V1 in 0 9\nR1 in out 2k\nR2 out 0 1k\n.control\nop\n{verb} x 1 2\n.endc\n");
        // Fails in linear `parse()` naming the verb.
        let err_parse = parse(&deck).unwrap_err();
        assert!(
            err_parse.message.contains(verb),
            "parse() error should name '{verb}', got: {err_parse}"
        );
        // Fails in `ControlScript::parse()` naming the verb.
        let err_script = ControlScript::parse(&deck).unwrap_err();
        assert!(
            err_script.message.contains(verb),
            "ControlScript::parse() error should name '{verb}', got: {err_script}"
        );
    }
}

#[test]
fn dc_ac_tran_meas_print_expressions_and_quit_work_end_to_end() {
    // 1. DC sweep + print vector
    let dc_deck = "\
DC sweep test
V1 in 0 0
R1 in out 1k
R2 out 0 1k
.control
dc V1 0 4 1
print v(out) v(in) - v(out)
.endc
";
    let dc_rep = run_control(dc_deck).unwrap();
    assert_eq!(dc_rep.dc_results.len(), 1);
    assert_eq!(dc_rep.dc_results[0].1.len(), 5);
    match &dc_rep.prints[0].data {
        PrintedData::RealVector(pts) => {
            assert_eq!(pts.len(), 5);
            for (k, &(vin, vout)) in pts.iter().enumerate() {
                assert!((vin - k as f64).abs() < 1e-12);
                assert!((vout - 0.5 * k as f64).abs() < 1e-12);
            }
        }
        other => panic!("expected RealVector, got {other:?}"),
    }

    // 2. AC sweep on RC low-pass filter + vm/vdb/alter C1 + re-solve
    let ac_deck = "\
RC lowpass
V1 in 0 DC 0 AC 1
R1 in out 1k
C1 out 0 1u
.control
ac lin 2 100 1000
print vm(out) v(out)
alter C1 100n
ac lin 1 1000 1000
print vm(out)
.endc
";
    let ac_rep = run_control(ac_deck).unwrap();
    assert_eq!(ac_rep.ac_results.len(), 2);
    let expected_mag = |f: f64, c: f64| 1.0 / (1.0 + (TAU * f * 1e3 * c).powi(2)).sqrt();
    match &ac_rep.prints[0].data {
        PrintedData::ComplexVector(pts) => {
            assert_eq!(pts.len(), 2);
            assert!((pts[0].1.re - expected_mag(100.0, 1e-6)).abs() < 1e-9);
            assert!((pts[1].1.re - expected_mag(1000.0, 1e-6)).abs() < 1e-9);
        }
        other => panic!("expected ComplexVector, got {other:?}"),
    }
    match &ac_rep.prints[2].data {
        PrintedData::ComplexVector(pts) => {
            assert_eq!(pts.len(), 1);
            assert!((pts[0].1.re - expected_mag(1000.0, 100e-9)).abs() < 1e-9);
        }
        other => panic!("expected ComplexVector, got {other:?}"),
    }

    // 3. Transient + meas + quit (echo after quit must not run)
    let tran_deck = "\
RC step
V1 in 0 PULSE(0 5 0 1u 1u 10m 20m)
R1 in out 1k
C1 out 0 1u
.control
tran 50u 5m
meas tran vmax MAX V(out)
echo \"after meas\"
quit
echo must not appear
.endc
";
    let tran_rep = run_control(tran_deck).unwrap();
    assert_eq!(tran_rep.tran_results.len(), 1);
    assert_eq!(tran_rep.measures.len(), 1);
    assert!(tran_rep.output.iter().any(|l| l == "after meas"));
    assert!(
        !tran_rep
            .output
            .iter()
            .any(|l| l.contains("must not appear"))
    );
}

#[test]
fn nonlinear_diode_alter_and_option_temp_re_solve() {
    let deck = "\
Diode bias control script
V1 in 0 5
R1 in a 1k
D1 a 0 dmod
.model dmod D(IS=1e-14 N=1)
.control
op
print v(a)
alter V1 10
op
print v(a)
option temp=85
op
print v(a)
.endc
";
    let rep = run_control(deck).unwrap();
    assert_eq!(rep.prints.len(), 3);
    let v_5v = match rep.prints[0].data {
        PrintedData::Scalar(v) => v,
        _ => panic!("expected scalar"),
    };
    let v_10v = match rep.prints[1].data {
        PrintedData::Scalar(v) => v,
        _ => panic!("expected scalar"),
    };
    let v_hot = match rep.prints[2].data {
        PrintedData::Scalar(v) => v,
        _ => panic!("expected scalar"),
    };
    // Increasing V1 from 5V to 10V increases diode current and raises forward drop slightly.
    assert!(v_10v > v_5v && (0.55..0.85).contains(&v_5v));
    // Heating silicon diode from 27C to 85C decreases forward drop (~ -2 mV/K -> ~ -116 mV).
    assert!(
        v_hot < v_10v - 0.05,
        "v_hot={v_hot} should be < v_10v={v_10v}"
    );
}

#[test]
fn runtime_error_paths_and_cli_control_mode() {
    // Print before any analysis fails cleanly.
    let err = run_control("V1 a 0 5\nR1 a 0 1k\n.control\nprint v(a)\n.endc\n").unwrap_err();
    assert!(matches!(err, ControlError::Runtime(_)));

    // Unknown node in print fails naming node.
    let err =
        run_control("V1 a 0 5\nR1 a 0 1k\n.control\nop\nprint v(missing)\n.endc\n").unwrap_err();
    assert!(err.to_string().contains("missing"));

    // Unknown device in alter fails naming device.
    let err = run_control("V1 a 0 5\nR1 a 0 1k\n.control\nalter R99 2k\n.endc\n").unwrap_err();
    assert!(err.to_string().contains("R99"));

    // Non-positive resistance in alter fails cleanly.
    let err = run_control("V1 a 0 5\nR1 a 0 1k\n.control\nalter R1 -10\n.endc\n").unwrap_err();
    assert!(matches!(err, ControlError::Runtime(_)));

    // Unknown parameter in alterparam fails naming parameter.
    let err =
        run_control("V1 a 0 5\nR1 a 0 1k\n.control\nalterparam nope = 2k\n.endc\n").unwrap_err();
    assert!(err.to_string().contains("nope"));

    // Unterminated .control fails at parse.
    assert!(ControlScript::parse("V1 a 0 5\nR1 a 0 1k\n.control\nop\n").is_err());

    // CLI `electra control FILE` emits stdout cleanly.
    let tmp = std::env::temp_dir().join(format!("electra_ctrl_cli_{}.cir", std::process::id()));
    std::fs::write(
        &tmp,
        "V1 in 0 9\nR1 in out 2k\nR2 out 0 1k\n.control\nop\nprint v(out)\n.endc\n",
    )
    .unwrap();
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_electra"))
        .args(["control", tmp.to_str().unwrap()])
        .output()
        .unwrap();
    let _ = std::fs::remove_file(&tmp);
    assert!(
        out.status.success(),
        "electra control failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert_eq!(stdout.trim(), "v(out) = 3.000000e+00");
}

#[test]
fn alter_canonical_alias_dedup_preserves_waveforms_and_supports_braced_expressions() {
    // BUG-1: Mixing parameter aliases (`resistance` vs positional) must update the same slot.
    let alias_deck = "\
V1 in 0 9
R1 in out 2k
R2 out 0 1k
.control
alter R2 resistance 2k
alter R2 4k
alter R2 resistance 1k
op
print v(out)
.endc
";
    let rep = run_control(alias_deck).unwrap();
    match rep.prints[0].data {
        PrintedData::Scalar(v) => assert!((v - 3.0).abs() < 1e-12, "got {v}, expected 3.0"),
        ref other => panic!("expected scalar, got {other:?}"),
    }

    // BUG-2: `alter V1 dc = X` must preserve transient PULSE waveform (not strip it).
    let wf_deck = "\
V1 in 0 DC 0 PULSE(0 5 0 1u 1u 50u 100u)
R1 in out 1k
C1 out 0 1n
.control
alter V1 dc = 2
op
print v(out)
tran 1u 40u
meas tran peak MAX V(out)
.endc
";
    let wf_rep = run_control(wf_deck).unwrap();
    match wf_rep.prints[0].data {
        PrintedData::Scalar(v) => assert!((v - 2.0).abs() < 1e-12, "DC op got {v}"),
        ref other => panic!("expected scalar, got {other:?}"),
    }
    match wf_rep.measures[0].value {
        electra_circuit::MeasureValue::Voltage(v) => {
            assert!(
                v.into_base() > 4.5,
                "PULSE waveform was stripped by alter V1 dc: peak = {}",
                v.into_base()
            );
        }
        other => panic!("expected voltage measure, got {other:?}"),
    }

    // BUG-5a/5c: `alterparam` with spaced `{expr}` and `dc` with `{param}` bounds.
    let param_dc_deck = "\
.param vmax=2
V1 in 0 0
R1 in out 1k
R2 out 0 1k
.control
alterparam vmax = {2 + 2}
dc V1 0 {vmax} 1
print all
.endc
";
    let dc_rep = run_control(param_dc_deck).unwrap();
    assert_eq!(dc_rep.dc_results[0].1.len(), 5);
    // BUG-7d: `print all` on `dc` must include both node voltages and branch currents `i(...)`.
    assert!(
        dc_rep.prints.iter().any(|p| p.expression.starts_with("v(")),
        "expected voltages in dc print all"
    );
    assert!(
        dc_rep.prints.iter().any(|p| p.expression.starts_with("i(")),
        "expected branch currents in dc print all"
    );

    // BUG-5b: malformed `alter` with extra/misplaced `=` must fail at parse.
    for bad in [
        "V1 a 0 5\nR1 a 0 1k\n.control\nalter = R1 = = 2k =\n.endc\n",
        "V1 a 0 5\nR1 a 0 1k\n.control\nalter R1 = resistance 2k\n.endc\n",
        "V1 a 0 5\nR1 a 0 1k\n.control\nalter R1 {1k + 2k\n.endc\n",
        "V1 a 0 5\nR1 a 0 1k\n.control\nalterparam = 2k\n.endc\n",
    ] {
        assert!(
            ControlScript::parse(bad).is_err(),
            "expected parse error for malformed alter/alterparam:\n{bad}"
        );
    }
}

#[test]
fn sp_in_control_script_ac_currents_precedence_and_option_reset() {
    // BUG-4: `sp` command inside `.control` + `print s(1,1)` + `alter` + re-run `sp`.
    let sp_ctrl = "\
V1 a 0 portnum 1 z0 50
R1 a 0 100
.control
sp lin 2 1e6 2e6
print s(1,1) sm(1,1)
alter R1 50
sp lin 1 1e6 1e6
print all
.endc
";
    let sp_rep = run_control(sp_ctrl).unwrap();
    assert_eq!(sp_rep.sp_results.len(), 2);
    match &sp_rep.prints[0].data {
        PrintedData::ComplexVector(pts) => {
            assert_eq!(pts.len(), 2);
            assert!((pts[0].1.re - 1.0 / 3.0).abs() < 1e-12);
        }
        other => panic!("expected ComplexVector, got {other:?}"),
    }
    match &sp_rep.prints[2].data {
        PrintedData::ComplexVector(pts) => {
            assert_eq!(pts.len(), 1);
            assert!(
                pts[0].1.norm() < 1e-12,
                "matched 50 Ohm load must give S11=0"
            );
        }
        other => panic!("expected ComplexVector, got {other:?}"),
    }

    // BUG-7a/7b/7c/7e: `-2^2 = -4`, `2^-3 = 0.125`, `log10(-10)` complex, AC `i(v1)`/`im(r1)`,
    // and `echo` with multiple quoted segments.
    let expr_deck = "\
V1 in 0 DC 4 AC 1
R1 in out 1k
R2 out 0 1k
.control
echo \"a\" \"b\"
op
print -2^2 2^-3 (-2)^2
ac lin 1 1e3 1e3
print i(v1) im(r1) log10(-10)
.endc
";
    let rep = run_control(expr_deck).unwrap();
    assert_eq!(rep.output[0], "\"a\" \"b\"");
    match rep.prints[0].data {
        PrintedData::Scalar(v) => assert!((v - (-4.0)).abs() < 1e-12, "-2^2 got {v}"),
        ref other => panic!("expected scalar, got {other:?}"),
    }
    match rep.prints[1].data {
        PrintedData::Scalar(v) => assert!((v - 0.125).abs() < 1e-12, "2^-3 got {v}"),
        ref other => panic!("expected scalar, got {other:?}"),
    }
    match rep.prints[2].data {
        PrintedData::Scalar(v) => assert!((v - 4.0).abs() < 1e-12, "(-2)^2 got {v}"),
        ref other => panic!("expected scalar, got {other:?}"),
    }
    // AC branch current: V1=1V across R1+R2=2k -> I(V1) = -0.5 mA, |I(R1)| = 0.5 mA.
    match &rep.prints[3].data {
        PrintedData::ComplexVector(pts) => {
            assert!(
                (pts[0].1.re - (-5e-4)).abs() < 1e-12,
                "AC i(v1) = {:?}",
                pts[0].1
            );
        }
        other => panic!("expected ComplexVector, got {other:?}"),
    }
    match &rep.prints[4].data {
        PrintedData::ComplexVector(pts) => {
            assert!(
                (pts[0].1.re - 5e-4).abs() < 1e-12,
                "AC im(r1) = {:?}",
                pts[0].1
            );
        }
        other => panic!("expected ComplexVector, got {other:?}"),
    }
    match &rep.prints[5].data {
        PrintedData::ComplexVector(pts) => {
            assert!((pts[0].1.re - 1.0).abs() < 1e-12);
            assert!(
                (pts[0].1.im - std::f64::consts::PI / std::f64::consts::LN_10).abs() < 1e-12,
                "log10(-10) = {:?}",
                pts[0].1
            );
        }
        other => panic!("expected ComplexVector, got {other:?}"),
    }

    // BUG-3: `option itl1=100` (which equals NewtonOptions::default().max_iterations) must
    // override a deck's `.options itl1=1` (which would otherwise fail diode convergence!).
    let opt_reset_deck = "\
V1 in 0 5
R1 in a 1k
D1 a 0 dmod
.model dmod D(IS=1e-14 N=1)
.options itl1=1
.control
option itl1=100
op
print v(a)
.endc
";
    let opt_rep = run_control(opt_reset_deck).unwrap();
    assert_eq!(opt_rep.op_results.len(), 1);
}
