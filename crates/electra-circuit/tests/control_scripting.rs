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
