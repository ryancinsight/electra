//! Integration tests for `.meas tran` parsing and evaluation across linear and nonlinear solvers.
use electra_circuit::nonlinear::{NewtonOptions, NonlinearCircuit, TransientAccuracy};
use electra_circuit::semiconductor::{DiodeModel, JunctionDiode, ThermodynamicTemperature};
use electra_circuit::{
    CrossingEdge, CrossingSpec, Dimensionless, ElectricCurrent, ElectricPotential, MeasureError,
    MeasureValue, Time, TranMeasure, TranSignal, parse, parse_nonlinear,
};

#[test]
fn rc_half_crossing_matches_ln2_tau_on_linear_and_nonlinear_solvers() {
    let deck = "\
* RC step half-crossing
V1 in 0 PULSE(0 1 0 1p 1p 10n 20n)
R1 in out 1k
C1 out 0 1p
.tran 10p 5n
.meas tran t_half when V(out)=0.5 rise=1
.meas tran v_max max V(out)
.meas tran v_min min V(out)
.meas tran i_start min I(V1)
.end
";
    let want = 2_f64.ln() * 1e-9;

    // 1. Linear SDIRK path.
    let circuit = parse(deck).unwrap();
    assert_eq!(circuit.tran_measures().len(), 4);
    let lin_run = circuit.transient().unwrap();
    let lin_meas = lin_run.measure_all(circuit.tran_measures()).unwrap();
    let MeasureValue::Time(t_half_lin) = lin_meas[0].value else {
        panic!("expected Time, got {:?}", lin_meas[0]);
    };
    let rel_lin = (t_half_lin.into_base() - want).abs() / want;
    assert!(
        rel_lin < 5e-3,
        "linear t_half={} want={want} rel={rel_lin}",
        t_half_lin.into_base()
    );
    let MeasureValue::Voltage(v_max) = lin_meas[1].value else {
        panic!("expected Voltage");
    };
    assert!(v_max.into_base() > 0.99 && v_max.into_base() <= 1.0 + 1e-6);
    let MeasureValue::Current(i_start) = lin_meas[3].value else {
        panic!("expected Current");
    };
    // Current enters V1's negative terminal and leaves its positive terminal (<= -0.99 mA).
    assert!(i_start.into_base() < -0.99e-3, "i_start={i_start:?}");

    // 2. Nonlinear TR-BDF2 path with a reverse-biased diode (leaving RC step intact).
    let deck_nl = format!(
        "{}\nD1 0 out DM\n.model DM D(IS=1e-16 N=1)\n",
        deck.trim_end_matches(".end\n")
    );
    let nl = parse_nonlinear(&deck_nl).unwrap();
    assert_eq!(nl.tran_measures().len(), 4);
    let nl_run = nl
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .unwrap();
    let MeasureValue::Time(t_half_nl) = nl_run.measure(&nl.tran_measures()[0]).unwrap() else {
        panic!("expected Time");
    };
    let rel_nl = (t_half_nl.into_base() - want).abs() / want;
    assert!(
        rel_nl < 1e-2,
        "nonlinear t_half={} want={want} rel={rel_nl}",
        t_half_nl.into_base()
    );

    // 3. Direct library API check.
    let net = NonlinearCircuit::new(parse(deck).unwrap());
    let direct_run = net.transient(NewtonOptions::default()).unwrap();
    let spec = TranMeasure::when(
        "half_lib",
        CrossingSpec::voltage(
            TranSignal::Voltage("out".into()),
            ElectricPotential::from_base(0.5),
            CrossingEdge::Rise(1),
            None,
        ),
    );
    let MeasureValue::Time(t_lib) = direct_run.measure(&spec).unwrap() else {
        panic!("expected Time");
    };
    assert!((t_lib.into_base() - want).abs() / want < 1e-2);
    // Keep unused imports check clean.
    let _ = DiodeModel::new(
        JunctionDiode::new(
            ElectricCurrent::from_base(1e-14),
            Dimensionless::from_base(1.),
            ThermodynamicTemperature::from_base(300.15),
        )
        .unwrap(),
    );
}

#[test]
fn trig_targ_windowed_stats_and_differential_signals() {
    let deck = "\
V1 in 0 SIN(1 2 1k)
R1 in mid 1k
R2 mid 0 1k
.tran 5u 2.5m
.meas tran period trig V(in) val=1 rise=1 targ V(in) val=1 rise=2
.meas tran v_avg avg V(mid) from=0 to=1m
.meas tran v_rms rms V(mid) from=0 to=1m
.meas tran v_pp pp V(in, mid) from=0 to=1m
.meas tran i_last when I(V1)=-0.5m rise=last
.end
";
    let circuit = parse(deck).unwrap();
    let run = circuit.transient().unwrap();
    let res = run.measure_all(circuit.tran_measures()).unwrap();
    let get = |name: &str| {
        res.iter()
            .find(|m| m.name == name)
            .unwrap_or_else(|| panic!("missing {name}"))
            .value
            .into_base()
    };
    // One cycle of 1 kHz sine = 1 ms.
    assert!(
        (get("period") - 1e-3).abs() < 1e-5,
        "period={}",
        get("period")
    );
    // mid = 0.5 + 1.0 * sin(2π * 1k * t): avg = 0.5 V, rms = sqrt(0.5^2 + 0.5) = sqrt(0.75) V.
    assert!((get("v_avg") - 0.5).abs() < 1e-3, "v_avg={}", get("v_avg"));
    assert!(
        (get("v_rms") - 0.75_f64.sqrt()).abs() < 1e-3,
        "v_rms={}",
        get("v_rms")
    );
    // V(in, mid) = V(mid), peak-to-peak = 2.0 V.
    assert!((get("v_pp") - 2.0).abs() < 5e-3, "v_pp={}", get("v_pp"));
    // I(V1) = -(0.5 + sin(w*t)) / 1k crosses -0.5 mA rising at 1.5 ms.
    assert!(
        (get("i_last") - 1.5e-3).abs() < 1e-5,
        "i_last={}",
        get("i_last")
    );
}

#[test]
fn missing_signals_no_crossings_and_bad_syntax_fail_loudly() {
    let deck = "V1 in 0 PULSE(0 1 0 1n 1n 1u 2u)\nR1 in 0 1k\n.tran 10n 500n\n.end\n";
    let run = parse(deck).unwrap().transient().unwrap();

    let missing = TranMeasure::max(
        "bad_sig",
        TranSignal::Voltage("nope".into()),
        None,
        Some(Time::from_base(100e-9)),
    );
    let err = run.measure(&missing).unwrap_err();
    assert!(matches!(err, MeasureError::MissingSignal { ref measure, .. } if measure == "bad_sig"));
    assert!(err.to_string().contains("bad_sig"));

    let never = TranMeasure::when(
        "never_hits",
        CrossingSpec::voltage(
            TranSignal::Voltage("in".into()),
            ElectricPotential::from_base(5.0),
            CrossingEdge::Rise(1),
            None,
        ),
    );
    let err = run.measure(&never).unwrap_err();
    assert!(matches!(err, MeasureError::NoCrossing { ref measure, .. } if measure == "never_hits"));
    assert!(err.to_string().contains("never_hits"));

    let empty = TranMeasure::avg(
        "inv_win",
        TranSignal::Voltage("in".into()),
        Some(Time::from_base(200e-9)),
        Some(Time::from_base(100e-9)),
    );
    assert!(matches!(
        run.measure(&empty),
        Err(MeasureError::EmptyWindow { .. })
    ));

    assert!(parse("V1 in 0 1\nR1 in 0 1k\n.tran 1u 10u\n.meas ac m1 max V(in)\n").is_err());
    assert!(
        parse("V1 in 0 1\nR1 in 0 1k\n.tran 1u 10u\n.meas tran dup max V(in)\n.meas tran DUP min V(in)\n")
            .is_err()
    );
}

#[test]
fn linear_measurements_bind_root_parameters_after_collecting_declarations() {
    let deck = "\
V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)
R1 in 0 1k
.tran 100n 5u
.meas tran half when v(in) = {vth} rise=1 td={start}
.control
measure tran top max v(in) from={start} to={stop / 2}
.endc
.param vth=2.5V start=0s stop=5us
.end
";
    let circuit = parse(deck).unwrap();
    let run = circuit.transient().unwrap();
    let results = run.measure_all(circuit.tran_measures()).unwrap();
    assert_eq!(results.len(), 2);
    assert!((results[0].value.into_base() - 0.5e-6).abs() < 1e-12);
    assert!((results[1].value.into_base() - 5.0).abs() < 1e-10);
    for bad in ["{stop}", "{missing}"] {
        let err = parse(&deck.replace("{vth}", bad)).unwrap_err();
        assert_eq!(err.line, 4, "{err}");
    }
}

#[test]
fn both_readers_check_measurement_units_at_each_position() {
    let deck = |clause: &str| {
        format!("V1 in 0 1\nR1 in 0 1k\n.tran 1u 20u\n.meas tran m {clause}\n.end\n")
    };
    for clause in [
        "when v(in)=2s",
        "when v(in, 0) val=1mA",
        "when i(V1)=-2mV",
        "when v(in)=2V td=1V",
        "trig v(in) val=2A targ i(V1) val=1mA",
        "trig v(in) val=2V targ i(V1) val=1s",
        "avg v(in) from=1V",
        "rms i(V1) to=2A",
    ] {
        let text = deck(clause);
        assert!(parse(&text).is_err(), "linear accepted {clause}");
        assert!(
            parse_nonlinear(&text).is_err(),
            "nonlinear accepted {clause}"
        );
    }
    for clause in [
        "when v(in, 0)=2mV td=1us",
        "trig v(in) val=2V targ i(V1) val=-1mA",
        "avg i(V1) from=1u to=2us",
    ] {
        let text = deck(clause);
        parse(&text).unwrap();
        parse_nonlinear(&text).unwrap();
    }
}

#[test]
fn tran_command_prints_typed_results_and_reports_failed_measurements() {
    let path = std::env::temp_dir().join(format!("electra-meas-{}.cir", std::process::id()));
    let run = |extra: &str, threshold: &str| {
        let deck = format!(
            "\
V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)
R1 in 0 1k
{extra}
.tran 100n 5u
.meas tran half when v(in)={threshold} rise=1
.meas tran top max v(in)
.meas tran low min i(V1)
.end
"
        );
        std::fs::write(&path, deck).unwrap();
        let output = std::process::Command::new(env!("CARGO_BIN_EXE_electra"))
            .arg("tran")
            .arg(&path)
            .output()
            .unwrap();
        std::fs::remove_file(&path).unwrap();
        output
    };
    for extra in ["", ".temp 27"] {
        let output = run(extra, "2.5V");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let stdout = String::from_utf8(output.stdout).unwrap();
        let rows: Vec<_> = stdout.lines().filter(|s| s.starts_with("meas ")).collect();
        assert_eq!(
            rows,
            [
                "meas half = 5.000000000e-7 s",
                "meas top = 5.000000000e0 V",
                "meas low = -5.000000000e-3 A",
            ]
        );
        let failed = run(extra, "6V");
        assert!(!failed.status.success());
        assert!(String::from_utf8_lossy(&failed.stderr).contains("half"));
    }
}
