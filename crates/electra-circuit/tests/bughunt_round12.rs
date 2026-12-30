//! Round-12 bug hunt regression tests for `electra-circuit`
//! (`R12-1`–`R12-10`, `R12-15`–`R12-23`).

use aequitas::systems::si::quantities::Angle;
use electra_ac::Frequency;
use electra_circuit::components::{HystereticCapacitor, Play};
use electra_circuit::nonlinear::{
    HarmonicBalanceSpec, HbExcitation, NewtonOptions, NoiseSpec, TransientAccuracy,
};
use electra_circuit::{
    Capacitance, ControlScript, Dimensionless, ElectricPotential, PrintedData, RfPort, Time, parse,
    parse_nonlinear, run_control,
};
use std::process::Command;

/// R12-1: `.options itl1=N` and `.control` `option itl1=N` actually set `max_iterations = N`
/// even when `N < 2000`, rather than taking `2000.max(N)`.
#[test]
fn r12_1_options_itl1_sets_max_iterations_below_default() {
    let deck_fail = "\
V1 in 0 5
R1 in a 1k
D1 a 0 dmod
.model dmod D(IS=1e-14 N=1)
.options itl1=1
";
    let parsed = parse_nonlinear(deck_fail).unwrap();
    assert_eq!(parsed.options().max_iterations, 1);
    assert!(
        parsed.operating_point(parsed.options()).is_err(),
        "diode circuit with .options itl1=1 must fail convergence in 1 iteration"
    );

    // Overriding with `option itl1=100` in `.control` restores convergence.
    let deck_override = format!("{deck_fail}.control\noption itl1=100\nop\nprint v(a)\n.endc\n");
    let rep = run_control(&deck_override).unwrap();
    assert_eq!(rep.op_results.len(), 1);

    // Lowering `option itl1=1` inside `.control` from default 2000 must also enforce limit=1.
    let deck_lower = "\
V1 in 0 5
R1 in a 1k
D1 a 0 dmod
.model dmod D(IS=1e-14 N=1)
.control
option itl1=1
op
.endc
";
    assert!(
        run_control(deck_lower).is_err(),
        "option itl1=1 inside .control must enforce max_iterations=1"
    );
}

/// R12-2: `.control` `option tnom=...` updates model reference temperature and changes diode OP.
#[test]
fn r12_2_control_option_tnom_takes_effect() {
    let deck = "\
Diode tnom test
V1 in 0 5
R1 in d 1k
D1 d 0 dm
.model dm D(IS=2e-14 N=1.5)
.control
op
print v(d)
option tnom=50
op
print v(d)
.endc
";
    let rep = run_control(deck).unwrap();
    let v_default = match rep.prints[0].data {
        PrintedData::Scalar(v) => v,
        ref other => panic!("expected scalar, got {other:?}"),
    };
    let v_tnom50 = match rep.prints[1].data {
        PrintedData::Scalar(v) => v,
        ref other => panic!("expected scalar, got {other:?}"),
    };
    assert!(
        (v_tnom50 - v_default).abs() > 0.05,
        "option tnom=50 must shift diode forward voltage: default={v_default}, tnom50={v_tnom50}"
    );
    // Matches ngspice 42 reference from spice_nonlinear_decks.rs (1.093385494763 V).
    assert!(
        (v_tnom50 - 1.093385494763).abs() < 1e-4,
        "expected ~1.0934 V at tnom=50, got {v_tnom50}"
    );
}

/// R12-3: `.control` `print` preserves nonzero imaginary parts on `op`/`dc`/`tran`,
/// `(-1)^0.5` evaluates to `+i`, and `0^(-1 + pi*i)` / `0^(ln(-1))` fail closed.
#[test]
fn r12_3_control_print_complex_on_op_dc_tran_and_pow_edge_cases() {
    let deck = "\
V1 in 0 2
R1 in 0 1k
.control
op
print sqrt(-1) (-1)^0.5 ln(-1)
dc V1 1 2 1
print sqrt(-v(in))
tran 1u 2u
print sqrt(-v(in))
.endc
";
    let rep = run_control(deck).unwrap();
    // op prints: sqrt(-1), (-1)^0.5, ln(-1)
    match rep.prints[0].data {
        PrintedData::ComplexScalar(z) => {
            assert!(z.re.abs() < 1e-12 && (z.im - 1.0).abs() < 1e-12, "{z:?}");
        }
        ref other => panic!("sqrt(-1) expected ComplexScalar, got {other:?}"),
    }
    match rep.prints[1].data {
        PrintedData::ComplexScalar(z) => {
            assert!(z.re.abs() < 1e-12 && (z.im - 1.0).abs() < 1e-12, "{z:?}");
        }
        ref other => panic!("(-1)^0.5 expected ComplexScalar, got {other:?}"),
    }
    match rep.prints[2].data {
        PrintedData::ComplexScalar(z) => {
            assert!(
                z.re.abs() < 1e-12 && (z.im - std::f64::consts::PI).abs() < 1e-12,
                "{z:?}"
            );
        }
        ref other => panic!("ln(-1) expected ComplexScalar, got {other:?}"),
    }
    assert!(
        rep.output[0].contains(','),
        "op complex text output must include imaginary part: {}",
        rep.output[0]
    );
    // dc print: sqrt(-v(in)) -> ComplexVector
    match &rep.prints[3].data {
        PrintedData::ComplexVector(pts) => {
            assert_eq!(pts.len(), 2);
            assert!((pts[0].1.im - 1.0).abs() < 1e-12);
            assert!((pts[1].1.im - 2.0_f64.sqrt()).abs() < 1e-12);
        }
        other => panic!("dc sqrt(-v(in)) expected ComplexVector, got {other:?}"),
    }
    // tran print: sqrt(-v(in)) -> ComplexVector
    match &rep.prints[4].data {
        PrintedData::ComplexVector(pts) => {
            assert!(!pts.is_empty());
            assert!((pts[0].1.im - 2.0_f64.sqrt()).abs() < 1e-12);
        }
        other => panic!("tran sqrt(-v(in)) expected ComplexVector, got {other:?}"),
    }

    // Zero raised to negative or purely imaginary power must fail closed, not return 0.
    for expr in ["0^(-1)", "0^(-1 + ln(-1))", "0^(ln(-1))"] {
        let bad = format!("V1 in 0 1\nR1 in 0 1k\n.control\nop\nprint {expr}\n.endc\n");
        assert!(
            run_control(&bad).is_err(),
            "{expr} must fail closed instead of returning 0"
        );
    }
}

/// R12-4: `dc`, `ac`, `sp`, and `tran` in `.control` keep braced expressions with spaces
/// intact and defer `.param` / `alterparam` expansion until execution.
#[test]
fn r12_4_control_dc_ac_sp_tran_support_braced_param_expressions() {
    let deck = "\
.param vmax=2 f1=1k f2=10k tstep=1u tstop=5u
V1 in 0 DC 1 AC 1 portnum=1 z0=50
R1 in out 50
R2 out 0 50
C1 out 0 10n
.control
dc V1 0 {vmax * 2} 2
ac lin {2 + 1} {f1} {f2}
sp lin 2 {f1} {f2}
tran {tstep} {tstop}
alterparam vmax = 3
alterparam f2 = 100k
alterparam tstop = 10u
dc V1 0 {vmax * 2} 3
ac lin 2 {f1} {f2}
tran {tstep} {tstop}
.endc
";
    let rep = run_control(deck).unwrap();
    assert_eq!(rep.dc_results.len(), 2);
    assert_eq!(rep.dc_results[0].1.len(), 3); // 0, 2, 4
    assert_eq!(rep.dc_results[1].1.len(), 3); // 0, 3, 6
    assert_eq!(rep.ac_results.len(), 2);
    assert_eq!(rep.ac_results[0].len(), 3);
    assert!((rep.ac_results[0].last().unwrap().frequency.into_base() - 1e4).abs() < 1e-6);
    assert!((rep.ac_results[1].last().unwrap().frequency.into_base() - 1e5).abs() < 1e-6);
    assert_eq!(rep.sp_results.len(), 1);
    assert_eq!(rep.sp_results[0].points.len(), 2);
    assert_eq!(rep.tran_results.len(), 2);
    assert!((rep.tran_results[0].samples.last().unwrap().time.into_base() - 5e-6).abs() < 1e-9);
    assert!((rep.tran_results[1].samples.last().unwrap().time.into_base() - 10e-6).abs() < 1e-9);

    // Linear `parse()` (both hierarchical with `.param` and flat without `.param`) must also
    // parse braced expressions in `.control` `dc` sweeps and check source SI dimensions.
    let lin_hier = "\
.param vmax=5V
V1 in 0 1
R1 in 0 1k
.control
dc V1 0 {vmax * 2} 1
.endc
";
    let c_hier = parse(lin_hier).unwrap();
    let mut sw_hier = c_hier.dc_sweep(Default::default()).unwrap();
    let mut count_hier = 0;
    while sw_hier.next_point().unwrap().is_some() {
        count_hier += 1;
    }
    assert_eq!(count_hier, 11);

    let lin_flat = "\
V1 in 0 1
R1 in 0 1k
.control
dc V1 0 {1V + 1V} 1
.endc
";
    let c_flat = parse(lin_flat).unwrap();
    let mut sw_flat = c_flat.dc_sweep(Default::default()).unwrap();
    let mut count_flat = 0;
    while sw_flat.next_point().unwrap().is_some() {
        count_flat += 1;
    }
    assert_eq!(count_flat, 3);

    let lin_bad_dim = "\
V1 in 0 1
R1 in 0 1k
.control
dc V1 0 {5 A} 1
.endc
";
    assert!(
        parse(lin_bad_dim).is_err(),
        "dc V1 with Ampere sweep stop must fail dimension check in linear parse()"
    );
}

/// R12-5: `.control` `option` accepts spaced `=` and snapshots evaluated option values so
/// subsequent `alterparam` does not retroactively mutate earlier `option` commands.
#[test]
fn r12_5_control_option_spaced_eq_and_no_retroactive_alterparam_mutation() {
    let deck = "\
.param lim=100
V1 in 0 5
R1 in a 1k
D1 a 0 dm
.model dm D(IS=1e-14 N=1)
.control
option reltol = 1e-6 itl1 = {lim}
op
print v(a)
alterparam lim = 1
op
print v(a)
.endc
";
    let rep = run_control(deck).unwrap();
    // If `option itl1 = {lim}` had been replayed with the mutated `lim = 1`, the second `op`
    // would fail diode convergence in 1 iteration!
    assert_eq!(rep.op_results.len(), 2);
    assert_eq!(rep.prints.len(), 2);
}

/// R12-6: `alter C1 0` and `alter L1 0` fail immediately on the `alter` step.
#[test]
fn r12_6_alter_rejects_zero_capacitance_and_inductance() {
    let c_deck = "V1 a 0 5\nR1 a b 1k\nC1 b 0 1u\n.control\nalter C1 0\n.endc\n";
    let err = run_control(c_deck).unwrap_err().to_string();
    assert!(
        err.contains("positive"),
        "expected positive error, got {err}"
    );

    let l_deck = "V1 a 0 5\nR1 a b 1k\nL1 b 0 1m\n.control\nalter L1 0\n.endc\n";
    let err = run_control(l_deck).unwrap_err().to_string();
    assert!(
        err.contains("positive"),
        "expected positive error, got {err}"
    );
}

/// R12-7: `print all` after `ac` includes AC branch currents `i(...)`, and
/// `read_raw_paren_args` rejects malformed empty comma arguments (`v(in,)`, `v(,in)`).
#[test]
fn r12_7_print_all_ac_includes_currents_and_rejects_malformed_commas() {
    let deck = "\
V1 in 0 AC 1
R1 in 0 1k
.control
ac lin 1 1k 1k
print all
.endc
";
    let rep = run_control(deck).unwrap();
    let exprs: Vec<&str> = rep.prints.iter().map(|p| p.expression.as_str()).collect();
    assert!(
        exprs.iter().any(|e| e.eq_ignore_ascii_case("v(in)")),
        "missing v(in) in {exprs:?}"
    );
    assert!(
        exprs.iter().any(|e| e.eq_ignore_ascii_case("i(v1)")),
        "missing AC branch current i(v1) in {exprs:?}"
    );

    for bad in ["v(in,)", "v(,in)", "v(in,,0)", "i(v1,)"] {
        let d = format!("V1 in 0 5\nR1 in 0 1k\n.control\nop\nprint {bad}\n.endc\n");
        assert!(
            run_control(&d).is_err(),
            "malformed argument '{bad}' must be rejected"
        );
    }
}

/// R12-8: `electra control FILE --max-iterations 200` is accepted by the CLI.
#[test]
fn r12_8_cli_control_accepts_max_iterations() {
    let dir = std::env::temp_dir().join(format!("electra-r12-8-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("ctrl.cir");
    std::fs::write(
        &path,
        "V1 in 0 5\nR1 in a 1k\nD1 a 0 dm\n.model dm D(IS=1e-14)\n.control\nop\nprint v(a)\n.endc\n",
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_electra"))
        .args(["control", path.to_str().unwrap(), "--max-iterations", "200"])
        .output()
        .unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(
        out.status.success(),
        "electra control --max-iterations 200 failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("v(a) = "), "stdout: {stdout}");
}

/// R12-9: `SmallSignal::s_parameters` sorts ports by `port_number` and rejects duplicates / gaps.
#[test]
fn r12_9_small_signal_s_parameters_orders_by_port_number_and_rejects_duplicates() {
    let deck = parse_nonlinear(
        "\
* Asymmetric 2-port
V1 p1 0 DC 0 portnum=1 z0=50
V2 p2 0 DC 0 portnum=2 z0=50
Rser p1 p2 50
Rsh p2 0 100
.sp lin 1 1meg 1meg
",
    )
    .unwrap();
    let net = deck.build().unwrap();
    let ss = net.small_signal(NewtonOptions::default()).unwrap();
    let ports = deck.sp_ports();
    assert_eq!(ports.len(), 2);
    let freqs = [Frequency::from_base(1e6)];
    let ref_sp = ss.s_parameters(ports, freqs).unwrap();
    let reversed = [ports[1].clone(), ports[0].clone()];
    let rev_sp = ss.s_parameters(&reversed, freqs).unwrap();
    for r in 0..2 {
        for c in 0..2 {
            let a = ref_sp.s(0, r, c).unwrap();
            let b = rev_sp.s(0, r, c).unwrap();
            assert!(
                (a - b).norm() < 1e-12,
                "reversed port slice must produce identical S({},{}) ({a:?} vs {b:?})",
                r + 1,
                c + 1
            );
        }
    }
    // Duplicate port_number must be rejected.
    let dup = [ports[0].clone(), ports[0].clone()];
    assert!(ss.s_parameters(&dup, freqs).is_err());

    // Duplicate underlying voltage source with distinct port_numbers must also be rejected.
    let mut dup_src = ports[0].clone();
    dup_src.port_number = 2;
    assert!(
        ss.s_parameters(&[ports[0].clone(), dup_src], freqs)
            .is_err()
    );

    // Gap / port_number=0 must be rejected.
    let mut gap = ports[1].clone();
    gap.port_number = 3;
    assert!(ss.s_parameters(&[ports[0].clone(), gap], freqs).is_err());
    let zero = RfPort {
        port_number: 0,
        ..ports[0].clone()
    };
    assert!(ss.s_parameters(&[zero], freqs).is_err());
}

/// R12-10: `portnum={p}` (scientific notation `1e0`), `z0 = 50 Ohm` after `tighten()`, and
/// `.pz` matching lowered RF port sources all work cleanly.
#[test]
fn r12_10_portnum_param_spaced_z0_ohm_and_pz_on_rf_port() {
    let deck = parse_nonlinear(
        "\
.param p=1
V1 in 0 DC 0 portnum={p} z0 = 50 Ohm
R1 in out 50
C1 out 0 1n
.sp lin 1 1meg 1meg
.pz in 0 out 0 vol pz
",
    )
    .unwrap();
    assert_eq!(deck.sp_ports().len(), 1);
    assert_eq!(deck.sp_ports()[0].port_number, 1);
    assert!((deck.sp_ports()[0].reference.into_base() - 50.0).abs() < 1e-12);
    let sp = deck.sp_sweep(NewtonOptions::default()).unwrap();
    assert_eq!(sp.points.len(), 1);
    let pz = deck.run_pole_zero(NewtonOptions::default()).unwrap();
    assert_eq!(pz.poles.len(), 1);
    // RC pole at -1 / ((50 + 50) * 1n) = -1e7 rad/s.
    let pole = pz.poles[0].into_base();
    assert!((pole.re - (-1e7)).abs() < 1e4, "unexpected pole {pole:?}");
}

/// R12-15: Multi-well periodic behavioral sources (`sin`/`cos`, nested `if`, multi-op sums)
/// break period-2 Newton limit cycles across pi/2 and converge in DC and transient.
#[test]
fn r12_15_multi_well_periodic_behavioral_converges_in_dc_and_tran() {
    // 1. High-gain multi-well sin(10*V(a)) pushed past the first pi/2 fold bifurcation.
    let dc_sin = "\
V1 in 0 12
R1 in a 1k
B1 a 0 I={0.01 * sin(10 * V(a))}
";
    let d1 = parse_nonlinear(dc_sin).unwrap();
    let p1 = d1.operating_point(NewtonOptions::default()).unwrap();
    let va1 = p1
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "a")
        .unwrap()
        .1
        .into_base();
    let kcl1 = (va1 - 12.0) / 1000.0 + 0.01 * (10.0 * va1).sin();
    assert!(kcl1.abs() < 1e-9, "sin multi-well KCL residual = {kcl1:e}");

    // 2. Multi-op sum sin + cos across multiple wells.
    let dc_sum = "\
V1 in 0 10
R1 in a 1k
B1 a 0 I={0.008 * sin(12 * V(a)) + 0.005 * cos(23 * V(a))}
";
    let d2 = parse_nonlinear(dc_sum).unwrap();
    let p2 = d2.operating_point(NewtonOptions::default()).unwrap();
    let va2 = p2
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "a")
        .unwrap()
        .1
        .into_base();
    let kcl2 = (va2 - 10.0) / 1000.0 + 0.008 * (12.0 * va2).sin() + 0.005 * (23.0 * va2).cos();
    assert!(kcl2.abs() < 1e-9, "multi-op sum KCL residual = {kcl2:e}");

    // 3. Nested if with periodic branches.
    let dc_if = "\
V1 in 0 9
R1 in a 1k
B1 a 0 I={if(V(a) > 1.5, 0.006 * cos(10 * V(a)), 0.006 * sin(10 * V(a)))}
";
    let d3 = parse_nonlinear(dc_if).unwrap();
    let p3 = d3.operating_point(NewtonOptions::default()).unwrap();
    let va3 = p3
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "a")
        .unwrap()
        .1
        .into_base();
    let ib3 = if va3 > 1.5 {
        0.006 * (10.0 * va3).cos()
    } else {
        0.006 * (10.0 * va3).sin()
    };
    let kcl3 = (va3 - 9.0) / 1000.0 + ib3;
    assert!(
        kcl3.abs() < 1e-9,
        "nested-if periodic KCL residual = {kcl3:e}"
    );

    // 4. Negative supply & high-frequency multi-well cos(50*V(a)).
    let dc_neg = "\
V1 in 0 -12
R1 in a 1k
B1 a 0 I={0.01 * cos(50 * V(a))}
";
    let d_neg = parse_nonlinear(dc_neg).unwrap();
    let p_neg = d_neg.operating_point(NewtonOptions::default()).unwrap();
    let va_neg = p_neg
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "a")
        .unwrap()
        .1
        .into_base();
    let kcl_neg = (va_neg + 12.0) / 1000.0 + 0.01 * (50.0 * va_neg).cos();
    assert!(
        kcl_neg.abs() < 1e-9,
        "high-freq negative multi-well KCL residual = {kcl_neg:e}"
    );

    // 5. Coupled 2-node periodic behavioral network.
    let dc_2node = "\
V1 in 0 10
R1 in a 1k
R2 in b 1k
B1 a 0 I={0.008 * sin(10 * V(b))}
B2 b 0 I={0.008 * cos(10 * V(a))}
";
    let d_2n = parse_nonlinear(dc_2node).unwrap();
    let p_2n = d_2n.operating_point(NewtonOptions::default()).unwrap();
    let va_2n = p_2n
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "a")
        .unwrap()
        .1
        .into_base();
    let vb_2n = p_2n
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "b")
        .unwrap()
        .1
        .into_base();
    assert!(((va_2n - 10.0) / 1000.0 + 0.008 * (10.0 * vb_2n).sin()).abs() < 1e-9);
    assert!(((vb_2n - 10.0) / 1000.0 + 0.008 * (10.0 * va_2n).cos()).abs() < 1e-9);

    // 6. Transient sweep across fold bifurcation with periodic behavioral source.
    let tran_deck = "\
V1 in 0 PULSE(0 12 0 5u 5u 1u 20u)
R1 in a 1k
C1 a 0 100p
B1 a 0 I={0.01 * sin(10 * V(a))}
.tran 100n 6u
";
    let d4 = parse_nonlinear(tran_deck).unwrap();
    let tr = d4
        .transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
        .unwrap();
    assert!(tr.samples.len() > 20);

    // 7. Periodic behavioral source combined with a domain hole at the linear (periodic_scale=0)
    // bias point V(a) = 12 V (radicand 10 - V(a) < 0), plus high-frequency transient with C=10p.
    let hole_deck = "\
V1 in 0 12
R1 in a 1k
B1 a 0 I={0.004 * sqrt(10 - V(a)) + 0.01 * sin(50 * V(a))}
";
    let d_hole = parse_nonlinear(hole_deck).unwrap();
    let p_hole = d_hole.operating_point(NewtonOptions::default()).unwrap();
    let va_h = p_hole
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "a")
        .unwrap()
        .1
        .into_base();
    let kcl_h = (va_h - 12.0) / 1000.0 + 0.004 * (10.0 - va_h).sqrt() + 0.01 * (50.0 * va_h).sin();
    assert!(kcl_h.abs() < 1e-9, "hole+periodic KCL residual = {kcl_h:e}");

    let fast_tran = "\
V1 in 0 PULSE(0 12 0 1u 1u 1u 5u)
R1 in a 1k
C1 a 0 10p
B1 a 0 I={0.01 * cos(50 * V(a))}
.tran 50n 3u
";
    let d_fast = parse_nonlinear(fast_tran).unwrap();
    let tr_fast = d_fast
        .transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
        .unwrap();
    assert!(tr_fast.samples.len() > 20);
}

/// R12-16: `HystereticCapacitor` uses `#load` (excluded from thermal noise) instead of `#leak`,
/// and `harmonic_balance` converges cleanly above the C^0 play threshold.
#[test]
fn r12_16_hysteretic_capacitor_noise_excludes_load_and_hb_converges_above_threshold() {
    let play = Play {
        threshold: ElectricPotential::from_base(2.0),
        capacitance: Capacitance::from_base(50e-12),
    };
    let hcap = HystereticCapacitor::new(Capacitance::from_base(100e-12), vec![play]).unwrap();

    // 1. Thermal noise must NOT include any `#leak` / `#load` helper resistor from HystereticCapacitor.
    let base = parse_nonlinear("V1 in 0 0\nR1 in out 1k\n").unwrap();
    let mut net = base.build().unwrap();
    hcap.stamp(&mut net, "CH", ["out", "0"], Time::from_base(1e-9))
        .unwrap();
    let ss = net.small_signal(NewtonOptions::default()).unwrap();
    let noise = ss
        .noise_sweep(
            &NoiseSpec {
                output_positive: "out".into(),
                output_negative: None,
                input_source: Some("V1".into()),
                temperature: aequitas::systems::si::quantities::ThermodynamicTemperature::from_base(
                    300.15,
                ),
            },
            &[Frequency::from_base(1e3), Frequency::from_base(1e4)],
        )
        .unwrap();
    assert!(
        noise.points[0]
            .contributions
            .iter()
            .all(|(label, _)| !label.contains("CH_R")),
        "HystereticCapacitor DC-path helper resistor must not contribute thermal noise: {:?}",
        noise.points[0].contributions
    );

    // 2. Harmonic balance driven ABOVE the 2 V play threshold converges cleanly.
    let hb_base = parse_nonlinear("V1 in 0 0\nR1 in out 100\n").unwrap();
    let mut hb_net = hb_base.build().unwrap();
    hcap.stamp(&mut hb_net, "CH", ["out", "0"], Time::from_base(1e-9))
        .unwrap();
    let hb = hb_net
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(1e6),
                harmonics: 9,
                source: "V1".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(0.0),
                    amplitude: ElectricPotential::from_base(6.0),
                    phase: Angle::from_base(0.0),
                },
                max_iterations: 80,
                tolerance: Dimensionless::from_base(1e-4),
            },
            NewtonOptions::default(),
        )
        .unwrap();
    let wf = hb.waveform("CH_0").unwrap();
    let max_u = wf
        .iter()
        .map(|(_, v)| v.into_base().abs())
        .fold(0.0_f64, f64::max);
    // Play node CH_0 clamps near threshold 2.0 V when driven at 6 V amplitude!
    assert!(
        max_u > 1.8 && max_u < 2.5,
        "play node CH_0 should clamp near 2 V threshold in HB, got max_u = {max_u}"
    );

    // 3. Multi-play Rayleigh HystereticCapacitor (10 plays) driven above reach also converges
    // cleanly with bounded aliasing under the residual-guarded active-set fallback.
    let rayleigh = HystereticCapacitor::rayleigh(
        Capacitance::from_base(100e-12),
        Capacitance::from_base(50e-12),
        ElectricPotential::from_base(5.0),
        10,
    )
    .unwrap();
    let r_base = parse_nonlinear("V1 in 0 0\nR1 in out 100\n").unwrap();
    let mut r_net = r_base.build().unwrap();
    rayleigh
        .stamp(&mut r_net, "CHR", ["out", "0"], Time::from_base(1e-9))
        .unwrap();
    let hb_r = r_net
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(1e6),
                harmonics: 9,
                source: "V1".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(0.0),
                    amplitude: ElectricPotential::from_base(8.0),
                    phase: Angle::from_base(0.0),
                },
                max_iterations: 80,
                tolerance: Dimensionless::from_base(1e-4),
            },
            NewtonOptions::default(),
        )
        .unwrap();
    assert!(
        hb_r.aliasing().into_base() < 1e-2,
        "10-play Rayleigh HB aliasing should remain small, got {:e}",
        hb_r.aliasing().into_base()
    );
}

/// R12-17: Linear `parse()` accepts two `dc` sweeps on different sources, `dc`/`tran` separated
/// by `option`, and repeated `meas` names after `alter` + `tran`.
#[test]
fn r12_17_linear_parse_allows_multi_source_dc_option_sep_and_repeated_meas() {
    let deck_two_dc = "\
V1 a 0 5
V2 b 0 3
R1 a 0 1k
R2 b 0 1k
.control
dc V1 0 5 1
dc V2 0 3 1
.endc
";
    let c1 = parse(deck_two_dc).unwrap();
    assert_eq!(c1.control_commands().len(), 2);

    let deck_opt_sep = "\
V1 a 0 5
R1 a 0 1k
.control
dc V1 0 5 1
option reltol=1e-6
dc V1 0 5 1
tran 1u 10u
option reltol=1e-5
tran 1u 20u
.endc
";
    let c2 = parse(deck_opt_sep).unwrap();
    assert_eq!(c2.control_commands().len(), 6);

    let deck_rep_meas = "\
V1 in 0 PULSE(0 5 0 1n 1n 10u 20u)
R1 in out 1k
C1 out 0 1n
.control
tran 100n 5u
meas tran vmax MAX v(out)
alter R1 2k
tran 100n 5u
meas tran vmax MAX v(out)
.endc
";
    let c3 = parse(deck_rep_meas).unwrap();
    assert_eq!(c3.tran_measures().len(), 1);
    assert_eq!(c3.tran_measures()[0].name, "vmax");
    let rep = run_control(deck_rep_meas).unwrap();
    assert_eq!(rep.measures.len(), 2);
}

/// R12-18: `alter V1 ac MAG` / `acmag` preserves existing AC phase.
#[test]
fn r12_18_alter_ac_preserves_existing_phase() {
    let deck = "\
V1 in 0 DC 0 AC 1 90
R1 in 0 1k
.control
ac lin 1 1k 1k
print v(in)
alter V1 ac 3
ac lin 1 1k 1k
print v(in)
alter V1 acmag = 5
ac lin 1 1k 1k
print v(in)
.endc
";
    let rep = run_control(deck).unwrap();
    for (idx, expected_im) in [(0, 1.0), (1, 3.0), (2, 5.0)] {
        match &rep.prints[idx].data {
            PrintedData::ComplexVector(pts) => {
                let z = pts[0].1;
                assert!(
                    z.re.abs() < 1e-12 && (z.im - expected_im).abs() < 1e-12,
                    "step {idx}: expected (0, {expected_im}), got {z:?}"
                );
            }
            other => panic!("expected ComplexVector, got {other:?}"),
        }
    }
}

/// R12-19 & R12-20: Sub-1e-162 division/pow does not falsely underflow to zero, and `1 / -1`
/// does not leave `-0.0` imaginary part that flips `ln`/`log10`/`sqrt`/`ph` branch cuts.
#[test]
fn r12_19_and_r12_20_sub_1e162_and_neg_zero_branch_cut_safety() {
    let deck = "\
V1 in 0 1
R1 in 0 1k
.control
op
print 1e-200/1e-200 (1e-200)^0.5 ln(1/-1) log10(1/-1) sqrt(1/-1) ph(1/-1)
.endc
";
    let rep = run_control(deck).unwrap();
    // 1e-200 / 1e-200 == 1.0
    match rep.prints[0].data {
        PrintedData::Scalar(v) => assert!((v - 1.0).abs() < 1e-12, "1e-200/1e-200 = {v}"),
        ref other => panic!("expected scalar 1.0, got {other:?}"),
    }
    // (1e-200)^0.5 == 1e-100
    match rep.prints[1].data {
        PrintedData::Scalar(v) => assert!((v - 1e-100).abs() < 1e-112, "(1e-200)^0.5 = {v}"),
        ref other => panic!("expected scalar 1e-100, got {other:?}"),
    }
    // ln(1 / -1) == 0 + pi*i (NOT -pi*i!)
    match rep.prints[2].data {
        PrintedData::ComplexScalar(z) => {
            assert!(
                z.re.abs() < 1e-12 && (z.im - std::f64::consts::PI).abs() < 1e-12,
                "ln(1/-1) = {z:?}"
            );
        }
        ref other => panic!("expected ComplexScalar, got {other:?}"),
    }
    // log10(1 / -1) == 0 + (pi / ln 10)*i
    match rep.prints[3].data {
        PrintedData::ComplexScalar(z) => {
            assert!(
                z.re.abs() < 1e-12
                    && (z.im - std::f64::consts::PI / std::f64::consts::LN_10).abs() < 1e-12,
                "log10(1/-1) = {z:?}"
            );
        }
        ref other => panic!("expected ComplexScalar, got {other:?}"),
    }
    // sqrt(1 / -1) == 0 + 1i (NOT -1i!)
    match rep.prints[4].data {
        PrintedData::ComplexScalar(z) => {
            assert!(
                z.re.abs() < 1e-12 && (z.im - 1.0).abs() < 1e-12,
                "sqrt(1/-1) = {z:?}"
            );
        }
        ref other => panic!("expected ComplexScalar, got {other:?}"),
    }
    // ph(1 / -1) == +pi (NOT -pi!)
    match rep.prints[5].data {
        PrintedData::Scalar(v) => {
            assert!((v - std::f64::consts::PI).abs() < 1e-12, "ph(1/-1) = {v}");
        }
        ref other => panic!("expected scalar +pi, got {other:?}"),
    }
}

/// R12-21: `ControlScript::parse_file` executes `.control` blocks inside `.include`d files and
/// preserves exact original line numbers for circuit parse errors after blanks/comments/control.
#[test]
fn r12_21_control_script_includes_and_original_line_numbers() {
    let dir = std::env::temp_dir().join(format!("electra-r12-21-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let inc = dir.join("script.inc");
    let main_cir = dir.join("main.cir");
    std::fs::write(&inc, "R2 out 0 1k\n.control\nop\nprint v(out)\n.endc\n").unwrap();
    std::fs::write(
        &main_cir,
        "V1 in 0 6\nR1 in out 2k\n.include \"script.inc\"\n",
    )
    .unwrap();

    let script = ControlScript::parse_file(&main_cir).unwrap();
    let rep = script.run(Default::default()).unwrap();
    assert_eq!(rep.op_results.len(), 1);
    match rep.prints[0].data {
        PrintedData::Scalar(v) => assert!((v - 2.0).abs() < 1e-12, "got {v}"),
        ref other => panic!("expected scalar 2.0, got {other:?}"),
    }
    let _ = std::fs::remove_dir_all(&dir);

    // Line-number preservation after title, comment, blank, continuation, and .control block.
    let bad_deck = "\
Title line
* comment line 2

V1 in 0
+ 5
.control
op
.endc
R1 in 0 -100
";
    let err = ControlScript::parse(bad_deck).unwrap_err();
    assert_eq!(
        err.line, 9,
        "error on line 9 must report line 9 (not shifted), got: {err}"
    );
}

/// R12-22: Single-quoted strings containing `;` or `$` are not truncated as comments.
#[test]
fn r12_22_single_quoted_semicolon_and_dollar_not_truncated() {
    let deck = "\
V1 in 0 5
R1 in 0 1k
.control
echo 'alpha ; beta $ gamma'
.endc
";
    let rep = run_control(deck).unwrap();
    assert_eq!(rep.output, vec!["alpha ; beta $ gamma"]);
}

/// R12-23: `alter` checks SI dimensions from `DimExpr::eval` and rejects mismatched units.
#[test]
fn r12_23_alter_rejects_mismatched_si_dimensions() {
    let bad_r = "V1 a 0 5\nR1 a 0 1k\n.control\nalter R1 {5 V}\n.endc\n";
    let err = run_control(bad_r).unwrap_err().to_string();
    assert!(
        err.contains("Ohm") && err.contains("V"),
        "alter R1 {{5 V}} must report dimension mismatch, got: {err}"
    );

    let ok_r = "V1 a 0 5\nR1 a 0 1k\n.control\nalter R1 {2 kOhm}\nop\nprint i(v1)\n.endc\n";
    let rep = run_control(ok_r).unwrap();
    match rep.prints[0].data {
        PrintedData::Scalar(i) => assert!((i - (-2.5e-3)).abs() < 1e-12, "got {i}"),
        ref other => panic!("expected scalar, got {other:?}"),
    }

    // Mismatched dimension on `alter V1 ac {5 A}` must also fail closed.
    let bad_ac = "V1 a 0 DC 0 AC 1\nR1 a 0 1k\n.control\nalter V1 ac {5 A}\n.endc\n";
    assert!(run_control(bad_ac).is_err());

    // `0^(1e-300 * i)` must also fail closed.
    let bad_tiny_imag = "V1 a 0 1\nR1 a 0 1k\n.control\nop\nprint 0^(1e-300 * sqrt(-1))\n.endc\n";
    assert!(run_control(bad_tiny_imag).is_err());
}
