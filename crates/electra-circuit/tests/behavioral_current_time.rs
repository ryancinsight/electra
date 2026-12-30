//! Integration tests for behavioral branch-current `I(Vname)` and transient `time` operands (#177).

use electra_circuit::{BehavioralExpr, nonlinear::TransientAccuracy, parse_nonlinear};

#[test]
fn behavioral_expr_current_and_time_forward_ad() {
    let expr = BehavioralExpr::parse("2 * V(a) + 50 * I(Vsense) + 10 * I(Vsense)^2 + 3 * time")
        .expect("parse behavioral expression with V, I, and time");
    assert_eq!(expr.node_names(), &["a"]);
    assert_eq!(expr.current_names(), &["vsense"]);
    assert!(expr.uses_time());

    let v = [1.25];
    let i = [0.04];
    let t = 0.5;
    let (val, grad) = expr.eval_with_grad_at(&v, &i, t).unwrap();
    let expected = 2.0 * 1.25 + 50.0 * 0.04 + 10.0 * 0.04 * 0.04 + 3.0 * 0.5;
    assert!(
        (val - expected).abs() < 1e-12,
        "got {val}, expected {expected}"
    );
    assert_eq!(expr.eval_at(&v, &i, t), Some(val));
    assert_eq!(grad.len(), 2);
    // d/dV(a) = 2, d/dI(Vsense) = 50 + 20 * 0.04 = 50.8
    assert!((grad[0] - 2.0).abs() < 1e-12);
    assert!((grad[1] - 50.8).abs() < 1e-12);

    // Invalid I(...) syntax must fail cleanly.
    assert!(BehavioralExpr::parse("I()").is_err());
    assert!(BehavioralExpr::parse("I(V1, V2)").is_err());
    assert!(BehavioralExpr::parse("I(V1").is_err());
}

#[test]
fn behavioral_current_dc_open_and_closed_loop_feedback() {
    // Open-loop transresistance & nonlinear current sensing:
    // V1 = 10 V across R1 = 1k -> I(V1) = -10 mA (SPICE passive sign convention: current enters V1+ -> -10 mA).
    // Bv out_v 0 V={-500 * I(V1) + 1e4 * I(V1)^2} -> V(out_v) = 5.0 + 1.0 = 6.0 V.
    // Bi 0 out_i I={-2 * I(V1)} -> drives 20 mA into R2 = 100 Ω -> V(out_i) = 2.0 V.
    let deck = "\
* Behavioral I(V1) DC test
V1 in 0 10
R1 in 0 1k
Bv out_v 0 V=-500 * I(V1) + 1e4 * I(V1)^2
Rload1 out_v 0 10k
Bi 0 out_i I=-2 * I(V1)
Rload2 out_i 0 100
.end
";
    let parsed = parse_nonlinear(deck).unwrap();
    let net = parsed.build().unwrap();
    let dc = net.operating_point(parsed.options()).unwrap();
    let v_out_v = dc.voltage("out_v").unwrap().into_base();
    let v_out_i = dc.voltage("out_i").unwrap().into_base();
    assert!((v_out_v - 6.0).abs() < 1e-9, "V(out_v) = {v_out_v}");
    assert!((v_out_i - 2.0).abs() < 1e-9, "V(out_i) = {v_out_i}");

    // Closed-loop current feedback:
    // V1 = 10 V -> R1 = 1k -> node x -> Vsense (0 V) -> node y -> B_fb (V = 1k * I(Vsense)) -> 0.
    // Loop equation: 10 = I * 1k + 1k * I = 2k * I => I(Vsense) = 5 mA, V(y) = 5 V!
    let fb_deck = "\
* Closed-loop I(Vsense) feedback
V1 in 0 10
R1 in x 1k
Vsense x y 0
Bfb y 0 V=1k * I(Vsense)
.end
";
    let parsed_fb = parse_nonlinear(fb_deck).unwrap();
    let net_fb = parsed_fb.build().unwrap();
    let dc_fb = net_fb.operating_point(parsed_fb.options()).unwrap();
    let vy = dc_fb.voltage("y").unwrap().into_base();
    let i_sense = dc_fb
        .linear
        .probes
        .amperes
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("vsense"))
        .unwrap()
        .1
        .into_base();
    assert!((vy - 5.0).abs() < 1e-9, "V(y) = {vy}, expected 5.0");
    assert!(
        (i_sense - 5e-3).abs() < 1e-12,
        "I(Vsense) = {i_sense}, expected 5e-3"
    );
}

#[test]
fn behavioral_current_small_signal_ac_exact_jacobian() {
    // Nonlinear transresistance amplifier linearized at DC bias:
    // V1 = 2 V DC + 1 V AC -> R1 = 1k -> Vsense (0 V) -> 0 => I_dc = 2 mA, i_ac = 1 mA.
    // B1 out 0 V = 1e6 * I(Vsense)^2 -> dV/dI = 2e6 * I_dc = 4000 Ω => v_ac(out) = 4.0 V!
    let deck = "\
* AC small-signal Jacobian for I(Vsense)
V1 in 0 DC 2 AC 1
R1 in s 1k
Vsense s 0 0
B1 out 0 V=1e6 * I(Vsense)^2
Rload out 0 10k
.ac dec 1 1k 1k
.end
";
    let parsed = parse_nonlinear(deck).unwrap();
    let sweep = parsed.ac_sweep(parsed.options()).unwrap();
    assert_eq!(sweep.len(), 1);
    let v_out = sweep[0]
        .volts
        .iter()
        .find(|(name, _)| name.eq_ignore_ascii_case("out"))
        .unwrap()
        .1
        .into_base();
    assert!(
        (v_out.re - 4.0).abs() < 1e-6 && v_out.im.abs() < 1e-6,
        "AC V(out) = {v_out}, expected 4 + 0j"
    );
}

#[test]
fn behavioral_time_and_current_in_transient() {
    // Time-varying behavioral voltage source Bsrc drives an RC low-pass filter,
    // while Bsense mirrors the capacitor current via I(Vsense) across a 1k resistor!
    // Vsrc(t) = 5 * sin(2 * pi * 1k * time)
    // At t = 0.25 ms: sin(pi/2) = 1 => V(src) = 5.0 V.
    // At t = 0.75 ms: sin(3*pi/2) = -1 => V(src) = -5.0 V.
    // Also V(sense) = 1k * I(Vsense) = 1k * (V(src) - V(cap)) / 1k = V(src) - V(cap)!
    let deck = "\
* Behavioral time + I(Vsense) transient
Bsrc src 0 V=5 * sin(2 * pi * 1k * time)
R1 src mid 1k
Vsense mid cap 0
C1 cap 0 100n
Bsense isig 0 V=1k * I(Vsense)
Rload isig 0 10k
.tran 10u 1m
.end
";
    let parsed = parse_nonlinear(deck).unwrap();
    let tran = parsed
        .transient(parsed.options(), TransientAccuracy::default())
        .unwrap();
    let mut found_q1 = false;
    let mut found_q3 = false;
    for sample in &tran.samples {
        let t = sample.time.into_base();
        let v_of = |name: &str| {
            sample
                .volts
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case(name))
                .unwrap()
                .1
                .into_base()
        };
        let v_src = v_of("src");
        let v_cap = v_of("cap");
        let v_isig = v_of("isig");
        let want_src = 5.0 * (std::f64::consts::TAU * 1e3 * t).sin();
        assert!(
            (v_src - want_src).abs() < 1e-6,
            "at t={t}: V(src)={v_src}, expected {want_src}"
        );
        // Exact KVL identity: V(isig) == 1k * I(Vsense) == V(src) - V(cap).
        assert!(
            (v_isig - (v_src - v_cap)).abs() < 1e-5,
            "at t={t}: V(isig)={v_isig} vs V(src)-V(cap)={}",
            v_src - v_cap
        );
        if (t - 0.25e-3).abs() < 1e-9 {
            assert!((v_src - 5.0).abs() < 1e-6);
            found_q1 = true;
        }
        if (t - 0.75e-3).abs() < 1e-9 {
            assert!((v_src + 5.0).abs() < 1e-6);
            found_q3 = true;
        }
    }
    assert!(found_q1 && found_q3, "expected 0.25 ms and 0.75 ms samples");
}

#[test]
fn behavioral_current_works_inside_subcircuits_and_rejects_non_voltage_sources() {
    let deck = "\
* Subcircuit I(Vsense) scoping
.subckt ISENSE in out
Vsense in mid 0
R1 mid 0 1k
B1 out 0 V=2k * I(Vsense)
Rload out 0 10k
.ends
V1 a 0 3
V2 b 0 5
X1 a o1 ISENSE
X2 b o2 ISENSE
.end
";
    let parsed = parse_nonlinear(deck).unwrap();
    let net = parsed.build().unwrap();
    let dc = net.operating_point(parsed.options()).unwrap();
    assert!((dc.voltage("o1").unwrap().into_base() - 6.0).abs() < 1e-9);
    assert!((dc.voltage("o2").unwrap().into_base() - 10.0).abs() < 1e-9);

    // Referencing a resistor current I(R1) must fail cleanly instead of panicking or silently returning 0.
    let bad_deck = "\
* Invalid I(R1)
V1 a 0 5
R1 a 0 1k
B1 out 0 V=1k * I(R1)
Rload out 0 10k
.end
";
    let parsed_bad = parse_nonlinear(bad_deck).unwrap();
    assert!(
        parsed_bad.build().is_err(),
        "I(R1) must be rejected when building circuit"
    );

    // Inductor declared BEFORE V1 in a transient deck: verify CCVS sense slot remapping works!
    let rl_deck = "\
* L1 before V1 with I(V1) in transient
L1 in mid 1m
V1 in 0 PULSE(0 10 0 1u 1u 100u 200u)
Vsense mid out 0
R1 out 0 100
B1 mon 0 V=100 * I(Vsense)
Rmon mon 0 10k
.tran 2u 40u
.end
";
    let parsed_rl = parse_nonlinear(rl_deck).unwrap();
    let tran_rl = parsed_rl
        .transient(parsed_rl.options(), TransientAccuracy::default())
        .unwrap();
    for sample in &tran_rl.samples {
        let v_out = sample
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("out"))
            .unwrap()
            .1
            .into_base();
        let v_mon = sample
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("mon"))
            .unwrap()
            .1
            .into_base();
        // V(mon) = 100 * I(Vsense) = 100 * (V(out) / 100) = V(out)!
        assert!(
            (v_mon - v_out).abs() < 1e-5,
            "L1-before-Vsense transient mismatch: V(mon)={v_mon} vs V(out)={v_out}"
        );
    }

    // Sensing a behavioral voltage source's own current via I(Bsrc).
    let b_sense_deck = "\
* Sense I(Bsrc)
Bsrc in 0 V=5
R1 in 0 500
Bmon mon 0 V=-1k * I(Bsrc)
Rmon mon 0 10k
.end
";
    let parsed_bs = parse_nonlinear(b_sense_deck).unwrap();
    let net_bs = parsed_bs.build().unwrap();
    let dc_bs = net_bs.operating_point(parsed_bs.options()).unwrap();
    let v_mon = dc_bs.voltage("mon").unwrap().into_base();
    assert!((v_mon - 10.0).abs() < 1e-9, "V(mon)={v_mon}, expected 10.0");

    // Forward-referenced I(B2) (B1 declared BEFORE B2) and self-referenced I(B2).
    let fwd_deck = "\
* Forward- and self-referenced behavioral I(B)
B1 sense 0 V = -100 * I(B2)
B2 out 0 V = 5 - 10 * I(B2)
Rload out 0 40
Rsense sense 0 1k
.end
";
    let parsed_fwd = parse_nonlinear(fwd_deck).unwrap();
    let net_fwd = parsed_fwd.build().unwrap();
    let dc_fwd = net_fwd.operating_point(parsed_fwd.options()).unwrap();
    // I(B2) = -V(out)/40 => V(out) = 5 + 0.25*V(out) => V(out) = 20/3 V; V(sense) = -100*(-1/6) = 50/3 V.
    let v_out_fwd = dc_fwd.voltage("out").unwrap().into_base();
    let v_sense_fwd = dc_fwd.voltage("sense").unwrap().into_base();
    assert!(
        (v_out_fwd - 20.0 / 3.0).abs() < 1e-9,
        "V(out)={v_out_fwd}, expected {}",
        20.0 / 3.0
    );
    assert!(
        (v_sense_fwd - 50.0 / 3.0).abs() < 1e-9,
        "V(sense)={v_sense_fwd}, expected {}",
        50.0 / 3.0
    );
}
