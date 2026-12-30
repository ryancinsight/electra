//! Round-11 bug-hunt regression tests for `electra-circuit` (#406):
//! - R11-1: Floating-island gauge-fix row no longer pushes a spurious `-1 V·s/A` impulse or masks
//!   unbalanced steady net current KCL violations.
//! - R11-12: `Phase::voltage`, `Phase::energy`, and `Phase::distance` use post-inductor connected
//!   components inside isolated floating islands.
//! - R11-2: `DcSquid::stamp` reduces macroscopic `external_flux` via `.rem_euclid(PHI_0_WB)`.
//! - R11-3: Periodic behavioral discontinuity bracket search does not teleport across domain holes
//!   to unclamped `valid_hi`.
//! - R11-14: `BehavioralExpr::run_with_periodic` rejects `NaN`/`±Inf` in `control_volts` and
//!   `branch_currents`.
//! - R11-15: `run_from_open_state` applies `line_back` to `TranState` when a source jumps at
//!   `spec.stop`.

use aequitas::systems::si::quantities::{
    Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    Inductance, MagneticFlux, Time,
};
use electra_circuit::nonlinear::{NewtonOptions, NonlinearCircuit, TransientAccuracy};
use electra_circuit::quantum::{
    DcSquid, JosephsonJunction, JosephsonSpec, SquidSpec, flux_quantum,
};
use electra_circuit::transient::circuit::{CircuitError, GROUND, Level, SwitchedNetlist};
use electra_circuit::{
    BehavioralExpr, OwnedNonlinearPoint, TranSample, TranSpec, parse, parse_nonlinear,
};

fn owned_v(pt: &OwnedNonlinearPoint, node: &str) -> f64 {
    pt.volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .unwrap_or_else(|| panic!("missing node {node}"))
        .1
        .into_base()
}

fn sample_v(sample: &TranSample, node: &str) -> f64 {
    sample
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .unwrap_or_else(|| panic!("missing node {node}"))
        .1
        .into_base()
}

fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn amp(i: f64) -> ElectricCurrent {
    ElectricCurrent::from_base(i)
}
fn ohm(r: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(r)
}
fn henry(l: f64) -> Inductance {
    Inductance::from_base(l)
}
fn farad(c: f64) -> Capacitance {
    Capacitance::from_base(c)
}
fn sec(t: f64) -> Time {
    Time::from_base(t)
}
fn dim(x: f64) -> Dimensionless {
    Dimensionless::from_base(x)
}

#[test]
fn r11_1_floating_island_gauge_fix_no_spurious_impulse_and_rejects_unbalanced_kcl() {
    // (a) Single-group floating island with unbalanced steady net current: `phase()` must fail
    //     closed with `InterruptedCurrent` rather than masking KCL behind `v_root = 0`.
    let mut net = SwitchedNetlist::new();
    let (a, b) = (net.node(), net.node());
    net.resistor(a, b, ohm(10.0)).unwrap();
    net.current(GROUND, a, amp(1.0)).unwrap();
    let circuit = net.prepare::<0>().unwrap();
    assert_eq!(
        circuit.phase(&circuit.gates(&[])).err(),
        Some(CircuitError::InterruptedCurrent),
        "single-group floating island with unbalanced steady current must fail KCL"
    );

    // (b) Multi-group floating island (two nodes joined only by an inductor) with unbalanced
    //     steady currents (1 A in, 0.5 A out): must also fail KCL.
    let mut net = SwitchedNetlist::new();
    let (a, b) = (net.node(), net.node());
    net.inductor(a, b, henry(1e-3)).unwrap();
    net.current(GROUND, a, amp(1.0)).unwrap();
    net.current(b, GROUND, amp(0.5)).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    assert_eq!(
        circuit.phase(&circuit.gates(&[])).err(),
        Some(CircuitError::InterruptedCurrent),
        "multi-group floating island with unbalanced steady current must fail KCL"
    );

    // (c) Balanced steady current across a floating island (`1 A` into `a`, `1 A` out of `b`)
    //     must succeed, compute exact internal voltage `v(a, b) = 1 A * 10 Ohm = 10 V`, and still
    //     report `Floating` relative to `GROUND`.
    let mut net = SwitchedNetlist::new();
    let (a, b) = (net.node(), net.node());
    net.resistor(a, b, ohm(10.0)).unwrap();
    net.current(GROUND, a, amp(1.0)).unwrap();
    net.current(b, GROUND, amp(1.0)).unwrap();
    let circuit = net.prepare::<0>().unwrap();
    let phase = circuit.phase(&circuit.gates(&[])).unwrap();
    let v_ab = phase.voltage(a, b).unwrap().at(&circuit.rest()).into_base();
    assert!((v_ab - 10.0).abs() < 1e-12, "expected 10 V, got {v_ab}");
    assert_eq!(
        phase.voltage(a, GROUND).unwrap_err(),
        CircuitError::Floating
    );

    // (d) Isolated floating winding with tiny inductance (1 nH) and freewheeling diode:
    //     Previously the gauge-fix row injected a spurious `-1 V·s/A` impulse on every node of the
    //     isolated winding, inflating `impulse.largest` by 1e9x and drowning out the real `L * i`
    //     impulse across the freewheeling diode, AND injecting a bogus `-1 * i` impulse onto any
    //     diode referencing GROUND.
    let mut net = SwitchedNetlist::new();
    let (a, b) = (net.node(), net.node());
    let l_iso = net.inductor(a, b, henry(1e-9)).unwrap();
    let freewheel = net.diode(b, a, volt(0.5), ohm(0.1)).unwrap();
    // Reverse-biased tie diode to GROUND: must NOT falsely conduct on a spurious `-1 V·s/A` impulse.
    let tie = net.diode(GROUND, a, volt(0.7), ohm(0.1)).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let mut init = circuit.rest();
    circuit.set_current(&mut init, l_iso, amp(2.0)).unwrap();
    let mut run = circuit.run(init).unwrap();
    run.advance(&circuit.gates(&[]), sec(5e-9), |interval| {
        let i_tie = interval
            .phase
            .current(tie)
            .unwrap()
            .at(&interval.start)
            .into_base();
        assert!(
            i_tie.abs() < 1e-12,
            "single tie diode to isolated winding must carry 0 A, got {i_tie}"
        );
    })
    .unwrap();
    // Freewheeling diode carried the isolated inductor current down toward zero.
    let i_end = circuit.current(run.state(), l_iso).unwrap().into_base();
    assert!(
        (-1e-12..1.0).contains(&i_end),
        "isolated winding should freewheel cleanly through diode, ended at {i_end} A"
    );
    let _ = freewheel;
}

#[test]
fn r11_12_phase_voltage_energy_distance_inside_isolated_floating_island() {
    // Grounded primary (V1 = 10 V across L1 = 1 mH) magnetically coupled (k = 0.5) to an isolated
    // floating secondary L2 = 1 mH between `sec_a` and `sec_b`.
    // In this open-secondary phase, `sec_a` and `sec_b` belong to DIFFERENT pre-inductor conductive
    // groups (`group[sec_a] != group[sec_b]`) and NEITHER reaches GROUND (`!held`), yet they are
    // joined by L2 in the same post-inductor component!
    let mut net = SwitchedNetlist::new();
    let (pri, sec_a, sec_b) = (net.node(), net.node(), net.node());
    net.voltage(pri, GROUND, volt(10.0)).unwrap();
    let l1 = net.inductor(pri, GROUND, henry(1e-3)).unwrap();
    let l2 = net.inductor(sec_a, sec_b, henry(1e-3)).unwrap();
    net.couple(l1, l2, dim(0.5)).unwrap();
    // Small parallel current source across the isolated secondary to test `Phase::energy`.
    let load_i = net.current(sec_a, sec_b, amp(0.1)).unwrap();

    let circuit = net.prepare::<2>().unwrap();
    let gates = circuit.gates(&[]);
    let phase = circuit.phase(&gates).unwrap();
    let mut state = circuit.rest();
    // Satisfy KCL on isolated secondary: i_L2 + 0.1 A = 0 => i_L2 = -0.1 A.
    circuit.set_current(&mut state, l2, amp(-0.1)).unwrap();

    // 1. `Phase::voltage(sec_a, sec_b)` must succeed and equal M/L1 * V1 = 0.5 * 10 = 5 V.
    let v_sec = phase
        .voltage(sec_a, sec_b)
        .expect("nodes joined by isolated winding have a defined voltage difference")
        .at(&state)
        .into_base();
    assert!(
        (v_sec - 5.0).abs() < 1e-12,
        "expected 5.0 V induced across isolated secondary, got {v_sec} V"
    );

    // 2. Voltage between the floating island and GROUND must still return `Floating`.
    assert_eq!(
        phase.voltage(sec_a, GROUND).unwrap_err(),
        CircuitError::Floating
    );
    assert_eq!(
        phase.voltage(sec_b, GROUND).unwrap_err(),
        CircuitError::Floating
    );

    // 3. `Phase::energy` for a current source inside the isolated floating island must succeed
    //    and equal I * V * dt = 0.1 A * 5 V * 1e-3 s = 5e-4 J.
    let e_src = phase
        .energy(load_i, &state, sec(1e-3))
        .expect("energy of part inside isolated winding must not fail with Floating")
        .into_base();
    assert!(
        (e_src - 5e-4).abs() < 1e-12,
        "expected 5e-4 J, got {e_src} J"
    );

    // 4. `Run::until` with `Level::Voltage(sec_a, sec_b, ...)` (exercises `Phase::distance`)
    //    must succeed without returning `Floating`.
    // Add a resistor in series with primary so V(sec_a, sec_b) decays across 4 V.
    let mut net2 = SwitchedNetlist::new();
    let (vsrc, pri_n, sa, sb) = (net2.node(), net2.node(), net2.node(), net2.node());
    net2.voltage(vsrc, GROUND, volt(10.0)).unwrap();
    net2.resistor(vsrc, pri_n, ohm(10.0)).unwrap();
    let lp = net2.inductor(pri_n, GROUND, henry(1e-3)).unwrap();
    let ls = net2.inductor(sa, sb, henry(1e-3)).unwrap();
    net2.couple(lp, ls, dim(0.5)).unwrap();
    let c2 = net2.prepare::<2>().unwrap();
    let mut run2 = c2.run(c2.rest()).unwrap();
    // V(sa, sb) starts at 5 V and decays as 5 * exp(-t / 100 us), crossing 4 V at t = 100 us * ln(5/4).
    let hit = run2
        .until(
            &c2.gates(&[]),
            Level::Voltage(sa, sb, volt(4.0)),
            sec(1e-3),
            |_| {},
        )
        .expect("Level::Voltage across isolated winding must not fail with Floating")
        .expect("should cross 4 V within 1 ms");
    let expected_t = 1e-4 * (5.0_f64 / 4.0).ln();
    assert!(
        (hit.into_base() - expected_t).abs() < 1e-10,
        "expected crossing at {expected_t} s, got {} s",
        hit.into_base()
    );
}

#[test]
fn r11_2_dc_squid_stamp_reduces_macroscopic_external_flux() {
    let phi_0 = flux_quantum().into_base();
    let j = JosephsonJunction::new(JosephsonSpec {
        critical_current: amp(10e-6),
        capacitance: farad(1e-15),
        shunt_resistance: ohm(10.0),
    })
    .unwrap();

    for l_loop in [0.0, 20e-12] {
        for raw_flux in [1e-6_f64, -1e-6_f64] {
            let reduced_flux = raw_flux.rem_euclid(phi_0);
            let solve_dc = |phi_wb: f64| -> f64 {
                let squid = DcSquid::new(SquidSpec {
                    junction_1: j,
                    junction_2: j,
                    loop_inductance: henry(l_loop),
                    external_flux: MagneticFlux::from_base(phi_wb),
                })
                .unwrap();
                let phi_name = if l_loop == 0.0 { "SQ_phi" } else { "SQ_J1_phi" };
                let base_deck = format!(
                    "SQUID bias\nVb in 0 1m\nRb in sq 1k\nVpin pin 0 0.7\nRpin pin {phi_name} 1\n.end\n"
                );
                let base = parse(&base_deck).unwrap();
                let mut nc = NonlinearCircuit::new(base);
                let nodes = squid.stamp(&mut nc, "SQ", ["sq", "0"]).unwrap();
                assert_eq!(nodes.phase_node, phi_name);
                let dc = nc.operating_point(NewtonOptions::default()).unwrap();
                dc.linear
                    .probes
                    .volts
                    .iter()
                    .find(|(n, _)| n.eq_ignore_ascii_case("sq"))
                    .unwrap()
                    .1
                    .into_base()
            };

            let v_macro = solve_dc(raw_flux);
            let v_reduced = solve_dc(reduced_flux);
            assert!(
                (v_macro - v_reduced).abs() < 1e-11,
                "DcSquid::stamp(L={l_loop}, Phi={raw_flux}) diverged from reduced flux: macro={v_macro}, reduced={v_reduced}"
            );
        }
    }
}

#[test]
fn r11_3_periodic_behavioral_domain_hole_does_not_teleport() {
    // Periodic behavioral source with a domain hole for V(a) in (0.5, 1.5):
    //   I(a -> 0) = 1e-3 * sin(20 * V(a)) + 1e-5 * sqrt((V(a) - 1.0)^2 - 0.25)
    let deck = "\
Domain hole periodic test
Isrc 0 a 0.0004
Rsrc a 0 1000
B1 a 0 I={0.001*sin(20*V(a)) + 1e-5*sqrt((V(a)-1.0)^2 - 0.25)}
.end
";
    let nc = parse_nonlinear(deck).unwrap();
    let dc = nc.operating_point(NewtonOptions::default()).unwrap();
    let va = owned_v(&dc, "a");
    let i_b = 0.001 * (20.0 * va).sin() + 1e-5 * ((va - 1.0).powi(2) - 0.25).sqrt();
    let kcl = va / 1000.0 + i_b - 0.0004;
    assert!(
        va.is_finite() && va <= 0.5 && kcl.abs() < 1e-9,
        "expected clean convergence on valid branch <= 0.5 V, got V(a)={va}, KCL residual={kcl}"
    );

    // First Newton trial jumps from V(a)=0 to V(a)=2.0 (valid, delta > MAX_PERIODIC_STEP),
    // while V(a) in (0.5, 1.5) is a domain hole.
    let deck_jump_over_hole = "\
Jump over domain hole
Vsrc in 0 2.0
Rsrc in a 1000
B1 a 0 I={0.003*sin(8*V(a)) + 0.001*sqrt((V(a)-1.0)^2 - 0.25)}
.end
";
    let nc2 = parse_nonlinear(deck_jump_over_hole).unwrap();
    let dc2 = nc2.operating_point(NewtonOptions::default()).unwrap();
    let va2 = owned_v(&dc2, "a");
    let rad = (va2 - 1.0).powi(2) - 0.25;
    assert!(rad >= 0.0, "solution landed inside domain hole: V(a)={va2}");
    let kcl2 = (va2 - 2.0) / 1000.0 + 0.003 * (8.0 * va2).sin() + 0.001 * rad.sqrt();
    assert!(
        kcl2.abs() < 1e-9,
        "expected exact KCL at solution, got V(a)={va2}, KCL={kcl2}"
    );

    // Genuine jump discontinuity (`if(V(a) > 0.5, sin(10), sin(0))`) must still converge cleanly.
    let deck_true_jump = "\
Genuine periodic jump discontinuity
Vsrc in 0 1.0
Rsrc in a 1000
B1 a 0 I={1e-4 * if(V(a) > 0.5, sin(10), sin(0))}
.end
";
    let nc3 = parse_nonlinear(deck_true_jump).unwrap();
    let dc3 = nc3.operating_point(NewtonOptions::default()).unwrap();
    let va3 = owned_v(&dc3, "a");
    let expected3 = 1.0 - 1000.0 * 1e-4 * 10.0_f64.sin();
    assert!(
        (va3 - expected3).abs() < 1e-9,
        "genuine jump discontinuity failed: got {va3}, expected {expected3}"
    );
}

#[test]
fn r11_14_behavioral_expr_rejects_nan_and_inf_controls() {
    let volt_exprs = [
        "min(V(a), 1)",
        "max(V(a), 1)",
        "uramp(V(a))",
        "!V(a)",
        "if(V(a), 1, 2)",
        "V(a)^0",
        "pwr(V(a), 0)",
        "u(V(a))",
    ];
    for src in volt_exprs {
        let expr = BehavioralExpr::parse(src).unwrap();
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(
                expr.eval(&[bad]).is_none(),
                "`{src}` eval({bad}) must return None"
            );
            assert!(
                expr.eval_with_grad(&[bad]).is_none(),
                "`{src}` eval_with_grad({bad}) must return None"
            );
        }
        // Finite control must still evaluate cleanly.
        assert!(
            expr.eval_with_grad(&[0.0]).is_some(),
            "`{src}` eval_with_grad(0.0) should succeed"
        );
    }

    let current_exprs = [
        "min(I(V1), 1)",
        "max(I(V1), 1)",
        "uramp(I(V1))",
        "!I(V1)",
        "if(I(V1), 1, 2)",
        "I(V1)^0",
        "pwr(I(V1), 0)",
    ];
    for src in current_exprs {
        let expr = BehavioralExpr::parse(src).unwrap();
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(
                expr.eval_at(&[], &[bad], 0.0).is_none(),
                "`{src}` eval_at([], [{bad}], 0) must return None"
            );
            assert!(
                expr.eval_with_grad_at(&[], &[bad], 0.0).is_none(),
                "`{src}` eval_with_grad_at([], [{bad}], 0) must return None"
            );
        }
        assert!(
            expr.eval_with_grad_at(&[], &[0.0], 0.0).is_some(),
            "`{src}` eval_with_grad_at([], [0.0], 0) should succeed"
        );
    }
}

#[test]
fn r11_15_tran_state_applies_line_back_when_source_jumps_at_stop() {
    // Fast RC circuit (tau = R * C = 100 Ohm * 1 nF = 100 ns) with a discontinuous PWL voltage step
    // from 0 V to 10 V right at t = spec.stop = 1 us (so `owed = Some(1e-6)`).
    // Immediately after the step at t = 1 us+:
    //   V(in)  = 10.0 V
    //   V(out) = 0.0 V (capacitor voltage is continuous across the step!)
    // Without `line_back`, `TranState` saved the value at `t = 1 us + 3*h`, where `V(out)` had
    // already charged noticeably above 0 V and diverged from `run.samples.last()`!
    let deck = "\
Stop-jump RC
V1 in 0 PWL(0 0 1u 0 1u 10 2u 10)
R1 in out 100
C1 out 0 1n
.end
";
    let deck = parse_nonlinear(deck).unwrap();
    let nc = deck.build().unwrap();
    let spec = TranSpec {
        step: sec(1e-6),
        stop: sec(1e-6),
        start: sec(0.0),
        max_step: None,
    };
    let (run, state) = nc
        .transient_from(
            None,
            spec,
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .unwrap();

    let last = run.samples.last().unwrap();
    let sample_in = sample_v(last, "in");
    let sample_out = sample_v(last, "out");
    let state_in = state.node_voltage("in").unwrap().into_base();
    let state_out = state.node_voltage("out").unwrap().into_base();

    assert!(
        (sample_in - 10.0).abs() < 1e-6 && (state_in - 10.0).abs() < 1e-6,
        "V(in) at t=1us+ should be 10 V: sample={sample_in}, state={state_in}"
    );
    assert!(
        (state_out - sample_out).abs() < 1e-12,
        "TranState V(out) ({state_out}) must match line-backed last sample ({sample_out}) at stop jump"
    );
    assert!(
        state_out.abs() < 1e-4,
        "capacitor V(out) right at t=1us+ jump must be ~0 V (not charged for 3*h), got {state_out} V"
    );

    // Also test chaining `transient_from(Some(&state), ...)` across a `spec.stop` jump on an
    // RL inductor circuit (tau = L / R = 1 uH / 10 Ohm = 100 ns):
    // At t = 1 us+, V(in) steps 0 -> 10 V, so I(L1) must remain ~0 A right at t = 1 us+ and
    // V(mid) must step to ~10 V, then in Run 2 (constant 10 V for 100 ns) I(L1) must rise to
    // 1 A * (1 - e^-1) = 0.6321 A!
    let rl_deck1 = "\
* Stop-jump RL part 1
V1 in 0 PWL(0 0 1u 0 1u 10 2u 10)
R1 in mid 10
L1 mid 0 1u
.end
";
    let rl_parsed1 = parse_nonlinear(rl_deck1).unwrap();
    let nc_rl1 = rl_parsed1.build().unwrap();
    let (rl_run1, rl_state1) = nc_rl1
        .transient_from(
            None,
            spec,
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .unwrap();
    let rl_last1 = rl_run1.samples.last().unwrap();
    let s_mid = sample_v(rl_last1, "mid");
    let st_mid = rl_state1.node_voltage("mid").unwrap().into_base();
    assert!(
        (st_mid - s_mid).abs() < 1e-12 && (st_mid - 10.0).abs() < 1e-3,
        "RL stop-jump V(mid) mismatch: sample={s_mid}, state={st_mid}"
    );

    // Continue from `rl_state1` for one time constant (100 ns) at constant 10 V.
    let rl_deck2 = "\
* Stop-jump RL part 2
V1 in 0 10
R1 in mid 10
L1 mid 0 1u
.end
";
    let rl_parsed2 = parse_nonlinear(rl_deck2).unwrap();
    let nc_rl2 = rl_parsed2.build().unwrap();
    let spec2 = TranSpec {
        step: sec(1e-7),
        stop: sec(1e-7),
        start: sec(0.0),
        max_step: None,
    };
    let (rl_run2, _rl_state2) = nc_rl2
        .transient_from(
            Some(&rl_state1),
            spec2,
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .unwrap();
    let sample_i = |sample: &TranSample, part: &str| -> f64 {
        sample
            .amperes
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(part))
            .unwrap()
            .1
            .into_base()
    };
    let il_start = sample_i(rl_run2.samples.first().unwrap(), "L1");
    assert!(
        il_start.abs() < 1e-4,
        "inductor I(L1) saved in TranState at t=1us+ jump must be ~0 A (not ramped for 3*h), got {il_start} A"
    );
    let il_tau = sample_i(rl_run2.samples.last().unwrap(), "L1");
    let expected_il = 1.0 - (-1.0_f64).exp();
    assert!(
        (il_tau - expected_il).abs() < 2e-3,
        "continued RL current after 1 tau expected {expected_il} A, got {il_tau} A"
    );
}

#[test]
fn r11_1_floating_island_dual_diode_bridge_to_ground_and_coupled_flux_imbalance() {
    // (a) Floating inductor `L1` (a -> b) carrying initial current `2 A`, with TWO diodes
    //     bridging to GROUND (`D1: GROUND -> a` and `D2: b -> GROUND`). Neither single diode
    //     can carry the current alone; `settle`/`search` must activate BOTH diodes simultaneously.
    let mut net = SwitchedNetlist::new();
    let (a, b) = (net.node(), net.node());
    let l1 = net.inductor(a, b, henry(1e-6)).unwrap();
    let d1 = net.diode(GROUND, a, volt(0.5), ohm(0.5)).unwrap();
    let d2 = net.diode(b, GROUND, volt(0.5), ohm(0.5)).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let mut init = circuit.rest();
    circuit.set_current(&mut init, l1, amp(2.0)).unwrap();
    let mut run = circuit.run(init).unwrap();
    let mut saw_both_on = false;
    run.advance(&circuit.gates(&[]), sec(1e-7), |interval| {
        let i1 = interval
            .phase
            .current(d1)
            .unwrap()
            .at(&interval.start)
            .into_base();
        let i2 = interval
            .phase
            .current(d2)
            .unwrap()
            .at(&interval.start)
            .into_base();
        if i1 > 0.5 && i2 > 0.5 {
            saw_both_on = true;
            assert!(
                (i1 - i2).abs() < 1e-9,
                "bridge diodes must carry equal current: {i1} vs {i2}"
            );
        }
    })
    .unwrap();
    assert!(
        saw_both_on,
        "dual diodes bridging floating inductor to ground must both conduct"
    );
    let i_end = circuit.current(run.state(), l1).unwrap().into_base();
    assert!(
        i_end < 2.0 && i_end > 0.0,
        "inductor current should decay cleanly, got {i_end}"
    );

    // (b) Coupled transformer (grounded primary L1, open isolated floating secondary L2 with
    //     k = 0.5 leakage) with nonzero initial secondary current `i_L2 = 1 A` and no secondary
    //     path must report `InterruptedCurrent` (leakage flux cannot vanish without a path).
    let mut net2 = SwitchedNetlist::new();
    let (pri, sa, sb) = (net2.node(), net2.node(), net2.node());
    net2.voltage(pri, GROUND, volt(0.0)).unwrap();
    let lp = net2.inductor(pri, GROUND, henry(1e-3)).unwrap();
    let ls = net2.inductor(sa, sb, henry(1e-3)).unwrap();
    net2.couple(lp, ls, dim(0.5)).unwrap();
    let c2 = net2.prepare::<2>().unwrap();
    let mut init2 = c2.rest();
    c2.set_current(&mut init2, ls, amp(1.0)).unwrap();
    let mut run2 = c2.run(init2).unwrap();
    assert_eq!(
        run2.advance(&c2.gates(&[]), sec(1e-6), |_| {}),
        Err(CircuitError::InterruptedCurrent),
        "open isolated secondary with leakage inductance and nonzero current must report InterruptedCurrent"
    );

    // (c) Coupled isolated flyback (grounded primary L1 with switch opened at i_L1 = 2 A,
    //     coupled k = 0.99 to floating secondary L2 with freewheeling diode + load resistor):
    //     when primary current is interrupted, magnetic coupling transfers flux into the floating
    //     secondary via its diode without any spurious gauge-fix impulse.
    let mut net3 = SwitchedNetlist::new();
    let (p_in, p_sw, s_a, s_b, s_c) = (
        net3.node(),
        net3.node(),
        net3.node(),
        net3.node(),
        net3.node(),
    );
    net3.voltage(p_in, GROUND, volt(10.0)).unwrap();
    let l_pri = net3.inductor(p_in, p_sw, henry(1e-4)).unwrap();
    let sw = net3.switch(p_sw, GROUND, ohm(0.01)).unwrap();
    // Primary snubber clamp diode + voltage source for leakage energy (k = 0.99).
    let clamp = net3.node();
    net3.voltage(clamp, GROUND, volt(50.0)).unwrap();
    net3.diode(p_sw, clamp, volt(0.7), ohm(0.1)).unwrap();
    let l_sec = net3.inductor(s_a, s_b, henry(1e-4)).unwrap();
    net3.couple(l_pri, l_sec, dim(0.99)).unwrap();
    let d_sec = net3.diode(s_b, s_c, volt(0.5), ohm(0.1)).unwrap();
    net3.resistor(s_c, s_a, ohm(10.0)).unwrap();
    let c3 = net3.prepare::<2>().unwrap();
    let mut init3 = c3.rest();
    c3.set_current(&mut init3, l_pri, amp(2.0)).unwrap();
    let mut run3 = c3.run(init3).unwrap();
    let open_gates = c3.gates(&[]); // sw is open
    let mut saw_sec_current = false;
    run3.advance(&open_gates, sec(2e-6), |interval| {
        let i_d = interval
            .phase
            .current(d_sec)
            .unwrap()
            .at(&interval.start)
            .into_base();
        if i_d > 0.5 {
            saw_sec_current = true;
        }
    })
    .unwrap();
    assert!(
        saw_sec_current,
        "isolated floating flyback secondary diode must conduct when primary switch opens"
    );
    let _ = sw;
}
