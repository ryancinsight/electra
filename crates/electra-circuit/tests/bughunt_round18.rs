//! Regression tests for Round 18 `electra-circuit` fixes
//! (R17-13, R17-15, R17-17, R17-19, R18K-1, R18K-2, R18K-3, R18K-5, R18K-6, and loop_gain).

use std::sync::Arc;

use electra_ac::{Complex64, Frequency};
use electra_circuit::components::{DdsModel, SolarCell};
use electra_circuit::nonlinear::{
    AcExcitation, LoopGainPoint, NewtonOptions, NonlinearCircuit, SensitivityResult,
    TransientAccuracy, compute_stability_margins,
};
use electra_circuit::optimize::adjoint_ac_sensitivities;
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, StlError, StlTrace,
    Time, TranSample, TranStats, Transient, parse, parse_nonlinear,
};

fn fine() -> TransientAccuracy {
    TransientAccuracy {
        relative: Dimensionless::from_base(1e-6),
        voltage_absolute: ElectricPotential::from_base(1e-9),
        current_absolute: ElectricCurrent::from_base(1e-12),
    }
}

#[test]
fn r17_13_tran_spec_and_solve_reject_non_finite_and_unbounded_steps() {
    // Non-finite inputs in .tran directive must fail parsing.
    for bad_deck in [
        "V1 a 0 1\nR1 a 0 1k\n.tran 1u 1e400\n.end",
        "V1 a 0 1\nR1 a 0 1k\n.tran 1e400 1m\n.end",
        "V1 a 0 1\nR1 a 0 1k\n.tran 1u 1m 0 1e400\n.end",
    ] {
        assert!(
            parse(bad_deck).is_err(),
            "expected parse error for {bad_deck}"
        );
    }

    // Extreme ratio stop/grid > 2^52 or non-finite must return Err instead of hanging/panicking.
    let huge_count = parse("V1 a 0 1\nR1 a 0 1k\n.tran 1 1e300 0 1e-20\n.end").unwrap();
    assert!(huge_count.transient().is_err());

    // Step / max_step ratio overflowing f64 -> grid underflows to 0.0 -> must return Err.
    let zero_grid = parse("V1 a 0 1\nR1 a 0 1k\n.tran 1e300 1e300 0 1e-300\n.end").unwrap();
    assert!(zero_grid.transient().is_err());
}

#[test]
fn r17_15_solar_cell_converges_for_si_and_high_voc_gaas_perovskite() {
    // 1. Forward-biased Si solar cell with finite R_s and R_sh.
    let si = SolarCell {
        photocurrent: ElectricCurrent::from_base(5.0),
        i_s: ElectricCurrent::from_base(1e-10),
        v_th_eff: 0.026,
        r_s: ElectricalImpedance::from_base(0.05),
        r_sh: ElectricalImpedance::from_base(500.0),
    };
    for v in [-1.0, 0.0, 0.45, 0.60, 0.70, 0.90] {
        let i = si.current_at(ElectricPotential::from_base(v)).into_base();
        assert!(i.is_finite(), "Si current non-finite at V={v}");
        let vd = v + i * 0.05;
        let kcl = 5.0 - 1e-10 * ((vd / 0.026).exp() - 1.0) - vd / 500.0 - i;
        assert!(kcl.abs() < 1e-10, "Si KCL residual {kcl:e} at V={v}, I={i}");
    }
    let si_mpp = si.maximum_power_point();
    assert!(si_mpp.v_oc.into_base() > 0.55 && si_mpp.v_oc.into_base() < 0.70);
    let i_at_mpp = si.current_at(si_mpp.v_mpp).into_base();
    assert!((si_mpp.v_mpp.into_base() * i_at_mpp - si_mpp.p_max_w).abs() < 1e-9);
    assert!(si_mpp.p_max_w > 1.5 && si_mpp.fill_factor.into_base() > 0.50);

    // 2. High-Voc GaAs / perovskite cell where V_oc / v_th_eff ≈ 47 > 40 (old clamp broke this!).
    let perovskite = SolarCell {
        photocurrent: ElectricCurrent::from_base(0.025),
        i_s: ElectricCurrent::from_base(1e-22),
        v_th_eff: 0.026,
        r_s: ElectricalImpedance::from_base(0.5),
        r_sh: ElectricalImpedance::from_base(1e4),
    };
    let mpp = perovskite.maximum_power_point();
    let expected_voc = 0.026 * (0.025_f64 / 1e-22 + 1.0).ln();
    assert!(
        (mpp.v_oc.into_base() - expected_voc).abs() < 5e-3,
        "expected V_oc ≈ {expected_voc}, got {}",
        mpp.v_oc.into_base()
    );
    let i_at_voc = perovskite.current_at(mpp.v_oc).into_base();
    assert!(
        i_at_voc.abs() < 1e-9,
        "I(V_oc) should be ~0, got {i_at_voc}"
    );
    assert!(mpp.p_max_w > 0.02 && mpp.fill_factor.into_base() > 0.8);

    // 3. Very small R_s = 1e-12 and R_s = 0.0 keep full precision.
    let ideal_rs = SolarCell {
        r_s: ElectricalImpedance::from_base(1e-12),
        ..si
    };
    let zero_rs = SolarCell {
        r_s: ElectricalImpedance::from_base(0.0),
        ..si
    };
    let i1 = ideal_rs
        .current_at(ElectricPotential::from_base(0.5))
        .into_base();
    let i0 = zero_rs
        .current_at(ElectricPotential::from_base(0.5))
        .into_base();
    assert!(
        (i1 - i0).abs() < 1e-9,
        "tiny R_s lost precision: {i1} vs {i0}"
    );
}

#[test]
fn r17_17_dds_model_sfdr_saturates_u8_dac_bits() {
    let dds_max = DdsModel {
        phase_bits: 255,
        dac_bits: 255,
    };
    let dds_254 = DdsModel {
        phase_bits: 255,
        dac_bits: 254,
    };
    assert!((dds_max.sfdr_dbc() - 6.0206 * 255.0).abs() < 1e-9);
    assert!((dds_254.sfdr_dbc() - 6.0206 * 255.0).abs() < 1e-9);
}

#[test]
fn r17_19_stl_trace_from_transient_handles_reordered_and_missing_signals() {
    let make_sample = |t: f64, volts: Vec<(&str, f64)>, amperes: Vec<(&str, f64)>| TranSample {
        time: Time::from_base(t),
        volts: volts
            .into_iter()
            .map(|(n, v)| (Arc::<str>::from(n), ElectricPotential::from_base(v)))
            .collect(),
        amperes: amperes
            .into_iter()
            .map(|(n, a)| (Arc::<str>::from(n), ElectricCurrent::from_base(a)))
            .collect(),
    };

    // Reordered signals across samples must resolve by name instead of indexing blindly.
    let reordered = Transient {
        step: Time::from_base(1e-3),
        samples: vec![
            make_sample(
                0.0,
                vec![("a", 1.0), ("b", 2.0)],
                vec![("V1", 0.1), ("L1", 0.2)],
            ),
            make_sample(
                1e-3,
                vec![("b", 20.0), ("a", 10.0)],
                vec![("L1", 2.0), ("V1", 1.0)],
            ),
        ],
        residual_amperes: ElectricCurrent::default(),
        residual_volts: ElectricPotential::default(),
        stats: TranStats::default(),
    };
    let trace = StlTrace::from_transient(&reordered).expect("reordered samples must succeed");
    assert_eq!(trace.len(), 2);

    // Missing voltage channel on a later sample must return Err(MissingSignal), not panic.
    let missing_v = Transient {
        step: Time::from_base(1e-3),
        samples: vec![
            make_sample(0.0, vec![("a", 1.0), ("b", 2.0)], vec![]),
            make_sample(1e-3, vec![("a", 10.0)], vec![]),
        ],
        residual_amperes: ElectricCurrent::default(),
        residual_volts: ElectricPotential::default(),
        stats: TranStats::default(),
    };
    assert_eq!(
        StlTrace::from_transient(&missing_v).unwrap_err(),
        StlError::MissingSignal {
            signal: "V(b)".into()
        }
    );

    // Missing current channel on a later sample must return Err(MissingSignal), not panic.
    let missing_i = Transient {
        step: Time::from_base(1e-3),
        samples: vec![
            make_sample(0.0, vec![("a", 1.0)], vec![("V1", 0.1), ("L1", 0.2)]),
            make_sample(1e-3, vec![("a", 1.0)], vec![("V1", 0.1)]),
        ],
        residual_amperes: ElectricCurrent::default(),
        residual_volts: ElectricPotential::default(),
        stats: TranStats::default(),
    };
    assert_eq!(
        StlTrace::from_transient(&missing_i).unwrap_err(),
        StlError::MissingSignal {
            signal: "I(L1)".into()
        }
    );
}

#[test]
fn r18k_1_nonlinear_subcircuit_scope_isolation_and_collision_free_mangling() {
    // 1. Top-level K card must NOT be able to reach inductors inside a subcircuit.
    let cross_k = "* cross-scope K\n\
        .subckt pair a b\n\
        L1 a 0 1u\n\
        L2 b 0 1u\n\
        .ends\n\
        V1 s 0 1\n\
        R1 s a 10\n\
        R2 b 0 10\n\
        X1 a b pair\n\
        K1 L_X1_1 L_X1_2 0.5\n\
        .end";
    assert!(parse_nonlinear(cross_k).is_err());

    // 2. Top-level F card must NOT sense a voltage source inside a subcircuit.
    let cross_f = "* cross-scope F\n\
        .subckt src a\n\
        V1 a 0 1\n\
        .ends\n\
        X1 n1 src\n\
        R1 n1 0 10\n\
        F1 out 0 V_X1_1 2\n\
        R2 out 0 10\n\
        .end";
    assert!(parse_nonlinear(cross_f).is_err());

    // 3. Subcircuit K card must NOT reach top-level inductors.
    let inner_to_outer = "* subckt to top-level K\n\
        .subckt bad a\n\
        L1 a 0 1u\n\
        K1 L1 L2 0.5\n\
        .ends\n\
        V1 s 0 1\n\
        R1 s a 10\n\
        L2 b 0 1u\n\
        R2 b 0 10\n\
        X1 a bad\n\
        .end";
    assert!(parse_nonlinear(inner_to_outer).is_err());

    // 4. Nested X1/X2 and sibling X1_X2 plus top-level L_X1_1 must NOT collide and must keep
    //    their couplings completely independent!
    let disambiguated = "* collision-free nested & sibling scopes\n\
        .subckt leaf p q k=0.5\n\
        L1 p 0 1u\n\
        L2 q 0 1u\n\
        K1 L1 L2 {k}\n\
        .ends\n\
        .subckt outer p q\n\
        X2 p q leaf k=0.6\n\
        .ends\n\
        V1 s 0 PULSE(0 1 0 1n 1n 1 2)\n\
        R1 s p1 50\n\
        R2 q1 0 50\n\
        R3 s p2 50\n\
        R4 q2 0 50\n\
        R5 s t1 50\n\
        L_X1_1 t1 0 1u\n\
        X1 p1 q1 outer\n\
        X1_X2 p2 q2 leaf k=-0.6\n\
        .tran 1n 50n\n\
        .end";
    let deck = parse_nonlinear(disambiguated).expect("nested X1/X2 and sibling X1_X2 must parse");
    let run = deck
        .transient(NewtonOptions::default(), fine())
        .expect("disambiguated coupled subcircuits must simulate");
    let q1_peak = run
        .samples
        .iter()
        .filter_map(|s| s.volts.iter().find(|(n, _)| n.as_ref() == "q1"))
        .map(|(_, v)| v.into_base())
        .fold(0.0_f64, |acc, v| if v.abs() > acc.abs() { v } else { acc });
    let q2_peak = run
        .samples
        .iter()
        .filter_map(|s| s.volts.iter().find(|(n, _)| n.as_ref() == "q2"))
        .map(|(_, v)| v.into_base())
        .fold(0.0_f64, |acc, v| if v.abs() > acc.abs() { v } else { acc });
    assert!(q1_peak.abs() > 0.05 && q2_peak.abs() > 0.05);
    assert!(
        (q1_peak + q2_peak).abs() < 1e-6,
        "opposite-polarity subcircuits should mirror: q1={q1_peak}, q2={q2_peak}"
    );
}

#[test]
fn r18k_2_coupled_inductors_avoid_premature_overflow_on_valid_small_l_spd_groups() {
    // L1 = L2 = 1e-307 H, k = 0.99 -> (K^-1)_11 ≈ 50.25, so naive 50.25 / 1e-307 ≈ 5.025e308 = +inf!
    // With TSTEP = 1e-300 s, rate ~ 2e300, so rate * L ~ 2e-7 and G_eq ~ 2.5e8 S is completely finite!
    let small_l = "* tiny L coupled group\n\
        V1 s 0 PULSE(0 1 0 1e-300 1e-300 1 2)\n\
        R1 s p 1\n\
        L1 p 0 1e-307\n\
        L2 q 0 1e-307\n\
        R2 q 0 1\n\
        K1 L1 L2 0.99\n\
        .tran 1e-300 5e-300\n\
        .end";
    let deck = parse_nonlinear(small_l).expect("parse small-L coupled deck");
    let run = deck
        .transient(NewtonOptions::default(), fine())
        .expect("valid small-L SPD group must not overflow prematurely in Circuit::coupled()");
    assert!(!run.samples.is_empty());
    for s in &run.samples {
        for (_, v) in &s.volts {
            assert!(v.into_base().is_finite());
        }
    }

    // Conversely, when rate * L genuinely overflows companion conductance (> f64::MAX), fail closed.
    let genuine_overflow = "* genuinely overflowing companion conductance\n\
        V1 s 0 PULSE(0 1 0 1e-3 1e-3 1 2)\n\
        R1 s p 1\n\
        L1 p 0 1e-315\n\
        L2 q 0 1e-315\n\
        R2 q 0 1\n\
        K1 L1 L2 0.5\n\
        .tran 1e-2 5e-2\n\
        .end";
    let deck_ov = parse_nonlinear(genuine_overflow).unwrap();
    assert!(
        deck_ov.transient(NewtonOptions::default(), fine()).is_err(),
        "truly overflowing companion conductance must return Err"
    );
}

#[test]
fn r18k_3_pz_handles_tiny_and_max_inductances_without_nan_or_precision_loss() {
    // 1. Small-L perfect coupling (k = 1): must still cancel to a single finite pole.
    let small_pz = "* small-L perfect coupling PZ\n\
        V1 s 0 1\n\
        R1 s p 1\n\
        L1 p 0 1e-180\n\
        L2 q 0 1e-180\n\
        R2 q 0 1\n\
        K1 L1 L2 1.0\n\
        .pz V1 q 0\n\
        .end";
    let res_small = parse_nonlinear(small_pz)
        .unwrap()
        .run_pole_zero(NewtonOptions::default())
        .expect("small-L k=1 PZ must succeed");
    assert_eq!(
        res_small.poles.len(),
        1,
        "k=1 leaves one pole: {:?}",
        res_small.poles
    );
    assert!(res_small.poles[0].into_base().re.is_finite());

    // 2. Huge inductance near f64::MAX with k = 0.5 and k = 1.0 must produce finite poles (no NaN).
    for k in [0.5, 1.0] {
        let huge_pz = format!(
            "* huge-L coupled PZ\n\
             V1 s 0 1\n\
             R1 s p 1\n\
             L1 p 0 1.7e308\n\
             L2 q 0 1.7e308\n\
             R2 q 0 1\n\
             K1 L1 L2 {k}\n\
             .pz V1 q 0\n\
             .end"
        );
        let res = parse_nonlinear(&huge_pz)
            .unwrap()
            .run_pole_zero(NewtonOptions::default())
            .expect("huge-L PZ must not fail with NaN");
        assert!(!res.poles.is_empty());
        for p in &res.poles {
            let c = p.into_base();
            assert!(
                c.re.is_finite() && c.im.is_finite(),
                "non-finite pole {c:?} for k={k}"
            );
        }
    }
}

#[test]
fn r18k_5_extreme_inductance_ratio_ac_sensitivity_avoids_dmd_l_overflow() {
    // L1 = 1e-318 H (sqrt = 1e-159), L2 = 1e303 H (sqrt = 3.16e151), k = 0.5 at f = 1 kHz:
    // omega * L2 ≈ 6.28e306 (finite!), M ≈ 15.8 nH (finite!),
    // yet naive dM/dL1 = 0.5 * 3.16e151 / (2 * 1e-159) ≈ 7.9e309 overflows f64::MAX!
    let deck_text = "* extreme inductance ratio sensitivity\n\
        V1 s 0 AC 1\n\
        R1 s p 50\n\
        L1 p 0 1e-318\n\
        L2 q 0 1e303\n\
        R2 q 0 50\n\
        K1 L1 L2 0.5\n\
        .sens V(q) AC lin 1 1k 1k\n\
        .end";
    let deck = parse_nonlinear(deck_text).expect("parse extreme-ratio sensitivity deck");
    let SensitivityResult::Ac(pts) = deck
        .run_sens(NewtonOptions::default())
        .expect("run_sens must not overflow/NaN on extreme L_other / L_part")
    else {
        panic!("expected AC sensitivity result");
    };
    assert_eq!(pts.len(), 1);
    for entry in &pts[0].entries {
        assert!(
            entry.sensitivity.re.is_finite()
                && entry.sensitivity.im.is_finite()
                && entry.mag_sensitivity.is_finite(),
            "non-finite AC sensitivity entry: {entry:?}"
        );
    }

    // Also verify optimize::adjoint_ac_sensitivities on the same circuit.
    let net = NonlinearCircuit::new(
        parse(
            "V1 s 0 0\n\
             R1 s p 50\n\
             L1 p 0 1e-318\n\
             L2 q 0 1e303\n\
             R2 q 0 50\n\
             K1 L1 L2 0.5\n",
        )
        .unwrap(),
    );
    let small = net.small_signal(NewtonOptions::default()).unwrap();
    let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0)));
    let opt_sens =
        adjoint_ac_sensitivities(&small, "V1", one, Frequency::from_base(1e3), "q", None)
            .expect("adjoint_ac_sensitivities must stay finite");
    for entry in &opt_sens {
        assert!(
            entry.dv_dvalue.re.is_finite()
                && entry.dv_dvalue.im.is_finite()
                && entry.dmag_dvalue.is_finite(),
            "non-finite optimizer sensitivity entry: {entry:?}"
        );
    }
}

#[test]
fn r18k_6_uninstantiated_subckt_validates_coupling_self_dup_range_and_passivity() {
    let base = "V1 a 0 1\nR1 a 0 1k\n";
    let cases = [
        // Self-coupling
        (
            format!(".subckt bad x y\nL1 x 0 1u\nK1 L1 l1 0.5\n.ends\n{base}.end"),
            "itself",
        ),
        // Duplicate pair
        (
            format!(
                ".subckt bad x y\nL1 x 0 1u\nL2 y 0 1u\nK1 L1 L2 0.5\nK2 L2 L1 0.4\n.ends\n{base}.end"
            ),
            "already coupled",
        ),
        // Out-of-range constant factor
        (
            format!(".subckt bad x y\nL1 x 0 1u\nL2 y 0 1u\nK1 L1 L2 1.2\n.ends\n{base}.end"),
            "from -1 to 1",
        ),
        // Non-passive constant 3-winding clique
        (
            format!(
                ".subckt bad x y z\nL1 x 0 1u\nL2 y 0 1u\nL3 z 0 1u\nK1 L1 L2 L3 -0.6\n.ends\n{base}.end"
            ),
            "energy",
        ),
        // Non-passive constant 3-winding triangle across 3 cards
        (
            format!(
                ".subckt bad x y z\nL1 x 0 1u\nL2 y 0 1u\nL3 z 0 1u\nK1 L1 L2 0.8\nK2 L2 L3 0.8\nK3 L1 L3 -0.8\n.ends\n{base}.end"
            ),
            "energy",
        ),
    ];
    for (deck, expected_msg) in cases {
        let err = parse(&deck)
            .expect_err(&format!(
                "expected uninstantiated .subckt error for:\n{deck}"
            ))
            .to_string();
        assert!(
            err.contains(expected_msg),
            "expected '{expected_msg}' in error '{err}' for:\n{deck}"
        );
    }

    // Valid parameterized uninstantiated .subckt (passivity depends on {f}) must still be accepted!
    let valid_param = format!(
        ".subckt ok x y z params: f=1x\n\
         L1 x 0 1u\nL2 y 0 1u\nL3 z 0 1u\n\
         K1 L1 L2 1\nK2 L2 L3 1\nK3 L1 L3 {{f}}\n\
         .ends\n{base}.end"
    );
    parse(&valid_param).expect("valid parameterized uninstantiated .subckt must be accepted");
}

#[test]
fn loop_gain_duplicate_frequency_handles_exact_gain_crossing_symmetrically() {
    let f = Frequency::from_base;
    let p_non_unit = LoopGainPoint::from_complex(f(100.0), Complex64::new(2.0, 0.0));
    let p_unit = LoopGainPoint::from_complex(f(100.0), Complex64::from_polar(1.0, -2.0));
    let p_after = LoopGainPoint::from_complex(f(1000.0), Complex64::from_polar(0.5, -2.5));

    // Duplicate frequency where first point is NOT unit gain and second IS unit gain -> must emit once!
    let m_diff = compute_stability_margins(&[p_non_unit, p_unit, p_after]);
    assert_eq!(m_diff.gain_crossings.len(), 1);
    assert_eq!(m_diff.gain_crossings[0].0.into_base(), 100.0);

    // Duplicate frequency where both points ARE unit gain -> must emit only once!
    let m_same = compute_stability_margins(&[p_unit, p_unit, p_after]);
    assert_eq!(m_same.gain_crossings.len(), 1);
}

#[test]
fn r18_followup_r17_15_small_rs_solar_cell_does_not_exit_prematurely() {
    // At V = 0.0, R_s = 1e-14, I_ph = 5.0, I_s = 1.0, V_th = 1e-14 (or extreme small R_s with
    // steep diode): hi - lo = 5e-14 <= 1e-13 * (1 + 0) caused iter 0 to break BEFORE solving!
    let cell = SolarCell {
        photocurrent: ElectricCurrent::from_base(5.0),
        i_s: ElectricCurrent::from_base(1.0),
        v_th_eff: 1e-14,
        r_s: ElectricalImpedance::from_base(1e-14),
        r_sh: ElectricalImpedance::from_base(1e6),
    };
    let i = cell
        .current_at(ElectricPotential::from_base(0.0))
        .into_base();
    let vd = i * 1e-14;
    let kcl = 5.0 - 1.0 * ((vd / 1e-14).exp() - 1.0) - vd / 1e6 - i;
    assert!(
        kcl.abs() < 1e-10,
        "small-R_s SolarCell exited prematurely with KCL residual {kcl:e} (I={i})"
    );
}

#[test]
fn r18_followup_r18k_5_small_l_small_excitation_sensitivity_does_not_underflow_to_zero() {
    // L1 = L2 = 1e-300 H, k = 0.5, small excitation V1 = 1e-200 V -> pair ~ 1e-200,
    // numerator ~ 0.5e-150, denominator ~ 2e-150:
    // true dV(q)/dL1 is non-zero (~ j * omega * (-1/50 * 1e-200) * 0.25),
    // but naive (pair * numerator) underflows to 0.0 and passes is_finite()!
    let deck_text = "* small-L small-excitation sensitivity\n\
        V1 s 0 AC 1e-200\n\
        R1 s p 50\n\
        L1 p 0 1e-300\n\
        L2 q 0 1e-300\n\
        R2 q 0 50\n\
        K1 L1 L2 0.5\n\
        .sens V(q) AC lin 1 1k 1k\n\
        .end";
    let deck = parse_nonlinear(deck_text).expect("parse small-L sensitivity deck");
    let SensitivityResult::Ac(pts) = deck
        .run_sens(NewtonOptions::default())
        .expect("run_sens must succeed")
    else {
        panic!("expected AC sensitivity result");
    };
    let l1_entry = pts[0]
        .entries
        .iter()
        .find(|e| e.part_name.eq_ignore_ascii_case("L1"))
        .expect("L1 sensitivity entry");
    let omega = std::f64::consts::TAU * 1e3;
    // Analytic: I1 ≈ V1/50 = 2e-202, V(q) ≈ -j * omega * M * I1 (with R2=50 >> omega*L2),
    // dM/dL1 = k/2 * sqrt(L2/L1) = 0.25, so |dV(q)/dL1| ≈ omega * 0.25 * 2e-202 ≈ 3.14e-199!
    let expected_mag = omega * 0.25 * (1e-200 / 50.0);
    let actual_mag = l1_entry.sensitivity.norm();
    assert!(
        actual_mag > 0.0 && (actual_mag - expected_mag).abs() / expected_mag < 1e-6,
        "L1 sensitivity underflowed: got {actual_mag:e}, expected {expected_mag:e}"
    );

    // Also verify optimize::adjoint_ac_sensitivities does not underflow to zero or mis-scale
    // when small L (1e-300 H) meets small branch current (I1 = 1 V / 1e200 Ohm = 1e-200 A) and
    // non-unit equilibration scales!
    let net = NonlinearCircuit::new(
        parse(
            "V1 s 0 0\n\
             R1 s p 1e200\n\
             L1 p 0 1e-300\n\
             L2 q 0 1e-300\n\
             R2 q 0 50\n\
             K1 L1 L2 0.5\n",
        )
        .unwrap(),
    );
    let small = net.small_signal(NewtonOptions::default()).unwrap();
    let exc = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0)));
    let opt_sens =
        adjoint_ac_sensitivities(&small, "V1", exc, Frequency::from_base(1e3), "q", None)
            .expect("adjoint_ac_sensitivities must succeed");
    let opt_l1 = opt_sens
        .iter()
        .find(|e| e.part_name.eq_ignore_ascii_case("L1"))
        .expect("L1 optimizer entry");
    // Analytic: I1 = 1 / 1e200 = 1e-200, |dV(q)/dL1| = omega * 0.25 * 1e-200 ≈ 1.5708e-197.
    let expected_opt_mag = omega * 0.25 * 1e-200;
    let opt_mag = opt_l1.dv_dvalue.norm();
    assert!(
        opt_mag > 0.0 && (opt_mag - expected_opt_mag).abs() / expected_opt_mag < 1e-6,
        "optimizer L1 sensitivity underflowed or mis-scaled: got {opt_mag:e}, expected {expected_opt_mag:e}"
    );
    // Also verify run_sens and adjoint_ac_sensitivities agree on the exact same circuit.
    let deck_opt = parse_nonlinear(
        "* optimizer vs sens parity on equilibrated small-L circuit\n\
         V1 s 0 AC 1\n\
         R1 s p 1e200\n\
         L1 p 0 1e-300\n\
         L2 q 0 1e-300\n\
         R2 q 0 50\n\
         K1 L1 L2 0.5\n\
         .sens V(q) AC lin 1 1k 1k\n\
         .end",
    )
    .unwrap();
    let SensitivityResult::Ac(pts_opt) = deck_opt.run_sens(NewtonOptions::default()).unwrap()
    else {
        panic!("expected AC sensitivity result");
    };
    let sens_l1 = pts_opt[0]
        .entries
        .iter()
        .find(|e| e.part_name.eq_ignore_ascii_case("L1"))
        .unwrap();
    assert!(
        (opt_l1.dv_dvalue - sens_l1.sensitivity).norm() <= expected_opt_mag * 1e-6,
        "optimizer ({:?}) and run_sens ({:?}) disagreed",
        opt_l1.dv_dvalue,
        sens_l1.sensitivity
    );
}

#[test]
fn r18_followup_r18k_6_partial_constant_non_passive_subset_in_parameterized_component() {
    let base = "V1 a 0 1\nR1 a 0 1k\n";
    let cases = [
        // Non-passive constant triangle {L1, L2, L3} sharing L3 with parameterized K34 L3 L4 {k}
        format!(
            ".subckt bad w x y z params: k=0.1x\n\
             L1 w 0 1u\nL2 x 0 1u\nL3 y 0 1u\nL4 z 0 1u\n\
             K12 L1 L2 0.8\nK23 L2 L3 0.8\nK13 L1 L3 -0.8\nK34 L3 L4 {{k}}\n\
             .ends\n{base}.end"
        ),
        // Non-passive constant chain {L1, L2, L3} (L1-L3 uncoupled = 0, det = 1 - 0.64 - 0.64 < 0)
        // sharing L3 with parameterized K34 L3 L4 {k}
        format!(
            ".subckt bad w x y z params: k=0.1x\n\
             L1 w 0 1u\nL2 x 0 1u\nL3 y 0 1u\nL4 z 0 1u\n\
             K12 L1 L2 0.8\nK23 L2 L3 0.8\nK34 L3 L4 {{k}}\n\
             .ends\n{base}.end"
        ),
        // Non-passive constant triangle {L1, L2, L3} where EVERY vertex touches a parameterized edge
        format!(
            ".subckt bad a1 a2 a3 a4 a5 a6 params: k=0.1x\n\
             L1 a1 0 1u\nL2 a2 0 1u\nL3 a3 0 1u\nL4 a4 0 1u\nL5 a5 0 1u\nL6 a6 0 1u\n\
             K12 L1 L2 0.8\nK23 L2 L3 0.8\nK13 L1 L3 -0.8\n\
             K14 L1 L4 {{k}}\nK25 L2 L5 {{k}}\nK36 L3 L6 {{k}}\n\
             .ends\n{base}.end"
        ),
    ];
    for deck in cases {
        let err = parse(&deck)
            .expect_err(&format!(
                "expected non-passive constant subset error for:\n{deck}"
            ))
            .to_string();
        assert!(err.contains("energy"), "unexpected error '{err}'");
    }
}

#[test]
fn r18_followup_r18k_1_mangled_slash_scope_id_isolation() {
    // Top-level K/F targeting the new `{kind}_{path}_{base}/{scope_id}` name must be rejected.
    let cross_k_new = "* cross-scope K with new mangled name\n\
        .subckt pair a b\n\
        L1 a 0 1u\n\
        L2 b 0 1u\n\
        .ends\n\
        V1 s 0 1\n\
        R1 s a 10\n\
        R2 b 0 10\n\
        X1 a b pair\n\
        K1 L_X1_1/1 L_X1_2/1 0.5\n\
        .end";
    assert!(parse_nonlinear(cross_k_new).is_err());

    // Top-level part literally named `L_X1_1/1` colliding with X1's L1 must be rejected in both orders.
    let collide_after = "* top-level colliding part after X1\n\
        .subckt one a\n\
        L1 a 0 1u\n\
        .ends\n\
        V1 s 0 1\n\
        R1 s a 10\n\
        X1 a one\n\
        L_X1_1/1 a 0 1u\n\
        .end";
    assert!(parse_nonlinear(collide_after).is_err());

    let collide_before = "* top-level colliding part before X1\n\
        .subckt one a\n\
        L1 a 0 1u\n\
        .ends\n\
        V1 s 0 1\n\
        R1 s a 10\n\
        L_X1_1/1 a 0 1u\n\
        X1 a one\n\
        .end";
    assert!(parse_nonlinear(collide_before).is_err());
}
