//! Regression tests for Round 19 `electra-circuit` fixes (R19-1, R19-2, R19-4).

use electra_circuit::components::SolarCell;
use electra_circuit::nonlinear::{NewtonOptions, NonlinearCircuit};
use electra_circuit::optimize::adjoint_dc_sensitivities;
use electra_circuit::{ElectricCurrent, ElectricPotential, ElectricalImpedance, parse};

#[test]
fn r19_4_solar_cell_guards_subnormal_rs_nan_rsh_and_non_finite_brackets() {
    let base = SolarCell {
        photocurrent: ElectricCurrent::from_base(5.0),
        i_s: ElectricCurrent::from_base(1e-10),
        v_th_eff: 0.026,
        r_s: ElectricalImpedance::from_base(0.0),
        r_sh: ElectricalImpedance::from_base(500.0),
    };
    let ideal_i = base
        .current_at(ElectricPotential::from_base(0.5))
        .into_base();

    // Subnormal positive R_s where rs != 0.0 yet !rs.recip().is_finite() must fall back to ideal R_s = 0.
    let subnormal_rs = SolarCell {
        r_s: ElectricalImpedance::from_base(1e-320),
        ..base
    };
    let sub_i = subnormal_rs
        .current_at(ElectricPotential::from_base(0.5))
        .into_base();
    assert!(
        sub_i.is_finite() && (sub_i - ideal_i).abs() <= 1e-12,
        "subnormal R_s should match ideal R_s=0: got {sub_i}, expected {ideal_i}"
    );

    // NaN R_sh must return NaN instead of silently turning into G_sh = 0.
    let nan_rsh = SolarCell {
        r_sh: ElectricalImpedance::from_base(f64::NAN),
        ..base
    };
    assert!(
        nan_rsh
            .current_at(ElectricPotential::from_base(0.5))
            .into_base()
            .is_nan(),
        "NaN R_sh must yield NaN current"
    );

    // +inf R_sh remains valid (open-circuit shunt, G_sh = 0).
    let inf_rsh = SolarCell {
        r_sh: ElectricalImpedance::from_base(f64::INFINITY),
        ..base
    };
    assert!(
        inf_rsh
            .current_at(ElectricPotential::from_base(0.5))
            .into_base()
            .is_finite(),
        "+inf R_sh should remain valid"
    );

    // NaN i_s and NaN r_s must return NaN rather than being clamped to 0.0 by f64::max.
    let nan_is = SolarCell {
        i_s: ElectricCurrent::from_base(f64::NAN),
        ..base
    };
    assert!(
        nan_is
            .current_at(ElectricPotential::from_base(0.5))
            .into_base()
            .is_nan()
    );
    let nan_rs = SolarCell {
        r_s: ElectricalImpedance::from_base(f64::NAN),
        ..base
    };
    assert!(
        nan_rs
            .current_at(ElectricPotential::from_base(0.5))
            .into_base()
            .is_nan()
    );

    // Extreme values producing non-finite bracket endpoints must return NaN without panicking in clamp().
    let huge_bracket = SolarCell {
        photocurrent: ElectricCurrent::from_base(1e308),
        i_s: ElectricCurrent::from_base(1e308),
        v_th_eff: 0.026,
        r_s: ElectricalImpedance::from_base(1.0),
        r_sh: ElectricalImpedance::from_base(1.0),
    };
    assert!(
        huge_bracket
            .current_at(ElectricPotential::from_base(-1e308))
            .into_base()
            .is_nan(),
        "overflowing bracket must return NaN without panicking"
    );
}

#[test]
fn r19_1_adjoint_dc_sensitivities_respects_non_unit_column_equilibration() {
    // High-impedance divider (1e9 / 2e9 Ohm) forces non-unit MNA column equilibration scales
    // (`units[0][out] != 1.0`), exposing the inverted `1.0 / units[0][out]` bug.
    let deck = "\
        V1 in 0 10\n\
        R1 in mid 1e9\n\
        R2 mid out 2e9\n\
        R3 out 0 3e9\n";
    let net = NonlinearCircuit::new(parse(deck).expect("parse divider"));
    let ss = net
        .small_signal(NewtonOptions::default())
        .expect("DC small-signal");

    // Single-ended output V(out): V_out = 10 * R3 / (R1 + R2 + R3) = 5.0 V.
    // dV_out/dR1 = -10 * R3 / (R1 + R2 + R3)^2 = -30 / 36e9 = -8.333333333333333e-10 V/Ohm.
    // dV_out/dR3 =  10 * (R1 + R2) / (R1 + R2 + R3)^2 = +30 / 36e9 = +8.333333333333333e-10 V/Ohm.
    let sens_se = adjoint_dc_sensitivities(&ss, "out", None).expect("single-ended adjoint DC");
    let find = |entries: &[electra_circuit::optimize::AdjointPartSensitivity], name: &str| {
        entries
            .iter()
            .find(|e| e.part_name.eq_ignore_ascii_case(name))
            .expect(name)
            .dv_dvalue
            .re
    };
    let r_sum = 6e9_f64;
    let exp_r1 = -10.0 * 3e9 / (r_sum * r_sum);
    let exp_r3 = 10.0 * 3e9 / (r_sum * r_sum);
    let got_r1 = find(&sens_se, "R1");
    let got_r3 = find(&sens_se, "R3");
    assert!(
        (got_r1 - exp_r1).abs() / exp_r1.abs() < 1e-10,
        "R1 DC sensitivity mismatch: got {got_r1:e}, expected {exp_r1:e}"
    );
    assert!(
        (got_r3 - exp_r3).abs() / exp_r3.abs() < 1e-10,
        "R3 DC sensitivity mismatch: got {got_r3:e}, expected {exp_r3:e}"
    );

    // Differential output V(mid) - V(out) = 10 * R2 / (R1 + R2 + R3) = 20/6 V.
    // d(V_mid - V_out)/dR2 = 10 * (R1 + R3) / (R1 + R2 + R3)^2 = 40 / 36e9.
    let sens_diff =
        adjoint_dc_sensitivities(&ss, "mid", Some("out")).expect("differential adjoint DC");
    let exp_diff_r2 = 10.0 * 4e9 / (r_sum * r_sum);
    let got_diff_r2 = find(&sens_diff, "R2");
    assert!(
        (got_diff_r2 - exp_diff_r2).abs() / exp_diff_r2.abs() < 1e-10,
        "differential R2 DC sensitivity mismatch: got {got_diff_r2:e}, expected {exp_diff_r2:e}"
    );
}

#[test]
fn r19_2_subckt_passivity_catches_constant_2path_and_4cycle_with_dangling_param_edges() {
    // Constant non-passive 2-path (L1-L2 = 0.8, L2-L3 = 0.8 -> min eigenvalue 1 - 0.8*sqrt(2) < 0)
    // plus a dangling parameterized coupling K34 L3 L4 {k} where L4 is outside const_verts.
    let active_2path = "\
        * active 2-path with dangling param edge\n\
        .subckt bad_2path a b params: k=0.1x\n\
        L1 a b 1m\n\
        L2 a b 1m\n\
        L3 a b 1m\n\
        L4 a b 1m\n\
        K12 L1 L2 0.8\n\
        K23 L2 L3 0.8\n\
        K34 L3 L4 {k}\n\
        .ends\n\
        V1 n1 0 1\n\
        R1 n1 0 1k\n\
        .end\n";
    let err_2path = parse(active_2path)
        .expect_err("constant non-passive 2-path with dangling parameterized edge must be rejected")
        .to_string();
    assert!(
        err_2path.contains("energy"),
        "expected passivity error, got: {err_2path}"
    );

    // Constant non-passive 4-cycle (all edges 0.6 -> min eigenvalue 1 - 2*0.6 = -0.2 < 0)
    // with dangling parameterized edges touching every vertex of the 4-cycle.
    let active_4cycle = "\
        * active 4-cycle with dangling param edges on all 4 vertices\n\
        .subckt bad_4cycle a b params: k=0.1x\n\
        L1 a b 1m\n\
        L2 a b 1m\n\
        L3 a b 1m\n\
        L4 a b 1m\n\
        L5 a b 1m\n\
        L6 a b 1m\n\
        L7 a b 1m\n\
        L8 a b 1m\n\
        K12 L1 L2 0.6\n\
        K23 L2 L3 0.6\n\
        K34 L3 L4 0.6\n\
        K41 L4 L1 0.6\n\
        K15 L1 L5 {k}\n\
        K26 L2 L6 {k}\n\
        K37 L3 L7 {k}\n\
        K48 L4 L8 {k}\n\
        .ends\n\
        V1 n1 0 1\n\
        R1 n1 0 1k\n\
        .end\n";
    let err_4cycle = parse(active_4cycle)
        .expect_err(
            "constant non-passive 4-cycle with dangling parameterized edges must be rejected",
        )
        .to_string();
    assert!(
        err_4cycle.contains("energy"),
        "expected passivity error, got: {err_4cycle}"
    );

    // Active constant 2-path inside a component that ALSO has internal parameterized edges
    // touching unrelated constant vertices (none of the 2-path's 3 pairs are parameterized).
    let active_2path_with_internal_param = "\
        * active 2-path with internal param edges\n\
        .subckt bad_internal a b params: k=0.1x\n\
        L1 a b 1m\n\
        L2 a b 1m\n\
        L3 a b 1m\n\
        L4 a b 1m\n\
        L5 a b 1m\n\
        L6 a b 1m\n\
        K12 L1 L2 0.8\n\
        K23 L2 L3 0.8\n\
        K45 L4 L5 0.1\n\
        K56 L5 L6 0.1\n\
        K14 L1 L4 {k}\n\
        K25 L2 L5 {k}\n\
        K36 L3 L6 {k}\n\
        .ends\n\
        V1 n1 0 1\n\
        R1 n1 0 1k\n\
        .end\n";
    let err_internal = parse(active_2path_with_internal_param)
        .expect_err(
            "constant non-passive 2-path alongside internal parameterized edges must be rejected",
        )
        .to_string();
    assert!(
        err_internal.contains("energy"),
        "expected passivity error, got: {err_internal}"
    );

    // Passive constant edges plus parameterized closing edge (can be passive at k=0.5) must parse!
    let valid_param = "\
        * valid parameterized triangle\n\
        .subckt ok_tri a b params: k=0.5x\n\
        L1 a b 1m\n\
        L2 a b 1m\n\
        L3 a b 1m\n\
        K12 L1 L2 0.8\n\
        K23 L2 L3 0.8\n\
        K13 L1 L3 {k}\n\
        .ends\n\
        V1 n1 0 1\n\
        R1 n1 0 1k\n\
        .end\n";
    assert!(
        parse(valid_param).is_ok(),
        "potentially passive parameterized triangle must remain accepted"
    );
}
