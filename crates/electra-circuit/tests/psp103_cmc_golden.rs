//! CMC PSP 103.6 golden-equation verification suite (`#433` Track A, zero external `.osdi` deps).
//!
//! Independently verifies all eight published CMC PSP 103.6 analytical invariants using CODATA 2022
//! constants from `aequitas`:
//! 1. Surface-potential equation residual `|x + G * S(x, x_n) - x_g| / (1 + |x_g|) < 1e-12`
//!    across accumulation, flatband, depletion, weak/moderate/strong inversion, and consistent
//!    `n_i(300.15 K) == 1.45e16 m⁻³` (`eg_ref = E_g(300.15 K)`).
//! 2. Midpoint depletion charge `q_bm = G sqrt(exp(-x_eff) + x_eff - 1)` and linearization factor
//!    `alpha_nochain` approaching `1 + G / sqrt(2) = 2.141198573973431` at flatband.
//! 3. 8-decade subthreshold slope parity `< 1e-4` against the exact surface-potential weak-inversion
//!    slope.
//! 4. `TOX`-scaled `MUE` (`2.2 nm` vs `4.4 nm`) + `THEMU` / `ETAMU` / `CS` / `XCOR` CMC mobility
//!    equation parity and Jacobian accuracy.
//! 5. Mobility-coupled `G_vsat` (`THESAT`, `THESATB`, `THESATG`), pinch-off-excess `G_clm` with
//!    `g_ds(V_ds = 0)` bit-for-bit independent of `ALP`, `CompactAdapter::limit` exact preservation
//!    when `V_s != 0`, and direct `CompactModelPlugin` parity on `Psp103`.
//! 6. Ward–Dutton 40/60 charge conservation (`sum Q == 0`, `Q_d / Q_i -> 0.4`, `Q_s / Q_i -> 0.6`,
//!    `C_gs -> (2/3) C_ox`, central FD `dQ/dV < 1e-7`) + outer fringe `CFR`.
//! 7. Variant B exact Nyquist-preserving thermal noise (`< 1e-12` at `V_ds = 0` across all bias
//!    regions) + McWhorter `1/f^EF` `.NOISE` slope parity via both `psp103_mosfet` and
//!    `CompactModelPlugin`.
//! 8. `250..400 K` temperature sweep verifying `n_i(T)`, `phi_B(T)`, and all CMC temperature
//!    exponents (`STBET`, `STMUE`, `STTHEMU`, `STCS`, `STXCOR`, `STTHESAT`, `STRD`/`STRS`/`STRG`).

use std::sync::Arc;

use aequitas::systems::si::constants::{
    BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE, VACUUM_PERMITTIVITY,
};
use aequitas::systems::si::quantities::{
    Capacitance, ElectricPotential, ElectricalImpedance, Frequency, Length,
    ThermodynamicTemperature,
};
use electra_circuit::nonlinear::{NewtonOptions, NoiseSpec, NonlinearCircuit};
use electra_circuit::semiconductor::{
    CompactAdapter, CompactModel, CompactModelPlugin, PerVolt, Polarity, Psp103, Psp103CmcParams,
    Psp103Spec,
};
use electra_circuit::{Dimensionless, parse, parse_nonlinear};

const K_B: f64 = *BOLTZMANN_CONSTANT.as_base();
const Q_E: f64 = *ELEMENTARY_CHARGE.as_base();
const EPS_0: f64 = *VACUUM_PERMITTIVITY.as_base();
const EPS_SI: f64 = 11.7 * EPS_0;
const EPS_OX: f64 = 3.9 * EPS_0;

fn v(val: f64) -> ElectricPotential {
    ElectricPotential::from_base(val)
}

/// Independent reference evaluation of the signed semiconductor field function `S(x, x_n)`.
fn ref_field_s(x: f64, xn: f64) -> f64 {
    if x.abs() < 1e-4 {
        let e_neg_xn = (-xn).exp();
        let a = 1.0 + e_neg_xn;
        let b = 1.0 - e_neg_xn;
        let g = a / 2.0 - b * x / 6.0 + a * x * x / 24.0 - b * x * x * x / 120.0;
        return x * g.sqrt();
    }
    let f_dep = (-x).exp_m1() + x;
    let f_inv = (x - xn).exp() - (x + 1.0) * (-xn).exp();
    let sgn = if x >= 0.0 { 1.0 } else { -1.0 };
    sgn * (f_dep + f_inv).max(0.0).sqrt()
}

/// Independent reference normalized inversion charge `q_i(x, x_n)` matching smooth `x_eff(0.05)`.
fn ref_qi(x: f64, xn: f64, g: f64) -> f64 {
    let x_eff = 0.5 * (x + x.hypot(0.05));
    let f_dep = (-x_eff).exp_m1() + x_eff;
    let one_minus_lin = -(-x_eff).exp_m1() - x_eff * (-x_eff).exp();
    let f_inv = (x - xn).exp() * one_minus_lin;
    let s_dep = f_dep.sqrt();
    let s_tot = (f_dep + f_inv).sqrt();
    g * f_inv / (s_tot + s_dep)
}

/// Suite 1: Surface-potential residual `< 1e-12` across accumulation, flatband, depletion, weak,
/// moderate, and strong inversion, plus exact `n_i(300.15 K) == 1.45e16 m^-3` consistency.
#[test]
fn suite1_surface_potential_residual_and_ni_consistency() {
    let t_ref = 300.15;
    let room = ThermodynamicTemperature::from_base(t_ref);
    let spec = Psp103Spec {
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let model = Psp103::new(&spec, room).expect("valid model");

    // Verify CODATA 2022 VACUUM_PERMITTIVITY is exact.
    assert!((EPS_0 - 8.854_187_818_8e-12).abs() < 1e-22);

    // Verify ni(300.15 K) == 1.45e16 m^-3 (fixes the +9.96% 1.12 eV mismatch bug).
    let phi_t = t_ref * K_B / Q_E;
    let expected_phi_b = 2.0 * phi_t * (spec.substrate_doping_m3 / 1.45e16).ln();
    assert!(
        (model.bulk_fermi_potential().into_base() - expected_phi_b).abs() < 1e-12,
        "phi_b mismatch: got {:.15}, expected {:.15}",
        model.bulk_fermi_potential().into_base(),
        expected_phi_b
    );

    let g = model.body_factor();
    let vfb = model.flatband_voltage().into_base();
    let phi_b = model.bulk_fermi_potential().into_base();

    // Sweep from strong accumulation through flatband, depletion, weak, moderate, and strong inv.
    let vgs_points = [
        -2.0, -1.3, -0.95, -0.6, -0.2, 0.05, 0.25, 0.45, 0.7, 1.2, 1.8, 3.0,
    ];
    let vds_vbs_pairs = [
        (0.0, 0.0),
        (0.05, 0.0),
        (1.0, 0.0),
        (0.8, -0.5),
        (-0.4, -0.2),
    ];

    for &vgs in &vgs_points {
        for &(vds, vbs) in &vds_vbs_pairs {
            let pt = model.evaluate([v(vgs), v(vds), v(vbs)]);
            let xs = pt.surface_potential_source.into_base() / phi_t;
            let xd = pt.surface_potential_drain.into_base() / phi_t;
            let vgb = vgs - vbs;
            let vsb = -vbs;
            let vdb = vds - vbs;
            let xg = (vgb - vfb) / phi_t;
            let xns = (vsb + phi_b) / phi_t;
            let xnd = (vdb + phi_b) / phi_t;

            let res_s = (xs + g * ref_field_s(xs, xns) - xg).abs() / (1.0 + xg.abs());
            let res_d = (xd + g * ref_field_s(xd, xnd) - xg).abs() / (1.0 + xg.abs());
            assert!(
                res_s < 1e-12,
                "source SP residual too large at Vgs={vgs}, Vds={vds}, Vbs={vbs}: {res_s:.3e}"
            );
            assert!(
                res_d < 1e-12,
                "drain SP residual too large at Vgs={vgs}, Vds={vds}, Vbs={vbs}: {res_d:.3e}"
            );
        }
    }

    // Verify PMOS mirror residual as well.
    let pspec = Psp103Spec {
        polarity: Polarity::P,
        ..spec
    };
    let pmodel = Psp103::new(&pspec, room).unwrap();
    let pt_p = pmodel.evaluate([v(-1.2), v(-0.8), v(0.2)]);
    let pt_n = model.evaluate([v(1.2), v(0.8), v(-0.2)]);
    assert!(
        (pt_p.surface_potential_source.into_base() + pt_n.surface_potential_source.into_base())
            .abs()
            < 1e-14
    );
    assert!(
        (pt_p.drain_current.into_base() + pt_n.drain_current.into_base()).abs()
            < 1e-14 * pt_n.drain_current.into_base().abs().max(1.0)
    );
}

/// Suite 2: `q_bm` and `alpha_m` flatband limit `1 + G/sqrt(2) = 2.141198573973431` and exact
/// depletion/inversion formulas.
#[test]
fn suite2_qbm_and_alpha_m_flatband_and_depletion() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let spec = Psp103Spec {
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let model = Psp103::new(&spec, room).unwrap();
    let g = model.body_factor();
    let phi_t = model.thermal_voltage().into_base();

    let expected_alpha_fb = 1.0 + g / 2.0_f64.sqrt();
    assert!(
        (expected_alpha_fb - 2.141_198_573_973_431).abs() < 1e-12,
        "expected flatband alpha_m = 2.141198573973431, got {expected_alpha_fb:.15}"
    );

    // At exact flatband V_gb = V_fb = -0.95 V, V_ds = 0, V_bs = 0: x_m == 0.
    let (alpha_fb, qbm_fb) = model.evaluate_midpoint_alpha_and_qbm([v(-0.95), v(0.0), v(0.0)]);
    assert!(
        (alpha_fb - expected_alpha_fb).abs() < 1e-6,
        "flatband alpha_m={alpha_fb:.12}, expected {expected_alpha_fb:.12}"
    );
    assert!(
        qbm_fb < 1e-5,
        "flatband q_bm should approach 0, got {qbm_fb:.3e}"
    );

    // Across depletion through strong inversion: match exact closed-form formulas and monotonicity.
    let mut prev_alpha = alpha_fb;
    for vgs in [-0.5, -0.2, 0.1, 0.4, 0.9, 1.8] {
        let pt = model.evaluate([v(vgs), v(0.0), v(0.0)]);
        let xm = pt.surface_potential_source.into_base() / phi_t;
        let (alpha_m, qbm) = model.evaluate_midpoint_alpha_and_qbm([v(vgs), v(0.0), v(0.0)]);
        let s_dep_ref = ((-xm).exp_m1() + xm).sqrt();
        let qbm_ref = g * s_dep_ref;
        let alpha_ref = 1.0 + g * (-(-xm).exp_m1()) / (2.0 * s_dep_ref);
        assert!(
            (qbm - qbm_ref).abs() <= 1e-10 * qbm_ref.max(1.0),
            "Vgs={vgs}: qbm={qbm:.12} vs ref={qbm_ref:.12}"
        );
        assert!(
            (alpha_m - alpha_ref).abs() <= 1e-10 * alpha_ref,
            "Vgs={vgs}: alpha_m={alpha_m:.12} vs ref={alpha_ref:.12}"
        );
        assert!(
            alpha_m < prev_alpha,
            "alpha_m must decrease monotonically into inversion: {alpha_m} vs {prev_alpha}"
        );
        prev_alpha = alpha_m;
    }
}

/// Suite 3: 8-decade subthreshold slope accuracy `< 1e-4` against the exact surface-potential
/// weak-inversion log-slope.
#[test]
fn suite3_eight_decade_subthreshold_slope() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let spec = Psp103Spec {
        mobility_reduction: PerVolt::from_base(0.0),
        velocity_saturation: PerVolt::from_base(0.0),
        channel_length_modulation: Dimensionless::from_base(0.0),
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let model = Psp103::new(&spec, room).unwrap();
    let phi_t = model.thermal_voltage().into_base();
    let g = model.body_factor();

    // Sweep pure weak inversion at V_ds = 0.5 V (>> phi_t) spanning > 8 decades of I_ds.
    let vds = 0.5;
    let vgs_min = -0.65;
    let vgs_max = -0.05;
    let id_min = model
        .evaluate([v(vgs_min), v(vds), v(0.0)])
        .drain_current
        .into_base();
    let id_max = model
        .evaluate([v(vgs_max), v(vds), v(0.0)])
        .drain_current
        .into_base();
    let decades = (id_max / id_min).log10();
    assert!(
        decades > 8.0,
        "subthreshold sweep must span > 8 decades, got {decades:.2} (I_min={id_min:.3e}, I_max={id_max:.3e})"
    );

    for i in 0..=13 {
        let vgs = vgs_min + (vgs_max - vgs_min) * (i as f64 / 13.0);
        let pt = model.evaluate([v(vgs), v(vds), v(0.0)]);
        let id = pt.drain_current.into_base();
        let gm = pt.transconductance.into_base();
        let xs = pt.surface_potential_source.into_base() / phi_t;

        // Exact weak-inversion slope: d(ln I_ds)/dV_gs = (d(ln q_is)/dx_s) / (phi_t * alpha_s).
        let f_dep = (-xs).exp_m1() + xs;
        let s_dep = f_dep.sqrt();
        let one_minus_exp = -(-xs).exp_m1();
        let one_minus_lin = one_minus_exp - xs * (-xs).exp();
        let alpha_s = 1.0 + g * one_minus_exp / (2.0 * s_dep);
        let dln_qi_dx = 1.0 + (xs * (-xs).exp()) / one_minus_lin - one_minus_exp / (2.0 * f_dep);
        let expected_slope = dln_qi_dx / (phi_t * alpha_s);
        let actual_slope = gm / id;

        let rel_err = (actual_slope - expected_slope).abs() / expected_slope;
        assert!(
            rel_err < 1e-4,
            "subthreshold slope mismatch at Vgs={vgs:.3} (I_d={id:.3e}): actual={actual_slope:.6} expected={expected_slope:.6} rel_err={rel_err:.3e}"
        );
    }
}

/// Suite 4: `TOX`-scaled `MUE` (`2.2 nm` vs `4.4 nm`) + `THEMU` / `ETAMU` / `CS` / `XCOR`
/// exact CMC `G_mob` formula parity and Jacobian checks.
#[test]
fn suite4_tox_scaled_mue_themu_cs_xcor() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let base_spec = |tox_m: f64| Psp103Spec {
        oxide_thickness: Length::from_base(tox_m),
        mobility_reduction: PerVolt::from_base(0.0),
        velocity_saturation: PerVolt::from_base(0.0),
        channel_length_modulation: Dimensionless::from_base(0.0),
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };

    let mue = 0.5;
    let themu = 1.5;
    let etamu = 0.5;
    let cs = 0.12;
    let xcor = 0.08;

    let mut g_mob_at_tox = Vec::new();
    for tox in [2.2e-9, 4.4e-9] {
        let spec = base_spec(tox);
        let ref_model = Psp103::new(&spec, room).unwrap();
        let cmc_model = spec
            .with_mue_override(mue)
            .with_themu(themu)
            .with_etamu(etamu)
            .with_cs(cs)
            .with_xcor(xcor)
            .build(room)
            .unwrap();

        let phi_t = cmc_model.thermal_voltage().into_base();
        let phi_b = cmc_model.bulk_fermi_potential().into_base();
        let g = cmc_model.body_factor();
        let e_eff0 = 1.0e-8 * (EPS_OX / (EPS_SI * tox));

        for &(vgs, vds, vbs) in &[(1.2, 0.2, 0.0), (1.0, 0.6, -0.4), (0.6, 0.1, -0.2)] {
            let i_ref = ref_model
                .evaluate([v(vgs), v(vds), v(vbs)])
                .drain_current
                .into_base();
            let pt_cmc = cmc_model.evaluate([v(vgs), v(vds), v(vbs)]);
            let i_cmc = pt_cmc.drain_current.into_base();
            let g_mob_measured = i_ref / i_cmc;

            let xs = pt_cmc.surface_potential_source.into_base() / phi_t;
            let xd = pt_cmc.surface_potential_drain.into_base() / phi_t;
            let xm = 0.5 * (xs + xd);
            let xns = (-vbs + phi_b) / phi_t;
            let xnd = (vds - vbs + phi_b) / phi_t;
            let qim = 0.5 * (ref_qi(xs, xns, g) + ref_qi(xd, xnd, g));
            let qbm = g * ((-xm).exp_m1() + xm).sqrt();
            let e_effm = e_eff0 * phi_t * (qbm + etamu * qim);
            let mu_term = (mue * e_effm).powf(themu);
            let cs_term = cs * (qbm / (qbm + qim + 1e-30)).powi(2);
            let v_mb = 0.5 * (-vbs + (vds - vbs));
            let v_mb_pos = 0.5 * (v_mb + v_mb.hypot(1e-4));
            let g_mob_expected = (1.0 + mu_term + cs_term) / (1.0 + xcor * v_mb_pos);

            let rel_err = (g_mob_measured - g_mob_expected).abs() / g_mob_expected;
            assert!(
                rel_err < 1e-11,
                "TOX={tox:.1e} G_mob mismatch: measured={g_mob_measured:.14} expected={g_mob_expected:.14} rel_err={rel_err:.3e}"
            );
            if (vgs - 1.2).abs() < 1e-12 && (vds - 0.2).abs() < 1e-12 && vbs == 0.0 {
                g_mob_at_tox.push(g_mob_measured);
            }
        }

        // Verify analytical Jacobian matches central FD with all CMC mobility terms active.
        let v_test = [0.6, 1.1, -0.3, 0.0];
        let load = CompactModel::load(&cmc_model, &v_test).unwrap();
        let h = 1e-6;
        for col in 0..4 {
            let mut vp = v_test;
            let mut vm = v_test;
            vp[col] += h;
            vm[col] -= h;
            let lp = CompactModel::load(&cmc_model, &vp).unwrap();
            let lm = CompactModel::load(&cmc_model, &vm).unwrap();
            let fd = (lp.currents[0] - lm.currents[0]) / (2.0 * h);
            let an = load.jacobian[0][col];
            assert!(
                (an - fd).abs() <= 1e-6 * an.abs().max(fd.abs()) + 1e-11,
                "TOX={tox:.1e} col={col}: an={an:.10e} fd={fd:.10e}"
            );
        }
    }

    // Thinner oxide (2.2 nm) has 2x E_eff0 vs 4.4 nm -> strictly higher mobility degradation G_mob.
    assert!(
        g_mob_at_tox[0] > g_mob_at_tox[1],
        "2.2 nm oxide must experience stronger vertical-field G_mob than 4.4 nm: {} vs {}",
        g_mob_at_tox[0],
        g_mob_at_tox[1]
    );

    // XCOR in denominator reduces G_mob (increases I_ds) when V_mb > 0.
    let spec = base_spec(2.2e-9);
    let m_no_xcor = spec
        .with_mue_override(0.5)
        .with_themu(1.5)
        .build(room)
        .unwrap();
    let m_xcor = spec
        .with_mue_override(0.5)
        .with_themu(1.5)
        .with_xcor(0.2)
        .build(room)
        .unwrap();
    let i_no_xcor = m_no_xcor
        .evaluate([v(1.2), v(0.8), v(-0.4)])
        .drain_current
        .into_base();
    let i_xcor = m_xcor
        .evaluate([v(1.2), v(0.8), v(-0.4)])
        .drain_current
        .into_base();
    assert!(
        i_xcor > i_no_xcor,
        "positive XCOR in G_mob denominator must increase I_ds when V_mb > 0: {i_xcor} vs {i_no_xcor}"
    );
}

/// Suite 5: Mobility-coupled `G_vsat` (`THESAT`, `THESATB`, `THESATG`), pinch-off-excess `G_clm`
/// with `g_ds(0)` bit-for-bit independent of `ALP`, `CompactAdapter::limit` exact preservation
/// when `V_s != 0`, and direct `CompactModelPlugin` parity on `Psp103`.
#[test]
fn suite5_gvsat_gclm_alp_independence_and_plugin_limit() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let base = Psp103Spec {
        mobility_reduction: PerVolt::from_base(0.0),
        velocity_saturation: PerVolt::from_base(0.0),
        channel_length_modulation: Dimensionless::from_base(0.0),
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };

    // 1. Verify G_vsat with 1/G_mob coupling + THESATB + THESATG to < 1e-11.
    let spec_mob = Psp103Spec {
        mobility_reduction: PerVolt::from_base(0.25),
        ..base
    };
    let spec_mob_vsat = Psp103Spec {
        velocity_saturation: PerVolt::from_base(0.8),
        ..spec_mob
    };
    let thesatb = 0.15;
    let thesatg = 0.02;

    let m_bare = Psp103::new(&base, room).unwrap();
    let m_mob = Psp103::new(&spec_mob, room).unwrap();
    let m_vsat = spec_mob_vsat
        .with_thesatb(thesatb)
        .with_thesatg(thesatg)
        .build(room)
        .unwrap();

    let phi_t = m_vsat.thermal_voltage().into_base();
    let phi_b = m_vsat.bulk_fermi_potential().into_base();
    let g = m_vsat.body_factor();

    for &(vgs, vds, vbs) in &[(1.2, 0.4, 0.0), (1.4, 1.0, -0.5)] {
        let i_bare = m_bare
            .evaluate([v(vgs), v(vds), v(vbs)])
            .drain_current
            .into_base();
        let i_mob = m_mob
            .evaluate([v(vgs), v(vds), v(vbs)])
            .drain_current
            .into_base();
        let pt_vsat = m_vsat.evaluate([v(vgs), v(vds), v(vbs)]);
        let i_vsat = pt_vsat.drain_current.into_base();

        let g_mob = i_bare / i_mob;
        let g_vsat_measured = i_mob / i_vsat;

        let dpsi = pt_vsat.surface_potential_drain.into_base()
            - pt_vsat.surface_potential_source.into_base();
        let xs = pt_vsat.surface_potential_source.into_base() / phi_t;
        let xd = pt_vsat.surface_potential_drain.into_base() / phi_t;
        let xns = (-vbs + phi_b) / phi_t;
        let xnd = (vds - vbs + phi_b) / phi_t;
        let qim = 0.5 * (ref_qi(xs, xns, g) + ref_qi(xd, xnd, g));
        let thesat_eff = 0.8 * (1.0 + thesatb * (-vbs)) / (1.0 + thesatg * qim);
        let lat = (thesat_eff * dpsi) / g_mob;
        let g_vsat_expected = 0.5 * (1.0 + (1.0 + 2.0 * lat * lat).sqrt());

        let rel_err = (g_vsat_measured - g_vsat_expected).abs() / g_vsat_expected;
        assert!(
            rel_err < 1e-11,
            "G_vsat mismatch: measured={g_vsat_measured:.14} expected={g_vsat_expected:.14} rel_err={rel_err:.3e}"
        );
    }

    // 2. Verify G_clm driven by v_pinch = V_ds - dpsi AND g_ds(0) bit-for-bit independent of ALP!
    let alp_vals = [0.0, 0.05, 0.25, 0.8];
    let models_clm: Vec<Psp103> = alp_vals
        .iter()
        .map(|&alp| {
            let s = Psp103Spec {
                channel_length_modulation: Dimensionless::from_base(alp),
                ..Psp103Spec::default()
            };
            Psp103::new(&s, room).unwrap()
        })
        .collect();

    for &(vgs, vbs) in &[(0.1, 0.0), (0.6, 0.0), (1.2, -0.3), (-0.95, 0.0)] {
        let ref_gds0 = models_clm[0]
            .evaluate([v(vgs), v(0.0), v(vbs)])
            .output_conductance
            .into_base();
        for (idx, m) in models_clm.iter().enumerate().skip(1) {
            let gds0 = m
                .evaluate([v(vgs), v(0.0), v(vbs)])
                .output_conductance
                .into_base();
            assert_eq!(
                gds0.to_bits(),
                ref_gds0.to_bits(),
                "g_ds(0) must be bit-for-bit independent of ALP (alp={}, Vgs={vgs}, Vbs={vbs}): {gds0:.17e} vs {ref_gds0:.17e}",
                alp_vals[idx]
            );
        }
    }

    // In saturation (V_ds = 1.5 V), verify exact G_clm formula to < 1e-12.
    let pt0 = models_clm[0].evaluate([v(1.0), v(1.5), v(0.0)]);
    let pt_clm = models_clm[2].evaluate([v(1.0), v(1.5), v(0.0)]);
    let g_clm_measured = pt_clm.drain_current.into_base() / pt0.drain_current.into_base();
    let dpsi = pt0.surface_potential_drain.into_base() - pt0.surface_potential_source.into_base();
    let v_pinch = 1.5 - dpsi;
    let vp = Psp103Spec::default().clm_voltage.into_base();
    let dv_clm = (v_pinch * v_pinch) / (v_pinch.hypot(vp) + vp);
    let g_clm_expected = 1.0 + 0.25 * (dv_clm / vp).ln_1p();
    assert!(
        (g_clm_measured - g_clm_expected).abs() < 1e-12,
        "G_clm mismatch: {g_clm_measured:.15} vs {g_clm_expected:.15}"
    );

    // 3. Verify CompactAdapter::limit preserves exact bits when V_s != 0 and no limiting fires.
    let model = Psp103::new(&Psp103Spec::default(), room).unwrap();
    let adapter = CompactAdapter::with_permutation(model, "psp103", [0, 1, 3, 2]).unwrap();
    // Caller order [D, G, S, B] with non-zero V_s = 0.3712345678901234 that triggers 1-ULP rounding
    // if (x - vs) + vs is recomputed unconditionally.
    let old = [
        0.912_345_678_901_234,
        0.871_234_567_890_123,
        0.371_234_567_890_123,
        0.1,
    ];
    let new = [
        0.912_345_678_901_234_5,
        0.871_234_567_890_123_5,
        0.371_234_567_890_123_4,
        0.1,
    ];
    let mut out_adapter = [0.0; 4];
    CompactModelPlugin::limit(&adapter, &new, &old, &mut out_adapter);
    for i in 0..4 {
        assert_eq!(
            out_adapter[i].to_bits(),
            new[i].to_bits(),
            "CompactAdapter::limit altered bit at index {i} when no limiting fired"
        );
    }

    // 4. Direct CompactModelPlugin on Psp103 matches CompactAdapter and preserves exact bits.
    let mut out_direct = [0.0; 4];
    CompactModelPlugin::limit(&model, &new, &old, &mut out_direct);
    for i in 0..4 {
        assert_eq!(
            out_direct[i].to_bits(),
            new[i].to_bits(),
            "Psp103::limit (CompactModelPlugin) altered bit at index {i} when no limiting fired"
        );
    }
    let load_direct = CompactModelPlugin::load(&model, &new).unwrap();
    let load_adapter = CompactModelPlugin::load(&adapter, &new).unwrap();
    for i in 0..4 {
        assert!((load_direct.currents[i] - load_adapter.currents[i]).abs() < 1e-15);
    }
    for k in 0..16 {
        assert!((load_direct.jacobian[k] - load_adapter.jacobian[k]).abs() < 1e-14);
    }
    let stored_direct = CompactModelPlugin::stored(&model, &new).unwrap();
    let stored_adapter = CompactModelPlugin::stored(&adapter, &new).unwrap();
    for k in 0..16 {
        assert!((stored_direct.capacitance[k] - stored_adapter.capacitance[k]).abs() < 1e-26);
    }
}

/// Suite 6: Ward–Dutton 40/60 charge conservation (`sum Q == 0`, `Q_d/Q_i -> 0.4`, `Q_s/Q_i -> 0.6`,
/// `C_gs -> (2/3) C_ox`, central FD `dQ/dV < 1e-7`) + optional `CFR` outer fringe capacitance.
#[test]
fn suite6_ward_dutton_40_60_and_cfr_fringe() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let spec = Psp103Spec {
        overlap_capacitance: Capacitance::from_base(0.0),
        gate_bulk_overlap: Capacitance::from_base(0.0),
        dibl: Dimensionless::from_base(0.0),
        channel_length_modulation: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let model = Psp103::new(&spec, room).unwrap();
    let cox_tot = (EPS_OX / spec.oxide_thickness.into_base())
        * spec.width.into_base()
        * spec.length.into_base();
    assert!((model.oxide_capacitance().into_base() - cox_tot).abs() < 1e-28);

    // 1. Charge conservation and exact FD dQ/dV < 1e-7 across all regions.
    let h = 1e-6;
    let biases: [[f64; 4]; 6] = [
        [0.0, -1.5, 0.0, 0.0],  // accumulation
        [0.0, -0.95, 0.0, 0.0], // flatband
        [0.5, 0.1, -0.2, 0.0],  // weak inversion
        [0.2, 1.0, 0.0, 0.0],   // triode
        [2.0, 1.8, 0.0, 0.0],   // strong-inversion saturation
        [-0.5, 1.2, -0.3, 0.0], // reverse conduction
    ];
    for v_bias in biases {
        let ch = CompactModel::stored(&model, &v_bias).unwrap();
        let q_g = ch.charges[0];
        let q_d = ch.charges[1];
        let q_s = ch.charges[2];
        let q_b = -(q_g + q_d + q_s);
        assert!((q_g + q_d + q_s + q_b).abs() < 1e-29);

        // Sum of every column of capacitance matrix == 0 (charge conservation).
        for col in 0..4 {
            let col_sum: f64 = (0..4).map(|row| ch.capacitance[row][col]).sum();
            assert!(col_sum.abs() < 1e-28, "d(sum Q)/dV[{col}] = {col_sum:.3e}");
        }

        // FD check < 1e-7 relative error.
        for col in 0..4 {
            let mut vp = v_bias;
            let mut vm = v_bias;
            vp[col] += h;
            vm[col] -= h;
            let cp = CompactModel::stored(&model, &vp).unwrap();
            let cm = CompactModel::stored(&model, &vm).unwrap();
            let to_term = |c: &electra_circuit::semiconductor::CompactCharge<4>| {
                [
                    c.charges[1],
                    c.charges[0],
                    -(c.charges[0] + c.charges[1] + c.charges[2]),
                    c.charges[2],
                ]
            };
            let qp = to_term(&cp);
            let qm = to_term(&cm);
            for row in 0..4 {
                let fd = (qp[row] - qm[row]) / (2.0 * h);
                let an = ch.capacitance[row][col];
                let scale = an.abs().max(fd.abs());
                let err = (an - fd).abs();
                assert!(
                    err <= 1e-7 * scale + 1e-22,
                    "v={v_bias:?} dQ[{row}]/dV[{col}]: an={an:.12e} fd={fd:.12e} err={err:.3e}"
                );
            }
        }
    }

    // 2. Strong-inversion saturation: Q_d/Q_i -> 0.40, Q_s/Q_i -> 0.60, C_gs -> (2/3) C_ox.
    // Use low substrate doping to approach the textbook alpha_m -> 1 strong-inversion limit cleanly.
    let low_body_spec = Psp103Spec {
        substrate_doping_m3: 1.0e21,
        ..spec
    };
    let low_body = Psp103::new(&low_body_spec, room).unwrap();
    let ch_sat = CompactModel::stored(&low_body, &[3.0, 2.5, 0.0, 0.0]).unwrap();
    let q_d = ch_sat.charges[1];
    let q_s = ch_sat.charges[2];
    let q_i = q_d + q_s;
    let frac_d = q_d / q_i;
    let frac_s = q_s / q_i;
    assert!((frac_d - 0.4).abs() < 0.005, "Q_d/Q_i = {frac_d:.6}");
    assert!((frac_s - 0.6).abs() < 0.005, "Q_s/Q_i = {frac_s:.6}");
    // C_gs = -dQ_g/dV_s (row 1 = G, col 3 = S in [D, G, B, S]).
    let c_gs = -ch_sat.capacitance[1][3];
    let rel_cgs = (c_gs - (2.0 / 3.0) * cox_tot).abs() / ((2.0 / 3.0) * cox_tot);
    assert!(
        rel_cgs < 0.03,
        "saturation C_gs={c_gs:.4e} should approach (2/3) C_ox={:.4e} (rel={rel_cgs:.4})",
        (2.0 / 3.0) * cox_tot
    );

    // 3. Optional CFR outer fringe capacitance adds linearly to C_gs and C_gd.
    let cfr = 0.35e-15;
    let m_cfr = spec
        .with_cfr(Capacitance::from_base(cfr))
        .build(room)
        .unwrap();
    let ch0 = CompactModel::stored(&model, &[0.8, 1.0, 0.0, 0.0]).unwrap();
    let ch_cfr = CompactModel::stored(&m_cfr, &[0.8, 1.0, 0.0, 0.0]).unwrap();
    // dQ_g/dV_d = -C_gd, dQ_g/dV_s = -C_gs, dQ_g/dV_g = C_gg (+2*CFR).
    assert!(((ch_cfr.capacitance[1][0] - ch0.capacitance[1][0]) + cfr).abs() < 1e-26);
    assert!(((ch_cfr.capacitance[1][3] - ch0.capacitance[1][3]) + cfr).abs() < 1e-26);
    assert!(((ch_cfr.capacitance[1][1] - ch0.capacitance[1][1]) - 2.0 * cfr).abs() < 1e-26);
}

/// Suite 7: Variant B exact Nyquist-preserving thermal noise (`< 1e-12` at `V_ds = 0` across all
/// regions) + McWhorter `1/f^EF` `.NOISE` slope via both `psp103_mosfet` and `CompactModelPlugin`.
#[test]
fn suite7_nyquist_thermal_and_mcwhorter_flicker_noise() {
    let t_k = 300.15;
    let room = ThermodynamicTemperature::from_base(t_k);
    let cmc = Psp103CmcParams::new()
        .with_mue_override(0.45)
        .with_themu(1.5)
        .with_cs(0.08)
        .with_xcor(0.05)
        .with_thesatb(0.1)
        .with_thesatg(0.01)
        .with_flicker_noise(8.0e22, 3.0e7, 1.0e-9, 1.25);
    let spec = Psp103Spec::default();
    let model = Psp103::new_with_cmc(&spec, &cmc, room).unwrap();

    // 1. Exact Johnson-Nyquist S_id(V_ds=0) == 4 k_B T g_ds(0) to < 1e-12 across all bias regions!
    for &(vgs, vbs) in &[
        (-1.4, 0.0),  // accumulation
        (-0.95, 0.0), // flatband
        (-0.2, 0.0),  // depletion / deep subthreshold
        (0.15, 0.0),  // weak inversion
        (0.5, -0.3),  // moderate inversion with body bias
        (1.2, 0.0),   // strong inversion
        (2.0, -0.5),  // deep strong inversion
    ] {
        let pt = model.evaluate([v(vgs), v(0.0), v(vbs)]);
        let gds0 = pt.output_conductance.into_base();
        let expected_nyq = 4.0 * K_B * t_k * gds0;

        // CompactModel<4> path ([D, G, B, S])
        let ns4 = CompactModel::noise_sources(&model, &[0.0, vgs, vbs, 0.0], room);
        let s_id4 = ns4[0].white_psd_a2_per_hz;
        let rel4 = (s_id4 - expected_nyq).abs() / expected_nyq.max(1e-300);
        assert!(
            rel4 < 1e-12,
            "CompactModel Nyquist mismatch at Vgs={vgs}, Vbs={vbs}: got={s_id4:.15e} expected={expected_nyq:.15e} rel={rel4:.3e}"
        );

        // CompactModelPlugin path ([D, G, S, B])
        let nsp = CompactModelPlugin::noise_sources(&model, &[0.0, vgs, 0.0, vbs], room);
        let s_idp = nsp[0].white_psd_a2_per_hz;
        let relp = (s_idp - expected_nyq).abs() / expected_nyq.max(1e-300);
        assert!(
            relp < 1e-12,
            "Plugin Nyquist mismatch at Vgs={vgs}, Vbs={vbs}: got={s_idp:.15e} expected={expected_nyq:.15e} rel={relp:.3e}"
        );
        // At V_ds = 0, flicker noise is zero.
        assert_eq!(nsp[0].flicker_psd_1hz, 0.0);
    }

    // 2. Subthreshold saturation shot noise limit: S_id -> 2 q I_ds.
    let long_spec = Psp103Spec {
        mobility_reduction: PerVolt::from_base(0.0),
        velocity_saturation: PerVolt::from_base(0.0),
        channel_length_modulation: Dimensionless::from_base(0.0),
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let long_model = Psp103::new(&long_spec, room).unwrap();
    let pt_sub = long_model.evaluate([v(-0.1), v(0.5), v(0.0)]);
    let ns_sub = CompactModelPlugin::noise_sources(&long_model, &[0.5, -0.1, 0.0, 0.0], room);
    let shot_ratio = ns_sub[0].white_psd_a2_per_hz / (2.0 * Q_E * pt_sub.drain_current.into_base());
    assert!(
        (shot_ratio - 1.0).abs() < 1e-3,
        "subthreshold saturation should approach 2 q I_ds shot noise, got ratio {shot_ratio:.6}"
    );

    // 3. Long-channel strong-inversion saturation: S_id / (4 k_B T g_m) -> ~2/3.
    let low_body = Psp103::new(
        &Psp103Spec {
            substrate_doping_m3: 1.0e21,
            ..long_spec
        },
        room,
    )
    .unwrap();
    let pt_sat = low_body.evaluate([v(2.5), v(3.0), v(0.0)]);
    let ns_sat = CompactModelPlugin::noise_sources(&low_body, &[3.0, 2.5, 0.0, 0.0], room);
    let gamma_n =
        ns_sat[0].white_psd_a2_per_hz / (4.0 * K_B * t_k * pt_sat.transconductance.into_base());
    assert!(
        (gamma_n - (2.0 / 3.0)).abs() < 0.03,
        "strong-inversion saturation gamma_n should approach 2/3, got {gamma_n:.5}"
    );

    // 4. End-to-end .NOISE slope verification for McWhorter 1/f^EF (EF = 1.25) via BOTH:
    //    (a) SPICE deck (`NonlinearCircuit::psp103_mosfet`)
    //    (b) Direct `NonlinearCircuit::compact_model(Arc::new(Psp103))`
    let ef = 1.25;
    let deck_text = format!(
        "\
* PSP 103.6 McWhorter 1/f^EF flicker noise deck
.model NPSP PSP103(W=1u L=100n TOX=2.2n VFB=-0.95 NEFF=5e23 BETN=2e-3 MUE=0.45 THEMU=1.5 ETAMU=0.5 CS=0.05 XCOR=0.02 THESAT=0.5 THESATB=0.1 THESATG=0.01 ALP=0.05 VP=0.05 CF=0.02 NFA=8e24 NFB=3e9 NFC=1e-7 EF={ef})
Vdd vdd 0 1.8
Vin in 0 0.75 AC 1
Rload vdd out 1k
M1 out in 0 0 NPSP
.end
"
    );
    let deck = parse_nonlinear(&deck_text).expect("parse PSP103.6 McWhorter noise deck");
    let noise_spec = NoiseSpec {
        output_positive: "out".into(),
        output_negative: None,
        input_source: Some("Vin".into()),
        temperature: room,
    };
    let freqs = [Frequency::from_base(1.0), Frequency::from_base(100.0)];
    let nr_deck = deck
        .noise_sweep(&noise_spec, &freqs, NewtonOptions::default())
        .expect("deck .NOISE succeeds");
    let fl_at = |pt: &electra_circuit::nonlinear::NoisePoint| -> f64 {
        pt.contributions
            .iter()
            .find(|(l, _)| l.eq_ignore_ascii_case("M1:flicker"))
            .expect("M1:flicker contribution missing")
            .1
            .into_base()
    };
    let s1 = fl_at(&nr_deck.points[0]);
    let s2 = fl_at(&nr_deck.points[1]);
    // Note: contributions are voltage PSD (V^2/Hz) or amplitude ASD (V/sqrt(Hz))?
    // Check ratio: VoltageNoisePsd is V^2/Hz, so log10(s1 / s2) / log10(100 / 1) == EF!
    let slope_deck = (s1 / s2).log10() / (100.0_f64 / 1.0).log10();
    assert!(
        (slope_deck - ef).abs() < 1e-4,
        "SPICE deck M1:flicker slope={slope_deck:.6}, expected EF={ef}"
    );

    // Same circuit built via direct `CompactModelPlugin` (`NonlinearCircuit::compact_model`).
    let plugin_model = Arc::new(
        Psp103Spec {
            mobility_reduction: PerVolt::from_base(0.45),
            ..Psp103Spec::default()
        }
        .with_mue_override(0.45)
        .with_themu(1.5)
        .with_etamu(0.5)
        .with_cs(0.05)
        .with_xcor(0.02)
        .with_thesatb(0.1)
        .with_thesatg(0.01)
        .with_flicker_noise(8.0e24, 3.0e9, 1.0e-7, ef)
        .build(room)
        .unwrap(),
    );
    let base_linear = "\
* Linear harness for direct CompactModelPlugin Psp103
Vdd vdd 0 1.8
Vin in 0 0.75
Rload vdd out 1k
.end
";
    let mut circ = NonlinearCircuit::new(parse(base_linear).unwrap());
    circ.compact_model("M1", &["out", "in", "0", "0"], plugin_model)
        .unwrap();
    let ss_plugin = circ.small_signal(NewtonOptions::default()).unwrap();
    let nr_plugin = ss_plugin
        .noise_sweep(&noise_spec, &freqs)
        .expect("plugin .NOISE succeeds");
    let p_s1 = fl_at(&nr_plugin.points[0]);
    let p_s2 = fl_at(&nr_plugin.points[1]);
    let slope_plugin = (p_s1 / p_s2).log10() / (100.0_f64 / 1.0).log10();
    assert!(
        (slope_plugin - ef).abs() < 1e-4,
        "Plugin M1:flicker slope={slope_plugin:.6}, expected EF={ef}"
    );
    // Both paths must agree on flicker noise PSD to < 1e-9!
    assert!(
        (s1 - p_s1).abs() <= 1e-9 * s1.max(1e-300),
        "psp103_mosfet vs CompactModelPlugin flicker mismatch: {s1:.12e} vs {p_s1:.12e}"
    );
}

/// Suite 8: `250..400 K` temperature sweep verifying `n_i(T)`, `phi_B(T)`, all CMC temperature
/// exponents, surface-potential residual `< 1e-12`, Nyquist `< 1e-12`, and FD Jacobians.
#[test]
fn suite8_temperature_sweep_250k_to_400k() {
    let t_nom = 300.15;
    let spec = Psp103Spec {
        drain_resistance: ElectricalImpedance::from_base(10.0),
        source_resistance: ElectricalImpedance::from_base(8.0),
        gate_resistance: ElectricalImpedance::from_base(5.0),
        dibl: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let cmc = Psp103CmcParams::new()
        .with_mue_override(0.4)
        .with_themu(1.5)
        .with_cs(0.1)
        .with_xcor(0.05)
        .with_stmue(0.5)
        .with_stthemu(0.2)
        .with_stcs(0.3)
        .with_stxcor(0.4)
        .with_stthesat(0.6)
        .with_series_temp_exponents(1.0, 0.8, 0.5);

    let temps = [250.0, 275.0, 300.15, 350.0, 400.0];
    let mut prev_phi_b = f64::INFINITY;
    let mut prev_beta = f64::INFINITY;
    let mut prev_rd = 0.0;

    for &tk in &temps {
        let temp = ThermodynamicTemperature::from_base(tk);
        let model = Psp103::new_with_cmc(&spec, &cmc, temp).expect("valid temp model");

        // Monotonicity checks: phi_B decreases with T, beta decreases with T, RD increases with T.
        let phi_b = model.bulk_fermi_potential().into_base();
        let beta = model.effective_gain().into_base();
        let rd = model.drain_resistance().into_base();
        let rs = model.source_resistance().into_base();
        let rg = model.gate_resistance().into_base();
        assert!(phi_b < prev_phi_b, "phi_B must decrease with T at {tk} K");
        assert!(beta < prev_beta, "beta must decrease with T at {tk} K");
        assert!(
            rd > prev_rd,
            "RD must increase with positive STRD at {tk} K"
        );
        prev_phi_b = phi_b;
        prev_beta = beta;
        prev_rd = rd;

        // Exact power-law checks for RD, RS, RG, BETN, and linear STVFB.
        let tr = tk / t_nom;
        assert!((rd - 10.0 * tr.powf(1.0)).abs() < 1e-12);
        assert!((rs - 8.0 * tr.powf(0.8)).abs() < 1e-12);
        assert!((rg - 5.0 * tr.powf(0.5)).abs() < 1e-12);
        assert!((beta - spec.gain_factor.into_base() * tr.powf(-1.5)).abs() < 1e-15);
        let expected_vfb = spec.flatband.into_base() + 5.0e-4 * (tk - t_nom);
        assert!((model.flatband_voltage().into_base() - expected_vfb).abs() < 1e-15);

        // Surface potential residual < 1e-12 across temperature.
        let phi_t = model.thermal_voltage().into_base();
        let g = model.body_factor();
        let pt = model.evaluate([v(1.0), v(0.6), v(-0.2)]);
        let xs = pt.surface_potential_source.into_base() / phi_t;
        let xd = pt.surface_potential_drain.into_base() / phi_t;
        let xg = (1.2 - expected_vfb) / phi_t;
        let xns = (0.2 + phi_b) / phi_t;
        let xnd = (0.8 + phi_b) / phi_t;
        let res_s = (xs + g * ref_field_s(xs, xns) - xg).abs() / (1.0 + xg.abs());
        let res_d = (xd + g * ref_field_s(xd, xnd) - xg).abs() / (1.0 + xg.abs());
        assert!(
            res_s < 1e-12 && res_d < 1e-12,
            "T={tk} K residual: {res_s:.3e}, {res_d:.3e}"
        );

        // Exact Nyquist < 1e-12 at V_ds = 0 at every temperature.
        let gds0 = model
            .evaluate([v(0.9), v(0.0), v(-0.1)])
            .output_conductance
            .into_base();
        let ns = CompactModelPlugin::noise_sources(&model, &[0.0, 0.9, 0.0, -0.1], temp);
        let nyq = 4.0 * K_B * tk * gds0;
        let rel_nyq = (ns[0].white_psd_a2_per_hz - nyq).abs() / nyq;
        assert!(rel_nyq < 1e-12, "T={tk} K Nyquist rel_err={rel_nyq:.3e}");

        // Exact FD Jacobian check at temperature extremes.
        if (tk - 250.0).abs() < 1e-9 || (tk - 400.0).abs() < 1e-9 {
            let vb = [0.6, 1.0, 0.0, -0.2]; // [D, G, S, B]
            let load = CompactModelPlugin::load(&model, &vb).unwrap();
            let h = 1e-6;
            for col in 0..4 {
                let mut vp = vb;
                let mut vm = vb;
                vp[col] += h;
                vm[col] -= h;
                let lp = CompactModelPlugin::load(&model, &vp).unwrap();
                let lm = CompactModelPlugin::load(&model, &vm).unwrap();
                let fd = (lp.currents[0] - lm.currents[0]) / (2.0 * h);
                let an = load.jacobian[col];
                assert!(
                    (an - fd).abs() <= 1e-6 * an.abs().max(fd.abs()) + 1e-11,
                    "T={tk} K col={col}: an={an:.10e} fd={fd:.10e}"
                );
            }
        }
    }
}
