//! Circuit-coupled MNA, transient, AC, and harmonic-balance stamps for MEMS, CMUT, and PMUT devices.
//!
//! Bridges the electromechanical port models in [`electra_ac::mems`] directly into
//! [`NonlinearCircuit`]:
//! - [`stamp_bvd`]: Multi-mode Butterworth–Van Dyke (`BvdLoad<N>`) electrical port stamp.
//! - [`stamp_pmut`]: Fluid-loaded 2D clamped [`PmutMembrane`] BVD circuit stamp.
//! - [`stamp_cmut_linearized`]: Small-signal linearized [`CmutCell`] BVD stamp around a DC bias.
//! - [`stamp_cmut_nonlinear`]: Full nonlinear electromechanical [`CmutCell`] DAE stamp
//!   (`m w'' + b w' + k_1 w + k_3 w^3 = eps_0 A V^2 / (2 (g_eff - w)^2)` and
//!   `I = d/dt [eps_0 A V / (g_eff - w)]`) with exact analytic Jacobians across DC pull-in,
//!   small-signal AC spring softening, large-signal transient, and harmonic balance.
use crate::nonlinear::{NonlinearCircuit, NonlinearError};
use crate::{
    BehavioralExpr, Capacitance, Dimensionless, ElectricConductance, ElectricPotential,
    ElectricalImpedance,
};
use aequitas::systems::si::constants::VACUUM_PERMITTIVITY;
use aequitas::systems::si::quantities::{DampingCoefficient, Length, Mass};
use electra_ac::mems::{CmutCell, CmutOperatingPoint, PmutFluidLoad, PmutMembrane};
use electra_ac::piezo::{BvdLoad, ElectromechanicalBvd};
use std::fmt::Write as _;

const EPS_0: f64 = *VACUUM_PERMITTIVITY.as_base();

/// Node handles created by [`stamp_cmut_nonlinear`] for reading back mechanical state from
/// DC operating points, transients, or harmonic-balance solutions.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NonlinearCmutNodes {
    /// Auxiliary node whose voltage equals normalized deflection `u = w / g_eff`.
    pub normalized_displacement_node: String,
    /// Auxiliary node whose voltage equals normalized velocity `du/dt = (dw/dt) / g_eff` (`1/s`).
    pub normalized_velocity_node: String,
    /// Effective dielectric gap `g_eff` (in meters) used to convert `V(u)` back to physical displacement.
    effective_gap_m: u64,
}

impl NonlinearCmutNodes {
    /// Convert a solved voltage at [`Self::normalized_displacement_node`] into physical
    /// membrane displacement `w = u * g_eff`.
    #[must_use]
    pub fn displacement_from_voltage(&self, v_u: ElectricPotential) -> Length {
        Length::from_base(v_u.into_base() * f64::from_bits(self.effective_gap_m))
    }
}

/// Stamp a `MODES`-branch Butterworth–Van Dyke [`BvdLoad`] between electrical terminals
/// `[pos, neg]` of a [`NonlinearCircuit`].
pub fn stamp_bvd<const MODES: usize>(
    circuit: &mut NonlinearCircuit<'_>,
    name: &str,
    [pos, neg]: [&str; 2],
    bvd: &BvdLoad<MODES>,
) -> Result<(), NonlinearError> {
    circuit.add_capacitor(&format!("{name}_C0"), [pos, neg], bvd.clamped())?;
    for (idx, mode) in bvd.modes().iter().enumerate() {
        let n_rl = format!("{name}_m{idx}_rl");
        let n_lc = format!("{name}_m{idx}_lc");
        let r_val = mode.resistance.into_base();
        if r_val > 0.0 {
            circuit.add_resistor(&format!("{name}_Rm{idx}"), [pos, &n_rl], mode.resistance)?;
            circuit.add_inductor(&format!("{name}_Lm{idx}"), [&n_rl, &n_lc], mode.inductance)?;
        } else {
            circuit.add_inductor(&format!("{name}_Lm{idx}"), [pos, &n_lc], mode.inductance)?;
        }
        circuit.add_capacitor(&format!("{name}_Cm{idx}"), [&n_lc, neg], mode.capacitance)?;
    }
    Ok(())
}

/// Per-mode mechanical/acoustic port nodes created by [`stamp_bvd_coupled`].
#[derive(Clone, Debug, PartialEq)]
pub struct BvdModePortNodes {
    /// Mechanical force input node: apply `V(force_input_node) = F_load,m / η_m` (`V`) to oppose
    /// positive modal displacement (`m_m q'' + b_m q' + k_m q = η_m V - F_load,m`). Left open,
    /// an internal `#load` termination holds it at `0 V` (unloaded/vacuum port).
    pub force_input_node: String,
    /// Modal velocity readout node: `V(velocity_node) = q_m'` (`m/s`).
    pub velocity_node: String,
    /// Modal displacement readout node: `V(displacement_node) = q_m` (`m`).
    pub displacement_node: String,
    /// Zero-volt branch sense source name whose current equals motional current `i_m = η_m q_m'`.
    pub sense_source: String,
    /// Force factor `η_m` (`N/V = A/(m/s)`) for converting between force `F_load,m` and voltage.
    pub force_factor_n_per_v: f64,
}

impl BvdModePortNodes {
    /// Convert an external modal load force `F_load,m` (Newtons) into the equivalent series
    /// voltage `V_mech,m = F_load,m / η_m` to drive [`Self::force_input_node`].
    #[must_use]
    pub fn force_to_voltage(&self, force_n: f64) -> ElectricPotential {
        ElectricPotential::from_base(force_n / self.force_factor_n_per_v)
    }
}

/// Mechanical/acoustic port handles for all `MODES` branches created by [`stamp_bvd_coupled`].
#[derive(Clone, Debug, PartialEq)]
pub struct BvdPortNodes {
    /// Per-mode mechanical port nodes in mode order.
    pub modes: Vec<BvdModePortNodes>,
}

/// Stamp a `MODES`-branch electromechanical Butterworth–Van Dyke [`ElectromechanicalBvd`] between
/// electrical terminals `[pos, neg]` of a [`NonlinearCircuit`], exposing per-mode acoustic/mechanical
/// force input (`V_mech,m = F_load,m / η_m`) and exact velocity (`q_m'`) & displacement (`q_m`)
/// readout nodes across DC, AC, transient, and harmonic balance analyses.
pub fn stamp_bvd_coupled<const MODES: usize>(
    circuit: &mut NonlinearCircuit<'_>,
    name: &str,
    [pos, neg]: [&str; 2],
    bvd: &ElectromechanicalBvd<MODES>,
) -> Result<BvdPortNodes, NonlinearError> {
    circuit.add_capacitor(&format!("{name}_C0"), [pos, neg], bvd.clamped())?;
    let mut modes = Vec::with_capacity(MODES);
    for (idx, (branch, mech)) in bvd
        .electrical()
        .modes()
        .iter()
        .zip(bvd.mechanical())
        .enumerate()
    {
        let eta = mech.force_factor.into_base();
        let cm = branch.capacitance.into_base();
        let n_rl = format!("{name}_m{idx}_rl");
        let n_lc = format!("{name}_m{idx}_lc");
        let n_cv = format!("{name}_m{idx}_cv");
        let n_mech = format!("{name}_m{idx}_mech");
        let fext_node = format!("{name}_m{idx}_fext");
        let vel_node = format!("{name}_m{idx}_vel");
        let disp_node = format!("{name}_m{idx}_disp");
        let sense_name = format!("{name}_Vsense{idx}");

        if branch.resistance.into_base() > 0.0 {
            circuit.add_resistor(&format!("{name}_Rm{idx}"), [pos, &n_rl], branch.resistance)?;
            circuit.add_inductor(
                &format!("{name}_Lm{idx}"),
                [&n_rl, &n_lc],
                branch.inductance,
            )?;
        } else {
            circuit.add_inductor(&format!("{name}_Lm{idx}"), [pos, &n_lc], branch.inductance)?;
        }
        circuit.add_capacitor(
            &format!("{name}_Cm{idx}"),
            [&n_lc, &n_cv],
            branch.capacitance,
        )?;
        let sense_idx = circuit.add_voltage_source(
            &sense_name,
            [&n_cv, &n_mech],
            ElectricPotential::from_base(0.0),
        )?;
        // Default 1 MOhm `#load` shunt holds `fext_node` at 0 V when unloaded (and is excluded
        // from electrical thermal noise via the `#load` naming convention).
        circuit.add_resistor(
            &format!("{name}_Rfext{idx}#load"),
            [&fext_node, "0"],
            ElectricalImpedance::from_base(1e6),
        )?;
        // Series mechanical back-EMF source: V(n_mech, neg) = V(fext_node) = F_load,m / η_m.
        circuit.add_vcvs(
            &format!("{name}_Efext{idx}"),
            [&n_mech, neg],
            [&fext_node, "0"],
            Dimensionless::from_base(1.0),
        )?;
        // Velocity readout: V(vel_node) = i_m / η_m = q_m'.
        circuit.add_ccvs(
            &format!("{name}_Hvel{idx}"),
            [&vel_node, "0"],
            sense_idx,
            ElectricalImpedance::from_base(eta.recip()),
        )?;
        // Displacement readout: V(n_lc, n_cv) = (η_m / C_m) q_m => V(disp_node) = (C_m / η_m) V_Cm = q_m.
        circuit.add_vcvs(
            &format!("{name}_Edisp{idx}"),
            [&disp_node, "0"],
            [&n_lc, &n_cv],
            Dimensionless::from_base(cm / eta),
        )?;
        modes.push(BvdModePortNodes {
            force_input_node: fext_node,
            velocity_node: vel_node,
            displacement_node: disp_node,
            sense_source: sense_name,
            force_factor_n_per_v: eta,
        });
    }
    Ok(BvdPortNodes { modes })
}

/// Emit a SPICE `.subckt` netlist definition for an `MODES`-branch [`ElectromechanicalBvd`]
/// transducer exposing electrical pins `pos neg` followed by per-mode mechanical pins
/// `fext_0 vel_0 disp_0 ...` (for direct inclusion in SPICE decks parsed by [`crate::parse`] or
/// [`crate::parse_nonlinear`]).
#[must_use]
pub fn bvd_coupled_subcircuit<const MODES: usize>(
    subckt_name: &str,
    bvd: &ElectromechanicalBvd<MODES>,
) -> String {
    let mut out = String::new();
    let _ = write!(out, ".subckt {subckt_name} pos neg");
    for idx in 0..MODES {
        let _ = write!(out, " fext_{idx} vel_{idx} disp_{idx}");
    }
    out.push('\n');
    let _ = writeln!(out, "C0 pos neg {:.17e}", bvd.clamped().into_base());
    for (idx, (branch, mech)) in bvd
        .electrical()
        .modes()
        .iter()
        .zip(bvd.mechanical())
        .enumerate()
    {
        let eta = mech.force_factor.into_base();
        let r = branch.resistance.into_base();
        let l = branch.inductance.into_base();
        let c = branch.capacitance.into_base();
        if r > 0.0 {
            let _ = writeln!(out, "Rm{idx} pos n_rl_{idx} {r:.17e}");
            let _ = writeln!(out, "Lm{idx} n_rl_{idx} n_lc_{idx} {l:.17e}");
        } else {
            let _ = writeln!(out, "Lm{idx} pos n_lc_{idx} {l:.17e}");
        }
        let _ = writeln!(out, "Cm{idx} n_lc_{idx} n_cv_{idx} {c:.17e}");
        let _ = writeln!(out, "Vsense{idx} n_cv_{idx} n_mech_{idx} 0");
        let _ = writeln!(out, "Rfext{idx}#load fext_{idx} 0 1e6");
        let _ = writeln!(out, "Efext{idx} n_mech_{idx} neg fext_{idx} 0 1");
        let _ = writeln!(
            out,
            "Hvel{idx} vel_{idx} 0 Vsense{idx} {:.17e}",
            eta.recip()
        );
        let _ = writeln!(
            out,
            "Edisp{idx} disp_{idx} 0 n_lc_{idx} n_cv_{idx} {:.17e}",
            c / eta
        );
    }
    let _ = writeln!(out, ".ends {subckt_name}");
    out
}

/// Stamp a fluid-loaded [`PmutMembrane`] BVD equivalent port between `[pos, neg]`.
pub fn stamp_pmut(
    circuit: &mut NonlinearCircuit<'_>,
    name: &str,
    terminals: [&str; 2],
    pmut: &PmutMembrane,
    fluid: PmutFluidLoad,
) -> Result<(), NonlinearError> {
    let bvd = pmut
        .to_bvd(fluid)
        .map_err(|e| NonlinearError::Source(format!("PMUT BVD conversion failed: {e}")))?;
    stamp_bvd(circuit, name, terminals, &bvd)
}

/// Stamp a linearized [`CmutCell`] BVD equivalent port around `op` with constant radiation
/// damping `r_rad` and added fluid mass `m_rad`.
pub fn stamp_cmut_linearized(
    circuit: &mut NonlinearCircuit<'_>,
    name: &str,
    terminals: [&str; 2],
    cmut: &CmutCell,
    op: &CmutOperatingPoint,
    r_rad: DampingCoefficient,
    m_rad: Mass,
) -> Result<(), NonlinearError> {
    let bvd = cmut
        .to_bvd(op, r_rad, m_rad)
        .map_err(|e| NonlinearError::Source(format!("CMUT BVD conversion failed: {e}")))?;
    stamp_bvd(circuit, name, terminals, &bvd)
}

/// Stamp a full nonlinear electromechanical [`CmutCell`] between `[pos, neg]` in a
/// [`NonlinearCircuit`], including optional external acoustic radiation damping `r_rad` and
/// added fluid mass `m_rad`.
///
/// The stamp introduces two normalized mechanical state nodes:
/// - `{name}_u`: normalized displacement `u = w / g_eff`,
/// - `{name}_vel`: normalized velocity `v = du/dt` (`1/s`),
///
/// with a smooth unilateral insulator contact stop at `u_stop = (g_0 / g_eff).min(0.98)`:
/// - `g_rem(u) = (1 - u_stop) + uramp(u_stop - u)` (identically `1 - u` for `u <= u_stop`,
///   saturating smoothly at the insulator dielectric floor `1 - u_stop >= 0.02` so Newton trial
///   steps never divide by zero),
/// - `du/dt = v`
/// - `((m_eff + m_rad) / k_1) dv/dt + ((b_m + r_rad) / k_1) v + u + (k_3 g_eff^2 / k_1) u^3
///    + k_contact * uramp(u - u_stop)^2 = (eps_0 A / (2 k_1 g_eff^3)) * V(pos, neg)^2 / g_rem(u)^2`
/// - `I(pos -> neg) = d/dt [ C_0(0) * V(pos, neg) / g_rem(u) ]`
///
/// Works seamlessly across conventional DC operating point / pull-in sweep, collapse-mode DC
/// landing (`V > V_pi`), small-signal AC (reproducing exact spring softening and Mason impedance),
/// large-signal transient pull-in and snap-back hysteresis, and harmonic balance.
pub fn stamp_cmut_nonlinear(
    circuit: &mut NonlinearCircuit<'_>,
    name: &str,
    [pos, neg]: [&str; 2],
    cmut: &CmutCell,
    r_rad: DampingCoefficient,
    m_rad: Mass,
) -> Result<NonlinearCmutNodes, NonlinearError> {
    let spec = cmut.spec();
    let g_0 = spec.cavity_gap.into_base();
    let g_eff = cmut.effective_gap().into_base();
    let a = spec.area.into_base();
    let k1 = spec.linear_stiffness.into_base();
    let k3 = spec.cubic_stiffness_n_per_m3;
    let m_tot = spec.effective_mass.into_base() + m_rad.into_base();
    let b_tot = spec.mechanical_damping.into_base() + r_rad.into_base();
    if !(m_tot.is_finite() && m_tot > 0.0 && b_tot.is_finite() && b_tot >= 0.0) {
        return Err(NonlinearError::Source(
            "CMUT total mass must be positive and damping nonnegative".into(),
        ));
    }

    let u_node = format!("{name}_u");
    let vel_node = format!("{name}_vel");
    let q_node = format!("{name}_q");
    let qs_node = format!("{name}_qs");

    // 1. Kinematic integrator: C_u = 1 F on `u` driven by +1 S * V(vel) => du/dt = vel.
    circuit.add_capacitor(
        &format!("{name}_Cu"),
        [&u_node, "0"],
        Capacitance::from_base(1.0),
    )?;
    circuit.add_vccs(
        &format!("{name}_Gkin"),
        ["0", &u_node],
        [&vel_node, "0"],
        ElectricConductance::from_base(1.0),
    )?;

    // 2. Normalized mechanical force balance on `vel`:
    //    (m_tot / k1) d(vel)/dt + (b_tot / k1) vel + 1.0 * u + alpha_k3 * u^3
    //      + k_contact * uramp(u - u_stop)^2 - alpha_es * V(pos, neg)^2 / g_rem(u)^2 = 0.
    circuit.add_capacitor(
        &format!("{name}_Cm"),
        [&vel_node, "0"],
        Capacitance::from_base(m_tot / k1),
    )?;
    if b_tot > 0.0 {
        // Suffix `#load` excludes this scaled mechanical damper from spurious unscaled
        // electrical resistor thermal noise in `SmallSignal::noise_sweep`.
        circuit.add_resistor(
            &format!("{name}_b#load"),
            [&vel_node, "0"],
            ElectricalImpedance::from_base(k1 / b_tot),
        )?;
    }
    circuit.add_vccs(
        &format!("{name}_Gk1"),
        [&vel_node, "0"],
        [&u_node, "0"],
        ElectricConductance::from_base(1.0),
    )?;

    let u_stop = (g_0 / g_eff).clamp(1e-6, 0.98);
    let g_min = 1.0 - u_stop;
    // Scale contact penalty against the insulator-stop electrostatic pressure scale 1 / g_min^2
    // so penetration past u_stop stays < ~1% across realistic overdrive voltages while keeping
    // the Jacobian well-conditioned for DC Newton and transient integration.
    let k_contact = 1.0e4 / (g_min * g_min);
    let g_rem = format!("({g_min:.17e} + uramp({u_stop:.17e} - V({u_node})))");
    let pen = format!("uramp(V({u_node}) - {u_stop:.17e})");

    let alpha_es = (EPS_0 * a) / (2.0 * k1 * g_eff.powi(3));
    let alpha_k3 = (k3 * g_eff * g_eff) / k1;
    let v_term = format_voltage_diff(pos, neg);
    let force_src = if alpha_k3 > 0.0 {
        format!(
            "{alpha_es:.17e} * ({v_term}) * ({v_term}) / ({g_rem} * {g_rem}) - {alpha_k3:.17e} * V({u_node}) * V({u_node}) * V({u_node}) - {k_contact:.17e} * {pen} * {pen}"
        )
    } else {
        format!(
            "{alpha_es:.17e} * ({v_term}) * ({v_term}) / ({g_rem} * {g_rem}) - {k_contact:.17e} * {pen} * {pen}"
        )
    };
    let force_expr = BehavioralExpr::parse(&force_src).map_err(NonlinearError::Source)?;
    // Inject +F_net from ground into `vel`.
    circuit.behavioral_current(&format!("{name}_Bes"), ["0", &vel_node], force_expr)?;

    // 3. Exact nonlinear electrical charge-differentiator:
    //    V(q) = V(pos, neg) / g_rem(u); C0_zero from `q` to `qs`; 0 V sense source `qs` -> 0;
    //    unity CCCS from `pos` to `neg` mirrors I(sense) = d/dt [C0_zero * V(pos, neg) / g_rem(u)].
    let q_src = format!("({v_term}) / {g_rem}");
    let q_expr = BehavioralExpr::parse(&q_src).map_err(NonlinearError::Source)?;
    circuit.behavioral_voltage(&format!("{name}_Bq"), [&q_node, "0"], q_expr)?;
    let c0_zero = cmut.zero_bias_capacitance();
    circuit.add_capacitor(&format!("{name}_C0z"), [&q_node, &qs_node], c0_zero)?;
    let sense_idx = circuit.add_voltage_source(
        &format!("{name}_Vsense"),
        [&qs_node, "0"],
        ElectricPotential::from_base(0.0),
    )?;
    circuit.add_cccs(
        &format!("{name}_Fchg"),
        [pos, neg],
        sense_idx,
        Dimensionless::from_base(1.0),
    )?;

    Ok(NonlinearCmutNodes {
        normalized_displacement_node: u_node,
        normalized_velocity_node: vel_node,
        effective_gap_m: g_eff.to_bits(),
    })
}

fn format_voltage_diff(pos: &str, neg: &str) -> String {
    let p_gnd = pos == "0" || pos.eq_ignore_ascii_case("gnd");
    let n_gnd = neg == "0" || neg.eq_ignore_ascii_case("gnd");
    match (p_gnd, n_gnd) {
        (true, true) => "0".to_owned(),
        (false, true) => format!("V({pos})"),
        (true, false) => format!("(-V({neg}))"),
        (false, false) => format!("V({pos}, {neg})"),
    }
}
