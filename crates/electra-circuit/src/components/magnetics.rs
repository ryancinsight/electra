//! Saturable magnetic cores, Chan hysteresis, ferrite beads, common-mode chokes,
//! transformers/baluns, and Antoniou active gyrators.
use crate::nonlinear::{NonlinearCircuit, NonlinearError};
use crate::{
    BehavioralExpr, Capacitance, Dimensionless, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Inductance,
};
use aequitas::systems::si::quantities::{MagneticFieldStrength, MagneticFlux, MagneticFluxDensity};
use electra_ac::components::{CommonModeChoke, FerriteBead};

/// Smoothly saturating core inductor with exact magnetic flux linkage:
/// `Phi(I) = L_sat * I + (L_0 - L_sat) * I_sat * tanh(I / I_sat)`,
/// so `L_diff(I) = dPhi/dI = L_sat + (L_0 - L_sat) * sech^2(I / I_sat)`.
#[derive(Clone, Copy, Debug)]
pub struct SaturableInductor {
    /// Unsaturated zero-bias inductance `L_0`.
    pub l_zero: Inductance,
    /// Deeply saturated residual inductance `L_sat` (`0 < L_sat <= L_0`).
    pub l_sat: Inductance,
    /// Characteristic saturation current `I_sat > 0`.
    pub i_sat: ElectricCurrent,
    /// Optional DC winding resistance `R_dcr`.
    pub r_dcr: ElectricalImpedance,
    /// Optional parallel core-loss resistance `R_core`.
    pub r_core: ElectricalImpedance,
}

impl SaturableInductor {
    /// Exact magnetic flux linkage `Phi(I)`.
    #[must_use]
    pub fn flux(&self, current: ElectricCurrent) -> MagneticFlux {
        let l0 = self.l_zero.into_base();
        let ls = self.l_sat.into_base();
        let isat = self.i_sat.into_base().max(1e-12);
        let i = current.into_base();
        MagneticFlux::from_base(ls * i + (l0 - ls) * isat * (i / isat).tanh())
    }

    /// Exact small-signal differential inductance `L_diff(I)`.
    #[must_use]
    pub fn differential_inductance(&self, current: ElectricCurrent) -> Inductance {
        let l0 = self.l_zero.into_base();
        let ls = self.l_sat.into_base();
        let isat = self.i_sat.into_base().max(1e-12);
        let th = (current.into_base() / isat).tanh();
        Inductance::from_base(ls + (l0 - ls) * (1.0 - th * th))
    }

    /// Stamp an exact flux-differentiator saturable inductor between `[pos, neg]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [pos, neg]: [&str; 2],
    ) -> Result<(), NonlinearError> {
        let mut p = pos.to_owned();
        if self.r_dcr.into_base() > 0.0 {
            let mid_r = format!("{name}_dcr");
            circuit.add_resistor(&format!("{name}_Rdcr"), [&p, &mid_r], self.r_dcr)?;
            p = mid_r;
        }
        if self.r_core.into_base().is_finite() && self.r_core.into_base() > 0.0 {
            circuit.add_resistor(&format!("{name}_Rcore"), [&p, neg], self.r_core)?;
        }

        let mid = format!("{name}_mid");
        let i_node = format!("{name}_i");
        let phi_node = format!("{name}_phi");
        let phis_node = format!("{name}_phis");

        let sense_i = circuit.add_voltage_source(
            &format!("{name}_Vsi"),
            [&p, &mid],
            ElectricPotential::from_base(0.0),
        )?;
        circuit.add_cccs(
            &format!("{name}_Fi"),
            ["0", &i_node],
            sense_i,
            Dimensionless::from_base(1.0),
        )?;
        circuit.add_resistor(
            &format!("{name}_ri#load"),
            [&i_node, "0"],
            ElectricalImpedance::from_base(1.0),
        )?;

        let l0 = self.l_zero.into_base();
        let ls = self.l_sat.into_base();
        let isat = self.i_sat.into_base().max(1e-12);
        let phi_expr_str = format!(
            "{ls:.17e} * V({i_node}) + {:.17e} * tanh(V({i_node}) / {isat:.17e})",
            (l0 - ls) * isat
        );
        let phi_expr = BehavioralExpr::parse(&phi_expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_voltage(&format!("{name}_Bphi"), [&phi_node, "0"], phi_expr)?;
        circuit.add_capacitor(
            &format!("{name}_C1"),
            [&phi_node, &phis_node],
            Capacitance::from_base(1.0),
        )?;
        let sense_phi = circuit.add_voltage_source(
            &format!("{name}_Vsphi"),
            [&phis_node, "0"],
            ElectricPotential::from_base(0.0),
        )?;
        circuit.add_ccvs(
            &format!("{name}_Hv"),
            [&mid, neg],
            sense_phi,
            ElectricalImpedance::from_base(1.0),
        )
    }
}

/// Chan (1991) hysteretic magnetic core `B(H)` curve evaluator (upper/lower saturation branches).
#[derive(Clone, Copy, Debug)]
pub struct ChanHysteresis {
    /// Saturation flux density `B_s`.
    pub b_sat: MagneticFluxDensity,
    /// Remnant flux density `B_r`.
    pub b_rem: MagneticFluxDensity,
    /// Coercive field `H_c`.
    pub h_coercive: MagneticFieldStrength,
}

impl ChanHysteresis {
    /// Evaluate upper (`ascending = false`) or lower (`ascending = true`) major hysteresis branch `B(H)`.
    #[must_use]
    pub fn flux_density(&self, h: MagneticFieldStrength, ascending: bool) -> MagneticFluxDensity {
        let bs = self.b_sat.into_base();
        let br = self.b_rem.into_base().min(0.99 * bs);
        let hc = self.h_coercive.into_base().max(1e-9);
        let a = hc * (bs / br - 1.0);
        let h_raw = h.into_base();
        let shifted = if ascending { h_raw - hc } else { h_raw + hc };
        MagneticFluxDensity::from_base(bs * shifted / (shifted.abs() + a))
    }
}

/// Stamp a multi-pole Snoek/Debye [`FerriteBead`] between `[a, b]` using parallel `R_k || L_k`
/// relaxation stages matching `electra_ac::components::FerriteBead::impedance`.
pub fn stamp_ferrite_bead(
    circuit: &mut NonlinearCircuit<'_>,
    name: &str,
    [a, b]: [&str; 2],
    bead: &FerriteBead,
) -> Result<(), NonlinearError> {
    let spec = bead.spec();
    let mut cur = a.to_owned();
    if spec.r_dc.into_base() > 0.0 {
        let next = format!("{name}_rdc");
        circuit.add_resistor(&format!("{name}_Rdc"), [&cur, &next], spec.r_dc)?;
        cur = next;
    }
    for (idx, &(l, fr)) in spec.poles.iter().enumerate() {
        let next = if idx + 1 == spec.poles.len() {
            b.to_owned()
        } else {
            format!("{name}_p{idx}")
        };
        let r_p = std::f64::consts::TAU * fr.into_base() * l.into_base();
        circuit.add_inductor(&format!("{name}_L{idx}"), [&cur, &next], l)?;
        circuit.add_resistor(
            &format!("{name}_Rp{idx}"),
            [&cur, &next],
            ElectricalImpedance::from_base(r_p),
        )?;
        cur = next;
    }
    if spec.parasitic_c.into_base() > 0.0 {
        circuit.add_capacitor(&format!("{name}_Cp"), [a, b], spec.parasitic_c)?;
    }
    Ok(())
}

/// Stamp a 4-port coupled [`CommonModeChoke`] between `[w1_in, w1_out, w2_in, w2_out]`.
///
/// Exact modal realization: each winding carries `R_dc` and leakage `L_dm` in series, and the
/// shared magnetizing branch `0.5 * L_cm || 0.5 * R_core` carries `I_1 + I_2` so common-mode
/// impedance sees `L_cm || R_core` while differential-mode impedance sees `R_dc + j w L_dm`.
/// Inter-winding capacitance `C_iw` is split symmetrically across input and output terminals.
pub fn stamp_common_mode_choke(
    circuit: &mut NonlinearCircuit<'_>,
    name: &str,
    [w1_in, w1_out, w2_in, w2_out]: [&str; 4],
    choke: &CommonModeChoke,
) -> Result<(), NonlinearError> {
    let spec = choke.spec();
    let mut w1_a = w1_in.to_owned();
    let mut w2_a = w2_in.to_owned();
    if spec.r_dc.into_base() > 0.0 {
        let n1 = format!("{name}_w1r");
        let n2 = format!("{name}_w2r");
        circuit.add_resistor(&format!("{name}_Rdc1"), [&w1_a, &n1], spec.r_dc)?;
        circuit.add_resistor(&format!("{name}_Rdc2"), [&w2_a, &n2], spec.r_dc)?;
        w1_a = n1;
        w2_a = n2;
    }
    let w1_m = format!("{name}_w1m");
    let w2_m = format!("{name}_w2m");
    if spec.leakage_inductance.into_base() > 0.0 {
        circuit.add_inductor(
            &format!("{name}_Ldm1"),
            [&w1_a, &w1_m],
            spec.leakage_inductance,
        )?;
        circuit.add_inductor(
            &format!("{name}_Ldm2"),
            [&w2_a, &w2_m],
            spec.leakage_inductance,
        )?;
    } else {
        circuit.add_voltage_source(
            &format!("{name}_Vsh1"),
            [&w1_a, &w1_m],
            ElectricPotential::from_base(0.0),
        )?;
        circuit.add_voltage_source(
            &format!("{name}_Vsh2"),
            [&w2_a, &w2_m],
            ElectricPotential::from_base(0.0),
        )?;
    }
    // Shared magnetizing branch carrying I_1 + I_2 (scaled by 0.5 so CM sees L_cm || R_core).
    let l_m = Inductance::from_base(0.5 * spec.cm_inductance.into_base());
    circuit.add_inductor(&format!("{name}_Lcm"), [&w1_m, w1_out], l_m)?;
    if spec.r_core.into_base().is_finite() && spec.r_core.into_base() > 0.0 {
        let r_m = ElectricalImpedance::from_base(0.5 * spec.r_core.into_base());
        circuit.add_resistor(&format!("{name}_Rcore"), [&w1_m, w1_out], r_m)?;
    }
    // Mirror magnetizing voltage V(w1_m, w1_out) onto winding 2 and feed I_2 into winding 1.
    let w2_ref = format!("{name}_w2ref");
    let sense_2 = circuit.add_voltage_source(
        &format!("{name}_Vs2"),
        [&w2_m, &w2_ref],
        ElectricPotential::from_base(0.0),
    )?;
    let v_expr =
        BehavioralExpr::parse(&format!("V({w1_m}, {w1_out})")).map_err(NonlinearError::Source)?;
    circuit.behavioral_voltage(&format!("{name}_Ew2"), [&w2_ref, w2_out], v_expr)?;
    circuit.add_cccs(
        &format!("{name}_Fw1"),
        [w1_out, &w1_m],
        sense_2,
        Dimensionless::from_base(1.0),
    )?;
    let ciw = spec.interwinding_c.into_base();
    if ciw > 0.0 {
        let c_half = Capacitance::from_base(0.5 * ciw);
        circuit.add_capacitor(&format!("{name}_Ciw_in"), [w1_in, w2_in], c_half)?;
        circuit.add_capacitor(&format!("{name}_Ciw_out"), [w1_out, w2_out], c_half)?;
    }
    Ok(())
}

/// Transformer functional family.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TransformerKind {
    /// Step-up / step-down power or isolation transformer.
    PowerIsolation,
    /// Autotransformer / variac (shared primary-secondary tap).
    Autotransformer,
    /// Planar PCB-winding transformer.
    Planar,
    /// Flyback coupled inductor.
    Flyback,
    /// Wideband pulse transformer.
    Pulse,
    /// Current transformer (CT).
    CurrentTransformer,
    /// Potential / voltage transformer (PT).
    PotentialTransformer,
    /// RF balun.
    RfBalun,
}

/// Ideal transformer with finite magnetizing inductance `L_m` and winding resistance.
#[derive(Clone, Copy, Debug)]
pub struct TransformerStamp {
    /// Functional family.
    pub kind: TransformerKind,
    /// Turns ratio `n = N_sec / N_pri` (`> 0`).
    pub turns_ratio: f64,
    /// Primary magnetizing inductance `L_m`.
    pub magnetizing_l: Inductance,
    /// Series winding resistance per side.
    pub winding_r: ElectricalImpedance,
}

impl TransformerStamp {
    /// Stamp between primary `[p_pos, p_neg]` and secondary `[s_pos, s_neg]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [p_pos, p_neg]: [&str; 2],
        [s_pos, s_neg]: [&str; 2],
    ) -> Result<(), NonlinearError> {
        let p_in = format!("{name}_pin");
        let s_in = format!("{name}_sin");
        circuit.add_resistor(&format!("{name}_Rp"), [p_pos, &p_in], self.winding_r)?;
        circuit.add_resistor(&format!("{name}_Rs"), [s_pos, &s_in], self.winding_r)?;
        circuit.add_inductor(&format!("{name}_Lm"), [&p_in, p_neg], self.magnetizing_l)?;
        // Ideal turns-ratio transformer: V_s = n * V_p, I_p = n * I_s.
        let n = self.turns_ratio;
        let sense_s = circuit.add_voltage_source(
            &format!("{name}_Vsense"),
            [&format!("{name}_sref"), &s_in],
            ElectricPotential::from_base(0.0),
        )?;
        let e_expr = BehavioralExpr::parse(&format!("{n:.17e} * V({p_in}, {p_neg})"))
            .map_err(NonlinearError::Source)?;
        circuit.behavioral_voltage(
            &format!("{name}_Esec"),
            [&format!("{name}_sref"), s_neg],
            e_expr,
        )?;
        circuit.add_cccs(
            &format!("{name}_Fpri"),
            [&p_in, p_neg],
            sense_s,
            Dimensionless::from_base(n),
        )
    }
}

/// Antoniou synthetic active inductor (gyrator) realizing `L_eq = R_1 R_3 R_5 C_4 / R_2`.
#[derive(Clone, Copy, Debug)]
pub struct ActiveGyrator {
    /// Port resistor `R_1`.
    pub r1: ElectricalImpedance,
    /// Feedback resistor `R_2`.
    pub r2: ElectricalImpedance,
    /// Bridge resistor `R_3`.
    pub r3: ElectricalImpedance,
    /// Gyrated capacitor `C_4`.
    pub c4: Capacitance,
    /// Ground resistor `R_5`.
    pub r5: ElectricalImpedance,
}

impl ActiveGyrator {
    /// Exact equivalent synthetic inductance `L_eq = R_1 * R_3 * R_5 * C_4 / R_2`.
    #[must_use]
    pub fn equivalent_inductance(&self) -> Inductance {
        Inductance::from_base(
            self.r1.into_base() * self.r3.into_base() * self.r5.into_base() * self.c4.into_base()
                / self.r2.into_base().max(1e-12),
        )
    }

    /// Stamp an ideal lossless gyrator between `[port, ground]` synthesizing `L_eq`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [pos, neg]: [&str; 2],
    ) -> Result<(), NonlinearError> {
        circuit.add_inductor(
            &format!("{name}_Leq"),
            [pos, neg],
            self.equivalent_inductance(),
        )
    }
}
