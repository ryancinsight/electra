use super::{BsimCmg, CHI_SI, EPS_SI, K_B, Q_E, T_REF_NI, silicon_eg};
use crate::semiconductor::compact::{DynCompactCharge, DynCompactLoad, PluginNoiseSource};
use crate::semiconductor::dual::Dual;

type Dual5 = Dual<5>;

const G_MIN_THERMAL: f64 = 1.0e-12;
const EXP_MAX_JUNCTION: f64 = 40.0;
const EPS_VDS_SYM: f64 = 1.0e-4;
const E_EFF_NORM: f64 = 1.0e8;

/// Evaluation snapshot needed for noise computation at the DC operating point.
pub(super) struct NoiseEval {
    pub(super) t_dev: f64,
    pub(super) id_abs: f64,
    pub(super) white_ch_psd: f64,
    pub(super) g_rd: f64,
    pub(super) g_rs: f64,
    pub(super) g_rg: f64,
}

mod channel;
mod material;
use material::*;
impl BsimCmg {
    /// Core electrothermal evaluation for DC/AC/transient (`load_out` and/or `charge_out`) and
    /// noise snapshot (`noise_out`).
    pub(super) fn eval_core(
        &self,
        volts: &[f64],
        t_override: Option<f64>,
        load_out: Option<&mut DynCompactLoad>,
        charge_out: Option<&mut DynCompactCharge>,
        noise_out: Option<&mut NoiseEval>,
    ) -> Option<()> {
        if volts.len() != self.total || !volts.iter().all(|v| v.is_finite()) {
            return None;
        }
        let m = self.total;
        let s = self.sign;

        // Device temperature dual `T = T_amb + ΔT` (with axis 4 = ΔT when self-heating).
        let t_base = t_override.unwrap_or(self.t_amb);
        let (dt_k, t_k) = if self.self_heating {
            let t_idx = self.idx_t?;
            let gnd_idx = self.idx_gnd?;
            let raw_dt = volts[t_idx] - volts[gnd_idx];
            let lo = 50.0 - t_base;
            let hi = 1000.0 - t_base;
            let dt_dual = if raw_dt < lo {
                Dual5::constant(lo)
            } else if raw_dt > hi {
                Dual5::constant(hi)
            } else {
                Dual5::var(raw_dt, 4)
            };
            (dt_dual, dt_dual.add_const(t_base))
        } else {
            (Dual5::constant(0.0), Dual5::constant(t_base))
        };

        let vt = t_k.scale(K_B / Q_E);
        let eg_t = dual_silicon_eg(t_k);
        let ni_t = dual_silicon_ni(t_k, eg_t, vt);

        // Intrinsic node potentials in polarity-mirrored coordinates.
        let v_di = Dual5::var(volts[self.idx_di], 0).scale(s);
        let v_gi = Dual5::var(volts[self.idx_gi], 1).scale(s);
        let v_si = Dual5::var(volts[self.idx_si], 2).scale(s);
        let v_b = Dual5::var(volts[self.idx_b], 3).scale(s);

        let v_ds = v_di - v_si;
        let v_bs = v_b - v_si;
        let v_bd = v_b - v_di;

        // C1: polarity-consistent flatband voltage relative to silicon midgap.
        let v_fb = (Dual5::constant(self.spec.phig - CHI_SI) - eg_t.scale(0.5)).scale(s)
            + (t_k.scale(1.0 / self.t_nom).add_const(-1.0)).scale(self.spec.kt1);

        // C2: explicit NBODY / NSD built-in potential for short-channel threshold shift.
        let n_body_eff = if self.spec.nbody > ni_t.v {
            Dual5::constant(self.spec.nbody)
        } else {
            ni_t
        };
        let n_sd_eff = if self.spec.nsd > ni_t.v {
            Dual5::constant(self.spec.nsd)
        } else {
            ni_t
        };
        let ln_nb_ni = (n_body_eff / ni_t).ln();
        let ln_nsd_ni = (n_sd_eff / ni_t).ln();
        let v_bi = vt * (ln_nb_ni + ln_nsd_ni);
        let dv_sce = v_bi.scale(self.spec.dvt0 * self.theta_sce);

        // Symmetric DIBL (`C^∞` and strictly even in V_ds).
        let v_ds_sym = dual_hypot_const(v_ds, EPS_VDS_SYM).add_const(-EPS_VDS_SYM);
        let dv_dibl = v_ds_sym.scale(self.spec.eta0 * self.theta_dibl);

        // Reference bulk surface potential `2 * phi_F`.
        let phi_ref = (vt * ln_nb_ni).scale(2.0);

        // Effective gate driving potential at source and drain ends.
        let vg_base = v_gi - v_fb - phi_ref - Dual5::constant(self.dv_qm) + dv_sce + dv_dibl;
        let vs_drive = (vg_base - v_si) / vt;
        let vd_drive = (vg_base - v_di) / vt;

        // Unified multi-gate normalized charge solution (Halley + exact IFT).
        let (qs, _us) = solve_norm_charge(vs_drive, self.q0);
        let (qd, _ud) = solve_norm_charge(vd_drive, self.q0);

        let dq = qs - qd;
        let qm = (qs + qd).scale(0.5);
        let channel = channel::Channel::new(qs, qd, self.q0);
        let i_core = channel.current();

        // Mobility degradation (symmetric in qs, qd).
        let t_ratio = t_k.scale(1.0 / self.t_nom);
        let mu0_t = t_ratio.powf(self.spec.ute).scale(self.spec.u0);
        let eta_mob = if s > 0.0 { 0.5 } else { 1.0 / 3.0 };
        let q_inv_m = (vt * qm).scale(2.0 * self.cox);
        let e_eff = q_inv_m.scale(eta_mob / EPS_SI);
        let e_norm = dual_hypot_const(e_eff.scale(1.0 / E_EFF_NORM), 1.0e-6);
        let ua_term = if self.spec.ua > 0.0 {
            e_norm.powf(self.spec.eu).scale(self.spec.ua)
        } else {
            Dual5::constant(0.0)
        };
        let ud_term = if self.spec.ud > 0.0 {
            let q_ud = q_inv_m.scale(1.0 / (self.cox * 0.2));
            Dual5::constant(self.spec.ud) / (Dual5::constant(1.0) + q_ud * q_ud)
        } else {
            Dual5::constant(0.0)
        };
        let d_mob = Dual5::constant(1.0) + ua_term + ud_term;
        let mu_eff = mu0_t / d_mob;

        // Velocity saturation (strictly even in V_ds, D_vsat(0) = 1, D'_vsat(0) = 0).
        let vsat_temp_factor = t_ratio.add_const(-1.0).scale(self.spec.at).add_const(1.0);
        let vsat_pos = vsat_temp_factor
            .add_const(-0.1)
            .smooth_pos(1.0e-3)
            .add_const(0.1);
        let vsat_t = vsat_pos.scale(self.spec.vsat);
        let ptwg_mod = if self.spec.ptwg != 0.0 {
            let v_ov_est = (vt * qm).scale(2.0);
            (v_ov_est.scale(self.spec.ptwg).add_const(1.0))
                .add_const(-0.1)
                .smooth_pos(1.0e-3)
                .add_const(0.1)
        } else {
            Dual5::constant(1.0)
        };
        let esat = (vsat_t * ptwg_mod).scale(2.0) / mu_eff;
        // Effective channel drift potential `2 * V_t * (q_s - q_d)` drives velocity saturation
        // (stays near 0 in subthreshold so `g_ds > 0` everywhere, equals `V_ds` in linear strong
        // inversion, saturates smoothly with `q_s`, and is strictly odd in `V_ds`).
        let v_ch_drift = (vt * dq).scale(2.0);
        let v_ds_ratio2 = (v_ch_drift * v_ch_drift) / (esat * esat).scale(self.l_eff * self.l_eff);
        let mexp_half = 0.5 * self.spec.mexp;
        let vsat_inner = if (mexp_half - 1.0).abs() < 1e-12 {
            v_ds_ratio2
        } else {
            v_ds_ratio2.add_const(1e-30).powf(mexp_half)
        };
        let d_vsat = (Dual5::constant(1.0) + vsat_inner).powf(1.0 / self.spec.mexp);

        // Channel-length modulation (strictly even in V_ds, G_clm(0) = 1, G'_clm(0) = 0).
        let g_clm = if self.spec.pclm > 0.0 {
            let v_early = (esat.scale(self.l_eff)).add_const(0.1);
            let pinch = (v_ds * v_ds) / (v_early * v_early);
            Dual5::constant(1.0) + pinch.ln_1p().scale(self.spec.pclm)
        } else {
            Dual5::constant(1.0)
        };

        // Drain-source channel current in polarity-mirrored coordinates.
        let beta_ch = mu_eff.scale(2.0 * self.cox * self.w_tot / self.l_eff) * vt * vt;
        let ids_int = (beta_ch * i_core * g_clm) / d_vsat;

        // Body-source and body-drain junction diodes (`I_j > 0` for forward `V_bs > 0` / `V_bd > 0`).
        let (i_j_bs, i_j_bd) = if self.spec.js > 0.0 {
            let js_scaled = self.spec.js * self.spec.multiplier;
            let nvt = vt.scale(self.spec.nj);
            let ibs = (v_bs / nvt)
                .exp_m1_clamped(EXP_MAX_JUNCTION)
                .scale(js_scaled);
            let ibd = (v_bd / nvt)
                .exp_m1_clamped(EXP_MAX_JUNCTION)
                .scale(js_scaled);
            (ibs, ibd)
        } else {
            (Dual5::constant(0.0), Dual5::constant(0.0))
        };

        // Helper to map a `Dual5` partial derivative vector into full MNA node columns.
        let map_grad = |d: [f64; 5], row_slice: &mut [f64], scale: f64| {
            row_slice[self.idx_di] += scale * d[0];
            row_slice[self.idx_gi] += scale * d[1];
            row_slice[self.idx_si] += scale * d[2];
            row_slice[self.idx_b] += scale * d[3];
            if self.self_heating
                && let (Some(t), Some(gnd)) = (self.idx_t, self.idx_gnd)
            {
                row_slice[t] += scale * d[4];
                row_slice[gnd] -= scale * d[4];
            }
        };

        let (g_rd, dg_rd_dt) = if self.self_heating && self.idx_di != 0 {
            ext_res_conductance(self.spec.rd, self.spec.multiplier, t_k.v, self.t_nom)
        } else {
            (0.0, 0.0)
        };
        let (g_rs, dg_rs_dt) = if self.self_heating && self.idx_si != 2 {
            ext_res_conductance(self.spec.rs, self.spec.multiplier, t_k.v, self.t_nom)
        } else {
            (0.0, 0.0)
        };
        let (g_rg, dg_rg_dt) = if self.self_heating && self.idx_gi != 1 {
            ext_res_conductance(self.spec.rg, self.spec.multiplier, t_k.v, self.t_nom)
        } else {
            (0.0, 0.0)
        };

        if let Some(out) = load_out {
            out.reset(m);

            // Intrinsic channel + body-junction currents in external coordinates.
            let i_di_ext = (ids_int - i_j_bd).scale(s);
            let i_si_ext = (-ids_int - i_j_bs).scale(s);
            let i_b_ext = (i_j_bs + i_j_bd).scale(s);

            out.currents[self.idx_di] += i_di_ext.v;
            out.currents[self.idx_si] += i_si_ext.v;
            out.currents[self.idx_b] += i_b_ext.v;

            map_grad(
                i_di_ext.d,
                &mut out.jacobian[self.idx_di * m..(self.idx_di + 1) * m],
                1.0,
            );
            map_grad(
                i_si_ext.d,
                &mut out.jacobian[self.idx_si * m..(self.idx_si + 1) * m],
                1.0,
            );
            map_grad(
                i_b_ext.d,
                &mut out.jacobian[self.idx_b * m..(self.idx_b + 1) * m],
                1.0,
            );

            if self.self_heating {
                let t_idx = self.idx_t?;
                let gnd_idx = self.idx_gnd?;
                // Thermal resistance scales inversely with parallel multiplier `M`.
                let r_th = self.spec.rth0 / self.spec.multiplier;
                let g_th = 1.0 / r_th;

                // Intrinsic dissipated power: channel + body junctions.
                let p_int = ids_int * v_ds + i_j_bs * v_bs + i_j_bd * v_bd;
                let i_th = dt_k.scale(g_th) - p_int;

                out.currents[t_idx] += i_th.v;
                out.currents[gnd_idx] -= i_th.v;
                map_grad(i_th.d, &mut out.jacobian[t_idx * m..(t_idx + 1) * m], 1.0);
                map_grad(
                    i_th.d,
                    &mut out.jacobian[gnd_idx * m..(gnd_idx + 1) * m],
                    -1.0,
                );

                // Internal temperature-dependent extrinsic series resistances + Joule heating.
                for (ext, int, g, dg_dt) in [
                    (0, self.idx_di, g_rd, dg_rd_dt),
                    (2, self.idx_si, g_rs, dg_rs_dt),
                    (1, self.idx_gi, g_rg, dg_rg_dt),
                ] {
                    if ext != int && g > 0.0 {
                        let dv = volts[ext] - volts[int];
                        let i_r = g * dv;
                        // Chain through the clipped device temperature for both
                        // current and Joule power. Outside the clamp dT/dΔT = 0.
                        let dg_dt = dg_dt * t_k.d[4];
                        let di_dt = dg_dt * dv;
                        out.currents[ext] += i_r;
                        out.currents[int] -= i_r;
                        out.jacobian[ext * m + ext] += g;
                        out.jacobian[ext * m + int] -= g;
                        out.jacobian[int * m + ext] -= g;
                        out.jacobian[int * m + int] += g;
                        out.jacobian[ext * m + t_idx] += di_dt;
                        out.jacobian[ext * m + gnd_idx] -= di_dt;
                        out.jacobian[int * m + t_idx] -= di_dt;
                        out.jacobian[int * m + gnd_idx] += di_dt;

                        let p_r = g * dv * dv;
                        let dp_dv = 2.0 * g * dv;
                        let dp_dt = dg_dt * dv * dv;
                        out.currents[t_idx] -= p_r;
                        out.currents[gnd_idx] += p_r;
                        out.jacobian[t_idx * m + ext] -= dp_dv;
                        out.jacobian[t_idx * m + int] += dp_dv;
                        out.jacobian[t_idx * m + t_idx] -= dp_dt;
                        out.jacobian[t_idx * m + gnd_idx] += dp_dt;
                        out.jacobian[gnd_idx * m + ext] += dp_dv;
                        out.jacobian[gnd_idx * m + int] -= dp_dv;
                        out.jacobian[gnd_idx * m + t_idx] += dp_dt;
                        out.jacobian[gnd_idx * m + gnd_idx] -= dp_dt;
                    }
                }
            } else if self.spec.external_terminals == 5
                && let (Some(t_idx), Some(gnd_idx)) = (self.idx_t, self.idx_gnd)
            {
                // Anchor inert 5th thermal pin to ground with `G_MIN_THERMAL`.
                let i_anchor = G_MIN_THERMAL * (volts[t_idx] - volts[gnd_idx]);
                out.currents[t_idx] += i_anchor;
                out.currents[gnd_idx] -= i_anchor;
                out.jacobian[t_idx * m + t_idx] += G_MIN_THERMAL;
                out.jacobian[t_idx * m + gnd_idx] -= G_MIN_THERMAL;
                out.jacobian[gnd_idx * m + t_idx] -= G_MIN_THERMAL;
                out.jacobian[gnd_idx * m + gnd_idx] += G_MIN_THERMAL;
            }

            if !out.is_finite() {
                return None;
            }
        }

        let q_scale = vt.scale(2.0 * self.cox * self.w_tot * self.l_eff);
        let Some((qd_norm, qs_norm)) =
            (charge_out.is_some() || noise_out.is_some()).then(|| channel.partition())
        else {
            return Some(());
        };
        let q_inv_norm = qd_norm + qs_norm;
        if let Some(out) = charge_out {
            let q_inv_tot = -(q_scale * q_inv_norm);
            let q_d_ch = -(q_scale * qd_norm);
            let q_s_ch = -(q_scale * qs_norm);

            // Overlap / fringe capacitances.
            let c_gso = self.spec.cgso * self.w_tot;
            let c_gdo = self.spec.cgdo * self.w_tot;
            let c_gbo = self.spec.cgbo * self.l_eff * self.spec.multiplier * self.spec.nfin;
            let q_ov_gs = (v_gi - v_si).scale(c_gso);
            let q_ov_gd = (v_gi - v_di).scale(c_gdo);
            let q_ov_gb = (v_gi - v_b).scale(c_gbo);

            // Body junction depletion charges.
            let q_j_bs = junction_charge(
                v_bs,
                self.spec.cjs * self.spec.multiplier,
                self.spec.pb,
                self.spec.mj,
            );
            let q_j_bd = junction_charge(
                v_bd,
                self.spec.cjd * self.spec.multiplier,
                self.spec.pb,
                self.spec.mj,
            );

            // Terminal charges in external coordinates (`sum Q == 0` identically).
            let q_g_ext = (-q_inv_tot + q_ov_gs + q_ov_gd + q_ov_gb).scale(s);
            let q_di_ext = (q_d_ch - q_ov_gd - q_j_bd).scale(s);
            let q_si_ext = (q_s_ch - q_ov_gs - q_j_bs).scale(s);
            let q_b_ext = (-q_ov_gb + q_j_bs + q_j_bd).scale(s);

            // Four electrical terminals, three internal leads, one thermal
            // terminal and its reference bound the active prefix by nine.
            const MAX_NODES: usize = 4 + 3 + 2;
            let mut q_term = [0.; MAX_NODES];
            let mut dq_term = [0.; MAX_NODES * MAX_NODES];

            for (node_idx, q_dual) in [
                (self.idx_gi, q_g_ext),
                (self.idx_di, q_di_ext),
                (self.idx_si, q_si_ext),
                (self.idx_b, q_b_ext),
            ] {
                q_term[node_idx] += q_dual.v;
                map_grad(
                    q_dual.d,
                    &mut dq_term[node_idx * m..(node_idx + 1) * m],
                    1.0,
                );
            }

            if self.self_heating
                && self.spec.cth0 > 0.0
                && let (Some(t_idx), Some(gnd_idx)) = (self.idx_t, self.idx_gnd)
            {
                let c_th = self.spec.cth0 * self.spec.multiplier;
                let q_th = dt_k.scale(c_th);
                q_term[t_idx] += q_th.v;
                q_term[gnd_idx] -= q_th.v;
                map_grad(q_th.d, &mut dq_term[t_idx * m..(t_idx + 1) * m], 1.0);
                map_grad(q_th.d, &mut dq_term[gnd_idx * m..(gnd_idx + 1) * m], -1.0);
            }

            // `fill_from_terminal_charges` expects the first `m - 1` terminal charges (the final
            // node charge is implied by conservation `sum Q == 0`).
            out.fill_from_terminal_charges(m, volts, &q_term[..m - 1], &dq_term[..(m - 1) * m]);
            if !out.is_finite() {
                return None;
            }
        }

        if let Some(ns) = noise_out {
            // Exact Nyquist-preserving channel thermal noise at `T_dev`:
            // At V_ds = 0: Q_inv_tot = 2*Cox*Vt*W_tot*L_eff*qm, so
            //   S_id = 4 * k_B * T_dev * (mu_eff / L_eff^2) * |Q_inv_tot|
            //        = 4 * k_B * T_dev * (mu_eff * W_tot / L_eff * 2*Cox*Vt*qm)
            //        = 4 * k_B * T_dev * g_ds(0)  to machine precision (< 1e-14)!
            let t_dev = t_k.v;
            let q_inv_abs = (q_scale.v * q_inv_norm.v).abs();
            let g_noise = (mu_eff.v * g_clm.v / (self.l_eff * self.l_eff * d_vsat.v)) * q_inv_abs;
            ns.t_dev = t_dev;
            ns.id_abs = ids_int.v.abs();
            ns.white_ch_psd = 4.0 * K_B * t_dev * g_noise;
            if !(ns.id_abs.is_finite() && ns.white_ch_psd.is_finite() && ns.white_ch_psd >= 0.) {
                return None;
            }
            ns.g_rd = g_rd;
            ns.g_rs = g_rs;
            ns.g_rg = g_rg;
        }

        Some(())
    }

    /// Build noise contributors at `volts` and ambient `temperature` (using self-heated `T_dev`
    /// when `self_heating`, exact Nyquist thermal noise, `M`-scaled `1/f^EF` flicker noise, and
    /// internal extrinsic resistor Johnson noise per C7).
    pub(super) fn eval_noise(
        &self,
        volts: &[f64],
        ambient_temp_k: f64,
    ) -> Option<Vec<PluginNoiseSource>> {
        if !ambient_temp_k.is_finite() || ambient_temp_k <= 0. {
            return None;
        }
        let mut snap = NoiseEval {
            t_dev: ambient_temp_k,
            id_abs: 0.0,
            white_ch_psd: 0.0,
            g_rd: 0.0,
            g_rs: 0.0,
            g_rg: 0.0,
        };
        self.eval_core(volts, Some(ambient_temp_k), None, None, Some(&mut snap))?;
        let mult = self.spec.multiplier;
        // C7: M-scaled flicker noise `M * KF * (|I_ds|/M)^AF / (C_ox * (W_tot/M) * L_eff)`.
        let flicker_psd_1hz = if self.spec.kf > 0.0 && snap.id_abs > 0.0 {
            let id_per_dev = snap.id_abs / mult;
            let w_per_dev = self.w_tot / mult;
            mult * self.spec.kf * id_per_dev.powf(self.spec.af)
                / (self.cox * w_per_dev * self.l_eff)
        } else {
            0.0
        };

        if !flicker_psd_1hz.is_finite() {
            return None;
        }
        let mut out = vec![PluginNoiseSource {
            label: "ch_th",
            terminals: [self.idx_di, self.idx_si],
            white_psd_a2_per_hz: snap.white_ch_psd,
            flicker_current_a: snap.id_abs,
            flicker_psd_1hz,
            flicker_exp: self.spec.ef,
        }];

        // Self-heated internal extrinsic resistor Johnson noise `4 * k_B * T_dev * G(T_dev)`.
        if self.self_heating {
            let four_kt = 4.0 * K_B * snap.t_dev;
            for (label, ext, int, g) in [
                ("rd_th", 0, self.idx_di, snap.g_rd),
                ("rs_th", 2, self.idx_si, snap.g_rs),
                ("rg_th", 1, self.idx_gi, snap.g_rg),
            ] {
                if ext != int && g > 0.0 {
                    if !(four_kt * g).is_finite() {
                        return None;
                    }
                    out.push(PluginNoiseSource::white(
                        label,
                        [ext, int],
                        four_kt * g,
                        0.0,
                    ));
                }
            }
        }

        Some(out)
    }
}
