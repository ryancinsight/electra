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

#[inline]
fn dual_hypot_const(x: Dual5, c: f64) -> Dual5 {
    let r = x.v.hypot(c);
    if r == 0.0 {
        Dual5::constant(0.0)
    } else {
        let slope = x.v / r;
        Dual5 {
            v: r,
            d: x.d.map(|d| d * slope),
        }
    }
}

/// Exact `atanh(x) - x` for `|x| < 1`, cancellation-free near `x = 0`.
#[inline]
fn dual_atanh_minus_x(x: Dual5) -> Dual5 {
    let xv = x.v.clamp(-1.0 + 1e-15, 1.0 - 1e-15);
    let x2 = xv * xv;
    let (v, slope) = if xv.abs() < 1.0e-4 {
        let v = xv * x2 * (1.0 / 3.0 + x2 * (0.2 + x2 / 7.0));
        let slope = x2 * (1.0 + x2 * (1.0 + x2));
        (v, slope)
    } else {
        let v = xv.atanh() - xv;
        let slope = x2 / (1.0 - x2);
        (v, slope)
    };
    Dual5 {
        v,
        d: x.d.map(|d| d * slope),
    }
}

/// Solve the unified multi-gate charge equation
/// `F(u) = u + ln(1 + exp(u) / q0) + 2 * exp(u) - v = 0`
/// for `u = ln(q)` via Halley's method, returning `(q, u)` with exact IFT derivatives in `Dual5`.
#[inline]
fn solve_norm_charge(v: Dual5, q0: f64) -> (Dual5, Dual5) {
    let vv = v.v;
    if vv < -45.0 {
        // Deep subthreshold: `q = exp(v)` is exact to < 1e-16 and avoids exp underflow issues.
        let qv = if vv < -700.0 { 0.0 } else { vv.exp() };
        let q = Dual5 {
            v: qv,
            d: v.d.map(|d| d * qv),
        };
        return (q, v);
    }

    let mut u = if vv > 2.0 {
        let q_init = 0.5 * (vv - (0.5 * vv).max(1.0).ln());
        q_init.max(1e-12).ln()
    } else if vv < -2.0 {
        vv
    } else {
        0.5 * vv - 0.5
    };

    for _ in 0..32 {
        let q = u.min(500.0).exp();
        let r = q / q0;
        let f = u + r.ln_1p() + 2.0 * q - vv;
        let df = 1.0 + r / (1.0 + r) + 2.0 * q;
        let d2f = r / ((1.0 + r) * (1.0 + r)) + 2.0 * q;
        let denom = df - 0.5 * f * d2f / df;
        let step = f / denom;
        u -= step;
        if step.abs() <= 1e-14 * (1.0 + u.abs()) {
            break;
        }
    }

    let qv = u.min(500.0).exp();
    let r = qv / q0;
    let df = 1.0 + r / (1.0 + r) + 2.0 * qv;
    let inv_df = df.recip();
    let u_dual = Dual5 {
        v: u,
        d: v.d.map(|d| d * inv_df),
    };
    let q_dual = Dual5 {
        v: qv,
        d: u_dual.d.map(|d| d * qv),
    };
    (q_dual, u_dual)
}

/// Silicon bandgap `E_g(T)` in `Dual5`.
#[inline]
fn dual_silicon_eg(t_k: Dual5) -> Dual5 {
    Dual5::constant(1.16) - (t_k * t_k).scale(7.02e-4) / t_k.add_const(1108.0)
}

/// Intrinsic carrier concentration `n_i(T)` in `Dual5` (`1.45e16 m^-3` at `300.15 K`).
#[inline]
fn dual_silicon_ni(t_k: Dual5, eg_t: Dual5, vt: Dual5) -> Dual5 {
    let eg_ref = silicon_eg(T_REF_NI);
    let vt_ref = K_B * T_REF_NI / Q_E;
    let ratio = t_k.scale(1.0 / T_REF_NI);
    let expo = (Dual5::constant(eg_ref / vt_ref) - eg_t / vt).scale(0.5);
    ratio.powf(1.5).scale(1.45e16) * expo.exp()
}

/// Smooth junction depletion charge `Q_j(v_j)` (`C^1` continuous across `fc * pb`).
#[inline]
fn junction_charge(v_j: Dual5, cj0: f64, pb: f64, mj: f64) -> Dual5 {
    if cj0 <= 0.0 {
        return Dual5::constant(0.0);
    }
    const FC: f64 = 0.5;
    let fcp = FC * pb;
    let one_m = 1.0 - mj;
    if v_j.v <= fcp {
        let s = Dual5::constant(1.0) - v_j.scale(1.0 / pb);
        (Dual5::constant(1.0) - s.powf(one_m)).scale(cj0 * pb / one_m)
    } else {
        let s0 = 1.0 - FC;
        let q0 = cj0 * pb * (1.0 - s0.powf(one_m)) / one_m;
        let c0 = cj0 * s0.powf(-mj);
        let dc0 = cj0 * mj * s0.powf(-mj - 1.0) / pb;
        let dv = v_j.add_const(-fcp);
        Dual5::constant(q0) + dv.scale(c0) + (dv * dv).scale(0.5 * dc0)
    }
}

/// Temperature-dependent extrinsic resistor conductance `(G(T), dG/dΔT)`.
#[inline]
fn ext_res_conductance(r0: f64, m: f64, t_dev: f64, t_nom: f64) -> (f64, f64) {
    if r0 <= 0.0 {
        return (0.0, 0.0);
    }
    // Mild positive metallic TCR `alpha = 1e-3 / K`, floored at 0.2 to stay strictly positive.
    const TCR: f64 = 1.0e-3;
    let raw = 1.0 + TCR * (t_dev - t_nom);
    let (scale, dscale_dt) = if raw > 0.2 { (raw, TCR) } else { (0.2, 0.0) };
    let r_eff = (r0 / m) * scale;
    let g = 1.0 / r_eff;
    let dg_dt = -g * dscale_dt / scale;
    (g, dg_dt)
}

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
        if volts.len() != self.total {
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
        let qm_plus_q0 = qm.add_const(self.q0);

        // Exact drift-diffusion charge-sheet integral (cancellation-free at V_ds = 0):
        //   int_{qd}^{qs} (1 + q/(q + q0) + 2*q) dq
        // = dq * (1 + qm/(qm + q0) + 2*qm) - 2*q0*(atanh(x) - x),  x = dq / (2*(qm + q0)).
        let x_int = dq / qm_plus_q0.scale(2.0);
        let i_core = dq * (Dual5::constant(1.0) + qm / qm_plus_q0 + qm.scale(2.0))
            - dual_atanh_minus_x(x_int).scale(2.0 * self.q0);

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
        let vsat_pos = vsat_temp_factor.smooth_pos(0.05).add_const(0.1);
        let vsat_t = vsat_pos.scale(self.spec.vsat);
        let ptwg_mod = if self.spec.ptwg != 0.0 {
            let v_ov_est = (vt * qm).scale(2.0);
            (v_ov_est.scale(self.spec.ptwg).add_const(1.0))
                .smooth_pos(0.05)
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

        // Exact Ward–Dutton channel charge integral (zero cancellation at V_ds = 0):
        //   h_m = q_m + 0.5 >= 0.5 (since normalized I_core ~ (2*q + 1) dq = 2*(q + 0.5) dq)
        //   Q_inv_norm = q_m + dq^2 / (12 * h_m)
        //   Q_d_norm   = q_m/2 - dq/12 + dq^2/(24*h_m) + dq^3/(240*h_m^2)
        //   Q_s_norm   = q_m/2 + dq/12 + dq^2/(24*h_m) - dq^3/(240*h_m^2)
        let q_scale = vt.scale(2.0 * self.cox * self.w_tot * self.l_eff);
        let hm = qm.add_const(0.5);
        let dq2 = dq * dq;
        let dq2_over_hm = dq2 / hm;
        let q_inv_norm = qm + dq2_over_hm.scale(1.0 / 12.0);

        if let Some(out) = charge_out {
            let dq3_over_hm2 = (dq2_over_hm * dq) / hm;
            let qd_norm = qm.scale(0.5) - dq.scale(1.0 / 12.0)
                + dq2_over_hm.scale(1.0 / 24.0)
                + dq3_over_hm2.scale(1.0 / 240.0);
            let qs_norm = qm.scale(0.5) + dq.scale(1.0 / 12.0) + dq2_over_hm.scale(1.0 / 24.0)
                - dq3_over_hm2.scale(1.0 / 240.0);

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

            let mut q_term = vec![0.0_f64; m];
            let mut dq_term = vec![0.0_f64; m * m];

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
            let t_dev = t_k.v.max(1.0);
            let q_inv_abs = (q_scale.v * q_inv_norm.v).abs();
            let g_noise = (mu_eff.v * g_clm.v / (self.l_eff * self.l_eff * d_vsat.v)) * q_inv_abs;
            ns.t_dev = t_dev;
            ns.id_abs = ids_int.v.abs();
            ns.white_ch_psd = (4.0 * K_B * t_dev * g_noise).max(0.0);
            ns.g_rd = g_rd;
            ns.g_rs = g_rs;
            ns.g_rg = g_rg;
        }

        Some(())
    }

    /// Build noise contributors at `volts` and ambient `temperature` (using self-heated `T_dev`
    /// when `self_heating`, exact Nyquist thermal noise, `M`-scaled `1/f^EF` flicker noise, and
    /// internal extrinsic resistor Johnson noise per C7).
    pub(super) fn eval_noise(&self, volts: &[f64], ambient_temp_k: f64) -> Vec<PluginNoiseSource> {
        let mut snap = NoiseEval {
            t_dev: ambient_temp_k.max(1.0),
            id_abs: 0.0,
            white_ch_psd: 0.0,
            g_rd: 0.0,
            g_rs: 0.0,
            g_rg: 0.0,
        };
        if self
            .eval_core(
                volts,
                Some(ambient_temp_k.max(1.0)),
                None,
                None,
                Some(&mut snap),
            )
            .is_none()
        {
            return Vec::new();
        }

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
                    out.push(PluginNoiseSource::white(
                        label,
                        [ext, int],
                        four_kt * g,
                        0.0,
                    ));
                }
            }
        }

        out
    }
}
