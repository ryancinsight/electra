use super::{AsmHemt, DOS_2DEG, K_B, Q_E};
use crate::semiconductor::compact::{DynCompactCharge, DynCompactLoad, PluginNoiseSource};
use crate::semiconductor::dual::Dual;

type Dual10 = Dual<10>;

const G_MIN_THERMAL: f64 = 1.0e-12;
const EXP_MAX_GATE: f64 = 40.0;
const EPS_VDS_SYM: f64 = 1.0e-4;
const EPS_POS0_TRAP: f64 = 5.0e-3;
/// Shifted-softplus width `w` and shift `s0` for dynamic trapping (`s0 / w = 15`, exact
/// `sp_shift(0) == 0`, strictly monotone `C^∞`, and `< 0.05%` detrapping accuracy per C4).
const TRAP_SP_W: f64 = 0.8e-3;
const TRAP_SP_SHIFT: f64 = 12.0e-3;

/// Evaluation snapshot needed for noise computation at the DC operating point.
pub(super) struct NoiseEval {
    pub(super) t_dev: f64,
    pub(super) id_abs: f64,
    pub(super) white_ch_psd: f64,
    pub(super) g_rd_acc: f64,
    pub(super) g_rs_acc: f64,
    pub(super) g_rg: f64,
    pub(super) ig_s_abs: f64,
    pub(super) ig_d_abs: f64,
}

#[inline]
fn dual_hypot_const(x: Dual10, c: f64) -> Dual10 {
    let r = x.v.hypot(c);
    if r == 0.0 {
        Dual10::constant(0.0)
    } else {
        let slope = x.v / r;
        Dual10 {
            v: r,
            d: x.d.map(|d| d * slope),
        }
    }
}

/// Exact-zero `C^1` positive part: `0` for `x <= 0`, `x^2 / hypot(x, eps)` for `x > 0` (C5).
#[inline]
fn pos0(x: Dual10, eps: f64) -> Dual10 {
    if x.v <= 0.0 {
        Dual10::constant(0.0)
    } else {
        let r = x.v.hypot(eps);
        let x2 = x.v * x.v;
        let v = x2 / r;
        let slope = x.v * (x2 + 2.0 * eps * eps) / (r * r * r);
        Dual10 {
            v,
            d: x.d.map(|d| d * slope),
        }
    }
}

#[inline]
fn softplus_scalar(z: f64) -> f64 {
    if z > 40.0 {
        z
    } else if z < -40.0 {
        z.exp()
    } else {
        z.exp().ln_1p()
    }
}

#[inline]
fn sigmoid_scalar(z: f64) -> f64 {
    if z >= 0.0 {
        1.0 / (1.0 + (-z).exp())
    } else {
        let e = z.exp();
        e / (1.0 + e)
    }
}

/// Strictly-monotone `C^∞` shifted-softplus capture law `w * (softplus((x - s0)/w) - softplus(-s0/w))`
/// with exact `shifted_softplus(0) == 0.0` (C4).
#[inline]
fn shifted_softplus(x: Dual10, w: f64, s0: f64) -> Dual10 {
    let z = (x.v - s0) / w;
    let base = softplus_scalar(-s0 / w);
    let v = if x.v == 0.0 {
        0.0
    } else {
        w * (softplus_scalar(z) - base)
    };
    let slope = sigmoid_scalar(z);
    Dual10 {
        v,
        d: x.d.map(|d| d * slope),
    }
}

/// Output of the 2-subband 2DEG Newton + IFT solver at one channel end.
struct SubbandPoint {
    /// Normalized 2DEG sheet charge `xi = q * n_s / (C_g * V_tn)`.
    xi: Dual10,
    /// Exact derivative `d(phi)/du = xi * d(phi)/d(xi)` (approaches `V_tn` smoothly in deep
    /// subthreshold with zero `0/0` per C6).
    dphi_du: Dual10,
}

/// Solve the 2-subband 2DEG Fermi-Dirac charge-control equation for `u = ln(xi)` via globally
/// convergent Newton iteration and compute exact IFT derivatives in `Dual10` (with deep-subthreshold
/// `0/0` guard per C6).
fn solve_2deg(v_ov: Dual10, vt_n: Dual10, cg: f64, gamma0: f64, gamma1: f64) -> SubbandPoint {
    let vov = v_ov.v;
    let vtn = vt_n.v;
    let c_dos = (cg / (Q_E * DOS_2DEG)).ln();
    let ns_scale = (cg * vtn) / Q_E;
    let k0 = gamma0 * ns_scale.powf(2.0 / 3.0);
    let k1 = gamma1 * ns_scale.powf(2.0 / 3.0);

    // Deep subthreshold analytical branch: when `v_ov / vtn < -45`, `E_0, E_1 -> 0` and
    // `xi = (2 * q * DOS / C_g) * exp(v_ov / vtn)` is exact to < 1e-16 with `dphi_du == V_tn`!
    let arg_sub = vov / vtn;
    if arg_sub < -45.0 {
        let u_val = arg_sub - c_dos + std::f64::consts::LN_2;
        let xi_val = if u_val < -700.0 { 0.0 } else { u_val.exp() };
        // du = d(v_ov / vt_n) = (d_vov - arg_sub * d_vtn) / vt_n
        let xi_dual = Dual10 {
            v: xi_val,
            d: std::array::from_fn(|i| xi_val * (v_ov.d[i] - arg_sub * vt_n.d[i]) / vtn),
        };
        return SubbandPoint {
            xi: xi_dual,
            dphi_du: vt_n,
        };
    }

    // Initial guess for `u = ln(xi)`: smooth transition between subthreshold and strong 2DEG.
    let mut u = if vov > 2.0 * vtn {
        (vov / vtn).ln().max(-20.0)
    } else {
        arg_sub - c_dos + std::f64::consts::LN_2
    };

    // Helper returning `(ln_s, w0, w1, a0, a1, e0, e1)` without underflow or 0/0.
    let eval_f = |u_cur: f64| -> (f64, f64, f64, f64, f64, f64, f64, f64) {
        let xi = u_cur.min(500.0).exp();
        let xi23 = (2.0 / 3.0 * u_cur.min(500.0)).exp();
        let e0 = k0 * xi23;
        let e1 = k1 * xi23;
        let phi = vov - vtn * xi;
        let a0 = (phi - e0) / vtn;
        let a1 = (phi - e1) / vtn;
        let amax = a0.max(a1);
        let (ln_s, w0, w1) = if amax < -35.0 {
            let r0 = (a0 - amax).exp();
            let r1 = (a1 - amax).exp();
            let rsum = r0 + r1;
            (amax + rsum.ln(), r0 / rsum, r1 / rsum)
        } else {
            let l0 = softplus_scalar(a0);
            let l1 = softplus_scalar(a1);
            let s = l0 + l1;
            let f0 = sigmoid_scalar(a0);
            let f1 = sigmoid_scalar(a1);
            (s.ln(), f0 / s, f1 / s)
        };
        let f = ln_s - c_dos - u_cur;
        let df_du = -(1.0 + (w0 + w1) * xi + (2.0 / 3.0) * (w0 * e0 + w1 * e1) / vtn);
        (f, df_du, w0, w1, a0, a1, e0, e1)
    };

    for _ in 0..40 {
        let (f, df_du, _, _, _, _, _, _) = eval_f(u);
        let step = (f / df_du).clamp(-10.0, 10.0);
        u -= step;
        if step.abs() <= 1e-14 * (1.0 + u.abs()) {
            break;
        }
    }

    let (_, df_du, w0, w1, a0, a1, e0, e1) = eval_f(u);
    let xi_val = u.min(500.0).exp();
    let neg_df_du = -df_du;

    // Exact IFT derivatives:
    //   dF/dV_ov = (w0 + w1) / V_tn
    //   dF/dV_tn = (w0*(-xi - a0 - 2*e0/(3*vtn)) + w1*(-xi - a1 - 2*e1/(3*vtn))) / V_tn
    let wsum = w0 + w1;
    let df_dvov = wsum / vtn;
    let df_dvtn = (w0 * (-xi_val - a0 - (2.0 / 3.0) * e0 / vtn)
        + w1 * (-xi_val - a1 - (2.0 / 3.0) * e1 / vtn))
        / vtn;

    let inv_neg_df = neg_df_du.recip();
    let u_dual = Dual10 {
        v: u,
        d: std::array::from_fn(|i| (df_dvov * v_ov.d[i] + df_dvtn * vt_n.d[i]) * inv_neg_df),
    };
    let xi_dual = Dual10 {
        v: xi_val,
        d: u_dual.d.map(|d| d * xi_val),
    };

    // Compute `dphi_du = V_tn * (1 + (2/3)*(w0*E0 + w1*E1)/V_tn) / (w0 + w1)` in `Dual10`
    // so `phi_eff` carries exact analytical derivatives even with subband quantum capacitance!
    let dphi_du = if a0.max(a1) < -35.0 {
        // Subthreshold asymptotic: w0 + w1 == 1, E0/E1 negligible -> dphi_du == V_tn.
        vt_n
    } else {
        let phi_d = v_ov - vt_n * xi_dual;
        let ns_d = (vt_n * xi_dual).scale(cg / Q_E);
        let ns23 = ns_d.powf(2.0 / 3.0);
        let e0_d = ns23.scale(gamma0);
        let e1_d = ns23.scale(gamma1);
        let a0_d = (phi_d - e0_d) / vt_n;
        let a1_d = (phi_d - e1_d) / vt_n;
        let sp = |a: Dual10| -> (Dual10, Dual10) {
            let lv = softplus_scalar(a.v);
            let sv = sigmoid_scalar(a.v);
            let dsv = sv * (1.0 - sv);
            (
                Dual10 {
                    v: lv,
                    d: a.d.map(|d| d * sv),
                },
                Dual10 {
                    v: sv,
                    d: a.d.map(|d| d * dsv),
                },
            )
        };
        let (l0_d, f0_d) = sp(a0_d);
        let (l1_d, f1_d) = sp(a1_d);
        let s_d = l0_d + l1_d;
        let w0_d = f0_d / s_d;
        let w1_d = f1_d / s_d;
        let num = vt_n + (w0_d * e0_d + w1_d * e1_d).scale(2.0 / 3.0);
        num / (w0_d + w1_d)
    };

    SubbandPoint {
        xi: xi_dual,
        dphi_du,
    }
}

/// Nonlinear velocity-saturating access region current `I_acc(v_acc)` and zero-bias conductance.
#[inline]
fn eval_access_region(v_acc: Dual10, r_tot: Dual10, i_sat: f64, mexp: f64) -> (Dual10, f64) {
    let g0 = r_tot.v.recip();
    let i_lin = v_acc / r_tot;
    if i_sat <= 0.0 || !i_sat.is_finite() {
        return (i_lin, g0);
    }
    let ratio2 = (i_lin * i_lin).scale(1.0 / (i_sat * i_sat));
    let m_half = 0.5 * mexp;
    let inner = if (m_half - 1.0).abs() < 1e-12 {
        ratio2
    } else {
        ratio2.add_const(1e-30).powf(m_half)
    };
    let denom = (Dual10::constant(1.0) + inner).powf(1.0 / mexp);
    let i_acc = i_lin / denom;
    (i_acc, g0 / denom.v)
}

/// Schottky + reverse Poole-Frenkel gate junction leakage current `I_g(v_gj)`.
#[inline]
fn eval_gate_leakage(
    v_gj: Dual10,
    vt: Dual10,
    w_tot: f64,
    igsdio: f64,
    njgs: f64,
    igpf: f64,
    vpf: f64,
) -> Dual10 {
    // Forward thermionic Schottky emission: `I_s * (exp(V / (n * V_t)) - 1)`
    let i_schottky = if igsdio > 0.0 {
        let nvt = vt.scale(njgs);
        (v_gj / nvt)
            .exp_m1_clamped(EXP_MAX_GATE)
            .scale(igsdio * w_tot)
    } else {
        Dual10::constant(0.0)
    };
    // Reverse Poole-Frenkel / trap-assisted leakage (strictly negative for `v_gj < 0`, zero for `v_gj >= 0`):
    let i_pf = if igpf > 0.0 {
        let v_rev = pos0(-v_gj, 0.05);
        let expo = (v_rev.add_const(1e-6).sqrt().scale(1.0 / vpf)).exp_clamped(EXP_MAX_GATE);
        -(v_rev * expo).scale(igpf * w_tot)
    } else {
        Dual10::constant(0.0)
    };
    i_schottky + i_pf
}

impl AsmHemt {
    /// Core electrothermal + dynamic-trapping evaluation for DC/AC/transient (`load_out`,
    /// `charge_out`) and noise snapshot (`noise_out`).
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
        let t_base = t_override.unwrap_or(self.t_amb);

        // Node dual variables (10 independent axes).
        let v_d = Dual10::var(volts[0], 0);
        let v_g = Dual10::var(volts[1], 1);
        let v_s = Dual10::var(volts[2], 2);
        let v_di = Dual10::var(volts[self.idx_di], 3);
        let v_gi = Dual10::var(volts[self.idx_gi], 4);
        let v_si = Dual10::var(volts[self.idx_si], 5);
        let v_b = self
            .idx_b
            .map_or(Dual10::constant(0.0), |b| Dual10::var(volts[b], 6));

        let (dt_k, t_k) = if self.self_heating {
            let dt_idx = self.idx_dt?;
            let gnd_idx = self.idx_gnd?;
            let raw_dt = volts[dt_idx] - volts[gnd_idx];
            let lo = 50.0 - t_base;
            let hi = 1000.0 - t_base;
            let dt_dual = if raw_dt < lo {
                Dual10::constant(lo)
            } else if raw_dt > hi {
                Dual10::constant(hi)
            } else {
                Dual10::var(raw_dt, 7)
            };
            (dt_dual, dt_dual.add_const(t_base))
        } else {
            (Dual10::constant(0.0), Dual10::constant(t_base))
        };

        let v_tr1 = if let (Some(tr1), Some(gnd)) = (self.idx_tr1, self.idx_gnd) {
            Dual10::var(volts[tr1] - volts[gnd], 8)
        } else {
            Dual10::constant(0.0)
        };
        let v_tr2 = if let (Some(tr2), Some(gnd)) = (self.idx_tr2, self.idx_gnd) {
            Dual10::var(volts[tr2] - volts[gnd], 9)
        } else {
            Dual10::constant(0.0)
        };

        let vt = t_k.scale(K_B / Q_E);
        let vt_n = vt.scale(1.0 + self.spec.nfactor);
        let t_ratio = t_k.scale(1.0 / self.t_nom);

        // C5: TRAPMOD-gated positive trap states via exact-zero `C^1` `pos0(x, eps)`.
        let v_tr1_pos = if self.spec.trapmod >= 1 {
            pos0(v_tr1, EPS_POS0_TRAP)
        } else {
            Dual10::constant(0.0)
        };
        let v_tr2_pos = if self.spec.trapmod >= 2 {
            pos0(v_tr2, EPS_POS0_TRAP)
        } else {
            Dual10::constant(0.0)
        };

        let dv_off_tr = v_tr1_pos.scale(self.spec.vofftr1) + v_tr2_pos.scale(self.spec.vofftr2);
        let dr_d_tr = v_tr1_pos.scale(self.spec.rdtr1) + v_tr2_pos.scale(self.spec.rdtr2);

        // Intrinsic channel voltages.
        let v_ds = v_di - v_si;
        let v_ds_sym = dual_hypot_const(v_ds, EPS_VDS_SYM).add_const(-EPS_VDS_SYM);
        let v_off_eff = Dual10::constant(self.spec.voff)
            + t_ratio.add_const(-1.0).scale(self.spec.kt1)
            + dv_off_tr
            - v_ds_sym.scale(self.spec.eta0);

        let v_go = v_gi - v_off_eff;

        // 2-subband 2DEG solution at source and drain ends (Newton + exact IFT + C6 0/0 guard).
        let pt_s = solve_2deg(
            v_go - v_si,
            vt_n,
            self.cg,
            self.spec.gamma0i,
            self.spec.gamma1i,
        );
        let pt_d = solve_2deg(
            v_go - v_di,
            vt_n,
            self.cg,
            self.spec.gamma0i,
            self.spec.gamma1i,
        );

        let xi_s = pt_s.xi;
        let xi_d = pt_d.xi;
        let xi_m = (xi_s + xi_d).scale(0.5);
        let dxi = xi_s - xi_d;
        let dphi_du_m = (pt_s.dphi_du + pt_d.dphi_du).scale(0.5);

        // C6: `phi_eff = V_tn * xi_m + dphi_du_m >= V_tn > 0` strictly (never 0/0 even at -40 V).
        let psi_ds = vt_n * dxi;
        let phi_eff = vt_n * xi_m + dphi_du_m;

        // Mobility degradation (strictly symmetric in S/D).
        let mu0_t = t_ratio.powf(self.spec.ute).scale(self.spec.u0);
        let e_vert = (vt_n * xi_m).scale(self.cg / self.spec.epsilon);
        let d_mob = Dual10::constant(1.0)
            + e_vert.scale(self.spec.ua)
            + (e_vert * e_vert).scale(self.spec.ub);
        let mu_eff = mu0_t / d_mob;

        // Velocity saturation driven by channel drift drop `psi_ds` (strictly even in V_ds,
        // `D_vsat(0) == 1`, `D'_vsat(0) == 0`, preserving Gummel symmetry & Nyquist noise).
        let vsat_temp = t_ratio.add_const(-1.0).scale(self.spec.at).add_const(1.0);
        let vsat_t = vsat_temp
            .add_const(-0.1)
            .smooth_pos(1.0e-3)
            .add_const(0.1)
            .scale(self.spec.vsat);
        let esat_l = (vsat_t.scale(2.0 * self.spec.length)) / mu_eff;
        let ratio2 = (psi_ds * psi_ds) / (esat_l * esat_l);
        let mexp_half = 0.5 * self.spec.mexp;
        let vsat_inner = if (mexp_half - 1.0).abs() < 1e-12 {
            ratio2
        } else {
            ratio2.add_const(1e-30).powf(mexp_half)
        };
        let d_vsat = (Dual10::constant(1.0) + vsat_inner).powf(1.0 / self.spec.mexp);

        // Smooth symmetric CLM (`G_clm(0) == 1`, `G'_clm(0) == 0`).
        let g_clm = if self.spec.lambda > 0.0 {
            Dual10::constant(1.0) + v_ds_sym.scale(self.spec.lambda)
        } else {
            Dual10::constant(1.0)
        };

        // Intrinsic 2DEG channel current.
        let ids_int =
            (mu_eff.scale(self.w_tot * self.cg / self.spec.length) * phi_eff * psi_ds * g_clm)
                / d_vsat;

        // Nonlinear velocity-saturating drain and source access regions.
        let rt_acc = t_ratio.powf(self.spec.uter);
        let (i_acc_d, g_rd_acc) = if self.has_drain_access {
            let r_2deg_d = if self.spec.ldg > 0.0 && self.spec.ns0accd > 0.0 {
                self.spec.ldg / (self.w_tot * Q_E * self.spec.u0accs * self.spec.ns0accd)
            } else {
                0.0
            };
            let r_d0 =
                (self.spec.rdc / self.spec.multiplier + r_2deg_d).max(1e-12 / self.spec.multiplier);
            let r_d_tot = rt_acc.scale(r_d0) + dr_d_tr.scale(1.0 / self.spec.multiplier);
            let i_sat_d = if self.spec.ns0accd > 0.0 {
                self.w_tot * Q_E * self.spec.ns0accd * self.spec.vsataccs
            } else {
                0.0
            };
            eval_access_region(v_d - v_di, r_d_tot, i_sat_d, self.spec.mexpaccd)
        } else {
            (Dual10::constant(0.0), 0.0)
        };

        let (i_acc_s, g_rs_acc) = if self.has_source_access {
            let r_2deg_s = if self.spec.lsg > 0.0 && self.spec.ns0accs > 0.0 {
                self.spec.lsg / (self.w_tot * Q_E * self.spec.u0accs * self.spec.ns0accs)
            } else {
                0.0
            };
            let r_s0 =
                (self.spec.rsc / self.spec.multiplier + r_2deg_s).max(1e-12 / self.spec.multiplier);
            let r_s_tot = rt_acc.scale(r_s0);
            let i_sat_s = if self.spec.ns0accs > 0.0 {
                self.w_tot * Q_E * self.spec.ns0accs * self.spec.vsataccs
            } else {
                0.0
            };
            eval_access_region(v_si - v_s, r_s_tot, i_sat_s, self.spec.mexpaccs)
        } else {
            (Dual10::constant(0.0), 0.0)
        };

        // Self-heated internal gate resistance (when `RG > 0 && self_heating`).
        let (i_rg, g_rg) = if self.idx_gi != 1 {
            let r_g0 = self.spec.rg / self.spec.multiplier;
            let tcr_factor = t_k.add_const(-self.t_nom).scale(1.0e-3).add_const(1.0);
            let r_g_t = tcr_factor
                .add_const(-0.2)
                .smooth_pos(1.0e-4)
                .add_const(0.2)
                .scale(r_g0);
            ((v_g - v_gi) / r_g_t, r_g_t.v.recip())
        } else {
            (Dual10::constant(0.0), 0.0)
        };

        // Gate leakage (`IGMOD == 1`).
        let (i_gs_leak, i_gd_leak) = if self.spec.igmod == 1 {
            let igs = eval_gate_leakage(
                v_gi - v_si,
                vt,
                self.w_tot,
                self.spec.igsdio,
                self.spec.njgs,
                self.spec.igpf,
                self.spec.vpf,
            );
            let igd = eval_gate_leakage(
                v_gi - v_di,
                vt,
                self.w_tot,
                self.spec.igsdio,
                self.spec.njgs,
                self.spec.igpf,
                self.spec.vpf,
            );
            (igs, igd)
        } else {
            (Dual10::constant(0.0), Dual10::constant(0.0))
        };

        // Substrate leakage (`external_terminals >= 4`).
        let (i_bs_sub, i_bd_sub) = if self.idx_b.is_some() && self.spec.gsub > 0.0 {
            let g_sub = self.spec.gsub * self.spec.multiplier;
            ((v_b - v_si).scale(g_sub), (v_b - v_di).scale(g_sub))
        } else {
            (Dual10::constant(0.0), Dual10::constant(0.0))
        };

        // Dynamic trapping currents (C4: strictly-monotone shifted-softplus, exact `I_tr(0) == 0`).
        let v_stress = v_d - v_s;
        let i_tr1 = if self.spec.trapmod >= 1 {
            let r_em1 = self.spec.tauem1 / self.spec.ctrap1;
            let r_cap1 = self.spec.taucap1 / self.spec.ctrap1;
            let v_target1 = pos0(v_stress.add_const(-self.spec.vtrapth1), EPS_POS0_TRAP)
                .scale(self.spec.atrap1);
            let cap1 = shifted_softplus(v_target1 - v_tr1, TRAP_SP_W, TRAP_SP_SHIFT);
            v_tr1.scale(1.0 / r_em1) - cap1.scale(1.0 / r_cap1)
        } else {
            Dual10::constant(0.0)
        };
        let i_tr2 = if self.spec.trapmod >= 2 {
            let r_em2 = self.spec.tauem2 / self.spec.ctrap2;
            let r_cap2 = self.spec.taucap2 / self.spec.ctrap2;
            let v_target2 = pos0(v_stress.add_const(-self.spec.vtrapth2), EPS_POS0_TRAP)
                .scale(self.spec.atrap2);
            let cap2 = shifted_softplus(v_target2 - v_tr2, TRAP_SP_W, TRAP_SP_SHIFT);
            v_tr2.scale(1.0 / r_em2) - cap2.scale(1.0 / r_cap2)
        } else {
            Dual10::constant(0.0)
        };

        // Map `Dual10` gradient into full MNA node columns.
        let map_grad = |d: [f64; 10], row: &mut [f64], scale: f64| {
            row[0] += scale * d[0];
            row[1] += scale * d[1];
            row[2] += scale * d[2];
            row[self.idx_di] += scale * d[3];
            row[self.idx_gi] += scale * d[4];
            row[self.idx_si] += scale * d[5];
            if let Some(b) = self.idx_b {
                row[b] += scale * d[6];
            }
            if self.self_heating
                && let (Some(dt), Some(gnd)) = (self.idx_dt, self.idx_gnd)
            {
                row[dt] += scale * d[7];
                row[gnd] -= scale * d[7];
            }
            if let (Some(tr1), Some(gnd)) = (self.idx_tr1, self.idx_gnd) {
                row[tr1] += scale * d[8];
                row[gnd] -= scale * d[8];
            }
            if let (Some(tr2), Some(gnd)) = (self.idx_tr2, self.idx_gnd) {
                row[tr2] += scale * d[9];
                row[gnd] -= scale * d[9];
            }
        };

        if let Some(out) = load_out {
            out.reset(m);

            let mut stamp_branch = |a: usize, b: usize, cur: Dual10| {
                if a == b {
                    return;
                }
                out.currents[a] += cur.v;
                out.currents[b] -= cur.v;
                map_grad(cur.d, &mut out.jacobian[a * m..(a + 1) * m], 1.0);
                map_grad(cur.d, &mut out.jacobian[b * m..(b + 1) * m], -1.0);
            };

            // Intrinsic channel.
            stamp_branch(self.idx_di, self.idx_si, ids_int);
            // Nonlinear access regions & internal gate resistance.
            if self.has_drain_access {
                stamp_branch(0, self.idx_di, i_acc_d);
            }
            if self.has_source_access {
                stamp_branch(self.idx_si, 2, i_acc_s);
            }
            if self.idx_gi != 1 {
                stamp_branch(1, self.idx_gi, i_rg);
            }
            // Gate leakage (`IGMOD == 1`).
            if self.spec.igmod == 1 {
                stamp_branch(self.idx_gi, self.idx_si, i_gs_leak);
                stamp_branch(self.idx_gi, self.idx_di, i_gd_leak);
            }
            // Substrate leakage (`external_terminals >= 4`).
            if let Some(b) = self.idx_b {
                stamp_branch(b, self.idx_si, i_bs_sub);
                stamp_branch(b, self.idx_di, i_bd_sub);
            }
            // Dynamic trapping subcircuits.
            if let (Some(tr1), Some(gnd)) = (self.idx_tr1, self.idx_gnd) {
                stamp_branch(tr1, gnd, i_tr1);
            }
            if let (Some(tr2), Some(gnd)) = (self.idx_tr2, self.idx_gnd) {
                stamp_branch(tr2, gnd, i_tr2);
            }

            // Thermal network (`SHMOD == 1 && RTH0 > 0`) or 5-pin inert anchor.
            if self.self_heating {
                let dt_idx = self.idx_dt?;
                let gnd_idx = self.idx_gnd?;
                let r_th = self.spec.rth0 / self.spec.multiplier;
                let mut p_diss = ids_int * v_ds;
                if self.has_drain_access {
                    p_diss = p_diss + i_acc_d * (v_d - v_di);
                }
                if self.has_source_access {
                    p_diss = p_diss + i_acc_s * (v_si - v_s);
                }
                if self.idx_gi != 1 {
                    p_diss = p_diss + i_rg * (v_g - v_gi);
                }
                if self.spec.igmod == 1 {
                    p_diss = p_diss + i_gs_leak * (v_gi - v_si) + i_gd_leak * (v_gi - v_di);
                }
                if self.idx_b.is_some() && self.spec.gsub > 0.0 {
                    p_diss = p_diss + i_bs_sub * (v_b - v_si) + i_bd_sub * (v_b - v_di);
                }
                let i_th = dt_k.scale(1.0 / r_th) - p_diss;
                stamp_branch(dt_idx, gnd_idx, i_th);
            } else if self.spec.external_terminals == 5
                && let (Some(dt_idx), Some(gnd_idx)) = (self.idx_dt, self.idx_gnd)
            {
                let i_anchor = G_MIN_THERMAL * (volts[dt_idx] - volts[gnd_idx]);
                out.currents[dt_idx] += i_anchor;
                out.currents[gnd_idx] -= i_anchor;
                out.jacobian[dt_idx * m + dt_idx] += G_MIN_THERMAL;
                out.jacobian[dt_idx * m + gnd_idx] -= G_MIN_THERMAL;
                out.jacobian[gnd_idx * m + dt_idx] -= G_MIN_THERMAL;
                out.jacobian[gnd_idx * m + gnd_idx] += G_MIN_THERMAL;
            }

            if !out.is_finite() {
                return None;
            }
        }

        // Exact closed-form 2DEG Ward–Dutton charges (`h_m = xi_m + 1 >= 1`, zero `0/0` at -40 V).
        let q_scale = vt_n.scale(self.cg * self.w_tot * self.spec.length);
        let hm = xi_m.add_const(1.0);
        let dxi2 = dxi * dxi;
        let dxi2_over_hm = dxi2 / hm;
        let q_inv_norm = xi_m + dxi2_over_hm.scale(1.0 / 12.0);

        if let Some(out) = charge_out {
            let dxi3_over_hm2 = (dxi2_over_hm * dxi) / hm;
            let qd_norm = xi_m.scale(0.5) - dxi.scale(1.0 / 12.0)
                + dxi2_over_hm.scale(1.0 / 24.0)
                + dxi3_over_hm2.scale(1.0 / 240.0);
            let qs_norm = xi_m.scale(0.5) + dxi.scale(1.0 / 12.0) + dxi2_over_hm.scale(1.0 / 24.0)
                - dxi3_over_hm2.scale(1.0 / 240.0);

            let q_inv_tot = -(q_scale * q_inv_norm);
            let q_d_ch = -(q_scale * qd_norm);
            let q_s_ch = -(q_scale * qs_norm);

            // Extrinsic overlap/fringe capacitances.
            let q_ov_gs = (v_gi - v_si).scale(self.spec.cgso * self.w_tot);
            let q_ov_gd = (v_gi - v_di).scale(self.spec.cgdo * self.w_tot);
            let q_ov_ds = (v_di - v_si).scale(self.spec.cdso * self.w_tot);

            let q_g_tot = -q_inv_tot + q_ov_gs + q_ov_gd;
            let q_d_tot = q_d_ch - q_ov_gd + q_ov_ds;
            let q_s_tot = q_s_ch - q_ov_gs - q_ov_ds;

            // Up to 5 external terminals + 3 internal leads + 2 traps + 1 ground reference <= 11.
            const MAX_NODES: usize = 11;
            let mut q_term = [0.0_f64; MAX_NODES];
            let mut dq_term = [0.0_f64; MAX_NODES * MAX_NODES];

            let mut add_charge = |node: usize, q_dual: Dual10, scale: f64| {
                q_term[node] += scale * q_dual.v;
                map_grad(q_dual.d, &mut dq_term[node * m..(node + 1) * m], scale);
            };

            add_charge(self.idx_gi, q_g_tot, 1.0);
            add_charge(self.idx_di, q_d_tot, 1.0);
            add_charge(self.idx_si, q_s_tot, 1.0);

            if self.self_heating
                && self.spec.cth0 > 0.0
                && let (Some(dt_idx), Some(gnd_idx)) = (self.idx_dt, self.idx_gnd)
            {
                let q_th = dt_k.scale(self.spec.cth0 * self.spec.multiplier);
                add_charge(dt_idx, q_th, 1.0);
                add_charge(gnd_idx, q_th, -1.0);
            }
            if let (Some(tr1), Some(gnd)) = (self.idx_tr1, self.idx_gnd) {
                let q_tr1 = v_tr1.scale(self.spec.ctrap1);
                add_charge(tr1, q_tr1, 1.0);
                add_charge(gnd, q_tr1, -1.0);
            }
            if let (Some(tr2), Some(gnd)) = (self.idx_tr2, self.idx_gnd) {
                let q_tr2 = v_tr2.scale(self.spec.ctrap2);
                add_charge(tr2, q_tr2, 1.0);
                add_charge(gnd, q_tr2, -1.0);
            }

            out.fill_from_terminal_charges(m, volts, &q_term[..m - 1], &dq_term[..(m - 1) * m]);
            if !out.is_finite() {
                return None;
            }
        }

        if let Some(ns) = noise_out {
            // Exact quantum-capacitance Nyquist thermal noise:
            //   At V_ds = 0: |Q_inv| = C_g * W_tot * L * V_tn * xi_m, so
            //   4 * k_B * T_dev * (mu_eff / L^2) * |Q_inv| == 4 * k_B * T_dev * g_ds(0)
            //   to machine precision (< 1e-14), and cleanly equals 0.0 (non-NaN) at V_g = -40 V!
            let t_dev = t_k.v;
            let q_inv_abs = (q_scale.v * q_inv_norm.v).abs();
            let g_noise =
                (mu_eff.v * g_clm.v / (self.spec.length * self.spec.length * d_vsat.v)) * q_inv_abs;
            ns.t_dev = t_dev;
            ns.id_abs = ids_int.v.abs();
            ns.white_ch_psd = 4.0 * K_B * t_dev * g_noise;
            if !(ns.t_dev.is_finite()
                && ns.t_dev > 0.0
                && ns.id_abs.is_finite()
                && ns.white_ch_psd.is_finite()
                && ns.white_ch_psd >= 0.0)
            {
                return None;
            }
            ns.g_rd_acc = g_rd_acc;
            ns.g_rs_acc = g_rs_acc;
            ns.g_rg = g_rg;
            ns.ig_s_abs = i_gs_leak.v.abs();
            ns.ig_d_abs = i_gd_leak.v.abs();
        }

        Some(())
    }

    /// Build ASM-HEMT noise contributors at `volts` and ambient `temperature` (C7).
    pub(super) fn eval_noise(
        &self,
        volts: &[f64],
        ambient_temp_k: f64,
    ) -> Option<Vec<PluginNoiseSource>> {
        if !ambient_temp_k.is_finite() || ambient_temp_k <= 0.0 {
            return None;
        }
        let mut snap = NoiseEval {
            t_dev: ambient_temp_k,
            id_abs: 0.0,
            white_ch_psd: 0.0,
            g_rd_acc: 0.0,
            g_rs_acc: 0.0,
            g_rg: 0.0,
            ig_s_abs: 0.0,
            ig_d_abs: 0.0,
        };
        self.eval_core(volts, Some(ambient_temp_k), None, None, Some(&mut snap))?;

        let mult = self.spec.multiplier;
        // C7: M-scaled flicker noise `M * KF * (|I_ds|/M)^AF / (C_g * (W_tot/M) * L)`.
        let flicker_psd_1hz = if self.spec.kf > 0.0 && snap.id_abs > 0.0 {
            let id_per_dev = snap.id_abs / mult;
            let w_per_dev = self.w_tot / mult;
            mult * self.spec.kf * id_per_dev.powf(self.spec.af)
                / (self.cg * w_per_dev * self.spec.length)
        } else {
            0.0
        };
        if !flicker_psd_1hz.is_finite() || flicker_psd_1hz < 0.0 {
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

        let four_kt = 4.0 * K_B * snap.t_dev;
        for (active, label, terminals, g) in [
            (
                self.has_drain_access,
                "rd_th",
                [0, self.idx_di],
                snap.g_rd_acc,
            ),
            (
                self.has_source_access,
                "rs_th",
                [self.idx_si, 2],
                snap.g_rs_acc,
            ),
            (self.idx_gi != 1, "rg_th", [1, self.idx_gi], snap.g_rg),
        ] {
            if active && g > 0.0 {
                let psd = four_kt * g;
                if !psd.is_finite() || psd < 0.0 {
                    return None;
                }
                out.push(PluginNoiseSource::white(label, terminals, psd, 0.0));
            }
        }
        if self.spec.igmod == 1 {
            let two_q = 2.0 * Q_E;
            for (label, terminals, ig_abs) in [
                ("igs_shot", [self.idx_gi, self.idx_si], snap.ig_s_abs),
                ("igd_shot", [self.idx_gi, self.idx_di], snap.ig_d_abs),
            ] {
                if ig_abs > 0.0 {
                    let psd = two_q * ig_abs;
                    if !psd.is_finite() || psd < 0.0 {
                        return None;
                    }
                    out.push(PluginNoiseSource::white(label, terminals, psd, 0.0));
                }
            }
        }

        Some(out)
    }
}
