use super::*;

impl Psp103 {
    /// Core dual-number evaluation returning `(Psp103Raw, Psp103Charges, Psp103Aux)` with exact
    /// analytical derivatives wrt `[V_gs, V_ds, V_bs]`.
    // Each caller consumes a different subset of the tuple. Inlining
    // removes the unused charge or transport work at the call site.
    #[inline(always)]
    pub(super) fn evaluate_core<const TRANSPORT: bool>(
        &self,
        [vgs_in, vds_in, vbs_in]: [f64; 3],
    ) -> (Psp103Raw, Psp103Charges, Psp103Aux) {
        let s = self.sign;
        // Mirror PMOS biases to N-channel equivalent; chain rule multiplies every derivative by `s`.
        let vgs = Dual3::var(s * vgs_in, 0);
        let vds = Dual3::var(s * vds_in, 1);
        let vbs = Dual3::var(s * vbs_in, 2);

        let inv_pt = self.phi_t.recip();
        let vgb = vgs.sub(vbs);
        let vsb = vbs.scale(-1.0);
        let vdb = vds.sub(vbs);

        // Even, C^infinity rationalized DIBL shift at V_ds = 0:
        //   PSP 103.6 Eq. 4.92 uses 0.1 V, independent of the CLM voltage VP.
        let vds_smooth = vds.mul(vds).div(dual_hypot_const(vds, 0.1).add_const(0.1));
        // Use one body correction for both endpoints and the gate.
        // Independent floors on the quasi-Fermi potentials violate
        // xnd−xns=Vdse/Vt and can reverse current under forward body bias.
        let shift = body_shift(vsb, vdb, vds, self.phi_b);
        let vgb_eff = vgb.add(shift).add(vds_smooth.scale(self.cf));
        let xg = vgb_eff.add_const(-self.vfb).scale(inv_pt);
        let reverse = vds.v < 0.;
        let (source, drop) = if reverse { (vdb, -vds) } else { (vsb, vds) };
        let ns = source.add(shift).add_const(self.phi_b).scale(inv_pt);
        let start = solve_sp_dual(xg, ns, self.g_body);
        let first = inversion_charge_dual(start, ns, self.g_body);
        // Pinch-off limits transport. Ward–Dutton storage instead sees
        // the actual terminal separation, so the drain charge can fully
        // deplete. Both use the same conditioned surface solver.
        let applied = drop.scale(inv_pt);
        let separation = if TRANSPORT {
            saturation::effective_drop(start, first, self.g_body, applied)
        } else {
            applied
        };
        let nd = ns.add(separation);
        let end = solve_sp_dual(xg, nd, self.g_body);
        let last = inversion_charge_dual(end, nd, self.g_body);
        let (xs, xd, qis, qid) = if reverse {
            (end, start, last, first)
        } else {
            (start, end, first, last)
        };

        let xm = xs.add(xd).scale(0.5);
        let dx = xd.sub(xs); // Strictly odd in V_ds!
        let dpsi = dx.scale(self.phi_t);

        let qim = qis.add(qid).scale(0.5);
        let dq = qis.sub(qid); // Strictly odd in V_ds!

        // Exact smooth bulk depletion field S_dep(x_eff) = sqrt(exp(-x_eff) + x_eff - 1) and
        // midpoint linearization alpha_nochain = 1 + G * (1 - exp(-x_eff)) / (2 * S_dep(x_eff)),
        // approaching 1 + G / sqrt(2) at flatband (x_m = 0).
        let xm_eff = xm.smooth_pos(1.0e-7);
        let (s_dep_m, alpha_term_m) = depletion_field_and_slope(xm_eff);
        let qbm = s_dep_m.scale(self.g_body);
        let alpha_m = alpha_term_m.scale(self.g_body).add_const(1.0);

        // Symmetric Pao-Sah / PSP charge-sheet core current: beta * phi_T^2 * (q_im * dx + (q_is - q_id)).
        let i_core = qim
            .mul(dx)
            .add(dq)
            .scale(self.beta * self.phi_t * self.phi_t);

        // Reduced mobility law with the CMC body correction:
        //   E_eff0 = 1e-8 * (EPS_OX / (EPS_SI * TOX))
        //   E_effm = E_eff0 * phi_t * (q_bm + etamu * q_im)
        //   mu_term = (mue * E_effm)^themu  (or legacy theta_mu * phi_t * (q_bm + etamu * q_im))
        //   cs_term = cs * (q_bm / (q_bm + q_im + 1e-30))^2
        //   G_mob = (1 + mu_term + cs_term) * R_xcor
        let q_eff_vert = qbm.add(qim.scale(self.etamu)).scale(self.phi_t);
        let mu_term = if let Some(mue) = self.mue_override {
            if mue > 0.0 {
                let e_eff0 = 1.0e-8 * (EPS_OX / (EPS_SI * self.tox));
                let e_effm = q_eff_vert.scale(e_eff0);
                e_effm.scale(mue).powf(self.themu)
            } else {
                Dual3::constant(0.0)
            }
        } else if self.theta_mu > 0.0 {
            q_eff_vert.scale(self.theta_mu)
        } else {
            Dual3::constant(0.0)
        };
        let cs_term = if self.cs > 0.0 {
            let ratio = qbm.div(qbm.add(qim).add_const(1.0e-30));
            ratio.mul(ratio).scale(self.cs)
        } else {
            Dual3::constant(0.0)
        };
        let g_mob_num = mu_term.add(cs_term).add_const(1.0);
        let body = vsb.add(vdb).sub(vds_smooth).scale(0.5).add(shift);
        let g_mob = if self.xcor > 0. {
            let x = body.scale(self.xcor);
            g_mob_num
                .mul(x.scale(0.2).add_const(1.))
                .div(x.add_const(1.))
        } else {
            g_mob_num
        };

        // PSP 103.6 Eqs. 4.196–199. The body correction affects wsat
        // only. q_im in the native solver is normalized by thermal voltage.
        let g_vsat = if self.theta_sat > 0. {
            let gate = if self.thesatg != 0. {
                let q = qim.scale(self.phi_t).mul(bias_factor(body, self.thesatb));
                let wsat = q.div(q.scale(0.01).add_const(1.));
                bias_factor(wsat, self.thesatg)
            } else {
                Dual3::constant(1.)
            };
            let lat = gate.scale(self.theta_sat).mul(dpsi).div(g_mob);
            let square = lat.mul(lat);
            // Interchanging the physical source and drain changes the
            // sign of dpsi. PMOS uses its magnitude. At zero the composite
            // z = x²/(1+|x|) has derivative zero from either side.
            let z = if self.sign < 0. {
                square.div(lat.scale(lat.v.signum()).add_const(1.))
            } else {
                square
            };
            z.scale(2.).add_const(1.).sqrt().add_const(1.).scale(0.5)
        } else {
            Dual3::constant(1.)
        };

        // Even C^infinity channel-length modulation driven by pinch-off excess v_pinch = V_ds - dpsi:
        //   dv_clm = v_pinch^2 / (hypot(v_pinch, vp) + vp)
        //   G_clm = 1 + alp * ln(1 + dv_clm / vp)
        // At V_ds = 0, v_pinch = 0 and dv_clm = (0, [0,0,0]), so g_ds(0) is bit-for-bit independent of ALP.
        let g_clm = if self.alp > 0.0 {
            let v_pinch = vds.sub(dpsi);
            let dv_clm = v_pinch
                .mul(v_pinch)
                .div(dual_hypot_const(v_pinch, self.vp).add_const(self.vp));
            dv_clm
                .scale(self.vp.recip())
                .ln_1p()
                .scale(self.alp)
                .add_const(1.0)
        } else {
            Dual3::constant(1.0)
        };

        let i_n = i_core.mul(g_clm).div(g_mob.mul(g_vsat));

        // Exact charge-conserving Ward-Dutton terminal charges (Q_g + Q_d + Q_s + Q_b == 0):
        // With midpoint linearization alpha_m and strictly odd asymmetry factor
        // F_j = dq / (2 (q_im + alpha_m)) in (-1, 1):
        //   Q_i = -C_ox phi_T * q_im * (1 + F_j^2 / 3)                     -> -(2/3) C_ox (V_gs - V_th) in saturation
        //   Q_d = -C_ox phi_T * q_im * (1/2 - F_j/6 + F_j^2/6 + F_j^3/30)  -> 40% of Q_i in saturation, 50% at V_ds=0
        //   Q_s = -C_ox phi_T * q_im * (1/2 + F_j/6 + F_j^2/6 - F_j^3/30)  -> 60% of Q_i in saturation, 50% at V_ds=0
        //   Q_g =  C_ox phi_T * (x_g - x_m + dx * F_j / 6)                 -> C_gs -> (2/3) C_ox in saturation
        let scale_q = self.cox_tot * self.phi_t;
        let fj = dq.div(qim.add(alpha_m).scale(2.0).add_const(1e-12));
        let fj2 = fj.mul(fj);
        let fj3 = fj2.mul(fj);

        let qg_int = xg.sub(xm).add(dx.mul(fj).scale(1.0 / 6.0)).scale(scale_q);
        let qi_base = qim.scale(-scale_q);
        let even_part = fj2.scale(1.0 / 6.0).add_const(0.5);
        let odd_part = fj.scale(1.0 / 6.0).sub(fj3.scale(1.0 / 30.0));
        let qd_int = qi_base.mul(even_part.sub(odd_part));
        let qs_int = qi_base.mul(even_part.add(odd_part));

        // Linear overlap + outer fringe capacitances (CGOV + CFR per side, CGBOV gate-bulk).
        let c_gd_ext = self.cgov + self.cfr;
        let vgd = vgs.sub(vds);
        let q_gso = vgs.scale(c_gd_ext);
        let q_gdo = vgd.scale(c_gd_ext);
        let q_gbo = vgb.scale(self.cgbov);

        let qg = qg_int.add(q_gso).add(q_gdo).add(q_gbo);
        let qd = qd_int.sub(q_gdo);
        let qs = qs_int.sub(q_gso);

        // Un-mirror PMOS sign: I_p = -I_n(-V), so dI_p/dV = (-1) * (-1) * dI_n/dV_n = +dI_n/dV_n!
        // Same for charges: Q_p = -Q_n(-V) => dQ_p/dV = +dQ_n/dV_n!
        let raw = Psp103Raw {
            id: s * i_n.v,
            gm: i_n.d[0],
            gds: i_n.d[1],
            gmb: i_n.d[2],
            psi_s: s * xs.v * self.phi_t,
            psi_d: s * xd.v * self.phi_t,
        };
        let charges = Psp103Charges {
            q_g: s * qg.v,
            q_d: s * qd.v,
            q_s: s * qs.v,
            dq_g: qg.d,
            dq_d: qd.d,
            dq_s: qs.d,
        };
        let aux = Psp103Aux {
            longitudinal: i_core.d[1] + 0.5 * (i_core.d[0] + i_core.d[2]),
            qis: qis.v,
            qid: qid.v,
            qbm: qbm.v,
            alpha_m: alpha_m.v,
            g_mob: g_mob.v,
            g_vsat: g_vsat.v,
            g_clm: g_clm.v,
            asymmetry: 0.5 * (i_core.d[0] + i_core.d[2]),
        };
        (raw, charges, aux)
    }

    pub(super) fn terminal_charges(&self, v: [f64; 3]) -> Psp103Charges {
        self.evaluate_core::<false>(v).1
    }

    pub(crate) fn evaluate_raw(&self, v: [f64; 3]) -> Psp103Raw {
        self.evaluate_core::<true>(v).0
    }

    /// Evaluate Variant B Nyquist-preserving thermal noise `S_id,nyq`, McWhorter flicker noise
    /// numerator `S_fl(1 Hz)`, and `|I_ds|` at `[V_gs, V_ds, V_bs]` and noise temperature `temperature`.
    pub(super) fn eval_noise_psd(
        &self,
        v: [f64; 3],
        temperature: ThermodynamicTemperature,
    ) -> (f64, f64, f64) {
        let (raw, _, aux) = self.evaluate_core::<true>(v);
        let t = temperature.into_base().max(0.0);
        let id_abs = raw.id.abs();

        // The two contact injection slopes must include the dependence
        // of Vdse on the terminal voltages. With gate and bulk held fixed
        // gD=∂Icore/∂Vd and gS=−∂Icore/∂Vs=gm+gmb+gD. Interchanging D/S
        // swaps them. The longitudinal perturbation (+h/2,−h/2) gives
        // their mean. Hold mobility, high-field gain and CLM fixed for
        // this thermal source. At equilibrium F_j=0 and gS=gD, giving
        // 4 kT gds. In diffusion saturation gS=I/Vt and gD tends to 0.
        let mob_vsat = aux.g_mob * aux.g_vsat;
        // For a linear interpolation of local conductance, its second
        // moment divided by its mean is mean*(1+F²/3), with F equal
        // to the half-difference divided by the mean. As for Ward–Dutton
        // partitioning, diffusion adds alpha*Vt to the mean charge in
        // the denominator. Use terminal injection slopes in conductance
        // units (beta times voltage), so no artificial drain charge at
        // pinch-off contributes to the noise moment.
        let partition = aux.asymmetry / (aux.longitudinal + self.beta * self.phi_t * aux.alpha_m);
        let white = 4. * K_B * t * aux.longitudinal * aux.g_clm / mob_vsat
            * (1. + partition * partition / 3.);

        // Published CMC PSP 103.6 McWhorter flicker noise (at f = 1 Hz, scaled by G_clm / (G_mob * G_vsat)):
        //   S_fl(1 Hz) = (q * phi_t^2 * beta * |I_ds| * G_clm) / (C_ox * G_mob * G_vsat * N*) *
        //                int_{N_lo}^{N_hi} (NFA + NFB * N + NFC * N^2) / (N + N*) dN
        let flicker_1hz = if (self.nfa > 0.0 || self.nfb > 0.0 || self.nfc > 0.0)
            && id_abs > 0.0
            && mob_vsat > 0.0
            && mob_vsat.is_finite()
        {
            let c_ox = EPS_OX / self.tox;
            let n0 = c_ox * self.phi_t / Q_E;
            let n_star = (n0 * aux.alpha_m).max(1e-30);
            let n_s = n0 * aux.qis.max(0.0);
            let n_d = n0 * aux.qid.max(0.0);
            let (n_hi, n_lo) = if n_s >= n_d { (n_s, n_d) } else { (n_d, n_s) };
            let dn = n_hi - n_lo;
            let bracket = if dn <= 0.0 {
                0.0
            } else if dn < 1.0e-3 * (n_lo + n_star) {
                // 3-point Gauss-Legendre quadrature avoids subtraction cancellation for small dN/N*.
                const X_GL: [f64; 3] = [-0.774_596_669_241_483_4, 0.0, 0.774_596_669_241_483_4];
                const W_GL: [f64; 3] = [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0];
                let mid = 0.5 * (n_hi + n_lo);
                let half = 0.5 * dn;
                let mut acc = 0.0;
                for (&xi, &wi) in X_GL.iter().zip(&W_GL) {
                    let n = mid + half * xi;
                    acc += wi * (self.nfa + n * (self.nfb + n * self.nfc)) / (n + n_star);
                }
                (half * acc).max(0.0)
            } else {
                let n_m = 0.5 * (n_hi + n_lo);
                let log_term = (dn / (n_lo + n_star)).ln_1p();
                ((self.nfa - self.nfb * n_star + self.nfc * n_star * n_star) * log_term
                    + (self.nfb + self.nfc * (n_m - n_star)) * dn)
                    .max(0.0)
            };
            let prefactor = (Q_E * self.phi_t * self.phi_t * self.beta * id_abs * aux.g_clm)
                / (c_ox * mob_vsat * n_star);
            (prefactor * bracket).max(0.0)
        } else {
            0.0
        };

        (white, flicker_1hz, id_abs)
    }
}

/// PSP 103.6 Eqs. 4.92–95 and 4.104. Both smooth minima use
/// delta = 0.05 phi_B. Express Vsbx using the terminal mean so
/// exchanging D and S leaves the clipped body potential invariant.
/// Subtract the clip at the origin using the identical arithmetic.
fn body_shift(vsb: Dual3, vdb: Dual3, vds: Dual3, phi: f64) -> Dual3 {
    let delta = 0.05 * phi;
    let clip = |v: Dual3| v.sub(dual_hypot_const(v, delta)).scale(0.5);
    let mean = vsb.add(vdb).scale(0.5);
    let lower = mean.sub(dual_hypot_const(vds, delta).scale(0.5));
    let shift = clip(Dual3::constant(0.95 * phi - 0.5 * delta));
    shift.sub(clip(lower.add_const(0.95 * phi)))
}

/// Signed linear/reciprocal law of Eqs. 4.139–140 and 4.196.
fn bias_factor(v: Dual3, coefficient: f64) -> Dual3 {
    if coefficient < 0. {
        v.scale(-coefficient).add_const(1.).recip()
    } else {
        v.scale(coefficient).add_const(1.)
    }
}
