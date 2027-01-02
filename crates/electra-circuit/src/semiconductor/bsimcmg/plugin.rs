use super::{BsimCmg, CHI_SI, K_B, Q_E, silicon_eg, silicon_ni};
use crate::ElectricalImpedance;
use crate::semiconductor::ThermodynamicTemperature;
use crate::semiconductor::compact::{
    CompactModelPlugin, DynCompactCharge, DynCompactLoad, PluginNoiseSource,
};

impl CompactModelPlugin for BsimCmg {
    fn model_name(&self) -> &'static str {
        "bsimcmg"
    }

    fn num_terminals(&self) -> usize {
        self.spec.external_terminals
    }

    fn internal_nodes(&self) -> &[&'static str] {
        &self.internal_names
    }

    fn uses_ground_reference(&self) -> bool {
        self.use_gnd
    }

    fn lead_resistances(&self) -> Vec<(usize, &'static str, ElectricalImpedance)> {
        self.leads.clone()
    }

    fn paths(&self) -> &[[usize; 2]] {
        &self.paths
    }

    fn junctions(&self) -> &[[usize; 2]] {
        &self.junctions
    }

    fn stores(&self) -> &[[usize; 2]] {
        &self.stores
    }

    fn load(&self, volts: &[f64]) -> Option<DynCompactLoad> {
        let mut out = DynCompactLoad::zeros(self.total);
        self.load_into(volts, &mut out)?;
        Some(out)
    }

    fn load_into(&self, volts: &[f64], out: &mut DynCompactLoad) -> Option<()> {
        self.eval_core(volts, None, Some(out), None, None)
    }

    fn stored(&self, volts: &[f64]) -> Option<DynCompactCharge> {
        let mut out = DynCompactCharge::default();
        self.stored_into(volts, &mut out)?;
        Some(out)
    }

    fn stored_into(&self, volts: &[f64], out: &mut DynCompactCharge) -> Option<()> {
        self.eval_core(volts, None, None, Some(out), None)
    }

    fn limit(&self, new: &[f64], old: &[f64], out: &mut [f64]) {
        if out.len() == new.len() {
            out.copy_from_slice(new);
        }
        if new.len() != self.total || old.len() != self.total || out.len() != self.total {
            return;
        }
        let s = self.sign;

        // Estimate nominal threshold voltage for SPICE `fetlim`.
        let vt = K_B * self.t_amb / Q_E;
        let eg = silicon_eg(self.t_amb);
        let ni = silicon_ni(self.t_amb);
        let vfb = s * (self.spec.phig - CHI_SI - 0.5 * eg)
            + self.spec.kt1 * (self.t_amb / self.t_nom - 1.0);
        let phi_f = vt * (self.spec.nbody.max(ni) / ni).ln();
        let vth_est = vfb + 2.0 * phi_f + self.dv_qm;

        let set_gi = |out: &mut [f64], target: f64| {
            let delta = target - out[self.idx_gi];
            out[self.idx_gi] = target;
            if self.idx_gi != 1 {
                out[1] += delta;
            }
        };
        let set_di = |out: &mut [f64], target: f64| {
            let delta = target - out[self.idx_di];
            out[self.idx_di] = target;
            if self.idx_di != 0 {
                out[0] += delta;
            }
        };
        let set_si = |out: &mut [f64], target: f64| {
            let delta = target - out[self.idx_si];
            out[self.idx_si] = target;
            if self.idx_si != 2 {
                out[2] += delta;
            }
        };

        // Limit intrinsic gate-source voltage via SPICE `fetlim` without touching unchanged entries.
        let vgs_new = s * (new[self.idx_gi] - new[self.idx_si]);
        let vgs_old = s * (old[self.idx_gi] - old[self.idx_si]);
        let vgs_lim = fetlim(vgs_new, vgs_old, vth_est);
        let mut changed = false;
        if vgs_lim != vgs_new {
            set_gi(out, out[self.idx_si] + s * vgs_lim);
            changed = true;
        }

        // Limit intrinsic drain-source step to +/- 5 V per Newton step.
        let vds_new = s * (out[self.idx_di] - out[self.idx_si]);
        let vds_old = s * (old[self.idx_di] - old[self.idx_si]);
        let dvds = vds_new - vds_old;
        if dvds.abs() > 5.0 {
            let vds_lim = vds_old + dvds.signum() * 5.0;
            set_di(out, out[self.idx_si] + s * vds_lim);
            changed = true;
        }

        // Limit forward body-source / body-drain junctions via SPICE `pnjlim`.
        if self.spec.js > 0.0 {
            let nvt = vt * self.spec.nj;
            let js_scaled = self.spec.js * self.spec.multiplier;
            let vcrit = nvt * (nvt / (std::f64::consts::SQRT_2 * js_scaled)).ln();
            let vbs_new = s * (out[self.idx_b] - out[self.idx_si]);
            let vbs_old = s * (old[self.idx_b] - old[self.idx_si]);
            let vbs_lim = pnjlim(vbs_new, vbs_old, nvt, vcrit);
            if vbs_lim != vbs_new {
                set_si(out, out[self.idx_b] - s * vbs_lim);
                changed = true;
            }
            let vbd_new = s * (out[self.idx_b] - out[self.idx_di]);
            let vbd_old = s * (old[self.idx_b] - old[self.idx_di]);
            let vbd_lim = pnjlim(vbd_new, vbd_old, nvt, vcrit);
            if vbd_lim != vbd_new {
                set_di(out, out[self.idx_b] - s * vbd_lim);
                changed = true;
            }
        }

        // Limit self-heating temperature step to `|ΔT_new - ΔT_old| <= 25 K`.
        if self.self_heating
            && let (Some(t_idx), Some(gnd_idx)) = (self.idx_t, self.idx_gnd)
        {
            let dt_new = out[t_idx] - out[gnd_idx];
            let dt_old = old[t_idx] - old[gnd_idx];
            let d = dt_new - dt_old;
            if d.abs() > 25.0 {
                out[t_idx] = out[gnd_idx] + dt_old + d.signum() * 25.0;
                changed = true;
            }
        }

        // Preserve the non-ground-referenced invariant `out[total - 1] == 0.0` only if mutated.
        if changed && !self.use_gnd {
            let v_ref = out[self.total - 1];
            if v_ref != 0.0 {
                for v in out.iter_mut() {
                    *v -= v_ref;
                }
            }
        }
    }

    fn noise_sources(
        &self,
        volts: &[f64],
        temperature: ThermodynamicTemperature,
    ) -> Vec<PluginNoiseSource> {
        self.try_noise_sources(volts, temperature)
            .unwrap_or_default()
    }
    fn try_noise_sources(
        &self,
        volts: &[f64],
        temperature: ThermodynamicTemperature,
    ) -> Option<Vec<PluginNoiseSource>> {
        self.eval_noise(volts, temperature.into_base())
    }
}

/// SPICE3 `DEVfetlim` gate-source voltage limiter.
#[inline]
fn fetlim(vnew: f64, vold: f64, vto: f64) -> f64 {
    let vtsthi = (2.0 * (vold - vto)).abs() + 2.0;
    let vtstlo = vtsthi * 0.5 + 2.0;
    let vtox = vto + 3.5;
    let delv = vnew - vold;

    if vold >= vto {
        if vold >= vtox {
            if delv <= 0.0 {
                if vnew >= vtox {
                    if -delv > vtstlo { vold - vtstlo } else { vnew }
                } else {
                    vnew.max(vto + 2.0)
                }
            } else if delv >= vtsthi {
                vold + vtsthi
            } else {
                vnew
            }
        } else if delv <= 0.0 {
            vnew.max(vto - 0.5)
        } else {
            vnew.min(vto + 4.0)
        }
    } else if delv <= 0.0 {
        if -delv > vtsthi { vold - vtsthi } else { vnew }
    } else {
        let vtemp = vto + 0.5;
        if vnew <= vtemp {
            if delv > vtstlo { vold + vtstlo } else { vnew }
        } else {
            vtemp
        }
    }
}

/// SPICE3 `DEVpnjlim` forward junction limiter.
#[inline]
fn pnjlim(vnew: f64, vold: f64, vt: f64, vcrit: f64) -> f64 {
    if vnew > vcrit && (vnew - vold).abs() > 2.0 * vt {
        if vold > 0.0 {
            let arg = 1.0 + (vnew - vold) / vt;
            if arg > 0.0 {
                vold + vt * arg.ln()
            } else {
                vcrit
            }
        } else {
            vt * (vnew / vt).ln()
        }
    } else {
        vnew
    }
}
