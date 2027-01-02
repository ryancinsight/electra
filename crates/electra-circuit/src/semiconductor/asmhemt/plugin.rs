use super::{AsmHemt, K_B, Q_E};
use crate::ElectricalImpedance;
use crate::semiconductor::ThermodynamicTemperature;
use crate::semiconductor::compact::{
    CompactModelPlugin, DynCompactCharge, DynCompactLoad, PluginNoiseSource,
};

impl CompactModelPlugin for AsmHemt {
    fn model_name(&self) -> &'static str {
        "asmhemt"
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
        let mut changed = false;

        // Helper to shift an intrinsic terminal while preserving its series drop to the external
        // pin (prevents `limit()` from synthesizing artificial huge drops & Joule heating across
        // access regions or `RG` during high-voltage Newton steps).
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

        // Limit intrinsic gate-source voltage step via SPICE `fetlim` without altering unchanged bits.
        let vgs_new = new[self.idx_gi] - new[self.idx_si];
        let vgs_old = old[self.idx_gi] - old[self.idx_si];
        let vgs_lim = fetlim(vgs_new, vgs_old, self.spec.voff);
        if vgs_lim != vgs_new {
            set_gi(out, out[self.idx_si] + vgs_lim);
            changed = true;
        }

        // Limit forward Schottky gate junctions when `IGMOD == 1`.
        if self.spec.igmod == 1 && self.spec.igsdio > 0.0 {
            let nvt = (K_B * self.t_amb / Q_E) * self.spec.njgs;
            let is_g = self.spec.igsdio * self.w_tot;
            let vcrit = nvt * (nvt / (std::f64::consts::SQRT_2 * is_g)).ln();

            let vgs_cur = out[self.idx_gi] - out[self.idx_si];
            let vgs_pnj = pnjlim(vgs_cur, old[self.idx_gi] - old[self.idx_si], nvt, vcrit);
            if vgs_pnj != vgs_cur {
                set_gi(out, out[self.idx_si] + vgs_pnj);
                changed = true;
            }
            let vgd_cur = out[self.idx_gi] - out[self.idx_di];
            let vgd_pnj = pnjlim(vgd_cur, old[self.idx_gi] - old[self.idx_di], nvt, vcrit);
            if vgd_pnj != vgd_cur {
                set_di(out, out[self.idx_gi] - vgd_pnj);
                changed = true;
            }
        }

        // Limit intrinsic drain-source step to +/- 10 V per Newton iteration (GaN high-voltage).
        let vds_new = out[self.idx_di] - out[self.idx_si];
        let vds_old = old[self.idx_di] - old[self.idx_si];
        let dvds = vds_new - vds_old;
        if dvds.abs() > 10.0 {
            set_di(out, out[self.idx_si] + vds_old + dvds.signum() * 10.0);
            changed = true;
        }

        // Limit self-heating temperature step to `|ΔT_new - ΔT_old| <= 25 K`.
        if self.self_heating
            && let (Some(dt_idx), Some(gnd_idx)) = (self.idx_dt, self.idx_gnd)
        {
            let dt_new = out[dt_idx] - out[gnd_idx];
            let dt_old = old[dt_idx] - old[gnd_idx];
            let d = dt_new - dt_old;
            if d.abs() > 25.0 {
                out[dt_idx] = out[gnd_idx] + dt_old + d.signum() * 25.0;
                changed = true;
            }
        }

        // Preserve non-ground-referenced invariant `out[total - 1] == 0.0` only if mutated.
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

/// SPICE3 `DEVpnjlim` forward Schottky junction limiter.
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
