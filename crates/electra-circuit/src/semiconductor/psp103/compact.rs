use super::*;

/// SPICE `fetlim` gate/drain step limiter for 4-terminal MOSFETs.
fn fet_limit(new: f64, old: f64, vto: f64) -> f64 {
    let vtsthi = 2.0 * (old - vto).abs() + 2.0;
    let vtstlo = vtsthi * 0.5 + 2.0;
    let vtox = vto + 3.5;
    let delv = new - old;
    if old >= vto {
        if old >= vtox {
            if delv <= 0.0 {
                if new >= vtox {
                    if -delv > vtstlo { old - vtstlo } else { new }
                } else {
                    new.max(vto + 2.0)
                }
            } else if delv >= vtstlo {
                old + vtstlo
            } else {
                new
            }
        } else if delv <= 0.0 {
            new.max(vto - 0.5)
        } else {
            new.min(vto + 4.0)
        }
    } else if delv <= 0.0 {
        if -delv > vtsthi { old - vtsthi } else { new }
    } else {
        let vtemp = vto + 0.5;
        if new <= vtemp {
            if delv > vtstlo { old + vtstlo } else { new }
        } else {
            vtemp
        }
    }
}

/// Drain (`0`), gate (`1`), bulk (`2`), source (`3`) pure-Rust [`CompactModel<4>`] implementation
/// for CMC PSP 103.6.
impl CompactModel<4> for Psp103 {
    const PATHS: &'static [[usize; 2]] = &[[0, 3], [2, 3], [2, 0]];
    const JUNCTIONS: &'static [[usize; 2]] = &[[2, 3], [2, 0]];
    const STORES: &'static [[usize; 2]] = &[[1, 2], [0, 2], [3, 2]];

    fn load(&self, volts: &[f64; 4]) -> Option<CompactLoad<4>> {
        let r = self.evaluate_raw([
            volts[1] - volts[3],
            volts[0] - volts[3],
            volts[2] - volts[3],
        ]);
        let mut load = CompactLoad::ZERO;
        // Channel current from drain (0) to source (3), controlled by Vgs, Vds, Vbs.
        load.currents[0] += r.id;
        load.currents[3] -= r.id;
        for ([p, m], g) in [([1, 3], r.gm), ([0, 3], r.gds), ([2, 3], r.gmb)] {
            load.jacobian[0][p] += g;
            load.jacobian[0][m] -= g;
            load.jacobian[3][p] -= g;
            load.jacobian[3][m] += g;
        }
        load.is_finite().then_some(load)
    }

    fn stored(&self, volts: &[f64; 4]) -> Option<CompactCharge<4>> {
        let mut out = CompactCharge::ZERO;
        if !self.stores() {
            return Some(out);
        }
        let q = self.terminal_charges([
            volts[1] - volts[3],
            volts[0] - volts[3],
            volts[2] - volts[3],
        ]);
        // Each charge Q_k is stored on pair `[term_k, 2]` (relative to bulk `2`), with
        // derivatives given wrt `[Vgs=(1-3), Vds=(0-3), Vbs=(2-3)]`.
        let entries = [
            (0usize, [1usize, 2usize], q.q_g, q.dq_g),
            (1usize, [0usize, 2usize], q.q_d, q.dq_d),
            (2usize, [3usize, 2usize], q.q_s, q.dq_s),
        ];
        for (slot, [from, to], charge, dq) in entries {
            out.charges[slot] = charge;
            let controls = [([1, 3], dq[0]), ([0, 3], dq[1]), ([2, 3], dq[2])];
            let moved: f64 = controls
                .iter()
                .map(|([p, m], c)| (c * volts[*p]).abs() + (c * volts[*m]).abs())
                .sum();
            out.grain[slot] = charge.abs() + moved;
            for ([p, m], c) in controls {
                out.gradient[slot][p] += c;
                out.gradient[slot][m] -= c;
                out.capacitance[from][p] += c;
                out.capacitance[from][m] -= c;
                out.capacitance[to][p] -= c;
                out.capacitance[to][m] += c;
            }
        }
        out.is_finite().then_some(out)
    }

    fn start(&self) -> [f64; 4] {
        [0.0; 4]
    }

    fn limit(&self, new: [f64; 4], old: &[f64; 4]) -> [f64; 4] {
        let s = self.sign;
        let mut v = new.map(|x| s * x);
        let last = old.map(|x| s * x);
        v[1] = fet_limit(v[1], last[1], self.vth_est);
        // Clamp large drain-source excursions smoothly without breaking symmetry.
        let dvds = v[0] - last[0];
        if dvds.abs() > 5.0 {
            v[0] = last[0] + dvds.signum() * 5.0;
        }
        v.map(|x| s * x)
    }

    fn noise_sources(
        &self,
        volts: &[f64; 4],
        temperature: ThermodynamicTemperature,
    ) -> Vec<CompactNoiseSource> {
        let (white, _, id_abs) = self.eval_noise_psd(
            [
                volts[1] - volts[3],
                volts[0] - volts[3],
                volts[2] - volts[3],
            ],
            temperature,
        );
        vec![CompactNoiseSource {
            label: "ch_th",
            terminals: [0, 3],
            white_psd_a2_per_hz: white,
            flicker_current_a: id_abs,
        }]
    }
}

/// SPICE / OSDI caller pin-order `[D, G, S, B]` (`0=D, 1=G, 2=S, 3=B`) pure-Rust
/// [`CompactModelPlugin`] implementation for CMC PSP 103.6.
impl CompactModelPlugin for Psp103 {
    fn model_name(&self) -> &'static str {
        "psp103"
    }

    fn num_terminals(&self) -> usize {
        4
    }

    fn lead_resistances(&self) -> Vec<(usize, &'static str, ElectricalImpedance)> {
        let mut leads = Vec::new();
        for (idx, tag, r) in [
            (0, "drain", self.rd),
            (1, "gate", self.rg),
            (2, "source", self.rs),
            (3, "bulk", self.rb),
        ] {
            if r > 0.0 {
                leads.push((idx, tag, ElectricalImpedance::from_base(r)));
            }
        }
        leads
    }

    fn paths(&self) -> &[[usize; 2]] {
        &PSP103_PLUGIN_PATHS
    }

    fn junctions(&self) -> &[[usize; 2]] {
        &PSP103_PLUGIN_JUNCTIONS
    }

    fn stores(&self) -> &[[usize; 2]] {
        &PSP103_PLUGIN_STORES
    }

    fn load(&self, volts: &[f64]) -> Option<DynCompactLoad> {
        let mut out = DynCompactLoad::zeros(4);
        self.load_into(volts, &mut out)?;
        Some(out)
    }

    fn load_into(&self, volts: &[f64], out: &mut DynCompactLoad) -> Option<()> {
        if volts.len() != 4 {
            return None;
        }
        let r = self.evaluate_raw([
            volts[1] - volts[2],
            volts[0] - volts[2],
            volts[3] - volts[2],
        ]);
        out.reset(4);
        out.currents[0] += r.id;
        out.currents[2] -= r.id;
        for ([p, m], g) in [([1, 2], r.gm), ([0, 2], r.gds), ([3, 2], r.gmb)] {
            out.jacobian[p] += g;
            out.jacobian[m] -= g;
            out.jacobian[2 * 4 + p] -= g;
            out.jacobian[2 * 4 + m] += g;
        }
        out.is_finite().then_some(())
    }

    fn stored(&self, volts: &[f64]) -> Option<DynCompactCharge> {
        let mut out = DynCompactCharge::default();
        self.stored_into(volts, &mut out)?;
        Some(out)
    }

    fn stored_into(&self, volts: &[f64], out: &mut DynCompactCharge) -> Option<()> {
        if volts.len() != 4 {
            return None;
        }
        let q = self.terminal_charges([
            volts[1] - volts[2],
            volts[0] - volts[2],
            volts[3] - volts[2],
        ]);
        let q_arr = [q.q_d, q.q_g, q.q_s];
        let mut dq = [0.0_f64; 3 * 4];
        for (row_idx, d) in [q.dq_d, q.dq_g, q.dq_s].into_iter().enumerate() {
            let row = row_idx * 4;
            // Controls are Vgs = V[1] - V[2], Vds = V[0] - V[2], Vbs = V[3] - V[2].
            dq[row] = d[1];
            dq[row + 1] = d[0];
            dq[row + 2] = -(d[0] + d[1] + d[2]);
            dq[row + 3] = d[2];
        }
        out.fill_from_terminal_charges(4, volts, &q_arr, &dq);
        out.is_finite().then_some(())
    }

    fn start(&self) -> Vec<f64> {
        vec![0.0; 4]
    }

    fn limit(&self, new: &[f64], old: &[f64], out: &mut [f64]) {
        if new.len() != 4 || old.len() != 4 || out.len() != 4 {
            if out.len() == new.len() {
                out.copy_from_slice(new);
            }
            return;
        }
        out.copy_from_slice(new);
        let s = self.sign;
        let vgs_new = s * (new[1] - new[2]);
        let vgs_old = s * (old[1] - old[2]);
        let vgs_lim = fet_limit(vgs_new, vgs_old, self.vth_est);
        // Only overwrite `out` when limiting actually fired; avoids 1-ULP rounding when V_s != 0.
        if vgs_lim != vgs_new {
            out[1] = new[2] + s * vgs_lim;
        }

        let vds_new = s * (new[0] - new[2]);
        let vds_old = s * (old[0] - old[2]);
        let dvds = vds_new - vds_old;
        if dvds.abs() > 5.0 {
            let vds_lim = vds_old + dvds.signum() * 5.0;
            out[0] = new[2] + s * vds_lim;
        }
    }

    fn noise_sources(
        &self,
        volts: &[f64],
        temperature: ThermodynamicTemperature,
    ) -> Vec<PluginNoiseSource> {
        if volts.len() != 4 {
            return Vec::new();
        }
        let (white, flicker_1hz, id_abs) = self.eval_noise_psd(
            [
                volts[1] - volts[2],
                volts[0] - volts[2],
                volts[3] - volts[2],
            ],
            temperature,
        );
        vec![PluginNoiseSource {
            label: "ch_th",
            terminals: [0, 2],
            white_psd_a2_per_hz: white,
            flicker_current_a: id_abs,
            flicker_psd_1hz: flicker_1hz,
            flicker_exp: self.ef,
        }]
    }

    fn dc_beta_term(&self, volts: &[f64]) -> Option<(usize, usize, f64, f64)> {
        if volts.len() != 4 {
            return None;
        }
        let r = self.evaluate_raw([
            volts[1] - volts[2],
            volts[0] - volts[2],
            volts[3] - volts[2],
        ]);
        Some((0, 2, r.id, self.beta))
    }
}
