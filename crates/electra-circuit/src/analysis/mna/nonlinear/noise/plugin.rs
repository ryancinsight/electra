use super::super::circuit::PlacedPlugin;
use super::*;

pub(super) fn collect(
    plugins: &[PlacedPlugin],
    open_volts: &[f64],
    spec: &NoiseSpec,
    lookup_flicker: impl Fn(&str) -> Option<(f64, f64)>,
    sources: &mut Vec<NoiseSource>,
) -> Result<(), NonlinearError> {
    for p in plugins {
        let m = p.nodes.len();
        let last = open_volts[p.nodes[m - 1]];
        let across: Vec<f64> = p.nodes.iter().map(|&n| open_volts[n] - last).collect();
        let plugin_noise = p
            .model
            .try_noise_sources(&across, spec.temperature)
            .ok_or(MnaError::Arithmetic)?;
        let ext_flicker = lookup_flicker(&p.name);
        let flicker_count = plugin_noise
            .iter()
            .filter(|ns| {
                ns.terminals[0] < m
                    && ns.terminals[1] < m
                    && p.nodes[ns.terminals[0]] != p.nodes[ns.terminals[1]]
                    && (ns.flicker_psd_1hz > 0.0
                        || (ns.flicker_current_a > 0.0 && ext_flicker.is_some()))
            })
            .count();
        // Direct labels have priority even when they occur after a generated
        // label. A generated suffix always ends in "flicker", never a digit.
        let direct =
            |label: &str, white: f64| white == 0.0 && !matches!(label, "" | "ch_th" | "flicker");
        let mut labels = Labels::default();
        if flicker_count > 0
            && (plugin_noise.len() > 1 || plugin_noise[0].white_psd_a2_per_hz > 0.0)
        {
            for ns in &plugin_noise {
                if ns.white_psd_a2_per_hz > 0.0
                    || (ns.flicker_psd_1hz > 0.0 && direct(ns.label, ns.white_psd_a2_per_hz))
                {
                    labels.reserved.insert(ns.label);
                }
            }
        }
        for ns in plugin_noise {
            if ns.terminals[0] >= m || ns.terminals[1] >= m {
                return Err(MnaError::Arithmetic.into());
            }
            if !(ns.white_psd_a2_per_hz.is_finite()
                && ns.white_psd_a2_per_hz >= 0.0
                && ns.flicker_current_a.is_finite()
                && ns.flicker_current_a >= 0.0
                && ns.flicker_psd_1hz.is_finite()
                && ns.flicker_psd_1hz >= 0.0
                && ns.flicker_exp.is_finite()
                && (ns.flicker_psd_1hz == 0.0 || ns.flicker_exp > 0.0))
            {
                return Err(MnaError::Arithmetic.into());
            }
            let [a, b] = [p.nodes[ns.terminals[0]], p.nodes[ns.terminals[1]]];
            if a == b {
                continue;
            }
            if ns.white_psd_a2_per_hz > 0.0 {
                sources.push(NoiseSource {
                    label: format!("{}:{}", p.name, ns.label),
                    a,
                    b,
                    white: ns.white_psd_a2_per_hz,
                    flicker_num: 0.0,
                    flicker_exp: 1.0,
                });
            }
            if ns.flicker_psd_1hz > 0.0 {
                let label = if direct(ns.label, ns.white_psd_a2_per_hz) {
                    format!("{}:{}", p.name, ns.label)
                } else {
                    labels.flicker(&p.name, ns.label, flicker_count)
                };
                sources.push(NoiseSource {
                    label,
                    a,
                    b,
                    white: 0.0,
                    flicker_num: ns.flicker_psd_1hz,
                    flicker_exp: ns.flicker_exp,
                });
            } else if ns.flicker_current_a > 0.0
                && let Some((kf, af)) = ext_flicker
            {
                let label = labels.flicker(&p.name, ns.label, flicker_count);
                sources.push(NoiseSource {
                    label,
                    a,
                    b,
                    white: 0.0,
                    flicker_num: kf * ns.flicker_current_a.powf(af),
                    flicker_exp: 1.0,
                });
            }
        }
    }

    Ok(())
}

#[derive(Default)]
struct Labels<'a> {
    reserved: std::collections::HashSet<&'a str>,
    counts: std::collections::HashMap<&'a str, usize>,
}
impl<'a> Labels<'a> {
    /// Preserve the conventional spelling where possible. Distinct bases
    /// cannot share a numbered candidate, so only explicit names can occupy
    /// a future suffix. Per-base cursors never revisit a rejected candidate.
    fn flicker(&mut self, instance: &str, label: &'a str, count: usize) -> String {
        use std::fmt::Write;
        let key = if count > 1 { label } else { "" };
        let mut name = if key.is_empty() {
            format!("{instance}:flicker")
        } else {
            format!("{instance}:{key}:flicker")
        };
        if count == 1 && self.reserved.is_empty() {
            return name;
        }
        let next = self.counts.entry(key).or_default();
        let len = name.len();
        loop {
            if *next != 0 {
                name.truncate(len);
                write!(name, ":{next}").expect("writing to String");
            }
            *next += 1;
            if !self.reserved.contains(&name[instance.len() + 1..]) {
                return name;
            }
        }
    }
}
