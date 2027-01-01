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
                let label = if ns.white_psd_a2_per_hz == 0.0
                    && !ns.label.is_empty()
                    && ns.label != "ch_th"
                    && ns.label != "flicker"
                {
                    format!("{}:{}", p.name, ns.label)
                } else if flicker_count > 1 && !ns.label.is_empty() {
                    format!("{}:{}:flicker", p.name, ns.label)
                } else {
                    format!("{}:flicker", p.name)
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
                let label = if flicker_count > 1 && !ns.label.is_empty() {
                    format!("{}:{}:flicker", p.name, ns.label)
                } else {
                    format!("{}:flicker", p.name)
                };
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
