//! Small-signal adjoint thermal and shot noise analysis (`.noise`) around a DC bias point.
use super::ac::position;
use super::device::Model;
use super::ports::{PlacedLine, Scattered};
use super::{MnaError, NonlinearError, SmallSignal};
use crate::semiconductor::ThermodynamicTemperature;
use crate::{ElectricPotential, Element};
use aequitas::systems::si::quantities::{CurrentNoisePsd, VoltageNoisePsd};
use aequitas::systems::si::spectral::{
    CurrentAmplitudeSpectralDensity, VoltageAmplitudeSpectralDensity,
};
use electra_ac::{Complex64, Frequency};

const K_B: f64 = *aequitas::systems::si::constants::BOLTZMANN_CONSTANT.as_base();
const Q_E: f64 = *aequitas::systems::si::constants::ELEMENTARY_CHARGE.as_base();

mod spectrum;
pub use spectrum::*;
mod plugin;
struct NoiseSource {
    label: String,
    /// Unknowns whose difference in the adjoint solution is the gain to the output.
    a: usize,
    b: usize,
    /// White density, V²/Hz in series with a source and A²/Hz between nodes.
    white: f64,
    flicker_num: f64,
    flicker_exp: f64,
}

/// What the waves of a part with the scattering matrix `value` lose on their way through it, by
/// their gains to the output: `g (1 - S Sᴴ) gᴴ`.
fn lost(gains: &[Complex64], rows: &[usize], value: impl Fn(usize, usize) -> Complex64) -> f64 {
    let mut left = 0.;
    for (column, &row) in rows.iter().enumerate() {
        let waves = rows.iter().enumerate();
        let sent = waves.map(|(k, &row)| gains[row] * value(k, column));
        left += gains[row].norm_sqr() - sent.sum::<Complex64>().norm_sqr();
    }
    // Rounding or a tolerated gain of measured values can leave less than nothing.
    left.max(0.)
}

impl SmallSignal<'_, '_> {
    /// Names of the lines and n-ports with losses, and what the thermal noise of each makes of
    /// the output, over `4 k T`. `gains` has the effect of each equation on the output.
    ///
    /// The waves that leave a passive part at the temperature `T` have the noise
    /// `k T (1 - S Sᴴ)` beside what it scatters (Bosma, 1967). In the equation of a port,
    /// `v - z i = S (v + z i)`, a wave counts `2 sqrt(z)` times.
    fn scattered_noise<'s>(
        &'s self,
        at: &'s Scattered,
        gains: &'s [Complex64],
    ) -> impl Iterator<Item = (&'s str, f64)> {
        let lossy = |line: &PlacedLine| {
            let (ohms, siemens) = line.spec.dc_totals();
            ohms.into_base() > 0. || siemens.into_base() > 0.
        };
        let lines = self.ports.lines.iter().zip(&at.lines);
        let lines = lines.filter(move |(line, _)| lossy(line));
        let lines = lines.map(move |(line, port)| {
            let value = |a: usize, b: usize| match a == b {
                true => port.reflection,
                false => port.transmission,
            };
            let z = line.spec.reference_impedance().into_base();
            (line.name.as_str(), z * lost(gains, &line.branches, value))
        });
        let ports = self.ports.ports.iter().zip(&at.ports);
        lines.chain(ports.map(move |(ports, values)| {
            let count = ports.branches.len();
            let value = |a: usize, b: usize| values[a * count + b];
            (ports.name.as_str(), lost(gains, &ports.branches, value))
        }))
    }

    /// Compute output-referred, per-source, optional input-referred, and integrated RMS noise
    /// across `frequencies` via one transposed sparse adjoint solve per frequency.
    pub fn noise_sweep(
        &self,
        spec: &NoiseSpec,
        frequencies: &[Frequency],
    ) -> Result<NoiseSummary, NonlinearError> {
        self.noise_sweep_with(spec, &AddedNoise::default(), frequencies)
    }

    /// Compute small-signal noise including per-device flicker (`1/f`) sources `KF * I^AF / f`
    /// and generators from data sheets.
    ///
    /// Returns [`NonlinearError::Source`] for a generator at a node or voltage source that the
    /// circuit does not have, and [`MnaError::InvalidOptions`] for a density that is negative or
    /// not finite.
    pub fn noise_sweep_with(
        &self,
        spec: &NoiseSpec,
        added: &AddedNoise<'_>,
        frequencies: &[Frequency],
    ) -> Result<NoiseSummary, NonlinearError> {
        let lookup_flicker = |device: &str| -> Option<(f64, f64)> {
            let f = added
                .flicker
                .iter()
                .find(|e| e.device_name.eq_ignore_ascii_case(device))?;
            (f.kf.is_finite() && f.kf > 0. && f.af.is_finite()).then_some((f.kf, f.af))
        };
        let temp = spec.temperature.into_base();
        if !(temp.is_finite() && temp > 0.) {
            return Err(MnaError::InvalidOptions.into());
        }
        let circuit = &self.net.net.circuit;
        let find_node = |name: &str| -> Result<usize, NonlinearError> {
            if name == "0" || name.eq_ignore_ascii_case("gnd") {
                return Ok(0);
            }
            position(circuit.names.iter(), name)
                .ok_or_else(|| NonlinearError::Source(format!("{name}: no such node")))
        };
        let out_p = find_node(&spec.output_positive)?;
        let out_n = match spec.output_negative.as_deref() {
            Some(n) => find_node(n)?,
            None => 0,
        };

        let in_src = match spec.input_source.as_deref() {
            Some(name) => {
                let at = position(circuit.part_names.iter(), name)
                    .ok_or_else(|| NonlinearError::Source(format!("{name}: no such source")))?;
                Some(at)
            }
            None => None,
        };

        // Reconstruct opened node voltages to evaluate semiconductor shot/thermal noise.
        // Verilog-A `analysis()`: the bias of a noise analysis is the noise OP (`static`, `noise`),
        // not the AC OP that `small_signal` computed, so solve it again when a plugin is present.
        let noise_op;
        let dc = if self.net.net.plugins.is_empty() {
            &self.dc
        } else {
            let _analysis = crate::semiconductor::AnalysisGuard::enter(
                crate::semiconductor::AnalysisKind::NoiseOp,
            );
            noise_op = self.net.operating_point(self.options)?;
            &noise_op
        };
        let dc_volts: Vec<f64> = dc
            .linear
            .probes
            .volts
            .iter()
            .map(|(_, v)| v.into_base())
            .collect();
        let (open, open_volts) = self.net.net.open(&dc_volts).ok_or(MnaError::Arithmetic)?;

        let mut sources = Vec::new();
        let four_kt = 4. * K_B * temp;
        let two_q = 2. * Q_E;

        // Devices keep their order when they are opened. The diodes of power MOSFETs follow.
        let closed = &self.net.net;
        let name = |at: usize| {
            let device = closed.ends.partition_point(|end| *end < at);
            closed.names.get(device)
        };
        let power = || closed.power_mosfets.iter().map(|p| p.at);
        // Opening gives these leads a node, in this order.
        let ohmic = |r: electra_ac::ElectricalImpedance| r.into_base() != 0.;
        let charged = |d: &crate::semiconductor::DiodeModel| d.stores() && ohmic(d.series());
        let diodes = closed.diodes.iter().filter(|d| charged(d.model));
        let mut leads =
            diodes
                .map(|d| (d.at, "rs_th"))
                .chain(closed.power_mosfets.iter().flat_map(|p| {
                    [
                        (ohmic(p.model.source_resistance()), "source_th"),
                        (ohmic(p.model.drain_resistance()), "drain_th"),
                        (charged(p.model.body()), "body_th"),
                    ]
                    .into_iter()
                    .filter_map(|(present, what)| present.then_some((p.at, what)))
                }));

        // 1. Linear resistors (including lead resistances of opened devices).
        // Lines and n-ports have their noise below, and not that of the parts that stand for them
        // at the operating point.
        let mut stand_in = vec![false; open.circuit.parts.len()];
        let of_lines = self.net.net.tlines.iter().flat_map(|line| &line.dc_parts);
        let of_ports = self.net.net.nports.iter().flat_map(|ports| &ports.dc_parts);
        for &part in of_lines.chain(of_ports) {
            stand_in[part] = true;
        }
        for (idx, part) in open.circuit.parts.iter().enumerate() {
            if stand_in[idx] {
                continue;
            }
            if let Element::Resistor { branch } = part.element {
                let g = open.circuit.branches[branch].conductance.into_base();
                let raw_name = open.circuit.part_names.get(idx);
                // `behavioral_voltage` synthesizes an internal 1 Ω `#load` resistor as a
                // mathematical voltage buffer; it is not a physical thermal noise source.
                if raw_name.ends_with("#load") {
                    continue;
                }
                let label = if raw_name.is_empty() {
                    let (at, what) = leads.next().ok_or(MnaError::Arithmetic)?;
                    format!("{}:{what}", name(at))
                } else {
                    raw_name.to_owned()
                };
                if g > 0. {
                    sources.push(NoiseSource {
                        label,
                        a: part.positive,
                        b: part.negative,
                        white: four_kt * g,
                        flicker_num: 0.,
                        flicker_exp: 1.,
                    });
                }
            }
        }
        let mut add = |at: usize, what: &str, [a, b]: [usize; 2], white: f64, flicker_num: f64| {
            if (white > 0. || flicker_num > 0.) && a != b {
                sources.push(NoiseSource {
                    label: format!("{}:{what}", name(at)),
                    a,
                    b,
                    white,
                    flicker_num,
                    flicker_exp: 1.,
                });
            }
        };
        // 2. Diodes (shot noise 2 q |I_d| + optional 1/f flicker KF * |I_d|^AF / f).
        let places = closed.diodes.iter().map(|d| d.at).chain(power());
        for (d, at) in open.diodes.iter().zip(places) {
            let across = d.nodes.map(|n| open_volts[n] - open_volts[d.nodes[1]]);
            let load = d.model.load(&across).ok_or(MnaError::Arithmetic)?;
            // A series resistance that has no node of its own divides the noise of the junction
            // and adds its own through the junction.
            let series = d.model.series().into_base();
            let slope = load.slope[0][0];
            let passed = 1. - series * slope;
            let i_d = load.current[0].abs();
            add(at, "shot", d.nodes, two_q * i_d * passed * passed, 0.);
            add(at, "rs_th", d.nodes, four_kt * series * slope * slope, 0.);
            if i_d > 0.
                && let Some((kf, af)) = lookup_flicker(name(at))
            {
                add(
                    at,
                    "flicker",
                    d.nodes,
                    0.,
                    kf * i_d.powf(af) * passed * passed,
                );
            }
        }
        // 3. Bipolars (collector shot, base shot, base resistance thermal, optional base 1/f).
        for (b, at) in open
            .bipolars
            .iter()
            .zip(closed.bipolars.iter().map(|b| b.at))
        {
            let across = b.nodes.map(|n| open_volts[n] - open_volts[b.nodes[3]]);
            let load = b.model.load(&across).ok_or(MnaError::Arithmetic)?;
            let [collector, base, inner, emitter] = b.nodes;
            // Behind a base resistance, the currents of the inner node add up to zero.
            let base_current = load.current[0] + load.current[3];
            let ib = base_current.abs();
            add(
                at,
                "ic_shot",
                [collector, emitter],
                two_q * load.current[0].abs(),
                0.,
            );
            add(at, "ib_shot", [inner, emitter], two_q * ib, 0.);
            add(at, "rb_th", [base, inner], four_kt * load.slope[1][1], 0.);
            if ib > 0.
                && let Some((kf, af)) = lookup_flicker(name(at))
            {
                add(at, "flicker", [inner, emitter], 0., kf * ib.powf(af));
            }
        }
        // 4. MOSFETs (channel thermal noise 8/3 k_B T |g_m| + optional 1/f flicker).
        let channel = (8. / 3.) * K_B * temp;
        for (m, at) in open.mosfets.iter().zip(closed.mosfets.iter().map(|m| m.at)) {
            let across = m.nodes.map(|n| open_volts[n] - open_volts[m.nodes[3]]);
            let load = m.model.load(&across).ok_or(MnaError::Arithmetic)?;
            let ends = [m.nodes[0], m.nodes[3]];
            add(at, "ch_th", ends, channel * load.slope[0][1].abs(), 0.);
            let id = load.current[0].abs();
            if id > 0.
                && let Some((kf, af)) = lookup_flicker(name(at))
            {
                add(at, "flicker", ends, 0., kf * id.powf(af));
            }
        }
        for (m, at) in open
            .ekv_mosfets
            .iter()
            .zip(closed.ekv_mosfets.iter().map(|m| m.at))
        {
            let across = m.nodes.map(|n| open_volts[n] - open_volts[m.nodes[3]]);
            let load = m.model.load(&across).ok_or(MnaError::Arithmetic)?;
            let ends = [m.nodes[0], m.nodes[3]];
            // EKV channel thermal noise: 4 k_B T * gamma_n * (g_m + g_ds) with gamma_n = 2/3
            // (reduces smoothly to 4 k_B T g_ds in triode/zero-bias and 8/3 k_B T g_m in saturation).
            let g_noise = load.slope[0][1].abs().max(1.5 * load.slope[0][0].abs());
            add(at, "ch_th", ends, channel * g_noise, 0.);
            let id = load.current[0].abs();
            if id > 0.
                && let Some((kf, af)) = lookup_flicker(name(at))
            {
                add(at, "flicker", ends, 0., kf * id.powf(af));
            }
        }
        for (m, at) in open.power_mosfets.iter().zip(power()) {
            let across = m.nodes.map(|n| open_volts[n] - open_volts[m.nodes[2]]);
            let load = m.model.load(&across).ok_or(MnaError::Arithmetic)?;
            let ends = [m.nodes[0], m.nodes[2]];
            add(at, "ch_th", ends, channel * load.slope[0][1].abs(), 0.);
            let id = load.current[0].abs();
            if id > 0.
                && let Some((kf, af)) = lookup_flicker(name(at))
            {
                add(at, "flicker", ends, 0., kf * id.powf(af));
            }
        }
        for (m, at) in open
            .psp103_mosfets
            .iter()
            .zip(closed.psp103_mosfets.iter().map(|m| m.at))
        {
            let across = m.nodes.map(|n| open_volts[n] - open_volts[m.nodes[3]]);
            for ns in m.model.plugin_noise_sources(&across, spec.temperature) {
                let ends = [m.nodes[ns.terminals[0]], m.nodes[ns.terminals[1]]];
                if ends[0] == ends[1] {
                    continue;
                }
                if ns.white_psd_a2_per_hz > 0.0 {
                    sources.push(NoiseSource {
                        label: format!("{}:{}", name(at), ns.label),
                        a: ends[0],
                        b: ends[1],
                        white: ns.white_psd_a2_per_hz,
                        flicker_num: 0.0,
                        flicker_exp: 1.0,
                    });
                }
                if ns.flicker_psd_1hz > 0.0 {
                    sources.push(NoiseSource {
                        label: format!("{}:flicker", name(at)),
                        a: ends[0],
                        b: ends[1],
                        white: 0.0,
                        flicker_num: ns.flicker_psd_1hz,
                        flicker_exp: ns.flicker_exp,
                    });
                } else if ns.flicker_current_a > 0.
                    && let Some((kf, af)) = lookup_flicker(name(at))
                {
                    sources.push(NoiseSource {
                        label: format!("{}:flicker", name(at)),
                        a: ends[0],
                        b: ends[1],
                        white: 0.0,
                        flicker_num: kf * ns.flicker_current_a.powf(af),
                        flicker_exp: 1.0,
                    });
                }
            }
        }
        // 4b. Pluggable compact models (`CompactModelPlugin`).
        let _analysis =
            crate::semiconductor::AnalysisGuard::enter(crate::semiconductor::AnalysisKind::Noise);
        plugin::collect(
            &open.plugins,
            &open_volts,
            spec,
            lookup_flicker,
            &mut sources,
        )?;

        // 5. Generators from data sheets. One in series with a source acts on the equation of its
        // branch.
        for generator in added.generators {
            let (label, a, b, density) = match *generator {
                NoiseGenerator::Voltage { source, density } => {
                    let branch = position(circuit.part_names.iter(), source)
                        .filter(|&at| matches!(circuit.parts[at].element, Element::Voltage { .. }))
                        .and_then(|at| self.branches[at])
                        .ok_or_else(|| {
                            NonlinearError::Source(format!("{source}: no such voltage source"))
                        })?;
                    (
                        source,
                        self.nodes + branch,
                        0,
                        density.squared().into_base(),
                    )
                }
                NoiseGenerator::Current {
                    name,
                    nodes: [a, b],
                    density,
                } => (
                    name,
                    find_node(a)?,
                    find_node(b)?,
                    density.squared().into_base(),
                ),
            };
            // A negative amplitude is a mistake that its square would hide.
            let amplitude = match generator {
                NoiseGenerator::Voltage { density, .. } => density.into_base(),
                NoiseGenerator::Current { density, .. } => density.into_base(),
            };
            if !(density.is_finite() && amplitude >= 0.) {
                return Err(MnaError::InvalidOptions.into());
            }
            sources.push(NoiseSource {
                label: format!("{label}:added"),
                a,
                b,
                white: density,
                flicker_num: 0.,
                flicker_exp: 1.,
            });
        }

        // The gain of every source to the output takes one solution of the transposed equations.
        let mut output = vec![Complex64::new(0., 0.); self.units[0].len()];
        for (node, sign) in [(out_p, 1.), (out_n, -1.)] {
            if node != 0 {
                output[node] += Complex64::new(sign, 0.);
            }
        }
        let mut work = self.work()?;
        let mut points = Vec::with_capacity(frequencies.len());

        for &freq in frequencies {
            let f_hz = freq.into_base();
            let at = self.factor_at(&mut work, freq)?;
            let z = self.solve_transposed(&mut work, &output)?;

            let mut total = 0.;
            let mut contributions = Vec::with_capacity(sources.len());
            for ns in &sources {
                let dz = z[ns.a] - z[ns.b];
                let psd = ns.density(f_hz);
                let out_c = (psd * dz.re) * dz.re + (psd * dz.im) * dz.im;
                total += out_c;
                if !total.is_finite() || out_c < 0. {
                    return Err(MnaError::Arithmetic.into());
                }
                contributions.push((ns.label.clone(), VoltageNoisePsd::from_base(out_c)));
            }
            for (name, share) in self.scattered_noise(&at, &z) {
                let density = four_kt * share;
                total += density;
                if !total.is_finite() {
                    return Err(MnaError::Arithmetic.into());
                }
                contributions.push((format!("{name}:th"), VoltageNoisePsd::from_base(density)));
            }

            let input = in_src.and_then(|at| {
                let p = &open.circuit.parts[at];
                let referred = |gain: Complex64| {
                    let g2 = gain.re * gain.re + gain.im * gain.im;
                    (g2 > 0.).then(|| total / g2).filter(|psd| psd.is_finite())
                };
                match (p.element, self.branches[at]) {
                    (Element::Voltage { .. }, Some(br)) => referred(z[self.nodes + br])
                        .map(|psd| InputNoise::Voltage(VoltageNoisePsd::from_base(psd))),
                    (Element::Current { .. }, _) => referred(z[p.negative] - z[p.positive])
                        .map(|psd| InputNoise::Current(CurrentNoisePsd::from_base(psd))),
                    _ => None,
                }
            });

            points.push(NoisePoint {
                frequency: freq,
                output: VoltageNoisePsd::from_base(total),
                input,
                contributions,
            });
        }

        let summary = NoiseSummary::new(points);
        if !summary.integrated_rms.into_base().is_finite() {
            return Err(MnaError::Arithmetic.into());
        }
        Ok(summary)
    }
}
