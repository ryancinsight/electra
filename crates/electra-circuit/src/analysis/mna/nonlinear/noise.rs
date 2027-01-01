//! Small-signal adjoint thermal and shot noise analysis (`.noise`) around a DC bias point.
use super::device::Model;
use super::{MnaError, NonlinearError, SmallSignal, ac::position};
use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::semiconductor::ThermodynamicTemperature;
use crate::{ElectricPotential, Element};
use aequitas::systems::si::quantities::{AngularFrequency, CurrentNoisePsd, VoltageNoisePsd};
use aequitas::systems::si::spectral::{
    CurrentAmplitudeSpectralDensity, VoltageAmplitudeSpectralDensity,
};
use electra_ac::{Complex64, Frequency};

const K_B: f64 = *aequitas::systems::si::constants::BOLTZMANN_CONSTANT.as_base();
const Q_E: f64 = *aequitas::systems::si::constants::ELEMENTARY_CHARGE.as_base();

/// Noise analysis configuration for [`SmallSignal::noise_sweep`].
#[derive(Clone, Debug)]
pub struct NoiseSpec {
    /// Positive output node name.
    pub output_positive: String,
    /// Optional negative output node name (defaults to ground `"0"`).
    pub output_negative: Option<String>,
    /// Optional independent source name for input-referred noise PSD.
    pub input_source: Option<String>,
    /// Device temperature for thermal noise `4 k_B T G`.
    pub temperature: ThermodynamicTemperature,
}

/// Noise spectral density and per-source contributions at one frequency.
#[derive(Clone, Debug)]
pub struct NoisePoint {
    /// Cyclic frequency.
    pub frequency: Frequency,
    /// Total noise of the output voltage.
    pub output: VoltageNoisePsd,
    /// Noise at the input when `input_source` is set and has a gain.
    pub input: Option<InputNoise>,
    /// Noise of the output voltage from each source, by label.
    pub contributions: Vec<(String, VoltageNoisePsd)>,
}

/// Noise in the quantity of the input source that gives the same noise at the output.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum InputNoise {
    /// The input is a voltage source.
    Voltage(VoltageNoisePsd),
    /// The input is a current source.
    Current(CurrentNoisePsd),
}

impl InputNoise {
    /// Noise in series with a voltage source.
    #[must_use]
    pub fn voltage(self) -> Option<VoltageNoisePsd> {
        match self {
            Self::Voltage(density) => Some(density),
            Self::Current(_) => None,
        }
    }
    /// Noise beside a current source.
    #[must_use]
    pub fn current(self) -> Option<CurrentNoisePsd> {
        match self {
            Self::Current(density) => Some(density),
            Self::Voltage(_) => None,
        }
    }
}

/// White noise that a data sheet states for a part, such as the noise at the input of an
/// amplifier whose inside is not in the circuit. All generators are independent.
///
/// ```compile_fail
/// use aequitas::systems::si::spectral::VoltageAmplitudeSpectralDensity;
/// use electra_circuit::nonlinear::NoiseGenerator;
/// let density = VoltageAmplitudeSpectralDensity::from_base(1e-9);
/// let _ = NoiseGenerator::Current { name: "A1", nodes: ["in", "0"], density };
/// ```
#[derive(Clone, Copy, Debug)]
pub enum NoiseGenerator<'a> {
    /// In series with a voltage source of the circuit, which may be one of 0 V.
    Voltage {
        /// Name of the source.
        source: &'a str,
        /// Noise voltage.
        density: VoltageAmplitudeSpectralDensity,
    },
    /// Between two nodes.
    Current {
        /// Label of its contribution.
        name: &'a str,
        /// Ends of the generator.
        nodes: [&'a str; 2],
        /// Noise current.
        density: CurrentAmplitudeSpectralDensity,
    },
}

/// Noise sources that the device models do not have themselves.
#[derive(Clone, Copy, Debug, Default)]
pub struct AddedNoise<'a> {
    /// Flicker noise of devices.
    pub flicker: &'a [FlickerNoise],
    /// White noise from data sheets, labeled with the suffix `:added`.
    pub generators: &'a [NoiseGenerator<'a>],
}

/// Aggregated noise sweep result including trapezoidal RMS integrated output voltage noise.
#[derive(Clone, Debug)]
pub struct NoiseSummary {
    /// Frequency-by-frequency noise results.
    pub points: Vec<NoisePoint>,
    /// Integrated output RMS voltage noise across the swept band.
    pub integrated_rms: ElectricPotential,
}

impl NoiseSummary {
    /// Integrate over the points by the trapezoidal rule, in the order of their frequencies.
    pub(crate) fn new(points: Vec<NoisePoint>) -> Self {
        let mut order: Vec<&NoisePoint> = points.iter().collect();
        order.sort_by(|a, b| a.frequency.into_base().total_cmp(&b.frequency.into_base()));
        let square = order.windows(2).fold(0., |sum, pair| {
            let width = pair[1].frequency.into_base() - pair[0].frequency.into_base();
            sum + 0.5 * width * (pair[0].output + pair[1].output).into_base()
        });
        Self {
            integrated_rms: ElectricPotential::from_base(square.sqrt()),
            points,
        }
    }
}

/// Per-device flicker (`1/f`) noise coefficients (`KF * I^AF / f`).
#[derive(Clone, Debug)]
pub struct FlickerNoise {
    /// Device instance name (case-insensitive match).
    pub device_name: String,
    /// Flicker noise coefficient `KF`.
    pub kf: f64,
    /// Flicker noise current exponent `AF` (default `1.0`).
    pub af: f64,
}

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

impl SmallSignal<'_, '_> {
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
        let dc_volts: Vec<f64> = self
            .dc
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
        for (idx, part) in open.circuit.parts.iter().enumerate() {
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
        for p in &open.plugins {
            let m = p.nodes.len();
            let last = open_volts[p.nodes[m - 1]];
            let across: Vec<f64> = p.nodes.iter().map(|&n| open_volts[n] - last).collect();
            for ns in p.model.noise_sources(&across, spec.temperature) {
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
                    let flicker_suffix = if !ns.label.is_empty() && ns.label != "ch_th" {
                        ns.label
                    } else {
                        "flicker"
                    };
                    sources.push(NoiseSource {
                        label: format!("{}:{flicker_suffix}", p.name),
                        a,
                        b,
                        white: 0.0,
                        flicker_num: ns.flicker_psd_1hz,
                        flicker_exp: ns.flicker_exp,
                    });
                } else if ns.flicker_current_a > 0.0
                    && let Some((kf, af)) = lookup_flicker(&p.name)
                {
                    sources.push(NoiseSource {
                        label: format!("{}:flicker", p.name),
                        a,
                        b,
                        white: 0.0,
                        flicker_num: kf * ns.flicker_current_a.powf(af),
                        flicker_exp: 1.0,
                    });
                }
            }
        }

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

        // Build transposed real-block sparse pattern: (G + jωC)^T -> swaps row & column.
        if !self.tlines.is_empty() {
            return Err(NonlinearError::Source(
                "small-signal noise analysis does not yet support distributed transmission lines"
                    .into(),
            ));
        }
        if !self.nports.is_empty() {
            return Err(NonlinearError::Source(
                "small-signal noise analysis does not yet support Touchstone n-port elements"
                    .into(),
            ));
        }
        let order = self.units[0].len();
        let dim = 2 * (order - 1);
        let mut pattern = Pattern::new(dim, |add| {
            for st in &self.stamps {
                let r = 2 * (st.column as usize - 1);
                let c = 2 * (st.row as usize - 1);
                for (i, j) in [(0, 0), (1, 1), (0, 1), (1, 0)] {
                    add(r + i, c + j);
                }
            }
        })?;
        let mut rhs = vec![0.; dim];
        if out_p != 0 {
            rhs[2 * out_p - 2] += 1.;
        }
        if out_n != 0 {
            rhs[2 * out_n - 2] -= 1.;
        }

        let mut factor: Option<Replay> = None;
        let mut w = vec![0.; dim];
        let mut z = vec![Complex64::new(0., 0.); order];
        let mut points = Vec::with_capacity(frequencies.len());

        for &freq in frequencies {
            let f_hz = freq.into_base();
            if !(f_hz.is_finite() && f_hz >= 0.) {
                return Err(MnaError::InvalidOptions.into());
            }
            let omega = AngularFrequency::from_frequency(freq).into_base();
            pattern.clear();
            for st in &self.stamps {
                let moving = omega * st.moving;
                for val in [st.steady, st.steady, -moving, moving] {
                    pattern.add(val);
                }
            }
            let reused = factor.as_mut().is_some_and(|f| f.refresh(&pattern));
            if !reused {
                factor = Some(Replay::new(&pattern)?);
            }
            if let Some(f) = &mut factor {
                f.solve(&rhs, &mut w);
            }
            // Undo row normalization: z_phys[row] = w[row] / rows[row].
            z[0] = Complex64::new(0., 0.);
            for r in 1..order {
                let inv = 1. / self.units[1][r];
                z[r] = Complex64::new(w[2 * r - 2] * inv, w[2 * r - 1] * inv);
            }

            let mut total = 0.;
            let mut contributions = Vec::with_capacity(sources.len());
            for ns in &sources {
                let dz = z[ns.a] - z[ns.b];
                let psd = if f_hz > 0. && ns.flicker_num > 0. {
                    let denom = if ns.flicker_exp == 1.0 {
                        f_hz
                    } else {
                        f_hz.powf(ns.flicker_exp)
                    };
                    ns.white + ns.flicker_num / denom
                } else {
                    ns.white
                };
                let out_c = psd * (dz.re * dz.re + dz.im * dz.im);
                total += out_c;
                contributions.push((ns.label.clone(), VoltageNoisePsd::from_base(out_c)));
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

        Ok(NoiseSummary::new(points))
    }
}
