//! Small-signal adjoint thermal and shot noise analysis (`.noise`) around a DC bias point.
use super::device::Model;
use super::{MnaError, NonlinearError, SmallSignal, ac::position};
use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::semiconductor::ThermodynamicTemperature;
use crate::{ElectricPotential, Element};
use electra_ac::{Complex64, Frequency};
use std::f64::consts::TAU;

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
    /// Total output voltage noise PSD in `V²/Hz`.
    pub output_psd_v2_hz: f64,
    /// Input-referred noise PSD (`V²/Hz` or `A²/Hz`) when `input_source` is set and gain > 0.
    pub input_referred_psd_v2_hz: Option<f64>,
    /// Per-source output-referred noise PSD contributions `(label, V²/Hz)`.
    pub contributions: Vec<(String, f64)>,
}

/// Aggregated noise sweep result including trapezoidal RMS integrated output voltage noise.
#[derive(Clone, Debug)]
pub struct NoiseSummary {
    /// Frequency-by-frequency noise results.
    pub points: Vec<NoisePoint>,
    /// Integrated output RMS voltage noise across the swept band.
    pub integrated_rms: ElectricPotential,
}

struct NoiseSource {
    label: String,
    a: usize,
    b: usize,
    psd_a2_hz: f64,
}

impl SmallSignal<'_, '_> {
    /// Compute output-referred, per-source, optional input-referred, and integrated RMS noise
    /// across `frequencies` via one transposed sparse adjoint solve per frequency.
    pub fn noise_sweep(
        &self,
        spec: &NoiseSpec,
        frequencies: &[Frequency],
    ) -> Result<NoiseSummary, NonlinearError> {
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

        // 1. Linear resistors (including lead resistances of opened devices).
        for (idx, part) in open.circuit.parts.iter().enumerate() {
            if let Element::Resistor { branch } = part.element {
                let g = open.circuit.branches[branch].conductance.into_base();
                if g > 0. {
                    let raw_name = open.circuit.part_names.get(idx);
                    let label = if raw_name.is_empty() {
                        format!("R_inner_{idx}")
                    } else {
                        raw_name.to_owned()
                    };
                    sources.push(NoiseSource {
                        label,
                        a: part.positive,
                        b: part.negative,
                        psd_a2_hz: four_kt * g,
                    });
                }
            }
        }
        // 2. Diodes (shot noise 2 q |I_d|).
        for (i, d) in open.diodes.iter().enumerate() {
            let across = d.nodes.map(|n| open_volts[n] - open_volts[d.nodes[1]]);
            if let Some(load) = d.model.load(&across) {
                let i_d = load.current[0].abs();
                if i_d > 0. {
                    sources.push(NoiseSource {
                        label: format!("D{i}:shot"),
                        a: d.nodes[0],
                        b: d.nodes[1],
                        psd_a2_hz: two_q * i_d,
                    });
                }
            }
        }
        // 3. Bipolars (collector shot, base shot, base resistance thermal).
        for (i, b) in open.bipolars.iter().enumerate() {
            let across = b.nodes.map(|n| open_volts[n] - open_volts[b.nodes[3]]);
            if let Some(load) = b.model.load(&across) {
                let ic = load.current[0].abs();
                let ib = load.current[2].abs();
                if ic > 0. {
                    sources.push(NoiseSource {
                        label: format!("Q{i}:ic_shot"),
                        a: b.nodes[0],
                        b: b.nodes[3],
                        psd_a2_hz: two_q * ic,
                    });
                }
                if ib > 0. {
                    sources.push(NoiseSource {
                        label: format!("Q{i}:ib_shot"),
                        a: b.nodes[2],
                        b: b.nodes[3],
                        psd_a2_hz: two_q * ib,
                    });
                }
                if b.nodes[1] != b.nodes[2] {
                    let g_rb = load.slope[1][1].abs();
                    if g_rb > 0. {
                        sources.push(NoiseSource {
                            label: format!("Q{i}:rb_th"),
                            a: b.nodes[1],
                            b: b.nodes[2],
                            psd_a2_hz: four_kt * g_rb,
                        });
                    }
                }
            }
        }
        // 4. MOSFETs (channel thermal noise 8/3 k_B T |g_m|).
        for (i, m) in open.mosfets.iter().enumerate() {
            let across = m.nodes.map(|n| open_volts[n] - open_volts[m.nodes[3]]);
            if let Some(load) = m.model.load(&across) {
                let gm = load.slope[0][1].abs();
                if gm > 0. {
                    sources.push(NoiseSource {
                        label: format!("M{i}:ch_th"),
                        a: m.nodes[0],
                        b: m.nodes[3],
                        psd_a2_hz: (8. / 3.) * K_B * temp * gm,
                    });
                }
            }
        }

        // Build transposed real-block sparse pattern: (G + jωC)^T -> swaps row & column.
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
            let omega = TAU * f_hz;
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
                let out_c = ns.psd_a2_hz * (dz.re * dz.re + dz.im * dz.im);
                total += out_c;
                contributions.push((ns.label.clone(), out_c));
            }

            let input_referred_psd_v2_hz = in_src.and_then(|at| {
                let p = &open.circuit.parts[at];
                let gain = match (p.element, self.branches[at]) {
                    (Element::Voltage { .. }, Some(br)) => z[self.nodes + br],
                    (Element::Current { .. }, _) => z[p.negative] - z[p.positive],
                    _ => Complex64::new(0., 0.),
                };
                let g2 = gain.re * gain.re + gain.im * gain.im;
                (g2 > 1e-30).then_some(total / g2)
            });

            points.push(NoisePoint {
                frequency: freq,
                output_psd_v2_hz: total,
                input_referred_psd_v2_hz,
                contributions,
            });
        }

        // Trapezoidal integration over sorted frequency points for RMS voltage noise.
        let mut integral = 0.;
        for pair in points.windows(2) {
            let f0 = pair[0].frequency.into_base();
            let f1 = pair[1].frequency.into_base();
            if f1 > f0 {
                integral += 0.5 * (f1 - f0) * (pair[0].output_psd_v2_hz + pair[1].output_psd_v2_hz);
            }
        }
        Ok(NoiseSummary {
            points,
            integrated_rms: ElectricPotential::from_base(integral.sqrt()),
        })
    }
}
