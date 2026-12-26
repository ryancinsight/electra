//! DC sensitivity, corner, and deterministic Monte Carlo statistical analysis.
use crate::ElectricPotential;
use crate::analysis::mna::nonlinear::{NewtonOptions, NonlinearError};
use crate::netlist::{Overrides, OwnedNonlinearPoint, ParseError, parse_nonlinear};
use std::collections::BTreeMap;
use std::f64::consts::TAU;

/// Zero-dependency deterministic SplitMix64 PRNG.
struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform sample in `(0, 1]`.
    fn uniform_open01(&mut self) -> f64 {
        let bits = self.next_u64() >> 11; // 53 bits
        ((bits + 1) as f64) * (1. / ((1u64 << 53) as f64))
    }

    /// Standard normal sample via Box-Muller transform.
    fn standard_normal(&mut self) -> f64 {
        let u1 = self.uniform_open01();
        let u2 = self.uniform_open01();
        (-2. * u1.ln()).sqrt() * (TAU * u2).cos()
    }
}

/// Parameter variation distribution for [`monte_carlo`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ParamDistribution {
    /// Normal distribution `N(nominal, sigma)`.
    Gaussian {
        /// Nominal parameter value.
        nominal: f64,
        /// Standard deviation (must be finite and nonnegative).
        sigma: f64,
    },
    /// Uniform distribution over `[nominal - half_width, nominal + half_width]`.
    Uniform {
        /// Nominal parameter value.
        nominal: f64,
        /// Half-width (must be finite and nonnegative).
        half_width: f64,
    },
}

impl ParamDistribution {
    fn sample(self, rng: &mut SplitMix64) -> f64 {
        match self {
            Self::Gaussian { nominal, sigma } => nominal + sigma * rng.standard_normal(),
            Self::Uniform {
                nominal,
                half_width,
            } => {
                let u = 2. * rng.uniform_open01() - 1.;
                nominal + half_width * u
            }
        }
    }
}

/// DC sensitivity of one node voltage to one named `.param`.
#[derive(Clone, Debug, PartialEq)]
pub struct SensitivityEntry {
    /// Parameter name.
    pub param: String,
    /// Node name.
    pub node: String,
    /// Raw partial derivative `∂V / ∂p` in V per unit of `p`.
    pub dv_dp: f64,
    /// Normalized sensitivity `(p / V) · (∂V / ∂p)`, or zero for a voltage below 1 fV.
    pub normalized: f64,
}

/// One process/voltage/temperature corner definition for [`corner_analysis`].
#[derive(Clone, Debug)]
pub struct CornerSpec {
    /// Corner label (e.g. `"SS_hot"`, `"FF_cold"`).
    pub name: String,
    /// Values for parameters that the deck defines with `.param` outside subcircuits.
    pub params: Vec<(String, f64)>,
    /// Temperature in degrees Celsius in place of the one of the deck.
    pub temp_celsius: Option<f64>,
}

/// Converged DC operating point for one corner.
#[derive(Clone, Debug)]
pub struct CornerResult {
    /// Corner label.
    pub name: String,
    /// Solved operating point.
    pub point: OwnedNonlinearPoint,
}

/// Configuration for a deterministic [`monte_carlo`] run.
#[derive(Clone, Debug)]
pub struct MonteCarloSpec {
    /// Number of independent trials (must be >= 1).
    pub trials: usize,
    /// Deterministic PRNG seed.
    pub seed: u64,
    /// `(param_name, distribution)` pairs sampled per trial, for parameters of the deck.
    pub distributions: Vec<(String, ParamDistribution)>,
}

/// Summary statistics for one node voltage across Monte Carlo trials.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NodeStats {
    /// Sample mean voltage.
    pub mean: ElectricPotential,
    /// Sample standard deviation (Bessel-corrected for `trials > 1`).
    pub std_dev: ElectricPotential,
    /// Minimum observed voltage.
    pub min: ElectricPotential,
    /// Maximum observed voltage.
    pub max: ElectricPotential,
}

/// Aggregated results of a [`monte_carlo`] run.
#[derive(Clone, Debug)]
pub struct MonteCarloResult {
    /// Number of completed trials.
    pub trials: usize,
    /// Per-node summary statistics keyed by node name.
    pub nodes: BTreeMap<String, NodeStats>,
}

/// Operating point of a deck with other values.
fn solve(
    deck: &str,
    parameters: &[(String, f64)],
    celsius: Option<f64>,
    options: NewtonOptions,
) -> Result<OwnedNonlinearPoint, NonlinearError> {
    let overrides = Overrides {
        parameters,
        celsius,
    };
    let deck = overrides.read(deck).map_err(source)?;
    deck.operating_point(options)
}

fn source(error: ParseError) -> NonlinearError {
    NonlinearError::Source(error.to_string())
}

/// Compute DC sensitivities `∂V(node)/∂p` for each named `.param` outside subcircuits.
///
/// They come from central differences of fourth order. The step is the one with the least
/// change from the next larger one and the least rounding: first among fractions of the
/// parameter, and then among all sizes if the parameter is zero or far below its effect.
pub fn dc_sensitivity(
    deck_text: &str,
    param_names: &[&str],
    options: NewtonOptions,
) -> Result<Vec<SensitivityEntry>, NonlinearError> {
    let deck = parse_nonlinear(deck_text).map_err(source)?;
    let base = deck.operating_point(options)?;
    let mut entries = Vec::new();
    for &name in param_names {
        let value = deck.parameter(name).ok_or_else(|| {
            NonlinearError::Source(format!(
                "sensitivity parameter '{name}' not found in .param"
            ))
        })?;
        let slopes = |step: f64| -> Result<Vec<f64>, NonlinearError> {
            let mut slopes = vec![0.; base.volts.len()];
            for (places, weight) in [(-2., 1.), (-1., -8.), (1., 8.), (2., -1.)] {
                let moved = [(name.to_owned(), value + places * step)];
                let point = solve(deck_text, &moved, None, options)?;
                if point.volts.len() != slopes.len() {
                    let message = format!("the nodes of the deck depend on parameter '{name}'");
                    return Err(NonlinearError::Source(message));
                }
                for (slope, (_, volts)) in slopes.iter_mut().zip(&point.volts) {
                    *slope += weight * volts.into_base() / (12. * step);
                }
            }
            Ok(slopes)
        };
        let volts = base.volts.iter().map(|(_, volts)| volts.into_base().abs());
        let mut search = Search::new(volts.collect());
        if value != 0. {
            search.run((2..=10).map(|k| value.abs() * 0.1_f64.powi(k)), slopes);
        }
        // If no node is good, the effect of the parameter has another scale.
        if !search.nodes.iter().any(|node| node.holds(1e-6)) {
            search.run((0..=15).map(|k| 0.1_f64.powi(k)), slopes);
        }
        let slopes = search.finish()?;
        for ((node, volts), dv_dp) in base.volts.iter().zip(slopes) {
            if node.as_ref() == "0" {
                continue;
            }
            let volts = volts.into_base();
            let normalized = if volts.abs() > 1e-15 {
                dv_dp * value / volts
            } else {
                0.
            };
            entries.push(SensitivityEntry {
                param: name.to_owned(),
                node: node.to_string(),
                dv_dp,
                normalized,
            });
        }
    }
    Ok(entries)
}

/// Best slope of one node.
struct Slope {
    volts: f64,
    value: f64,
    /// What the value can be wrong by.
    error: f64,
}

impl Slope {
    fn holds(&self, tolerance: f64) -> bool {
        self.value != 0. && self.error <= tolerance * self.value.abs()
    }
}

/// Search for the step of a derivative, for each node by itself.
struct Search {
    nodes: Vec<Slope>,
    failure: Option<NonlinearError>,
}

impl Search {
    fn new(volts: Vec<f64>) -> Self {
        let slope = |volts| Slope {
            volts,
            value: 0.,
            error: f64::INFINITY,
        };
        Self {
            nodes: volts.into_iter().map(slope).collect(),
            failure: None,
        }
    }

    /// Try the `steps`, each a tenth of the one before. Those for which the circuit has no
    /// solution are passed over.
    fn run(
        &mut self,
        steps: impl Iterator<Item = f64>,
        slopes: impl Fn(f64) -> Result<Vec<f64>, NonlinearError>,
    ) {
        const ROUNDING: f64 = 8. * f64::EPSILON;
        let largest = self.nodes.iter().fold(0_f64, |most, n| most.max(n.volts));
        let mut before: Option<Vec<f64>> = None;
        for step in steps {
            let found = match slopes(step) {
                Ok(found) => found,
                Err(failure) => {
                    self.failure = Some(failure);
                    before = None;
                    continue;
                }
            };
            if let Some(before) = &before {
                for ((node, &value), &last) in self.nodes.iter_mut().zip(&found).zip(before) {
                    // A change that is nowhere can be one below the rounding of the others.
                    let volts = if value == 0. && last == 0. {
                        largest
                    } else {
                        node.volts
                    };
                    let error = (value - last).abs() + ROUNDING * volts / step;
                    if error < node.error {
                        (node.value, node.error) = (value, error);
                    }
                }
                let settled = |node: &Slope| node.value == 0. || node.holds(1e-10);
                let any = self.nodes.iter().any(|node| node.holds(1e-10));
                if any && self.nodes.iter().all(settled) {
                    return;
                }
            }
            before = Some(found);
        }
    }

    fn finish(self) -> Result<Vec<f64>, NonlinearError> {
        if self.nodes.iter().any(|node| node.error.is_infinite()) {
            let none = "no step around the parameter has solutions";
            return Err(self
                .failure
                .unwrap_or_else(|| NonlinearError::Source(none.into())));
        }
        Ok(self.nodes.into_iter().map(|node| node.value).collect())
    }
}

/// Evaluate DC operating points across a list of parameter/temperature corners.
pub fn corner_analysis(
    deck_text: &str,
    corners: &[CornerSpec],
    options: NewtonOptions,
) -> Result<Vec<CornerResult>, NonlinearError> {
    let mut results = Vec::with_capacity(corners.len());
    for corner in corners {
        let point = solve(deck_text, &corner.params, corner.temp_celsius, options)?;
        results.push(CornerResult {
            name: corner.name.clone(),
            point,
        });
    }
    Ok(results)
}

/// Run deterministic seeded Monte Carlo DC operating-point trials.
pub fn monte_carlo(
    deck_text: &str,
    spec: &MonteCarloSpec,
    options: NewtonOptions,
) -> Result<MonteCarloResult, NonlinearError> {
    if spec.trials == 0 {
        return Err(NonlinearError::Source(
            "monte_carlo requires at least 1 trial".into(),
        ));
    }
    for (name, dist) in &spec.distributions {
        let ok = match *dist {
            ParamDistribution::Gaussian { nominal, sigma } => {
                nominal.is_finite() && sigma.is_finite() && sigma >= 0.
            }
            ParamDistribution::Uniform {
                nominal,
                half_width,
            } => nominal.is_finite() && half_width.is_finite() && half_width >= 0.,
        };
        if !ok {
            return Err(NonlinearError::Source(format!(
                "invalid distribution for parameter '{name}'"
            )));
        }
    }
    let mut rng = SplitMix64(spec.seed);
    let mut samples: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    for _ in 0..spec.trials {
        let overrides: Vec<(String, f64)> = spec
            .distributions
            .iter()
            .map(|(name, dist)| (name.clone(), dist.sample(&mut rng)))
            .collect();
        let pt = solve(deck_text, &overrides, None, options)?;
        for (node, v) in pt.volts {
            if node.as_ref() != "0" {
                samples
                    .entry(node.to_string())
                    .or_default()
                    .push(v.into_base());
            }
        }
    }
    let mut nodes = BTreeMap::new();
    for (name, vals) in samples {
        let n = vals.len() as f64;
        let mean = vals.iter().sum::<f64>() / n;
        let var = if vals.len() > 1 {
            vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.)
        } else {
            0.
        };
        let min = vals.iter().copied().fold(f64::INFINITY, f64::min);
        let max = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        nodes.insert(
            name,
            NodeStats {
                mean: ElectricPotential::from_base(mean),
                std_dev: ElectricPotential::from_base(var.sqrt()),
                min: ElectricPotential::from_base(min),
                max: ElectricPotential::from_base(max),
            },
        );
    }
    Ok(MonteCarloResult {
        trials: spec.trials,
        nodes,
    })
}
