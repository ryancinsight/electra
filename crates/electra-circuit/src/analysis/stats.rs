//! DC sensitivity, corner, and deterministic Monte Carlo statistical analysis.
use crate::ElectricPotential;
use crate::analysis::mna::nonlinear::{NewtonOptions, NonlinearError};
use crate::netlist::{OwnedNonlinearPoint, parse_nonlinear};
use std::collections::BTreeMap;
use std::f64::consts::TAU;
use std::fmt::Write as _;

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

/// Central-difference DC sensitivity of one node voltage to one named `.param`.
#[derive(Clone, Debug, PartialEq)]
pub struct SensitivityEntry {
    /// Parameter name.
    pub param: String,
    /// Node name.
    pub node: String,
    /// Raw partial derivative `∂V / ∂p` in V per unit of `p`.
    pub dv_dp: f64,
    /// Normalized sensitivity `(p / V) · (∂V / ∂p)` when `|V| > 0`, else `0`.
    pub normalized: f64,
}

/// One process/voltage/temperature corner definition for [`corner_analysis`].
#[derive(Clone, Debug)]
pub struct CornerSpec {
    /// Corner label (e.g. `"SS_hot"`, `"FF_cold"`).
    pub name: String,
    /// Parameter overrides injected as `.param` entries.
    pub params: Vec<(String, f64)>,
    /// Optional temperature override in degrees Celsius (`.temp`).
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
    /// `(param_name, distribution)` pairs sampled per trial.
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

/// Inject `.param` and optional `.temp` overrides into a deck before `.end`. A `.temp` of the
/// deck gives way to an override.
fn apply_overrides(deck: &str, params: &[(String, f64)], temp_c: Option<f64>) -> String {
    let mut overrides = String::new();
    let own = |line: &&str| {
        let word = line.split_whitespace().next();
        !word.is_some_and(|word| word.eq_ignore_ascii_case(".temp"))
    };
    let lines: Vec<&str> = deck
        .lines()
        .filter(|l| temp_c.is_none() || own(l))
        .collect();
    let deck = lines.join("\n");
    for (k, v) in params {
        let _ = writeln!(overrides, ".param {k}={v:.15e}");
    }
    if let Some(t) = temp_c {
        let _ = writeln!(overrides, ".temp {t:.15e}");
    }
    if let Some(pos) = deck
        .lines()
        .scan(0usize, |off, line| {
            let start = *off;
            *off += line.len() + 1;
            Some((start, line))
        })
        .find(|(_, line)| line.trim().eq_ignore_ascii_case(".end"))
        .map(|(start, _)| start)
    {
        let mut out = String::with_capacity(deck.len() + overrides.len() + 1);
        out.push_str(&deck[..pos]);
        out.push_str(&overrides);
        out.push_str(&deck[pos..]);
        out
    } else {
        format!("{deck}\n{overrides}")
    }
}

/// Extract the numeric value of a `.param` from the deck text for central-difference perturbation.
fn find_param_value(deck: &str, target: &str) -> Option<f64> {
    let mut params = crate::netlist::expr::Params::default();
    for line in deck.lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed
            .strip_prefix(".param")
            .or_else(|| trimmed.strip_prefix(".PARAM"))
            && rest.chars().next().is_some_and(char::is_whitespace)
        {
            let _ = params.parse_card(rest.trim());
        } else if trimmed.len() > 6 && trimmed[..6].eq_ignore_ascii_case(".param") {
            let rest = &trimmed[6..];
            if rest.chars().next().is_some_and(char::is_whitespace) {
                let _ = params.parse_card(rest.trim());
            }
        }
    }
    params.eval(target).ok()
}

/// Compute central-difference DC sensitivities `∂V(node)/∂p` for each named `.param`.
pub fn dc_sensitivity(
    deck_text: &str,
    param_names: &[&str],
    options: NewtonOptions,
) -> Result<Vec<SensitivityEntry>, NonlinearError> {
    let base_deck =
        parse_nonlinear(deck_text).map_err(|e| NonlinearError::Source(e.to_string()))?;
    let base_pt = base_deck.operating_point(options)?;
    let mut entries = Vec::new();
    for &pname in param_names {
        let p0 = find_param_value(deck_text, pname).ok_or_else(|| {
            NonlinearError::Source(format!(
                "sensitivity parameter '{pname}' not found in .param"
            ))
        })?;
        let dp = (1e-6 * p0.abs()).max(1e-12);
        let up_text = apply_overrides(deck_text, &[(pname.to_owned(), p0 + dp)], None);
        let dn_text = apply_overrides(deck_text, &[(pname.to_owned(), p0 - dp)], None);
        let up_pt = parse_nonlinear(&up_text)
            .map_err(|e| NonlinearError::Source(e.to_string()))?
            .operating_point(options)?;
        let dn_pt = parse_nonlinear(&dn_text)
            .map_err(|e| NonlinearError::Source(e.to_string()))?
            .operating_point(options)?;
        for (node, v0) in &base_pt.volts {
            if node.as_ref() == "0" {
                continue;
            }
            let vu = up_pt
                .volts
                .iter()
                .find(|(n, _)| n == node)
                .map(|(_, v)| v.into_base())
                .unwrap_or(0.);
            let vd = dn_pt
                .volts
                .iter()
                .find(|(n, _)| n == node)
                .map(|(_, v)| v.into_base())
                .unwrap_or(0.);
            let dv_dp = (vu - vd) / (2. * dp);
            let v0_b = v0.into_base();
            let normalized = if v0_b.abs() > 1e-15 {
                dv_dp * p0 / v0_b
            } else {
                0.
            };
            entries.push(SensitivityEntry {
                param: pname.to_owned(),
                node: node.to_string(),
                dv_dp,
                normalized,
            });
        }
    }
    Ok(entries)
}

/// Evaluate DC operating points across a list of parameter/temperature corners.
pub fn corner_analysis(
    deck_text: &str,
    corners: &[CornerSpec],
    options: NewtonOptions,
) -> Result<Vec<CornerResult>, NonlinearError> {
    let mut results = Vec::with_capacity(corners.len());
    for corner in corners {
        let modified = apply_overrides(deck_text, &corner.params, corner.temp_celsius);
        let deck = parse_nonlinear(&modified).map_err(|e| NonlinearError::Source(e.to_string()))?;
        let point = deck.operating_point(options)?;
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
        let modified = apply_overrides(deck_text, &overrides, None);
        let deck = parse_nonlinear(&modified).map_err(|e| NonlinearError::Source(e.to_string()))?;
        let pt = deck.operating_point(options)?;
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
