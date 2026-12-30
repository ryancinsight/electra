//! Single-component sizing/selection and constrained mixed-variable component-group
//! Pareto optimization (IEC 60063 E-series snapping, Deb's constrained NSGA-II, and
//! canonical co-optimizers for power stages, analog front-ends, RF matching stages,
//! and mixed-technology PDN capacitor banks).
use super::OptimizeError;
use crate::components::{OpAmpMacro, SaturableInductor};
use aequitas::systems::si::quantities::{
    Capacitance, ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency, Inductance,
    Power, ThermodynamicTemperature,
};
use electra_ac::Complex64;
use electra_ac::components::{
    CapacitorSpec, CapacitorTechnology, RealCapacitor, Supercapacitor, SupercapacitorKind,
    SupercapacitorSpec,
};
use electra_ac::pdn::{CapacitorBranch, PortImpedance};
use std::f64::consts::TAU;
use tyche_core::{Counter, Seed, SplitMix64, UserDomain};

const GROUP_OPT_DOMAIN: u64 = u64::from_le_bytes(*b"elgrpcop");
type GroupStream = Counter<UserDomain<GROUP_OPT_DOMAIN>, SplitMix64>;

/// IEC 60063 preferred passive component value series.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PreferredSeries {
    /// 20% tolerance (6 values per decade).
    E6,
    /// 10% tolerance (12 values per decade).
    E12,
    /// 5% tolerance (24 values per decade).
    E24,
    /// 1% tolerance (96 values per decade).
    E96,
    /// 0.5% tolerance (192 values per decade).
    E192,
}

const E6_MANT: [f64; 6] = [1.0, 1.5, 2.2, 3.3, 4.7, 6.8];
const E12_MANT: [f64; 12] = [1.0, 1.2, 1.5, 1.8, 2.2, 2.7, 3.3, 3.9, 4.7, 5.6, 6.8, 8.2];
const E24_MANT: [f64; 24] = [
    1.0, 1.1, 1.2, 1.3, 1.5, 1.6, 1.8, 2.0, 2.2, 2.4, 2.7, 3.0, 3.3, 3.6, 3.9, 4.3, 4.7, 5.1, 5.6,
    6.2, 6.8, 7.5, 8.2, 9.1,
];
const E96_MANT: [f64; 96] = [
    1.00, 1.02, 1.05, 1.07, 1.10, 1.13, 1.15, 1.18, 1.21, 1.24, 1.27, 1.30, 1.33, 1.37, 1.40, 1.43,
    1.47, 1.50, 1.54, 1.58, 1.62, 1.65, 1.69, 1.74, 1.78, 1.82, 1.87, 1.91, 1.96, 2.00, 2.05, 2.10,
    2.15, 2.21, 2.26, 2.32, 2.37, 2.43, 2.49, 2.55, 2.61, 2.67, 2.74, 2.80, 2.87, 2.94, 3.01, 3.09,
    3.16, 3.24, 3.32, 3.40, 3.48, 3.57, 3.65, 3.74, 3.83, 3.92, 4.02, 4.12, 4.22, 4.32, 4.42, 4.53,
    4.64, 4.75, 4.87, 4.99, 5.11, 5.23, 5.36, 5.49, 5.62, 5.76, 5.90, 6.04, 6.19, 6.34, 6.49, 6.65,
    6.81, 6.98, 7.15, 7.32, 7.50, 7.68, 7.87, 8.06, 8.25, 8.45, 8.66, 8.87, 9.09, 9.31, 9.53, 9.76,
];
const E192_MANT: [f64; 192] = [
    1.00, 1.01, 1.02, 1.04, 1.05, 1.06, 1.07, 1.09, 1.10, 1.11, 1.13, 1.14, 1.15, 1.17, 1.18, 1.20,
    1.21, 1.23, 1.24, 1.26, 1.27, 1.29, 1.30, 1.32, 1.33, 1.35, 1.37, 1.38, 1.40, 1.42, 1.43, 1.45,
    1.47, 1.49, 1.50, 1.52, 1.54, 1.56, 1.58, 1.60, 1.62, 1.64, 1.65, 1.67, 1.69, 1.72, 1.74, 1.76,
    1.78, 1.80, 1.82, 1.84, 1.87, 1.89, 1.91, 1.93, 1.96, 1.98, 2.00, 2.03, 2.05, 2.08, 2.10, 2.13,
    2.15, 2.18, 2.21, 2.23, 2.26, 2.29, 2.32, 2.34, 2.37, 2.40, 2.43, 2.46, 2.49, 2.52, 2.55, 2.58,
    2.61, 2.64, 2.67, 2.71, 2.74, 2.77, 2.80, 2.84, 2.87, 2.91, 2.94, 2.98, 3.01, 3.05, 3.09, 3.12,
    3.16, 3.20, 3.24, 3.28, 3.32, 3.36, 3.40, 3.44, 3.48, 3.52, 3.57, 3.61, 3.65, 3.70, 3.74, 3.79,
    3.83, 3.88, 3.92, 3.97, 4.02, 4.07, 4.12, 4.17, 4.22, 4.27, 4.32, 4.37, 4.42, 4.48, 4.53, 4.59,
    4.64, 4.70, 4.75, 4.81, 4.87, 4.93, 4.99, 5.05, 5.11, 5.17, 5.23, 5.30, 5.36, 5.42, 5.49, 5.56,
    5.62, 5.69, 5.76, 5.83, 5.90, 5.97, 6.04, 6.12, 6.19, 6.26, 6.34, 6.42, 6.49, 6.57, 6.65, 6.73,
    6.81, 6.90, 6.98, 7.06, 7.15, 7.23, 7.32, 7.41, 7.50, 7.59, 7.68, 7.77, 7.87, 7.96, 8.06, 8.16,
    8.25, 8.35, 8.45, 8.56, 8.66, 8.76, 8.87, 8.98, 9.09, 9.20, 9.31, 9.42, 9.53, 9.65, 9.76, 9.88,
];

impl PreferredSeries {
    /// Preferred mantissa table in `[1.0, 10.0)`.
    #[must_use]
    pub const fn mantissas(self) -> &'static [f64] {
        match self {
            Self::E6 => &E6_MANT,
            Self::E12 => &E12_MANT,
            Self::E24 => &E24_MANT,
            Self::E96 => &E96_MANT,
            Self::E192 => &E192_MANT,
        }
    }

    /// Snap a positive finite value to the nearest preferred value in log space.
    #[must_use]
    pub fn snap_nearest(self, value: f64) -> f64 {
        if value <= 0.0 || !value.is_finite() {
            return value;
        }
        let [lo, hi] = self.snap_neighbors(value);
        let lv = value.ln();
        let d_lo = (lv - lo.ln()).abs();
        let d_hi = (hi.ln() - lv).abs();
        if d_lo <= d_hi { lo } else { hi }
    }

    /// Return the bracketing `[lower, upper]` preferred values around `value`.
    #[must_use]
    pub fn snap_neighbors(self, value: f64) -> [f64; 2] {
        if !(value.is_finite() && value > 0.0) {
            return [value, value];
        }
        // Rescale subnormal inputs into normal range so `10^exp` never underflows to 0.
        let subnormal_shift = value < 1e-300;
        let shifted = if subnormal_shift { value * 1e20 } else { value };
        let exp = shifted.log10().floor();
        let scale = 10.0_f64.powf(exp);
        let m = shifted / scale;
        let unshift = |x: f64| if subnormal_shift { x * 1e-20 } else { x };
        let table = self.mantissas();
        let mut lo = unshift(table[table.len() - 1] * 0.1 * scale);
        let mut hi = unshift(table[0] * 10.0 * scale);
        for (i, &t) in table.iter().enumerate() {
            if t <= m * (1.0 + 1e-12) {
                lo = unshift(t * scale);
                hi = if i + 1 < table.len() {
                    unshift(table[i + 1] * scale)
                } else {
                    unshift(table[0] * 10.0 * scale)
                };
            } else if i == 0 {
                lo = unshift(table[table.len() - 1] * 0.1 * scale);
                hi = unshift(t * scale);
                break;
            } else {
                break;
            }
        }
        // Clamp overflow/underflow at IEEE-754 boundaries so neighbors remain positive and finite.
        if !hi.is_finite() || hi <= 0.0 {
            hi = if lo.is_finite() && lo > 0.0 {
                lo
            } else {
                value
            };
        }
        if !lo.is_finite() || lo <= 0.0 {
            lo = hi.min(value);
            if lo <= 0.0 {
                lo = value;
            }
        }
        [lo, hi]
    }

    /// Whether `value` matches a preferred value within relative tolerance `rel_tol`.
    #[must_use]
    pub fn contains(self, value: f64, rel_tol: f64) -> bool {
        if !(value.is_finite() && value > 0.0) {
            return false;
        }
        let snapped = self.snap_nearest(value);
        ((value - snapped) / snapped).abs() <= rel_tol
    }
}

/// Hard electrical and thermal rating limits with optional derating factor (`(0, 1]`).
///
/// ```compile_fail
/// use aequitas::systems::si::quantities::{Power, ThermodynamicTemperature};
/// use electra_circuit::{ElectricCurrent, ElectricPotential};
/// use electra_circuit::optimize::RatingLimits;
/// let limits = RatingLimits {
///     v_max: ElectricPotential::from_base(50.0),
///     i_max: ElectricCurrent::from_base(5.0),
///     p_max: Power::from_base(10.0),
///     t_max: ThermodynamicTemperature::from_base(400.0),
///     derating: 0.8,
/// };
/// // Passing a voltage where a power argument is expected fails at compile time.
/// let _ = limits.check(
///     ElectricPotential::from_base(20.0),
///     ElectricCurrent::from_base(2.0),
///     ElectricPotential::from_base(5.0),
///     ThermodynamicTemperature::from_base(350.0),
/// );
/// ```
#[derive(Clone, Copy, Debug)]
pub struct RatingLimits {
    /// Maximum rated voltage.
    pub v_max: ElectricPotential,
    /// Maximum rated current.
    pub i_max: ElectricCurrent,
    /// Maximum rated power dissipation.
    pub p_max: Power,
    /// Maximum rated junction/body temperature.
    pub t_max: ThermodynamicTemperature,
    /// Applied derating factor (e.g. `0.8` = 80% rule).
    pub derating: f64,
}

impl RatingLimits {
    /// Evaluate stress ratios against derated limits.
    #[must_use]
    pub fn check(
        &self,
        v: ElectricPotential,
        i: ElectricCurrent,
        p: Power,
        t: ThermodynamicTemperature,
    ) -> DeratingCheck {
        let d = if self.derating.is_finite() {
            self.derating.clamp(0.01, 1.0)
        } else {
            f64::NAN
        };
        let safe_denom = |limit: f64| {
            if limit.is_finite() {
                limit.max(1e-30)
            } else {
                f64::NAN
            }
        };
        let rv = v.into_base().abs() / safe_denom(self.v_max.into_base() * d);
        let ri = i.into_base().abs() / safe_denom(self.i_max.into_base() * d);
        let rp = p.into_base().abs() / safe_denom(self.p_max.into_base() * d);
        let rt = t.into_base() / safe_denom(self.t_max.into_base());
        let hinge = |r: f64| {
            if r.is_nan() {
                f64::NAN
            } else {
                (r - 1.0).max(0.0)
            }
        };
        let violations = [hinge(rv), hinge(ri), hinge(rp), hinge(rt)];
        DeratingCheck {
            voltage_ratio: rv,
            current_ratio: ri,
            power_ratio: rp,
            temperature_ratio: rt,
            violations,
        }
    }
}

/// Stress-vs-limit report produced by [`RatingLimits::check`].
#[derive(Clone, Copy, Debug)]
pub struct DeratingCheck {
    /// `|V| / (V_max * derating)`.
    pub voltage_ratio: f64,
    /// `|I| / (I_max * derating)`.
    pub current_ratio: f64,
    /// `|P| / (P_max * derating)`.
    pub power_ratio: f64,
    /// `T / T_max`.
    pub temperature_ratio: f64,
    /// Non-negative hinge violations `[V, I, P, T]`.
    pub violations: [f64; 4],
}

impl DeratingCheck {
    /// True when all electrical and thermal limits are satisfied.
    #[must_use]
    pub fn is_within_limits(&self) -> bool {
        self.voltage_ratio.is_finite()
            && self.current_ratio.is_finite()
            && self.power_ratio.is_finite()
            && self.temperature_ratio.is_finite()
            && self.violations.iter().all(|&v| v == 0.0)
    }

    /// Peak stress utilization across voltage, current, power, and temperature.
    #[must_use]
    pub fn max_utilization(&self) -> f64 {
        let ratios = [
            self.voltage_ratio,
            self.current_ratio,
            self.power_ratio,
            self.temperature_ratio,
        ];
        if ratios.iter().any(|r| r.is_nan()) {
            return f64::NAN;
        }
        ratios.into_iter().fold(f64::NEG_INFINITY, f64::max)
    }
}

/// Single-component sizing specification with optional IEC 60063 snapping.
#[derive(Clone, Copy, Debug)]
pub struct SingleComponentSpec {
    /// Lower bound (`> 0` when using `series` or log search).
    pub lower: f64,
    /// Upper bound (`> lower`).
    pub upper: f64,
    /// Optional preferred value series for post-optimization snapping.
    pub series: Option<PreferredSeries>,
    /// Maximum golden-section refinement iterations.
    pub max_iterations: usize,
}

/// Result of [`optimize_single_component`].
#[derive(Clone, Copy, Debug)]
pub struct SingleComponentResult {
    /// Best continuous optimum before snapping.
    pub continuous_value: f64,
    /// Objective at `continuous_value`.
    pub continuous_objective: f64,
    /// Selected value (snapped if `series` is `Some`).
    pub selected_value: f64,
    /// Objective at `selected_value`.
    pub selected_objective: f64,
    /// True if `selected_value` passed the feasibility predicate.
    pub feasible: bool,
    /// Total objective evaluations performed.
    pub evaluations: usize,
}

/// Optimize a single scalar component parameter over `[lower, upper]` (using log-space
/// golden-section search when `lower > 0` and spanning > 5x, linear otherwise) and snap
/// to the best feasible neighbor in `spec.series` if specified.
pub fn optimize_single_component<F, C>(
    spec: SingleComponentSpec,
    mut eval_objective: F,
    mut is_feasible: C,
) -> Result<SingleComponentResult, OptimizeError>
where
    F: FnMut(f64) -> Result<f64, OptimizeError>,
    C: FnMut(f64) -> bool,
{
    if !(spec.lower.is_finite() && spec.upper.is_finite() && spec.upper > spec.lower) {
        return Err(OptimizeError::InvalidSpec(
            "single-component bounds must be finite with upper > lower".into(),
        ));
    }
    if spec.series.is_some() && spec.lower <= 0.0 {
        return Err(OptimizeError::InvalidSpec(
            "E-series snapping requires positive lower bound".into(),
        ));
    }
    let use_log = spec.lower > 0.0 && spec.upper / spec.lower > 5.0;
    let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut a = if use_log { spec.lower.ln() } else { spec.lower };
    let mut b = if use_log { spec.upper.ln() } else { spec.upper };
    let map = |u: f64| if use_log { u.exp() } else { u };

    let mut c = (1.0 - phi) * b + phi * a;
    let mut d = (1.0 - phi) * a + phi * b;
    let mut fc = eval_objective(map(c))?;
    let mut fd = eval_objective(map(d))?;
    let mut evals = 2usize;
    let prefer_left = |l: f64, r: f64| match (l.is_finite(), r.is_finite()) {
        (true, true) => l <= r,
        (true, false) => true,
        (false, true) => false,
        (false, false) => true,
    };

    for _ in 0..spec.max_iterations.max(8) {
        if (0.5 * b - 0.5 * a).abs() < 0.5e-10 * (1.0 + a.abs().max(b.abs())) {
            break;
        }
        if prefer_left(fc, fd) {
            b = d;
            d = c;
            fd = fc;
            c = (1.0 - phi) * b + phi * a;
            fc = eval_objective(map(c))?;
        } else {
            a = c;
            c = d;
            fc = fd;
            d = (1.0 - phi) * a + phi * b;
            fd = eval_objective(map(d))?;
        }
        evals += 1;
    }

    let (cont_u, cont_f) = if prefer_left(fc, fd) {
        (c, fc)
    } else {
        (d, fd)
    };
    let cont_x = map(cont_u).clamp(spec.lower, spec.upper);

    let (sel_x, sel_f, feasible) = if let Some(series) = spec.series {
        let cands = in_bounds_neighbors(series, cont_x, spec.lower, spec.upper);
        let mut best: Option<(f64, f64, bool)> = None;
        for cand in cands {
            let f_cand = eval_objective(cand)?;
            evals += 1;
            let ok = is_feasible(cand) && f_cand.is_finite();
            best = match best {
                None => Some((cand, f_cand, ok)),
                Some((bx, bf, bok)) => {
                    let take = (ok && !bok)
                        || (ok == bok && f_cand.is_finite() && (!bf.is_finite() || f_cand < bf));
                    if take {
                        Some((cand, f_cand, ok))
                    } else {
                        Some((bx, bf, bok))
                    }
                }
            };
        }
        best.unwrap_or((cont_x, cont_f, is_feasible(cont_x) && cont_f.is_finite()))
    } else {
        (cont_x, cont_f, is_feasible(cont_x) && cont_f.is_finite())
    };
    if !sel_f.is_finite() {
        return Err(OptimizeError::Circuit(
            "single-component objective evaluated to non-finite value".into(),
        ));
    }

    Ok(SingleComponentResult {
        continuous_value: cont_x,
        continuous_objective: cont_f,
        selected_value: sel_x,
        selected_objective: sel_f,
        feasible,
        evaluations: evals,
    })
}

/// One discrete component candidate for catalog ranking / technology selection.
#[derive(Clone, Debug)]
pub struct CatalogCandidate<T> {
    /// Human-readable part or technology label.
    pub name: String,
    /// Domain payload (e.g. `RealCapacitor`, `OpAmpMacro`, switch preset).
    pub payload: T,
    /// Minimized objective vector.
    pub objectives: Vec<f64>,
    /// Non-negative hard constraint violations (all `<= 0` means feasible).
    pub constraint_violations: Vec<f64>,
}

/// Ranked catalog output produced by [`rank_component_catalog`].
#[derive(Clone, Debug)]
pub struct CatalogRanking<T> {
    /// Feasible candidates sorted by ascending weighted score.
    pub ranked: Vec<(CatalogCandidate<T>, f64)>,
    /// Indices into `ranked` that are Pareto non-dominated.
    pub pareto_indices: Vec<usize>,
    /// Number of candidates rejected for violating hard constraints.
    pub rejected_count: usize,
}

/// Filter a discrete component catalog by hard rating/thermal constraints, compute the
/// Pareto non-dominated subset, and rank feasible parts by weighted objective score.
pub fn rank_component_catalog<T: Clone>(
    candidates: &[CatalogCandidate<T>],
    weights: &[f64],
) -> Result<CatalogRanking<T>, OptimizeError> {
    if candidates.is_empty() {
        return Err(OptimizeError::InvalidSpec(
            "catalog must be non-empty".into(),
        ));
    }
    if !weights.iter().all(|w| w.is_finite() && *w >= 0.0) {
        return Err(OptimizeError::InvalidSpec(
            "catalog weights must be finite and non-negative".into(),
        ));
    }
    let mut expected_dim: Option<usize> = None;
    for c in candidates {
        if !c.objectives.is_empty() {
            match expected_dim {
                None => expected_dim = Some(c.objectives.len()),
                Some(dim) if dim != c.objectives.len() => {
                    return Err(OptimizeError::InvalidSpec(
                        "catalog candidates must have uniform objective vector length".into(),
                    ));
                }
                Some(_) => {}
            }
        }
    }
    let mut ranked = Vec::new();
    let mut rejected = 0usize;
    for c in candidates {
        let viol: f64 = c
            .constraint_violations
            .iter()
            .filter(|v| v.is_finite())
            .map(|&v| v.max(0.0))
            .sum();
        let all_finite = c.objectives.iter().all(|v| v.is_finite())
            && c.constraint_violations.iter().all(|v| v.is_finite());
        if !all_finite || viol > 0.0 || c.objectives.is_empty() {
            rejected += 1;
            continue;
        }
        let score: f64 = c
            .objectives
            .iter()
            .enumerate()
            .map(|(i, &o)| o * weights.get(i).copied().unwrap_or(1.0))
            .sum();
        ranked.push((c.clone(), score));
    }
    ranked.sort_by(|a, b| a.1.total_cmp(&b.1));

    let mut pareto_indices = Vec::new();
    for (i, (ci, _)) in ranked.iter().enumerate() {
        let dom = ranked
            .iter()
            .enumerate()
            .any(|(j, (cj, _))| i != j && dominates_vec(&cj.objectives, &ci.objectives));
        if !dom {
            pareto_indices.push(i);
        }
    }
    Ok(CatalogRanking {
        ranked,
        pareto_indices,
        rejected_count: rejected,
    })
}

/// Design variable for mixed-variable component-group optimization.
#[derive(Clone, Debug)]
pub enum GroupVariable {
    /// Continuous bounded parameter with optional IEC 60063 E-series snapping.
    Continuous {
        /// Variable label.
        name: String,
        /// Lower bound.
        lower: f64,
        /// Upper bound (`> lower`).
        upper: f64,
        /// Optional preferred value series.
        series: Option<PreferredSeries>,
    },
    /// Discrete index variable spanning `0..count`.
    Discrete {
        /// Variable label.
        name: String,
        /// Number of discrete options (`>= 1`).
        count: usize,
    },
}

/// Objective and hard-constraint evaluation of one component-group design point.
#[derive(Clone, Debug)]
pub struct GroupEvaluation {
    /// Minimized objective vector.
    pub objectives: Vec<f64>,
    /// Constraint violations (`<= 0` satisfied, `> 0` violated).
    pub constraint_violations: Vec<f64>,
}

impl GroupEvaluation {
    /// Sum of positive constraint violations (`0.0` means strictly feasible).
    #[must_use]
    pub fn total_violation(&self) -> f64 {
        self.constraint_violations
            .iter()
            .map(|&v| if v.is_finite() { v.max(0.0) } else { 1e9 })
            .sum()
    }

    /// True when every constraint is satisfied and every objective is finite.
    #[must_use]
    pub fn is_feasible(&self) -> bool {
        self.objectives.iter().all(|v| v.is_finite()) && self.total_violation() == 0.0
    }
}

/// Configuration for [`pareto_optimize_component_group`].
#[derive(Clone, Copy, Debug)]
pub struct GroupParetoOptions {
    /// Population size (`>= 8`).
    pub population: usize,
    /// Number of constrained NSGA-II generations (`>= 1`).
    pub generations: usize,
    /// Deterministic PRNG seed passed to [`tyche_core::Counter`] / [`tyche_core::SplitMix64`].
    pub seed: u64,
    /// Mutation probability per variable in `[0, 1]`.
    pub mutation_prob: f64,
    /// Optional Stage-2 continuous coordinate polish passes applied to rank-0 candidates.
    pub polish_steps: usize,
}

impl Default for GroupParetoOptions {
    fn default() -> Self {
        Self {
            population: 48,
            generations: 35,
            seed: 0x6A0B_C0DE,
            mutation_prob: 0.25,
            polish_steps: 4,
        }
    }
}

/// One candidate returned by [`pareto_optimize_component_group`].
#[derive(Clone, Debug)]
pub struct GroupParetoCandidate {
    /// Continuous variable values (in order of `GroupVariable::Continuous` entries).
    pub continuous: Vec<f64>,
    /// Discrete variable indices (in order of `GroupVariable::Discrete` entries).
    pub discrete: Vec<usize>,
    /// Minimized objective vector.
    pub objectives: Vec<f64>,
    /// Raw constraint violations.
    pub constraint_violations: Vec<f64>,
    /// Sum of positive constraint violations (`0.0` = strictly feasible).
    pub total_violation: f64,
}

impl GroupParetoCandidate {
    /// True when all constraints are satisfied.
    #[must_use]
    pub fn is_feasible(&self) -> bool {
        self.total_violation == 0.0
    }
}

/// Output of [`pareto_optimize_component_group`].
#[derive(Clone, Debug)]
pub struct GroupParetoFront {
    /// Rank-0 non-dominated candidates (feasible preferred over infeasible via Deb's rule).
    pub front: Vec<GroupParetoCandidate>,
    /// Total evaluations performed.
    pub evaluations: usize,
    /// Count of strictly feasible points on `front`.
    pub feasible_count: usize,
}

fn dominates_vec(a: &[f64], b: &[f64]) -> bool {
    let mut strictly = false;
    for (&ai, &bi) in a.iter().zip(b) {
        if ai > bi {
            return false;
        }
        if ai < bi {
            strictly = true;
        }
    }
    strictly
}

/// Deb (2000) constrained dominance:
/// 1. Feasible strictly dominates infeasible.
/// 2. Between two infeasible points, lower total violation dominates.
/// 3. Between two feasible points, standard Pareto dominance applies.
fn deb_dominates(a: &GroupParetoCandidate, b: &GroupParetoCandidate) -> bool {
    match (a.total_violation == 0.0, b.total_violation == 0.0) {
        (true, false) => true,
        (false, true) => false,
        (false, false) => a.total_violation < b.total_violation,
        (true, true) => dominates_vec(&a.objectives, &b.objectives),
    }
}

/// Constrained mixed-variable NSGA-II optimizer driven deterministically by `tyche_core`.
///
/// Continuous parameters marked with `series: Some(s)` are evaluated in continuous space
/// during evolution, then snapped to the nearest feasible IEC 60063 preferred value after
/// optional Stage-2 local coordinate polish.
pub fn pareto_optimize_component_group<F>(
    vars: &[GroupVariable],
    options: GroupParetoOptions,
    mut eval: F,
) -> Result<GroupParetoFront, OptimizeError>
where
    F: FnMut(&[f64], &[usize]) -> Result<GroupEvaluation, OptimizeError>,
{
    if vars.is_empty() || options.population < 4 || options.generations == 0 {
        return Err(OptimizeError::InvalidSpec(
            "group optimization requires >= 1 variable, population >= 4, generations >= 1".into(),
        ));
    }
    let mut cont_spec = Vec::new();
    let mut disc_spec = Vec::new();
    for v in vars {
        match v {
            GroupVariable::Continuous {
                name,
                lower,
                upper,
                series,
            } => {
                if !(lower.is_finite() && upper.is_finite() && upper > lower) {
                    return Err(OptimizeError::InvalidSpec(format!(
                        "invalid bounds for `{name}`"
                    )));
                }
                if series.is_some() && *lower <= 0.0 {
                    return Err(OptimizeError::InvalidSpec(format!(
                        "E-series variable `{name}` requires lower > 0"
                    )));
                }
                cont_spec.push((*lower, *upper, *series));
            }
            GroupVariable::Discrete { name, count } => {
                if *count == 0 {
                    return Err(OptimizeError::InvalidSpec(format!(
                        "discrete variable `{name}` must have count >= 1"
                    )));
                }
                disc_spec.push(*count);
            }
        }
    }

    let seed = Seed::new(options.seed);
    let mut stream_idx = 0u64;
    let mut next_u64 = || -> u64 {
        let w = GroupStream::word(seed, 0, stream_idx);
        stream_idx += 1;
        w
    };
    let next_f64 =
        |g: &mut dyn FnMut() -> u64| -> f64 { ((g() >> 11) as f64) * (1.0 / (1u64 << 53) as f64) };

    let mut evals = 0usize;
    let eval_cand = |cont: Vec<f64>,
                     disc: Vec<usize>,
                     f: &mut F,
                     cnt: &mut usize|
     -> Option<GroupParetoCandidate> {
        let res = f(&cont, &disc).ok()?;
        *cnt += 1;
        if res.objectives.is_empty() || !res.objectives.iter().all(|v| v.is_finite()) {
            return None;
        }
        let viol = res.total_violation();
        Some(GroupParetoCandidate {
            continuous: cont,
            discrete: disc,
            objectives: res.objectives,
            constraint_violations: res.constraint_violations,
            total_violation: viol,
        })
    };

    // Stratified initial population across continuous (log/linear) and discrete dimensions.
    let mut pop = Vec::with_capacity(options.population);
    let n_pop = options.population;
    let mut perms: Vec<Vec<usize>> = cont_spec
        .iter()
        .map(|_| {
            let mut p: Vec<usize> = (0..n_pop).collect();
            for i in (1..n_pop).rev() {
                let j = (next_u64() as usize) % (i + 1);
                p.swap(i, j);
            }
            p
        })
        .collect();

    for k in 0..n_pop {
        let cont: Vec<f64> = cont_spec
            .iter()
            .enumerate()
            .map(|(i, &(lo, hi, _))| {
                let stratum = perms.get(i).and_then(|p| p.get(k)).copied().unwrap_or(k);
                let u = (stratum as f64 + next_f64(&mut next_u64)) / (n_pop as f64);
                if lo > 0.0 && hi / lo > 5.0 {
                    ((1.0 - u) * lo.ln() + u * hi.ln()).exp()
                } else {
                    (1.0 - u) * lo + u * hi
                }
            })
            .collect();
        let disc: Vec<usize> = disc_spec
            .iter()
            .enumerate()
            .map(|(i, &cnt)| (k + i + (next_u64() as usize)) % cnt)
            .collect();
        if let Some(c) = eval_cand(cont, disc, &mut eval, &mut evals) {
            pop.push(c);
        }
    }
    perms.clear();
    if pop.is_empty() {
        return Err(OptimizeError::Circuit(
            "no valid candidate points evaluated in initial population".into(),
        ));
    }

    let obj_dim = pop[0].objectives.len();
    for _gen in 0..options.generations {
        let mut offspring = Vec::with_capacity(n_pop);
        let max_attempts = n_pop.saturating_mul(8).max(16);
        let mut attempts = 0usize;
        while offspring.len() < n_pop && attempts < max_attempts {
            attempts += 1;
            let p1 = tournament_select(&pop, &mut next_u64);
            let p2 = tournament_select(&pop, &mut next_u64);
            let mut cont = Vec::with_capacity(cont_spec.len());
            for (i, &(lo, hi, _)) in cont_spec.iter().enumerate() {
                let use_log = lo > 0.0 && hi / lo > 5.0;
                let a = if use_log {
                    p1.continuous[i].ln()
                } else {
                    p1.continuous[i]
                };
                let b = if use_log {
                    p2.continuous[i].ln()
                } else {
                    p2.continuous[i]
                };
                let blo = if use_log { lo.ln() } else { lo };
                let bhi = if use_log { hi.ln() } else { hi };
                let min_ab = a.min(b);
                let max_ab = a.max(b);
                let mid_ab = 0.5 * min_ab + 0.5 * max_ab;
                let half_ab = 0.5 * max_ab - 0.5 * min_ab;
                let r = next_f64(&mut next_u64);
                let mut u = mid_ab + (3.0 * r - 1.5) * half_ab;
                if next_f64(&mut next_u64) < options.mutation_prob {
                    let half_bounds = 0.5 * bhi - 0.5 * blo;
                    u += (next_f64(&mut next_u64) - 0.5) * 0.4 * half_bounds;
                }
                u = u.clamp(blo, bhi);
                cont.push(if use_log { u.exp() } else { u }.clamp(lo, hi));
            }
            let mut disc = Vec::with_capacity(disc_spec.len());
            for (i, &cnt) in disc_spec.iter().enumerate() {
                let mut d = if next_f64(&mut next_u64) < 0.5 {
                    p1.discrete[i]
                } else {
                    p2.discrete[i]
                };
                if cnt > 1 && next_f64(&mut next_u64) < options.mutation_prob {
                    d = (next_u64() as usize) % cnt;
                }
                disc.push(d);
            }
            if let Some(c) = eval_cand(cont, disc, &mut eval, &mut evals)
                && c.objectives.len() == obj_dim
            {
                offspring.push(c);
            }
        }
        let mut combined = pop;
        combined.extend(offspring);
        pop = nsga2_select_constrained(combined, n_pop);
    }

    // Extract rank-0 front under Deb dominance.
    let mut front = extract_rank0(&pop);

    // Optional Stage-2 coordinate polish (scalar sum of normalized objectives) + E-series snap.
    let has_series = cont_spec.iter().any(|&(_, _, s)| s.is_some());
    if options.polish_steps > 0 || has_series {
        for cand in &mut front {
            for step in 0..options.polish_steps {
                let frac = 0.08 * 0.5_f64.powi(step as i32);
                for (i, &(lo, hi, _)) in cont_spec.iter().enumerate() {
                    let use_log = lo > 0.0 && hi / lo > 5.0;
                    let base = if use_log {
                        cand.continuous[i].ln()
                    } else {
                        cand.continuous[i]
                    };
                    let delta = (2.0 * frac)
                        * if use_log {
                            0.5 * hi.ln() - 0.5 * lo.ln()
                        } else {
                            0.5 * hi - 0.5 * lo
                        };
                    for dir in [-1.0_f64, 1.0_f64] {
                        let u = base + dir * delta;
                        let val = if use_log { u.exp() } else { u }.clamp(lo, hi);
                        let mut trial = cand.continuous.clone();
                        trial[i] = val;
                        if let Some(t) =
                            eval_cand(trial, cand.discrete.clone(), &mut eval, &mut evals)
                            && deb_dominates(&t, cand)
                        {
                            *cand = t;
                        }
                    }
                }
            }
            if has_series {
                let mut snapped = cand.continuous.clone();
                for (i, &(lo, hi, series)) in cont_spec.iter().enumerate() {
                    if let Some(s) = series {
                        let orig = snapped[i];
                        let cands = in_bounds_neighbors(s, orig, lo, hi);
                        let mut best_opt: Option<GroupParetoCandidate> = None;
                        for n_val in cands {
                            let mut trial = snapped.clone();
                            trial[i] = n_val;
                            if let Some(t) =
                                eval_cand(trial, cand.discrete.clone(), &mut eval, &mut evals)
                            {
                                let take = match &best_opt {
                                    None => true,
                                    Some(b) => {
                                        if t.total_violation < b.total_violation {
                                            true
                                        } else if t.total_violation > b.total_violation {
                                            false
                                        } else if deb_dominates(&t, b) {
                                            true
                                        } else if deb_dominates(b, &t) {
                                            false
                                        } else {
                                            // Preserve Pareto spread by picking the neighbor closest to the pre-snap value.
                                            let dt = (t.continuous[i] / orig).ln().abs();
                                            let db = (b.continuous[i] / orig).ln().abs();
                                            dt < db
                                        }
                                    }
                                };
                                if take {
                                    best_opt = Some(t);
                                }
                            }
                        }
                        if let Some(chosen) = best_opt {
                            snapped[i] = chosen.continuous[i];
                            *cand = chosen;
                        }
                    }
                }
            }
        }
        front = extract_rank0(&front);
    }

    front.sort_by(|a, b| a.objectives[0].total_cmp(&b.objectives[0]));
    let feasible_count = front.iter().filter(|c| c.is_feasible()).count();
    Ok(GroupParetoFront {
        front,
        evaluations: evals,
        feasible_count,
    })
}

fn in_bounds_neighbors(series: PreferredSeries, value: f64, lower: f64, upper: f64) -> Vec<f64> {
    let eps = 1e-12;
    let in_range = |x: f64| x.is_finite() && x >= lower * (1.0 - eps) && x <= upper * (1.0 + eps);
    let [lo, hi] = series.snap_neighbors(value);
    let mut out = Vec::with_capacity(2);
    if in_range(lo) {
        out.push(lo);
    }
    if in_range(hi) && (hi - lo).abs() > eps * lo.max(1e-30) {
        out.push(hi);
    }
    if !out.is_empty() {
        return out;
    }
    // No immediate neighbor fell in bounds: scan the nearest in-bounds E-series values.
    let exp_lo = lower.log10().floor() as i32 - 1;
    let exp_hi = upper.log10().ceil() as i32 + 1;
    let mut best_below: Option<f64> = None;
    let mut best_above: Option<f64> = None;
    for exp in exp_lo..=exp_hi {
        let scale = 10.0_f64.powi(exp);
        for &m in series.mantissas() {
            let v = m * scale;
            if !in_range(v) {
                continue;
            }
            if v <= value {
                best_below = Some(v);
            } else if best_above.is_none() {
                best_above = Some(v);
            }
        }
    }
    if let Some(b) = best_below {
        out.push(b);
    }
    if let Some(a) = best_above {
        out.push(a);
    }
    if out.is_empty() {
        out.push(value.clamp(lower, upper));
    }
    out
}

fn tournament_select<'a>(
    pop: &'a [GroupParetoCandidate],
    next_u64: &mut dyn FnMut() -> u64,
) -> &'a GroupParetoCandidate {
    let a = &pop[(next_u64() as usize) % pop.len()];
    let b = &pop[(next_u64() as usize) % pop.len()];
    if deb_dominates(a, b) {
        a
    } else if deb_dominates(b, a) {
        b
    } else {
        a
    }
}

fn extract_rank0(pop: &[GroupParetoCandidate]) -> Vec<GroupParetoCandidate> {
    let mut front = Vec::new();
    for (i, c) in pop.iter().enumerate() {
        let dom = pop
            .iter()
            .enumerate()
            .any(|(j, o)| i != j && deb_dominates(o, c));
        if !dom {
            front.push(c.clone());
        }
    }
    front
}

fn nsga2_select_constrained(
    candidates: Vec<GroupParetoCandidate>,
    keep: usize,
) -> Vec<GroupParetoCandidate> {
    let mut remaining: Vec<usize> = (0..candidates.len()).collect();
    let mut selected = Vec::with_capacity(keep);
    while selected.len() < keep && !remaining.is_empty() {
        let mut front_idx = Vec::new();
        for &i in &remaining {
            let dom = remaining
                .iter()
                .any(|&j| i != j && deb_dominates(&candidates[j], &candidates[i]));
            if !dom {
                front_idx.push(i);
            }
        }
        if front_idx.is_empty() {
            break;
        }
        if selected.len() + front_idx.len() <= keep {
            for &i in &front_idx {
                selected.push(candidates[i].clone());
            }
            remaining.retain(|x| !front_idx.contains(x));
        } else {
            let m = candidates[front_idx[0]].objectives.len();
            let mut crowd = vec![0.0_f64; front_idx.len()];
            for obj in 0..m {
                let mut order: Vec<usize> = (0..front_idx.len()).collect();
                order.sort_by(|&a, &b| {
                    candidates[front_idx[a]].objectives[obj]
                        .total_cmp(&candidates[front_idx[b]].objectives[obj])
                });
                crowd[order[0]] = f64::INFINITY;
                crowd[*order.last().unwrap()] = f64::INFINITY;
                let lo = candidates[front_idx[order[0]]].objectives[obj];
                let hi = candidates[front_idx[*order.last().unwrap()]].objectives[obj];
                let span = (hi - lo).max(1e-30);
                for w in order.windows(3) {
                    let prev = candidates[front_idx[w[0]]].objectives[obj];
                    let next = candidates[front_idx[w[2]]].objectives[obj];
                    crowd[w[1]] += (next - prev) / span;
                }
            }
            let mut by_crowd: Vec<usize> = (0..front_idx.len()).collect();
            by_crowd.sort_by(|&a, &b| crowd[b].total_cmp(&crowd[a]));
            for &k in by_crowd.iter().take(keep - selected.len()) {
                selected.push(candidates[front_idx[k]].clone());
            }
            break;
        }
    }
    selected
}

// =========================================================================
// Canonical Component-Group Optimizer 1: Synchronous Buck Power Stage
// =========================================================================

/// Switch semiconductor technology family evaluated in [`optimize_power_stage_group`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PowerSwitchTech {
    /// Silicon planar/trench MOSFET (low-to-medium voltage, moderate switching loss).
    SiMosfet,
    /// Superjunction silicon MOSFET (600 V class, low `R_ds(on)*A`).
    Superjunction,
    /// Silicon Carbide MOSFET (high voltage, low `Q_rr`, high `T_j`).
    SiCMosfet,
    /// Enhancement-mode p-GaN HEMT (ultra-low `Q_g` & `C_oss`, zero `Q_rr`).
    EGanHemt,
    /// Field-stop trench IGBT (high voltage/current, lower frequency).
    Igbt,
}

impl PowerSwitchTech {
    /// All 5 switch families.
    pub const ALL: [Self; 5] = [
        Self::SiMosfet,
        Self::Superjunction,
        Self::SiCMosfet,
        Self::EGanHemt,
        Self::Igbt,
    ];

    /// Representative `(v_rated, r_on_ohm, e_sw_j_per_a_v, v_knee_v, t_j_max_k, r_th_ja, cost)`.
    #[must_use]
    pub const fn params(self) -> (f64, f64, f64, f64, f64, f64, f64) {
        match self {
            Self::SiMosfet => (100.0, 0.012, 1.8e-9, 0.0, 423.15, 22.0, 0.9),
            Self::Superjunction => (600.0, 0.095, 1.2e-9, 0.0, 423.15, 18.0, 2.2),
            Self::SiCMosfet => (1200.0, 0.045, 0.45e-9, 0.0, 448.15, 14.0, 6.5),
            Self::EGanHemt => (650.0, 0.050, 0.14e-9, 0.0, 423.15, 16.0, 5.2),
            Self::Igbt => (1200.0, 0.030, 8.5e-9, 0.95, 448.15, 12.0, 3.0),
        }
    }
}

/// Output capacitor technology evaluated in [`optimize_power_stage_group`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PowerCapTech {
    /// Class 2 X7R MLCC (DC-bias derated via [`RealCapacitor`]).
    MlccX7r,
    /// Solid polymer aluminum electrolytic (low ESR, no DC-bias rolloff).
    PolymerAluminum,
    /// Wet aluminum electrolytic (high bulk density, higher ESR).
    WetAluminum,
    /// EDLC supercapacitor bank (massive holdup energy).
    EdlcSupercap,
}

impl PowerCapTech {
    /// All 4 output capacitor families.
    pub const ALL: [Self; 4] = [
        Self::MlccX7r,
        Self::PolymerAluminum,
        Self::WetAluminum,
        Self::EdlcSupercap,
    ];
}

/// Design specification for [`optimize_power_stage_group`].
#[derive(Clone, Copy, Debug)]
pub struct PowerStageSpec {
    /// Input bus voltage `V_in`.
    pub v_in: ElectricPotential,
    /// Regulated output voltage `V_out` (`< V_in`).
    pub v_out: ElectricPotential,
    /// Continuous output load current `I_out`.
    pub i_out: ElectricCurrent,
    /// Ambient temperature `T_amb`.
    pub ambient_temp: ThermodynamicTemperature,
    /// Maximum allowed output voltage ripple `V_ripple_max`.
    pub max_ripple: ElectricPotential,
    /// Minimum switching frequency (`Hz`).
    pub f_sw_min: f64,
    /// Maximum switching frequency (`Hz`).
    pub f_sw_max: f64,
    /// Inductor saturation current rating `I_sat`.
    pub i_sat: ElectricCurrent,
    /// Voltage derating factor applied to switch ratings (e.g. `0.8`).
    pub voltage_derating: f64,
}

/// Decoded power-stage Pareto solution.
#[derive(Clone, Copy, Debug)]
pub struct PowerStageSolution {
    /// Selected switch family.
    pub switch_tech: PowerSwitchTech,
    /// Selected output capacitor family.
    pub cap_tech: PowerCapTech,
    /// Switching frequency (`Hz`).
    pub f_sw_hz: f64,
    /// Inductance (`H`).
    pub inductance_h: f64,
    /// Nominal output capacitance (`F`).
    pub capacitance_f: f64,
    /// Total power loss (`W`).
    pub total_loss_w: f64,
    /// Peak-to-peak output voltage ripple (`V`).
    pub output_ripple_v: f64,
    /// Relative BOM cost / footprint proxy.
    pub cost_area: f64,
    /// Estimated junction temperature (`K`).
    pub junction_temp_k: f64,
    /// True if all electrical, magnetic, and thermal limits hold.
    pub feasible: bool,
}

/// Multi-objective power-stage co-optimization selecting switch technology, output capacitor
/// technology (with exact [`RealCapacitor`] DC-bias derating & [`Supercapacitor`] ESR),
/// switching frequency, saturable inductor `L`, and output capacitance `C`.
///
/// Objectives minimized: `[total_loss_w, output_ripple_v, cost_area]`.
pub fn optimize_power_stage_group(
    spec: PowerStageSpec,
    options: GroupParetoOptions,
) -> Result<(GroupParetoFront, Vec<PowerStageSolution>), OptimizeError> {
    let vin = spec.v_in.into_base();
    let vout = spec.v_out.into_base();
    let iout = spec.i_out.into_base();
    let tamb = spec.ambient_temp.into_base();
    let max_ripple = spec.max_ripple.into_base();
    let isat = spec.i_sat.into_base();
    if !(vin.is_finite()
        && vout.is_finite()
        && (vout * 2.0).is_finite()
        && (vin - vout).is_finite()
        && iout.is_finite()
        && tamb.is_finite()
        && max_ripple.is_finite()
        && spec.f_sw_min.is_finite()
        && spec.f_sw_max.is_finite()
        && isat.is_finite()
        && spec.voltage_derating.is_finite()
        && vout > 0.0
        && vin > vout
        && iout > 0.0
        && tamb > 0.0
        && max_ripple > 0.0
        && spec.f_sw_min > 0.0
        && spec.f_sw_max > spec.f_sw_min
        && isat > 0.0
        && spec.voltage_derating > 0.0
        && spec.voltage_derating <= 1.0)
    {
        return Err(OptimizeError::InvalidSpec(
            "power stage requires finite v_in > v_out > 0 (with 2 * v_out finite), i_out > 0, ambient_temp > 0, max_ripple > 0, 0 < f_sw_min < f_sw_max, i_sat > 0, 0 < voltage_derating <= 1".into(),
        ));
    }
    let duty = (vout / vin).clamp(0.01, 0.99);

    let vars = [
        GroupVariable::Continuous {
            name: "f_sw".into(),
            lower: spec.f_sw_min,
            upper: spec.f_sw_max,
            series: None,
        },
        GroupVariable::Continuous {
            name: "L".into(),
            lower: 0.47e-6,
            upper: 220e-6,
            series: Some(PreferredSeries::E12),
        },
        GroupVariable::Continuous {
            name: "C".into(),
            lower: 4.7e-6,
            upper: 2200e-6,
            series: Some(PreferredSeries::E12),
        },
        GroupVariable::Discrete {
            name: "switch_tech".into(),
            count: PowerSwitchTech::ALL.len(),
        },
        GroupVariable::Discrete {
            name: "cap_tech".into(),
            count: PowerCapTech::ALL.len(),
        },
    ];

    let decode = |cont: &[f64], disc: &[usize]| -> Result<PowerStageSolution, OptimizeError> {
        let f_sw = cont[0];
        let l_nom = cont[1];
        let c_nom = cont[2];
        let sw = PowerSwitchTech::ALL[disc[0]];
        let ct = PowerCapTech::ALL[disc[1]];
        let (v_rat, r_on, e_sw_coeff, v_knee, t_jmax, r_th_ja, sw_cost) = sw.params();

        // Saturable inductor effective inductance at I_out.
        let ind = SaturableInductor {
            l_zero: Inductance::from_base(l_nom),
            l_sat: Inductance::from_base(0.15 * l_nom),
            i_sat: spec.i_sat,
            r_dcr: ElectricalImpedance::from_base(0.008 + 80.0 * l_nom),
            r_core: ElectricalImpedance::from_base(f64::INFINITY),
        };
        let l_eff = ind.differential_inductance(spec.i_out).into_base();
        let di = (vin - vout) * duty / (l_eff * f_sw).max(1e-18);
        let i_rms_ind = (iout * iout + di * di / 12.0).sqrt();

        // Real capacitor technology evaluation with DC-bias derating.
        let (c_eff, esr, cap_cost) = match ct {
            PowerCapTech::MlccX7r => {
                let c_spec = CapacitorSpec::preset(
                    CapacitorTechnology::X7r,
                    Capacitance::from_base(c_nom),
                    ElectricalImpedance::from_base(0.004),
                    Inductance::from_base(0.8e-9),
                    ElectricPotential::from_base((vout * 2.0).max(16.0)),
                );
                let rc = RealCapacitor::new(c_spec, spec.v_out, spec.ambient_temp)
                    .map_err(|err| OptimizeError::InvalidSpec(err.to_string()))?;
                (
                    rc.effective_capacitance().into_base(),
                    rc.effective_esr().into_base(),
                    1.5 + 1.8e4 * c_nom,
                )
            }
            PowerCapTech::PolymerAluminum => {
                let c_spec = CapacitorSpec::preset(
                    CapacitorTechnology::PolymerAluminum,
                    Capacitance::from_base(c_nom),
                    ElectricalImpedance::from_base(0.015),
                    Inductance::from_base(3e-9),
                    ElectricPotential::from_base((vout * 1.8).max(16.0)),
                );
                let rc = RealCapacitor::new(c_spec, spec.v_out, spec.ambient_temp)
                    .map_err(|err| OptimizeError::InvalidSpec(err.to_string()))?;
                (
                    rc.effective_capacitance().into_base(),
                    rc.effective_esr().into_base(),
                    0.9 + 2.5e3 * c_nom,
                )
            }
            PowerCapTech::WetAluminum => {
                let c_spec = CapacitorSpec::preset(
                    CapacitorTechnology::WetAluminum,
                    Capacitance::from_base(c_nom),
                    ElectricalImpedance::from_base(0.12),
                    Inductance::from_base(8e-9),
                    ElectricPotential::from_base((vout * 1.8).max(16.0)),
                );
                let rc = RealCapacitor::new(c_spec, spec.v_out, spec.ambient_temp)
                    .map_err(|err| OptimizeError::InvalidSpec(err.to_string()))?;
                (
                    rc.effective_capacitance().into_base(),
                    rc.effective_esr().into_base(),
                    0.45 + 1.2e3 * c_nom,
                )
            }
            PowerCapTech::EdlcSupercap => {
                let sc = Supercapacitor::new(SupercapacitorSpec {
                    kind: SupercapacitorKind::Edlc,
                    immediate_c0: Capacitance::from_base(c_nom.max(1e-3)),
                    immediate_kv_f_per_v: 0.0,
                    immediate_r: ElectricalImpedance::from_base(0.08),
                    delayed_r: ElectricalImpedance::from_base(0.5),
                    delayed_c: Capacitance::from_base(0.2 * c_nom.max(1e-3)),
                    longterm_r: ElectricalImpedance::from_base(2.0),
                    longterm_c: Capacitance::from_base(0.1 * c_nom.max(1e-3)),
                    leakage_r: ElectricalImpedance::from_base(1e4),
                    rated_voltage: ElectricPotential::from_base((vout * 1.5).max(5.5)),
                    mass: aequitas::systems::si::quantities::Mass::from_base(0.01),
                })
                .map_err(|err| OptimizeError::InvalidSpec(err.to_string()))?;
                (
                    sc.total_capacitance(spec.v_out).into_base(),
                    sc.spec().immediate_r.into_base(),
                    3.2 + 800.0 * c_nom,
                )
            }
        };

        let i_cap_rms = di / 12.0_f64.sqrt();
        let ripple_v = di / (8.0 * f_sw * c_eff).max(1e-18) + di * esr;

        let p_cond_sw = iout * iout * r_on + iout * v_knee;
        let p_sw = e_sw_coeff * vin * iout * f_sw;
        let p_cu_ind = i_rms_ind * i_rms_ind * ind.r_dcr.into_base();
        let p_core = 1.2e-11 * (f_sw.powf(1.35)) * (di.powf(2.1)) * (l_nom / 10e-6).powf(0.4);
        let p_cap = i_cap_rms * i_cap_rms * esr;
        let total_loss = p_cond_sw + p_sw + p_cu_ind + p_core + p_cap;
        let tj = tamb + (p_cond_sw + p_sw) * r_th_ja;
        let cost_area = sw_cost + cap_cost + (0.6 + 6e4 * l_nom) + (3e5 / f_sw.max(1.0));

        let v_ok = vin <= v_rat * spec.voltage_derating;
        let i_ok = iout + 0.5 * di <= isat;
        let t_ok = tj <= t_jmax;
        let r_ok = ripple_v <= spec.max_ripple.into_base();

        Ok(PowerStageSolution {
            switch_tech: sw,
            cap_tech: ct,
            f_sw_hz: f_sw,
            inductance_h: l_nom,
            capacitance_f: c_nom,
            total_loss_w: total_loss,
            output_ripple_v: ripple_v,
            cost_area,
            junction_temp_k: tj,
            feasible: v_ok && i_ok && t_ok && r_ok,
        })
    };

    let pf = pareto_optimize_component_group(&vars, options, |cont, disc| {
        let s = decode(cont, disc)?;
        let (v_rat, _, _, _, t_jmax, _, _) = s.switch_tech.params();
        let ind = SaturableInductor {
            l_zero: Inductance::from_base(s.inductance_h),
            l_sat: Inductance::from_base(0.15 * s.inductance_h),
            i_sat: spec.i_sat,
            r_dcr: ElectricalImpedance::from_base(0.008),
            r_core: ElectricalImpedance::from_base(f64::INFINITY),
        };
        let l_eff = ind.differential_inductance(spec.i_out).into_base();
        let di = (vin - vout) * duty / (l_eff * s.f_sw_hz).max(1e-18);
        let v_viol = (vin / (v_rat * spec.voltage_derating) - 1.0).max(0.0);
        let i_viol = ((iout + 0.5 * di) / isat - 1.0).max(0.0);
        let t_viol = ((s.junction_temp_k - t_jmax) / 100.0).max(0.0);
        let r_viol = (s.output_ripple_v / spec.max_ripple.into_base() - 1.0).max(0.0);
        Ok(GroupEvaluation {
            objectives: vec![s.total_loss_w, s.output_ripple_v, s.cost_area],
            constraint_violations: vec![v_viol, i_viol, t_viol, r_viol],
        })
    })?;
    let sols: Vec<PowerStageSolution> = pf
        .front
        .iter()
        .map(|c| decode(&c.continuous, &c.discrete))
        .collect::<Result<Vec<_>, _>>()?;
    Ok((pf, sols))
}

// =========================================================================
// Canonical Component-Group Optimizer 2: Analog Front-End (AFE)
// =========================================================================

/// Analog front-end co-optimization specification (Op-Amp selection + E96 feedback network).
#[derive(Clone, Debug)]
pub struct AfeSpec {
    /// Candidate [`OpAmpMacro`] devices (paired with quiescent power in Watts).
    pub opamps: Vec<(OpAmpMacro, f64)>,
    /// Target closed-loop non-inverting gain `A_v = 1 + R_f / R_g` (`>= 1`).
    pub target_gain: f64,
    /// Minimum required closed-loop `-3 dB` bandwidth.
    pub min_bandwidth: Frequency,
    /// Operating temperature (`K`) for Johnson resistor noise.
    pub temperature: ThermodynamicTemperature,
}

/// Decoded AFE Pareto solution.
#[derive(Clone, Copy, Debug)]
pub struct AfeSolution {
    /// Index into `AfeSpec::opamps`.
    pub opamp_index: usize,
    /// Snapped E96 feedback resistor `R_f` (`Ohm`).
    pub r_f_ohm: f64,
    /// Snapped E96 gain resistor `R_g` (`Ohm`).
    pub r_g_ohm: f64,
    /// Feedback anti-alias capacitance `C_f` (`F`).
    pub c_f_f: f64,
    /// Realized closed-loop gain.
    pub gain: f64,
    /// Realized `-3 dB` closed-loop bandwidth (`Hz`).
    pub bandwidth_hz: f64,
    /// Total input-referred RMS noise voltage over `[0, BW]` (`V`).
    pub input_noise_rms_v: f64,
    /// Quiescent + feedback power (`W`).
    pub power_w: f64,
    /// Relative gain error `|gain - target| / target`.
    pub gain_error: f64,
}

/// Optimize discrete [`OpAmpMacro`] selection + E96 `(R_f, R_g)` + anti-alias `C_f`
/// over `[input_noise_rms_v, power_w, gain_error]` subject to minimum closed-loop bandwidth.
pub fn optimize_afe_group(
    spec: &AfeSpec,
    options: GroupParetoOptions,
) -> Result<(GroupParetoFront, Vec<AfeSolution>), OptimizeError> {
    if spec.opamps.is_empty()
        || !spec.target_gain.is_finite()
        || spec.target_gain < 1.0
        || !spec.min_bandwidth.into_base().is_finite()
        || spec.min_bandwidth.into_base() <= 0.0
        || !spec.temperature.into_base().is_finite()
        || spec.temperature.into_base() <= 0.0
        || !spec.opamps.iter().all(|(op, pq)| {
            op.gbw.into_base().is_finite()
                && op.gbw.into_base() > 0.0
                && op.voltage_noise_v_per_rt_hz.is_finite()
                && op.voltage_noise_v_per_rt_hz >= 0.0
                && pq.is_finite()
                && *pq >= 0.0
        })
    {
        return Err(OptimizeError::InvalidSpec(
            "AFE optimization requires >= 1 valid op-amp (gbw > 0, noise >= 0, pq >= 0), target_gain >= 1, min_bandwidth > 0, and temperature > 0".into(),
        ));
    }
    const K_B: f64 = 1.380_649e-23;
    let temp = spec.temperature.into_base();
    let bw_min = spec.min_bandwidth.into_base();

    let vars = [
        GroupVariable::Continuous {
            name: "R_g".into(),
            lower: 100.0,
            upper: 100_000.0,
            series: Some(PreferredSeries::E96),
        },
        GroupVariable::Continuous {
            name: "R_f".into(),
            lower: 100.0,
            upper: 1_000_000.0,
            series: Some(PreferredSeries::E96),
        },
        GroupVariable::Continuous {
            name: "C_f".into(),
            lower: 1e-12,
            upper: 10e-9,
            series: Some(PreferredSeries::E12),
        },
        GroupVariable::Discrete {
            name: "opamp".into(),
            count: spec.opamps.len(),
        },
    ];

    let decode = |cont: &[f64], disc: &[usize]| -> AfeSolution {
        let rg = cont[0];
        let rf = cont[1];
        let cf = cont[2];
        let idx = disc[0];
        let (op, pq) = spec.opamps[idx];
        let gain = 1.0 + rf / rg;
        let f_gbw = op.gbw.into_base() / gain;
        let f_pole = 1.0 / (TAU * rf * cf).max(1e-18);
        let bw = f_gbw.min(f_pole);
        let r_par = (rf * rg) / (rf + rg);
        let en_r = 4.0 * K_B * temp * r_par;
        let en_op = op.voltage_noise_v_per_rt_hz * op.voltage_noise_v_per_rt_hz;
        let v_noise_rms = ((en_r + en_op) * bw * 1.57).sqrt();
        let gain_err = ((gain - spec.target_gain) / spec.target_gain).abs();
        // Signal-side dynamic power estimate assuming 1 Vrms output swing.
        let p_dyn = 1.0 / (rf + rg);
        AfeSolution {
            opamp_index: idx,
            r_f_ohm: rf,
            r_g_ohm: rg,
            c_f_f: cf,
            gain,
            bandwidth_hz: bw,
            input_noise_rms_v: v_noise_rms,
            power_w: pq + p_dyn,
            gain_error: gain_err,
        }
    };

    let pf = pareto_optimize_component_group(&vars, options, |cont, disc| {
        let s = decode(cont, disc);
        let bw_viol = (bw_min / s.bandwidth_hz.max(1e-6) - 1.0).max(0.0);
        let g_viol = (s.gain_error - 0.05).max(0.0) * 10.0;
        Ok(GroupEvaluation {
            objectives: vec![s.input_noise_rms_v, s.power_w, s.gain_error],
            constraint_violations: vec![bw_viol, g_viol],
        })
    })?;
    let sols = pf
        .front
        .iter()
        .map(|c| decode(&c.continuous, &c.discrete))
        .collect();
    Ok((pf, sols))
}

// =========================================================================
// Canonical Component-Group Optimizer 3: RF L-Match Amplifier Stage
// =========================================================================

/// RF active device candidate for [`optimize_rf_stage_group`].
#[derive(Clone, Copy, Debug)]
pub struct RfStageDevice {
    /// Device transconductance `g_m` (`S`).
    pub gm_s: f64,
    /// Input capacitance `C_gs` / `C_pi` (`F`).
    pub c_in_f: f64,
    /// Gate / base input series resistance `R_g` (`Ohm`).
    pub r_in_ohm: f64,
    /// Minimum noise figure proxy (`dB`).
    pub nf_min_db: f64,
}

/// RF input-matched amplifier stage optimization spec.
#[derive(Clone, Debug)]
pub struct RfStageSpec {
    /// Candidate RF transistors (HEMT / HBT / MESFET).
    pub devices: Vec<RfStageDevice>,
    /// Target carrier frequency `f_0`.
    pub frequency: Frequency,
    /// Port reference impedance `Z_0` (`Ohm`, typically `50 Ohm`).
    pub z0: ElectricalImpedance,
}

/// Decoded RF stage Pareto solution.
#[derive(Clone, Copy, Debug)]
pub struct RfStageSolution {
    /// Selected index in `RfStageSpec::devices`.
    pub device_index: usize,
    /// Series matching inductance `L_m` (`H`).
    pub l_match_h: f64,
    /// Shunt matching capacitance `C_m` (`F`).
    pub c_match_f: f64,
    /// Input reflection coefficient magnitude `|S11|`.
    pub s11_mag: f64,
    /// Estimated transducer voltage gain (`dB`).
    pub gain_db: f64,
    /// Noise figure proxy (`dB`).
    pub noise_figure_db: f64,
}

/// Co-optimize RF active device choice and LC input matching network at `spec.frequency`
/// over `[s11_mag, -gain_db, noise_figure_db]` subject to `|S11| <= 0.316` (`-10 dB` return loss).
pub fn optimize_rf_stage_group(
    spec: &RfStageSpec,
    options: GroupParetoOptions,
) -> Result<(GroupParetoFront, Vec<RfStageSolution>), OptimizeError> {
    if spec.devices.is_empty()
        || !spec.frequency.into_base().is_finite()
        || spec.frequency.into_base() <= 0.0
        || !spec.z0.into_base().is_finite()
        || spec.z0.into_base() <= 0.0
        || !spec.devices.iter().all(|d| {
            d.gm_s.is_finite()
                && d.gm_s > 0.0
                && d.c_in_f.is_finite()
                && d.c_in_f >= 0.0
                && d.r_in_ohm.is_finite()
                && d.r_in_ohm >= 0.0
                && d.nf_min_db.is_finite()
        })
    {
        return Err(OptimizeError::InvalidSpec(
            "RF stage optimization requires >= 1 valid device (gm_s > 0, c_in_f >= 0, r_in_ohm >= 0, finite nf_min_db), frequency > 0, and z0 > 0".into(),
        ));
    }
    let w = TAU * spec.frequency.into_base();
    let z0 = spec.z0.into_base();
    let vars = [
        GroupVariable::Continuous {
            name: "L_m".into(),
            lower: 0.2e-9,
            upper: 50e-9,
            series: Some(PreferredSeries::E24),
        },
        GroupVariable::Continuous {
            name: "C_m".into(),
            lower: 0.1e-12,
            upper: 20e-12,
            series: Some(PreferredSeries::E24),
        },
        GroupVariable::Discrete {
            name: "rf_device".into(),
            count: spec.devices.len(),
        },
    ];
    let decode = |cont: &[f64], disc: &[usize]| -> RfStageSolution {
        let lm = cont[0];
        let cm = cont[1];
        let idx = disc[0];
        let dev = spec.devices[idx];
        let y_in = Complex64::new(0.0, w * (dev.c_in_f + cm));
        let z_gate = Complex64::new(dev.r_in_ohm, 0.0) + Complex64::new(1.0, 0.0) / y_in;
        let z_tot = Complex64::new(0.0, w * lm) + z_gate;
        let gamma = (z_tot - Complex64::new(z0, 0.0)) / (z_tot + Complex64::new(z0, 0.0));
        let s11 = gamma.norm();
        let avail_trans = (1.0 - s11 * s11).max(1e-6);
        let gain_lin = dev.gm_s * z0 * avail_trans.sqrt() / (w * (dev.c_in_f + cm) * z0).max(0.5);
        let gain_db = 20.0 * gain_lin.max(1e-6).log10();
        let nf = dev.nf_min_db + 10.0 * (1.0 / avail_trans).log10();
        RfStageSolution {
            device_index: idx,
            l_match_h: lm,
            c_match_f: cm,
            s11_mag: s11,
            gain_db,
            noise_figure_db: nf,
        }
    };

    let pf = pareto_optimize_component_group(&vars, options, |cont, disc| {
        let s = decode(cont, disc);
        let s11_viol = (s.s11_mag - 0.316).max(0.0) * 5.0;
        Ok(GroupEvaluation {
            objectives: vec![s.s11_mag, -s.gain_db, s.noise_figure_db],
            constraint_violations: vec![s11_viol],
        })
    })?;
    let sols = pf
        .front
        .iter()
        .map(|c| decode(&c.continuous, &c.discrete))
        .collect();
    Ok((pf, sols))
}

// =========================================================================
// Canonical Component-Group Optimizer 4: Mixed-Technology PDN Capacitor Bank
// =========================================================================

/// One capacitor type available to populate a mixed-technology PDN bank.
#[derive(Clone, Copy, Debug)]
pub struct CapBankEntry {
    /// Physical specification (C0G, X7R, Polymer, Electrolytic, etc.).
    pub spec: CapacitorSpec,
    /// Unit BOM cost.
    pub unit_cost: f64,
    /// Unit PCB footprint area (`mm^2`).
    pub unit_area_mm2: f64,
    /// Maximum allowed parallel count.
    pub max_count: usize,
}

/// Multi-decade PDN capacitor bank optimization spec.
#[derive(Clone, Debug)]
pub struct CapBankSpec {
    /// Available capacitor technologies (e.g. C0G + X7R + Polymer Al).
    pub entries: Vec<CapBankEntry>,
    /// Optional bulk supercapacitor branch for holdup energy.
    pub supercap: Option<(Supercapacitor, f64, f64)>,
    /// Nominal DC rail voltage `V_nom` (used for exact DC-bias derating & holdup).
    pub v_nom: ElectricPotential,
    /// Minimum droop voltage `V_min` for energy holdup calculation.
    pub v_min: ElectricPotential,
    /// Operating temperature.
    pub temperature: ThermodynamicTemperature,
    /// Minimum required holdup energy `E(V_nom) - E(V_min)` (`J`).
    pub min_holdup_j: f64,
    /// Multi-decade impedance target mask `(frequency, Z_target)`.
    pub target_mask: Vec<(Frequency, ElectricalImpedance)>,
}

/// Decoded mixed-technology capacitor bank solution.
#[derive(Clone, Debug)]
pub struct CapBankSolution {
    /// Parallel unit count for each entry in `CapBankSpec::entries`.
    pub counts: Vec<usize>,
    /// Number of parallel supercapacitor cells (`0` if none).
    pub supercap_count: usize,
    /// Worst-case `|Z(f)| / Z_target(f)` across `target_mask` (`<= 1.0` feasible).
    pub max_z_ratio: f64,
    /// Available holdup energy (`J`).
    pub holdup_energy_j: f64,
    /// Total BOM cost.
    pub total_cost: f64,
    /// Total PCB area (`mm^2`).
    pub total_area_mm2: f64,
}

/// Optimize parallel counts of mixed capacitor technologies (C0G + X7R with DC-bias derating +
/// Polymer Al + optional EDLC/LIC [`Supercapacitor`]) using [`CapacitorBranch`] impedance
/// combination across decades of frequency.
///
/// Objectives minimized: `[total_cost, total_area_mm2, max_z_ratio]`.
pub fn optimize_capacitor_bank_group(
    spec: &CapBankSpec,
    options: GroupParetoOptions,
) -> Result<(GroupParetoFront, Vec<CapBankSolution>), OptimizeError> {
    let v_nom = spec.v_nom.into_base();
    let v_min = spec.v_min.into_base();
    let temp = spec.temperature.into_base();
    if spec.entries.is_empty()
        || spec.target_mask.is_empty()
        || !v_nom.is_finite()
        || !v_min.is_finite()
        || !temp.is_finite()
        || !spec.min_holdup_j.is_finite()
        || v_nom <= 0.0
        || v_min < 0.0
        || v_min > v_nom
        || temp <= 0.0
        || spec.min_holdup_j < 0.0
        || !spec.entries.iter().all(|e| {
            e.max_count.checked_add(1).is_some()
                && e.unit_cost.is_finite()
                && e.unit_cost >= 0.0
                && e.unit_area_mm2.is_finite()
                && e.unit_area_mm2 >= 0.0
        })
        || spec.supercap.is_some_and(|(_, sc_cost, sc_area)| {
            !(sc_cost.is_finite() && sc_cost >= 0.0 && sc_area.is_finite() && sc_area >= 0.0)
        })
        || !spec.target_mask.iter().all(|&(f, z)| {
            f.into_base().is_finite()
                && f.into_base() >= 0.0
                && z.into_base().is_finite()
                && z.into_base() > 0.0
        })
    {
        return Err(OptimizeError::InvalidSpec(
            "capacitor bank optimization requires >= 1 valid entry (finite non-negative cost/area, max_count < usize::MAX), >= 1 valid (f >= 0, Z > 0) target, v_nom > 0, 0 <= v_min <= v_nom, temperature > 0, and min_holdup_j >= 0".into(),
        ));
    }
    let mut vars: Vec<GroupVariable> = spec
        .entries
        .iter()
        .enumerate()
        .map(|(i, e)| GroupVariable::Discrete {
            name: format!("n_cap_{i}"),
            count: e.max_count + 1,
        })
        .collect();
    if spec.supercap.is_some() {
        vars.push(GroupVariable::Discrete {
            name: "n_supercap".into(),
            count: 5,
        });
    }

    let real_caps: Vec<RealCapacitor> = spec
        .entries
        .iter()
        .map(|e| {
            RealCapacitor::new(e.spec, spec.v_nom, spec.temperature)
                .map_err(|err| OptimizeError::InvalidSpec(err.to_string()))
        })
        .collect::<Result<Vec<_>, _>>()?;

    let decode = |_cont: &[f64], disc: &[usize]| -> CapBankSolution {
        let n_entries = spec.entries.len();
        let counts: Vec<usize> = disc[..n_entries].to_vec();
        let sc_count = if spec.supercap.is_some() {
            disc[n_entries]
        } else {
            0
        };
        let mut cost = 0.0;
        let mut area = 0.0;
        let mut holdup = 0.0;
        for (i, &cnt) in counts.iter().enumerate() {
            let f = cnt as f64;
            cost += f * spec.entries[i].unit_cost;
            area += f * spec.entries[i].unit_area_mm2;
            holdup += f
                * (real_caps[i].stored_energy(spec.v_nom).into_base()
                    - real_caps[i].stored_energy(spec.v_min).into_base())
                .max(0.0);
        }
        if let Some((sc, sc_cost, sc_area)) = spec.supercap {
            let f = sc_count as f64;
            cost += f * sc_cost;
            area += f * sc_area;
            holdup += f
                * (sc.stored_energy(spec.v_nom).into_base()
                    - sc.stored_energy(spec.v_min).into_base())
                .max(0.0);
        }

        let mut max_ratio = 0.0_f64;
        for &(freq, z_tgt) in &spec.target_mask {
            let mut y_tot = Complex64::new(0.0, 0.0);
            for (i, &cnt) in counts.iter().enumerate() {
                if cnt == 0 {
                    continue;
                }
                if let Ok(z) = real_caps[i].impedance(freq) {
                    y_tot += Complex64::new(cnt as f64, 0.0) / z.into_base();
                }
            }
            if sc_count > 0
                && let Some((sc, _, _)) = spec.supercap
                && let Ok(PortImpedance::Finite(z)) = sc.impedance(freq, spec.v_nom)
            {
                y_tot += Complex64::new(sc_count as f64, 0.0) / z.into_base();
            }
            let z_mag = if y_tot.norm() > 0.0 {
                1.0 / y_tot.norm()
            } else {
                1e9
            };
            let ratio = z_mag / z_tgt.into_base().max(1e-12);
            if ratio > max_ratio {
                max_ratio = ratio;
            }
        }

        CapBankSolution {
            counts,
            supercap_count: sc_count,
            max_z_ratio: max_ratio,
            holdup_energy_j: holdup,
            total_cost: cost,
            total_area_mm2: area,
        }
    };

    let pf = pareto_optimize_component_group(&vars, options, |cont, disc| {
        let s = decode(cont, disc);
        let z_viol = (s.max_z_ratio - 1.0).max(0.0);
        let e_viol = if spec.min_holdup_j > 0.0 {
            (1.0 - s.holdup_energy_j / spec.min_holdup_j).max(0.0)
        } else {
            0.0
        };
        Ok(GroupEvaluation {
            objectives: vec![s.total_cost, s.total_area_mm2, s.max_z_ratio],
            constraint_violations: vec![z_viol, e_viol],
        })
    })?;
    let sols = pf
        .front
        .iter()
        .map(|c| decode(&c.continuous, &c.discrete))
        .collect();
    Ok((pf, sols))
}
