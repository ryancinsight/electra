//! Small-signal feedback loop-gain extraction (Tian 2001 Eq. 17 bilateral and Middlebrook 1975
//! unilateral double injection) and continuous-time stability-margin computation.
use super::ac::SmallSignal;
use super::{MnaError, NonlinearError};
use crate::{Dimensionless, Element, Frequency, Time};
use electra_ac::{AmplitudeLevel, Complex64, Decibel, Neper};
use std::f64::consts::{FRAC_PI_2, LN_10, PI, TAU};

fn amplitude_db(level: AmplitudeLevel) -> f64 {
    level.square_law_power().in_unit::<Decibel>()
}

fn amplitude_from_db(db: f64) -> AmplitudeLevel {
    AmplitudeLevel::from_unit::<Neper>(db * (LN_10 / 20.0))
}

/// Double-injection extraction method for [`SmallSignal::loop_gain`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum LoopInjectionMethod {
    /// Tian et al. (2001) Eq. (17) bilateral return-ratio extraction.
    ///
    /// Exact in the presence of reverse transmission and finite input/output impedances, and
    /// invariant to probe voltage-source polarity.
    #[default]
    Tian,
    /// Middlebrook (1975) unilateral double-injection formula `(T_v T_i - 1) / (T_v + T_i + 2)`.
    ///
    /// Assumes forward transmission from the probe's positive terminal to its negative terminal.
    Middlebrook,
}

/// Specification of a loop-gain double-injection probe for [`SmallSignal::loop_gain`].
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct LoopProbeSpec {
    /// Name of a 0 V independent series voltage source inserted inside the feedback loop.
    pub probe_source: String,
    /// Double-injection extraction method (default: [`LoopInjectionMethod::Tian`]).
    pub method: LoopInjectionMethod,
    /// Optional pure transport / modulator / digital delay `T_d >= 0` applied as `e^{-j 2 pi f T_d}`.
    pub transport_delay: Option<Time>,
}

impl LoopProbeSpec {
    /// Construct a default Tian bilateral loop-gain probe referencing `probe_source`.
    #[must_use]
    pub fn new(probe_source: impl Into<String>) -> Self {
        Self {
            probe_source: probe_source.into(),
            method: LoopInjectionMethod::Tian,
            transport_delay: None,
        }
    }

    /// Select the double-injection method ([`LoopInjectionMethod::Tian`] or
    /// [`LoopInjectionMethod::Middlebrook`]).
    #[must_use]
    pub const fn with_method(mut self, method: LoopInjectionMethod) -> Self {
        self.method = method;
        self
    }

    /// Apply an additional pure transport delay `T_d >= 0` to the extracted loop gain.
    #[must_use]
    pub const fn with_transport_delay(mut self, delay: Time) -> Self {
        self.transport_delay = Some(delay);
        self
    }
}

/// Small-signal loop gain `T(j 2 pi f)` evaluated at one frequency.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct LoopGainPoint {
    /// Frequency `f`.
    pub frequency: Frequency,
    /// Complex open-loop gain `T(j omega)` (positive real at DC for negative feedback;
    /// critical Nyquist instability point is `T = -1`).
    pub loop_gain: Complex64,
    /// Open-loop magnitude `|T(j omega)|` as an [`AmplitudeLevel`].
    pub magnitude: AmplitudeLevel,
    /// Principal phase `arg(T(j omega))` in degrees in `(-180, 180]`.
    pub phase_deg: f64,
    /// Sensitivity magnitude `|S(j omega)| = |1 / (1 + T(j omega))|`.
    pub sensitivity_mag: f64,
    /// Complementary sensitivity magnitude `|T(j omega) / (1 + T(j omega))|`.
    pub complementary_sensitivity_mag: f64,
}

impl LoopGainPoint {
    /// Construct a [`LoopGainPoint`] from a frequency and complex loop gain `T(j omega)`.
    #[must_use]
    pub fn from_complex(frequency: Frequency, loop_gain: Complex64) -> Self {
        if loop_gain.re.is_nan() || loop_gain.im.is_nan() {
            return Self {
                frequency,
                loop_gain,
                magnitude: AmplitudeLevel::from_unit::<Neper>(f64::NAN),
                phase_deg: f64::NAN,
                sensitivity_mag: f64::NAN,
                complementary_sensitivity_mag: f64::NAN,
            };
        }
        let mag = loop_gain.norm();
        let phase_deg = loop_gain.arg().to_degrees();
        if loop_gain.re.is_infinite() || loop_gain.im.is_infinite() || !mag.is_finite() {
            return Self {
                frequency,
                loop_gain,
                magnitude: AmplitudeLevel::from_unit::<Neper>(f64::INFINITY),
                phase_deg,
                sensitivity_mag: 0.0,
                complementary_sensitivity_mag: 1.0,
            };
        }
        let magnitude = AmplitudeLevel::from_ratio(
            Dimensionless::from_base(mag),
            Dimensionless::from_base(1.0),
        )
        .unwrap_or_else(|| AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY));
        let one_plus_t = Complex64::new(1.0, 0.0) + loop_gain;
        let denom = one_plus_t.norm();
        let (sensitivity_mag, complementary_sensitivity_mag) = if !denom.is_finite() {
            (0.0, 1.0)
        } else if denom > 0.0 {
            (1.0 / denom, mag / denom)
        } else {
            (f64::INFINITY, f64::INFINITY)
        };
        Self {
            frequency,
            loop_gain,
            magnitude,
            phase_deg,
            sensitivity_mag,
            complementary_sensitivity_mag,
        }
    }
}

/// Classical and robust continuous-time feedback-loop stability margins extracted from a
/// frequency sweep of [`LoopGainPoint`]s.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct StabilityMargins {
    /// Loop-gain magnitude at the lowest swept frequency.
    pub dc_loop_gain: Option<AmplitudeLevel>,
    /// Crossover frequency of the worst-case (minimum) phase margin gain crossing.
    pub crossover_frequency: Option<Frequency>,
    /// Minimum phase margin (in degrees) across all `0 dB` gain crossings.
    pub phase_margin_deg: Option<f64>,
    /// Frequency of the worst-case (minimum) gain margin `-180 deg` phase crossing.
    pub phase_crossover_frequency: Option<Frequency>,
    /// Minimum gain margin `20 log10(1 / |T(f_pc)|)` across all signed `-180 deg` phase crossings.
    pub gain_margin: Option<AmplitudeLevel>,
    /// Minimum delay margin `min_k (PM_k / (2 pi f_{c,k}))` across all `0 dB` gain crossings.
    pub delay_margin: Option<Time>,
    /// Peak sensitivity `M_s = max |1 / (1 + T(j omega))|`.
    pub peak_sensitivity: f64,
    /// Frequency at which `M_s` attains its peak.
    pub peak_sensitivity_frequency: Option<Frequency>,
    /// Peak complementary sensitivity `M_t = max |T(j omega) / (1 + T(j omega))|`.
    pub peak_complementary_sensitivity: f64,
    /// Frequency at which `M_t` attains its peak.
    pub peak_complementary_sensitivity_frequency: Option<Frequency>,
    /// All detected `0 dB` gain crossings `(f_c, phase_margin_deg)`.
    pub gain_crossings: Vec<(Frequency, f64)>,
    /// All detected `-180 deg` phase crossings `(f_pc, gain_margin)`.
    pub phase_crossings: Vec<(Frequency, AmplitudeLevel)>,
}

/// Minimum acceptable stability-margin thresholds for continuous-time feedback-loop review
/// and compensator verification.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct LoopMarginLimits {
    /// Minimum required phase margin in degrees (default `45.0 deg`).
    pub min_phase_margin_deg: f64,
    /// Minimum required gain margin (default `10.0 dB`).
    pub min_gain_margin: AmplitudeLevel,
    /// Maximum allowed sensitivity peak `M_s` (default `2.0`).
    pub max_sensitivity_peak: f64,
    /// Maximum allowed complementary sensitivity peak `M_t` (default `1.5`).
    pub max_complementary_peak: f64,
    /// Optional minimum required delay margin.
    pub min_delay_margin: Option<Time>,
}

impl Default for LoopMarginLimits {
    fn default() -> Self {
        Self {
            min_phase_margin_deg: 45.0,
            min_gain_margin: amplitude_from_db(10.0),
            max_sensitivity_peak: 2.0,
            max_complementary_peak: 1.5,
            min_delay_margin: None,
        }
    }
}

impl LoopMarginLimits {
    /// Construct custom continuous-time feedback-loop margin limits.
    #[must_use]
    pub const fn new(
        min_phase_margin_deg: f64,
        min_gain_margin: AmplitudeLevel,
        max_sensitivity_peak: f64,
        max_complementary_peak: f64,
    ) -> Self {
        Self {
            min_phase_margin_deg,
            min_gain_margin,
            max_sensitivity_peak,
            max_complementary_peak,
            min_delay_margin: None,
        }
    }

    /// Require a minimum delay margin `min_delay_margin`.
    #[must_use]
    pub const fn with_min_delay_margin(mut self, min_delay_margin: Time) -> Self {
        self.min_delay_margin = Some(min_delay_margin);
        self
    }

    /// True when all configured limits are finite and non-negative and `margins` meets all
    /// phase, gain, sensitivity, and delay criteria.
    #[must_use]
    pub fn satisfied_by(&self, margins: &StabilityMargins) -> bool {
        let min_gm_db = amplitude_db(self.min_gain_margin);
        let delay_limit_ok = self
            .min_delay_margin
            .is_none_or(|min_dm| min_dm.into_base().is_finite() && min_dm.into_base() >= 0.0);
        let limits_ok = self.min_phase_margin_deg.is_finite()
            && self.min_phase_margin_deg >= 0.0
            && min_gm_db.is_finite()
            && min_gm_db >= 0.0
            && self.max_sensitivity_peak.is_finite()
            && self.max_sensitivity_peak >= 0.0
            && self.max_complementary_peak.is_finite()
            && self.max_complementary_peak >= 0.0
            && delay_limit_ok;
        if !limits_ok {
            return false;
        }
        let pm_ok = margins
            .phase_margin_deg
            .is_some_and(|pm| pm.is_finite() && pm >= self.min_phase_margin_deg);
        let gm_ok = margins.gain_margin.is_none_or(|gm| {
            let v = amplitude_db(gm);
            !v.is_nan() && v >= min_gm_db
        });
        let ms_ok = margins.peak_sensitivity.is_finite()
            && margins.peak_sensitivity <= self.max_sensitivity_peak;
        let mt_ok = margins.peak_complementary_sensitivity.is_finite()
            && margins.peak_complementary_sensitivity <= self.max_complementary_peak;
        let dm_ok = match self.min_delay_margin {
            Some(min_dm) => margins
                .delay_margin
                .is_some_and(|dm| dm.into_base().is_finite() && dm >= min_dm),
            None => true,
        };
        pm_ok && gm_ok && ms_ok && mt_ok && dm_ok
    }
}

impl SmallSignal<'_, '_> {
    /// Extract open-loop gain `T(j 2 pi f)` across `frequencies` using double injection on the
    /// 0 V series voltage source named in `spec.probe_source`.
    ///
    /// At each frequency the sparse AC Jacobian `(G + j omega C)` is factored **once** and solved
    /// twice with cleanly zeroed right-hand sides (`work.rhs.fill(0.0)`):
    /// 1. Unit AC voltage injection (`1 V`) across `probe_source`.
    /// 2. Unit AC current injection (`1 A`) into `probe_source`'s positive terminal.
    pub fn loop_gain(
        &self,
        spec: &LoopProbeSpec,
        frequencies: impl IntoIterator<Item = Frequency>,
    ) -> Result<Vec<LoopGainPoint>, NonlinearError> {
        let circuit = &self.net.net.circuit;
        let fault = |reason: &str| {
            Err(NonlinearError::Source(format!(
                "{}: {reason}",
                spec.probe_source
            )))
        };
        let Some(at) = circuit
            .part_names
            .iter()
            .position(|n| n.eq_ignore_ascii_case(&spec.probe_source))
        else {
            return fault("no such probe source");
        };
        let part = circuit.parts[at];
        if !matches!(part.element, Element::Voltage { .. }) {
            return fault("loop probe must be a 0 V independent voltage source");
        }
        let Some(branch) = self.branches[at] else {
            return fault("loop probe has no MNA branch equation");
        };
        if part.positive == 0 && part.negative == 0 {
            return fault("loop probe cannot have both terminals at ground (0)");
        }
        if part.positive == 0 && matches!(spec.method, LoopInjectionMethod::Middlebrook) {
            return fault(
                "Middlebrook loop probe positive terminal cannot be ground (0); use Tian or swap probe terminals",
            );
        }
        if let Some(td) = spec.transport_delay {
            let td_s = td.into_base();
            if !(td_s.is_finite() && td_s >= 0.0) {
                return Err(MnaError::InvalidOptions.into());
            }
        }

        // For Tian bilateral extraction when positive == 0 and negative != 0, inject at `negative`
        // with flipped voltage/current signs (Tian Eq. 17 is polarity-invariant).
        let (inj, sign) = if part.positive != 0 {
            (part.positive, 1.0)
        } else {
            (part.negative, -1.0)
        };
        let branch_row = self.nodes + branch;
        let v_unit = self.units[1][branch_row];
        let i_unit = self.units[1][inj];
        let one = Complex64::new(1.0, 0.0);

        let mut work = self.work()?;
        let mut points = Vec::new();
        for freq in frequencies {
            let factored = self.factor_at(&mut work, freq)?;

            // Solve 1: Unit AC voltage injection across probe_source (I_inj = 0).
            work.rhs.fill(0.0);
            work.rhs[2 * branch_row - 2] = sign / v_unit;
            let (sol_v, _) = self.solve_rhs(&mut work, &factored)?;
            let vx_v = sol_v[inj];
            let ip_v = sol_v[branch_row] * sign;

            // Solve 2: Unit AC current injection into the non-ground probe terminal (V_inj = 0).
            work.rhs.fill(0.0);
            work.rhs[2 * inj - 2] = 1.0 / i_unit;
            let (sol_i, _) = self.solve_rhs(&mut work, &factored)?;
            let vx_i = sol_i[inj];
            let ip_i = sol_i[branch_row] * sign;

            let mut t_val = match spec.method {
                LoopInjectionMethod::Tian => {
                    // Tian (2001) Eq. (17): exact bilateral loop gain, polarity-invariant.
                    let det = ip_i * vx_v - vx_i * ip_v;
                    let num = vx_v + ip_i - det * 2.0;
                    let den = det * 2.0 - vx_v - ip_i + one;
                    if den.norm() == 0.0 {
                        Complex64::new(f64::INFINITY, 0.0)
                    } else {
                        num / den
                    }
                }
                LoopInjectionMethod::Middlebrook => {
                    // Middlebrook (1975): algebraically exact singularity-free identity for
                    // (T_v T_i - 1) / (T_v + T_i + 2) using V_x - V_y = 1:
                    //   T = (I_p - V_x) / (1 - I_p + V_x).
                    let num = ip_i - vx_v;
                    let den = one - ip_i + vx_v;
                    if den.norm() == 0.0 {
                        Complex64::new(f64::INFINITY, 0.0)
                    } else {
                        num / den
                    }
                }
            };

            let mut infinite_phase: Option<f64> = None;
            if let Some(td) = spec.transport_delay {
                let td_s = td.into_base();
                if td_s > 0.0 && !(t_val.re.is_nan() || t_val.im.is_nan()) {
                    let phase = -TAU * freq.into_base() * td_s;
                    if t_val.re.is_infinite() || t_val.im.is_infinite() || !t_val.norm().is_finite()
                    {
                        let rotated = wrap_pi(t_val.arg() + phase);
                        if !rotated.is_finite() {
                            t_val = Complex64::new(f64::NAN, f64::NAN);
                        } else {
                            infinite_phase = Some(rotated);
                            let (s, c) = rotated.sin_cos();
                            t_val = if c.abs() < 1e-15 {
                                Complex64::new(0.0, f64::INFINITY.copysign(s))
                            } else if s.abs() < 1e-15 {
                                Complex64::new(f64::INFINITY.copysign(c), 0.0)
                            } else {
                                Complex64::new(f64::INFINITY.copysign(c), f64::INFINITY.copysign(s))
                            };
                        }
                    } else {
                        t_val *= Complex64::from_polar(1.0, phase);
                    }
                }
            }
            let mut point = LoopGainPoint::from_complex(freq, t_val);
            if let Some(rotated) = infinite_phase {
                point.phase_deg = rotated.to_degrees();
            }
            points.push(point);
        }

        Ok(points)
    }
}

fn wrap_pi(angle: f64) -> f64 {
    if !angle.is_finite() {
        return f64::NAN;
    }
    if angle > -PI && angle <= PI {
        return angle;
    }
    if angle <= -PI {
        let shifted = angle + TAU;
        if shifted > -PI && shifted <= PI {
            return shifted;
        }
    } else {
        let shifted = angle - TAU;
        if shifted > -PI && shifted <= PI {
            return shifted;
        }
    }
    let wrapped = (angle + PI).rem_euclid(TAU) - PI;
    if wrapped <= -PI {
        PI
    } else if wrapped > PI {
        wrapped - TAU
    } else {
        wrapped
    }
}

fn cmp_min_nan_worst(a: f64, b: f64) -> std::cmp::Ordering {
    match (a.is_nan(), b.is_nan()) {
        (true, true) => std::cmp::Ordering::Equal,
        (true, false) => std::cmp::Ordering::Less,
        (false, true) => std::cmp::Ordering::Greater,
        (false, false) => a.total_cmp(&b),
    }
}

fn point_arg_rad(p: &LoopGainPoint) -> f64 {
    if p.loop_gain.re.is_nan() || p.loop_gain.im.is_nan() {
        f64::NAN
    } else if p.loop_gain.re.is_infinite()
        || p.loop_gain.im.is_infinite()
        || !p.loop_gain.norm().is_finite()
    {
        p.phase_deg.to_radians()
    } else {
        p.loop_gain.arg()
    }
}

/// Compute classical and robust stability margins from a frequency-ordered slice of
/// [`LoopGainPoint`]s.
///
/// - Gain crossings (`|T| = 1`, `0 dB`) are interpolated in `(ln f, ln |T|)` with unwrapped
///   phase so multi-pole unstable loops report negative phase margin rather than wrapping to
///   `+360 deg + PM`.
/// - Delay margin is computed across **all** gain crossings as `min_k (PM_k / (2 pi f_{c,k}))`.
/// - Phase crossings detect signed `Im(T)` zero-crossings with `Re(T) < 0` and compute gain
///   margin via `AmplitudeLevel::from_ratio(1.0, |T|)`.
#[must_use]
pub fn compute_stability_margins(points: &[LoopGainPoint]) -> StabilityMargins {
    if points.is_empty() {
        return compute_stability_margins_with_unwrapped_phase(points, &[]);
    }

    // Unwrap phase along the sweep starting from the lowest frequency.
    // For negative-feedback loops, an initial principal angle in (pi/2, pi] (second quadrant,
    // e.g. double integrator past -180 deg or T = -1 at +180 deg) represents lag in (-3*pi/2, -pi]
    // rather than > +90 deg phase lead.
    let mut unwrapped_rad = Vec::with_capacity(points.len());
    let mut prev_arg = point_arg_rad(&points[0]);
    let mut acc_arg = if prev_arg > FRAC_PI_2 {
        prev_arg - TAU
    } else {
        prev_arg
    };
    unwrapped_rad.push(acc_arg);
    for p in &points[1..] {
        let arg = point_arg_rad(p);
        let delta = wrap_pi(arg - prev_arg);
        acc_arg += delta;
        unwrapped_rad.push(acc_arg);
        prev_arg = arg;
    }

    compute_stability_margins_with_unwrapped_phase(points, &unwrapped_rad)
}

/// Compute stability margins using caller-supplied exact unwrapped phase `unwrapped_rad`
/// (in radians, same length as `points`) so Q2-initial tabulated plants combined with an
/// integrator and extreme high-Q / large-delay analytic plants never alias by `±360 deg`.
#[must_use]
pub(crate) fn compute_stability_margins_with_unwrapped_phase(
    points: &[LoopGainPoint],
    unwrapped_rad: &[f64],
) -> StabilityMargins {
    debug_assert_eq!(points.len(), unwrapped_rad.len());
    if points.is_empty() || points.len() != unwrapped_rad.len() {
        return StabilityMargins {
            dc_loop_gain: None,
            crossover_frequency: None,
            phase_margin_deg: None,
            phase_crossover_frequency: None,
            gain_margin: None,
            delay_margin: None,
            peak_sensitivity: 0.0,
            peak_sensitivity_frequency: None,
            peak_complementary_sensitivity: 0.0,
            peak_complementary_sensitivity_frequency: None,
            gain_crossings: Vec::new(),
            phase_crossings: Vec::new(),
        };
    }

    let dc_loop_gain = Some(points[0].magnitude);

    // Track M_s and M_t peaks across the sweep (propagating NaN so corrupted sweeps fail closed).
    let mut peak_sensitivity = 0.0_f64;
    let mut peak_sensitivity_frequency = None;
    let mut peak_complementary_sensitivity = 0.0_f64;
    let mut peak_complementary_sensitivity_frequency = None;
    for p in points {
        if p.sensitivity_mag.is_nan() {
            if !peak_sensitivity.is_nan() {
                peak_sensitivity = f64::NAN;
                peak_sensitivity_frequency = Some(p.frequency);
            }
        } else if !peak_sensitivity.is_nan() && p.sensitivity_mag > peak_sensitivity {
            peak_sensitivity = p.sensitivity_mag;
            peak_sensitivity_frequency = Some(p.frequency);
        }
        if p.complementary_sensitivity_mag.is_nan() {
            if !peak_complementary_sensitivity.is_nan() {
                peak_complementary_sensitivity = f64::NAN;
                peak_complementary_sensitivity_frequency = Some(p.frequency);
            }
        } else if !peak_complementary_sensitivity.is_nan()
            && p.complementary_sensitivity_mag > peak_complementary_sensitivity
        {
            peak_complementary_sensitivity = p.complementary_sensitivity_mag;
            peak_complementary_sensitivity_frequency = Some(p.frequency);
        }
    }

    let mut gain_crossings = Vec::new();
    let mut phase_crossings = Vec::new();

    let is_exact_unit_gain = |p: LoopGainPoint| -> bool {
        let f = p.frequency.into_base();
        let m = p.loop_gain.norm();
        f.is_finite() && f > 0.0 && m.is_finite() && m == 1.0
    };
    let push_exact_gain = |p: LoopGainPoint, phi: f64, out: &mut Vec<(Frequency, f64)>| -> bool {
        if is_exact_unit_gain(p) {
            out.push((p.frequency, (PI + phi).to_degrees()));
            true
        } else {
            false
        }
    };
    let is_exact_neg_real = |p: LoopGainPoint| -> bool {
        let f = p.frequency.into_base();
        f.is_finite()
            && f > 0.0
            && p.loop_gain.im == 0.0
            && p.loop_gain.re.is_finite()
            && p.loop_gain.re < 0.0
    };
    let is_near_neg_real = |p: LoopGainPoint| -> bool {
        let f = p.frequency.into_base();
        f.is_finite()
            && f > 0.0
            && p.loop_gain.re.is_finite()
            && p.loop_gain.re < 0.0
            && p.loop_gain.im.is_finite()
            && p.loop_gain.im != 0.0
            && p.loop_gain.im.abs() <= p.loop_gain.re.abs() * 1e-12
    };
    let push_exact_phase = |p: LoopGainPoint, out: &mut Vec<(Frequency, AmplitudeLevel)>| -> bool {
        if is_exact_neg_real(p) {
            let mag = -p.loop_gain.re;
            let gm = AmplitudeLevel::from_ratio(
                Dimensionless::from_base(1.0),
                Dimensionless::from_base(mag),
            )
            .unwrap_or_else(|| AmplitudeLevel::from_unit::<Neper>(f64::INFINITY));
            out.push((p.frequency, gm));
            true
        } else {
            false
        }
    };
    // Largest |k| for which k - 1, k, k + 1, and 2*(k ± 1) + 1 are all exact IEEE 754 f64 integers.
    const MAX_EXACT_ODD_K: f64 = ((1u64 << 52) - 2) as f64;
    let exact_odd_pi_index = |phi: f64| -> Option<f64> {
        let k = ((phi / PI - 1.0) * 0.5).round();
        if k.is_finite() && k.abs() <= MAX_EXACT_ODD_K {
            let target = (2.0 * k + 1.0) * PI;
            if (phi - target).abs() < FRAC_PI_2 {
                return Some(k);
            }
        }
        None
    };
    let near_odd_pi_index = |phi: f64| -> Option<(f64, f64)> {
        let k = exact_odd_pi_index(phi)?;
        let target = (2.0 * k + 1.0) * PI;
        if (phi - target).abs() <= 1e-12 * (1.0 + target.abs()) {
            Some((k, target))
        } else {
            None
        }
    };

    // Check exact boundary crossing at the lowest swept point (points[0]).
    let mut prev_exact_gain_emitted =
        push_exact_gain(points[0], unwrapped_rad[0], &mut gain_crossings);
    let mut prev_exact_phase_emitted = push_exact_phase(points[0], &mut phase_crossings);
    let mut prev_emitted_odd_k = if prev_exact_phase_emitted {
        exact_odd_pi_index(unwrapped_rad[0])
    } else {
        None
    };

    for i in 0..points.len().saturating_sub(1) {
        let p0 = points[i];
        let p1 = points[i + 1];
        let f0 = p0.frequency.into_base();
        let f1 = p1.frequency.into_base();
        if !(f0.is_finite() && f1.is_finite() && f0 > 0.0 && f1 > f0) {
            if f1 != f0 {
                prev_exact_gain_emitted =
                    push_exact_gain(p1, unwrapped_rad[i + 1], &mut gain_crossings);
                prev_exact_phase_emitted = push_exact_phase(p1, &mut phase_crossings);
            } else {
                if !prev_exact_gain_emitted {
                    prev_exact_gain_emitted =
                        push_exact_gain(p1, unwrapped_rad[i + 1], &mut gain_crossings);
                } else {
                    prev_exact_gain_emitted = is_exact_unit_gain(p1);
                }
                if !prev_exact_phase_emitted {
                    prev_exact_phase_emitted = push_exact_phase(p1, &mut phase_crossings);
                } else {
                    prev_exact_phase_emitted = is_exact_neg_real(p1);
                }
            }
            prev_emitted_odd_k = if prev_exact_phase_emitted {
                exact_odd_pi_index(unwrapped_rad[i + 1])
            } else {
                None
            };
            continue;
        }
        let interp_freq = |frac: f64| -> Frequency {
            if frac <= 0.0 {
                return p0.frequency;
            }
            if frac >= 1.0 {
                return p1.frequency;
            }
            let ln_f = f0.ln() + frac * (f1.ln() - f0.ln());
            Frequency::from_base(ln_f.exp().clamp(f0, f1))
        };

        // 1. Gain crossing: |T(f)| crosses 1.0 (0 dB).
        let m0 = p0.loop_gain.norm();
        let m1 = p1.loop_gain.norm();
        if m0.is_finite() && m1.is_finite() && m0 > 0.0 && m1 > 0.0 {
            let l0 = m0.ln();
            let l1 = m1.ln();
            let crosses = (l0 > 0.0 && l1 <= 0.0) || (l0 < 0.0 && l1 >= 0.0);
            if crosses && (l1 - l0).abs() > 0.0 {
                let frac = (-l0 / (l1 - l0)).clamp(0.0, 1.0);
                let f_c = interp_freq(frac);
                let phi_c = unwrapped_rad[i] + frac * (unwrapped_rad[i + 1] - unwrapped_rad[i]);
                let pm_deg = (PI + phi_c).to_degrees();
                gain_crossings.push((f_c, pm_deg));
            }
        } else if m0 == 0.0 && m1.is_finite() && m1 >= 1.0 {
            let frac = (1.0 / m1).clamp(0.0, 1.0);
            let f_c = interp_freq(frac);
            let phi_c = unwrapped_rad[i] + frac * (unwrapped_rad[i + 1] - unwrapped_rad[i]);
            gain_crossings.push((f_c, (PI + phi_c).to_degrees()));
        } else if m0.is_finite() && m0 > 1.0 && m1 == 0.0 {
            let frac = ((m0 - 1.0) / m0).clamp(0.0, 1.0);
            let f_c = interp_freq(frac);
            let phi_c = unwrapped_rad[i] + frac * (unwrapped_rad[i + 1] - unwrapped_rad[i]);
            gain_crossings.push((f_c, (PI + phi_c).to_degrees()));
        } else {
            push_exact_gain(p1, unwrapped_rad[i + 1], &mut gain_crossings);
        }
        prev_exact_gain_emitted = is_exact_unit_gain(p1);

        // 2. Phase crossing: odd-multiple-of-pi unwrapped-phase crossing with log-magnitude
        //    interpolation whenever `unwrapped_rad` is finite; Cartesian chord fallback only for
        //    non-finite unwrapped phase.
        let phi0 = unwrapped_rad[i];
        let phi1 = unwrapped_rad[i + 1];
        let im0 = p0.loop_gain.im;
        let im1 = p1.loop_gain.im;
        let re0 = p0.loop_gain.re;
        let re1 = p1.loop_gain.re;
        let p0_exact = is_exact_neg_real(p0);
        let p1_exact = is_exact_neg_real(p1);
        if phi0.is_finite() && phi1.is_finite() {
            let dphi = phi1 - phi0;
            if dphi.is_finite() && dphi.abs() > 0.0 && m0.is_finite() && m1.is_finite() {
                let (mut k_lo, mut k_hi) = if dphi < 0.0 {
                    // Crossings in [phi1, phi0): odd multiples (2k + 1) * pi.
                    (
                        ((phi1 / PI - 1.0) * 0.5).ceil(),
                        ((phi0 / PI - 1.0) * 0.5).ceil() - 1.0,
                    )
                } else {
                    // Crossings in (phi0, phi1]: odd multiples (2k + 1) * pi.
                    (
                        ((phi0 / PI - 1.0) * 0.5).floor() + 1.0,
                        ((phi1 / PI - 1.0) * 0.5).floor(),
                    )
                };
                if p0_exact
                    && prev_exact_phase_emitted
                    && let Some(k0) = exact_odd_pi_index(phi0)
                {
                    if dphi < 0.0 {
                        k_hi = k_hi.min(k0 - 1.0);
                    } else {
                        k_lo = k_lo.max(k0 + 1.0);
                    }
                } else if is_near_neg_real(p0)
                    && let Some((k0, target0)) = near_odd_pi_index(phi0)
                {
                    if prev_emitted_odd_k == Some(k0) {
                        if dphi < 0.0 {
                            k_hi = k_hi.min(k0 - 1.0);
                        } else {
                            k_lo = k_lo.max(k0 + 1.0);
                        }
                    } else if im0 < 0.0 && dphi < 0.0 && phi0 <= target0 && phi1 < target0 {
                        k_hi = k_hi.max(k0);
                    } else if im0 > 0.0 && dphi > 0.0 && phi0 >= target0 && phi1 > target0 {
                        k_lo = k_lo.min(k0);
                    }
                }
                let mut k1_excluded = false;
                if p1_exact && let Some(k1) = exact_odd_pi_index(phi1) {
                    if dphi < 0.0 {
                        k_lo = k_lo.max(k1 + 1.0);
                    } else {
                        k_hi = k_hi.min(k1 - 1.0);
                    }
                    k1_excluded = true;
                }
                let push_crossing = |k: f64, out: &mut Vec<(Frequency, AmplitudeLevel)>| {
                    let target = (2.0 * k + 1.0) * PI;
                    let frac = ((target - phi0) / dphi).clamp(0.0, 1.0);
                    let mag = if m0 > 0.0 && m1 > 0.0 {
                        (m0.ln() + frac * (m1.ln() - m0.ln())).exp()
                    } else {
                        m0 + frac * (m1 - m0)
                    };
                    let gm = AmplitudeLevel::from_ratio(
                        Dimensionless::from_base(1.0),
                        Dimensionless::from_base(mag),
                    )
                    .unwrap_or_else(|| AmplitudeLevel::from_unit::<Neper>(f64::INFINITY));
                    out.push((interp_freq(frac), gm));
                };
                let emitted_interior = k_lo.is_finite() && k_hi.is_finite() && k_lo <= k_hi;
                if emitted_interior {
                    let span = k_hi - k_lo;
                    if span <= 64.0 {
                        let steps = span as u64;
                        if dphi < 0.0 {
                            for step in (0..=steps).rev() {
                                push_crossing(k_lo + step as f64, &mut phase_crossings);
                            }
                        } else {
                            for step in 0..=steps {
                                push_crossing(k_lo + step as f64, &mut phase_crossings);
                            }
                        }
                    } else if dphi < 0.0 {
                        push_crossing(k_hi, &mut phase_crossings);
                        push_crossing(k_lo, &mut phase_crossings);
                    } else {
                        push_crossing(k_lo, &mut phase_crossings);
                        push_crossing(k_hi, &mut phase_crossings);
                    }
                }
                prev_exact_phase_emitted = if p1_exact {
                    if k1_excluded || !emitted_interior {
                        push_exact_phase(p1, &mut phase_crossings)
                    } else {
                        true
                    }
                } else {
                    false
                };
                prev_emitted_odd_k = if prev_exact_phase_emitted {
                    exact_odd_pi_index(phi1)
                } else if emitted_interior
                    && is_near_neg_real(p1)
                    && let Some((k1, _)) = near_odd_pi_index(phi1)
                    && k1 >= k_lo
                    && k1 <= k_hi
                {
                    Some(k1)
                } else {
                    None
                };
            } else {
                prev_exact_phase_emitted = push_exact_phase(p1, &mut phase_crossings);
                prev_emitted_odd_k = if prev_exact_phase_emitted {
                    exact_odd_pi_index(phi1)
                } else if dphi == 0.0 && is_near_neg_real(p1) {
                    prev_emitted_odd_k
                } else {
                    None
                };
            }
        } else if im0.is_finite() && im1.is_finite() && re0.is_finite() && re1.is_finite() {
            if p1_exact {
                prev_exact_phase_emitted = push_exact_phase(p1, &mut phase_crossings);
                prev_emitted_odd_k = if prev_exact_phase_emitted {
                    exact_odd_pi_index(phi1)
                } else {
                    None
                };
            } else {
                let crosses_im = (im0 > 0.0 && im1 < 0.0) || (im0 < 0.0 && im1 > 0.0);
                if crosses_im && (im0 - im1).abs() > 0.0 {
                    let frac = (im0 / (im0 - im1)).clamp(0.0, 1.0);
                    let re_c = re0 + frac * (re1 - re0);
                    if re_c < 0.0 {
                        let mag = -re_c;
                        let gm = AmplitudeLevel::from_ratio(
                            Dimensionless::from_base(1.0),
                            Dimensionless::from_base(mag),
                        )
                        .unwrap_or_else(|| AmplitudeLevel::from_unit::<Neper>(f64::INFINITY));
                        phase_crossings.push((interp_freq(frac), gm));
                    }
                }
                prev_exact_phase_emitted = false;
                prev_emitted_odd_k = None;
            }
        } else {
            prev_exact_phase_emitted = push_exact_phase(p1, &mut phase_crossings);
            prev_emitted_odd_k = if prev_exact_phase_emitted {
                exact_odd_pi_index(phi1)
            } else {
                None
            };
        }
    }

    let worst_gain = gain_crossings
        .iter()
        .copied()
        .min_by(|a, b| cmp_min_nan_worst(a.1, b.1));
    let crossover_frequency = worst_gain.map(|(f, _)| f);
    let phase_margin_deg = worst_gain.map(|(_, pm)| pm);

    let delay_margin = gain_crossings
        .iter()
        .map(|&(f_c, pm_deg)| pm_deg.to_radians() / (TAU * f_c.into_base()))
        .min_by(|&a, &b| cmp_min_nan_worst(a, b))
        .map(Time::from_base);

    let worst_phase = phase_crossings
        .iter()
        .copied()
        .min_by(|a, b| cmp_min_nan_worst(amplitude_db(a.1), amplitude_db(b.1)));
    let phase_crossover_frequency = worst_phase.map(|(f, _)| f);
    let gain_margin = worst_phase.map(|(_, gm)| gm);

    StabilityMargins {
        dc_loop_gain,
        crossover_frequency,
        phase_margin_deg,
        phase_crossover_frequency,
        gain_margin,
        delay_margin,
        peak_sensitivity,
        peak_sensitivity_frequency,
        peak_complementary_sensitivity,
        peak_complementary_sensitivity_frequency,
        gain_crossings,
        phase_crossings,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wrap_pi_preserves_in_range_bit_exact_and_wraps_boundaries() {
        for &a in &[
            0.0_f64,
            1e-16,
            -1e-16,
            1e-300,
            -1e-300,
            1.1_f64.to_radians(),
            (-179.0_f64).to_radians(),
            PI,
            (-PI).next_up(),
        ] {
            assert_eq!(wrap_pi(a), a, "in-range angle {a:?} must stay bit-exact");
        }
        assert_eq!(wrap_pi(-PI), PI);
        assert_eq!(
            wrap_pi(PI - (-179.0_f64).to_radians()),
            (PI - (-179.0_f64).to_radians()) - TAU
        );
        let below_neg_pi = (-PI).next_down();
        assert!(wrap_pi(below_neg_pi) > -PI && wrap_pi(below_neg_pi) <= PI);
        let above_pos_pi = PI.next_up();
        assert!(wrap_pi(above_pos_pi) > -PI && wrap_pi(above_pos_pi) <= PI);
        for &big in &[-3.0 * PI, 3.0 * PI, -1e12, 1e12, f64::MAX, -f64::MAX] {
            let w = wrap_pi(big);
            assert!(w.is_finite() && w > -PI && w <= PI, "big={big:?} -> {w:?}");
        }
        assert!(wrap_pi(f64::NAN).is_nan());
        assert!(wrap_pi(f64::INFINITY).is_nan());
        assert!(wrap_pi(f64::NEG_INFINITY).is_nan());
    }

    #[test]
    fn unwrapped_phase_exact_neg_real_deduplicates_ulp_drift_on_turnaround_and_continue() {
        let f = |hz: f64| Frequency::from_base(hz);
        let p0 = LoopGainPoint::from_complex(
            f(10.0),
            Complex64::from_polar(2.0, (-100.0_f64).to_radians()),
        );
        let p1 = LoopGainPoint::from_complex(f(100.0), Complex64::new(-4.0, 0.0));
        let p2_turn = LoopGainPoint::from_complex(
            f(1000.0),
            Complex64::from_polar(2.0, (-530.0_f64).to_radians()),
        );
        let p2_cont = LoopGainPoint::from_complex(
            f(1000.0),
            Complex64::from_polar(2.0, (-550.0_f64).to_radians()),
        );

        let phi0 = (-100.0_f64).to_radians();
        let target_540 = -3.0 * PI;
        let phi_turn = (-530.0_f64).to_radians();
        let phi_cont = (-550.0_f64).to_radians();

        for phi1 in [
            target_540.next_down().next_down(),
            target_540.next_down(),
            target_540,
            target_540.next_up(),
            target_540.next_up().next_up(),
        ] {
            // Endpoint at -540 deg crossing both -180 deg (interior) and -540 deg (p1 exact).
            let m_end = compute_stability_margins_with_unwrapped_phase(&[p0, p1], &[phi0, phi1]);
            assert_eq!(
                m_end.phase_crossings.len(),
                2,
                "phi1={phi1:?}: expected [-180, -540], got {:?}",
                m_end.phase_crossings
            );
            assert_eq!(m_end.phase_crossings[1].0, f(100.0));
            assert!(
                (amplitude_db(m_end.phase_crossings[1].1) - (-20.0 * 4.0_f64.log10())).abs()
                    < 1e-12
            );

            // Turnaround at -540 deg: must still emit exactly 2 crossings (never double-emit p1).
            let m_turn = compute_stability_margins_with_unwrapped_phase(
                &[p0, p1, p2_turn],
                &[phi0, phi1, phi_turn],
            );
            assert_eq!(
                m_turn.phase_crossings.len(),
                2,
                "turnaround phi1={phi1:?}: expected 2 crossings, got {:?}",
                m_turn.phase_crossings
            );

            // Continuation past -540 deg: must still emit exactly 2 crossings (never double-emit p1).
            let m_cont = compute_stability_margins_with_unwrapped_phase(
                &[p0, p1, p2_cont],
                &[phi0, phi1, phi_cont],
            );
            assert_eq!(
                m_cont.phase_crossings.len(),
                2,
                "continuation phi1={phi1:?}: expected 2 crossings, got {:?}",
                m_cont.phase_crossings
            );
        }
    }

    #[test]
    fn sub_ulp_near_neg_real_crossings_large_phi_and_duplicate_freq_hardening() {
        let f = |hz: f64| Frequency::from_base(hz);
        let expected_gm_2 = -20.0 * 2.0_f64.log10();

        // 1. Unambiguous Q3 -> Q2 crossing starting at p0 = from_polar(2.0, -PI) (im = -2.45e-16 < 0,
        //    yet arg(p0) == -PI exact, e.g. pure transport delay at f = 1 / (2 * Td)).
        let p0_q3 = LoopGainPoint::from_complex(f(1000.0), Complex64::from_polar(2.0, -PI));
        let p1_q2 = LoopGainPoint::from_complex(
            f(1100.0),
            Complex64::from_polar(2.0, (-190.0_f64).to_radians()),
        );
        assert!(p0_q3.loop_gain.im < 0.0 && p1_q2.loop_gain.im > 0.0);
        let m_q3_q2 = compute_stability_margins(&[p0_q3, p1_q2]);
        assert_eq!(
            m_q3_q2.phase_crossings.len(),
            1,
            "Q3 (arg=-PI) -> Q2 must detect 1 crossing: {:?}",
            m_q3_q2.phase_crossings
        );
        assert_eq!(m_q3_q2.phase_crossings[0].0, f(1000.0));
        assert!((amplitude_db(m_q3_q2.phase_crossings[0].1) - expected_gm_2).abs() < 1e-12);

        // Staying in Q3 (p0_q3 -> -170 deg) must NOT emit a false crossing.
        let p1_q3 = LoopGainPoint::from_complex(
            f(1100.0),
            Complex64::from_polar(2.0, (-170.0_f64).to_radians()),
        );
        let m_q3_q3 = compute_stability_margins(&[p0_q3, p1_q3]);
        assert!(
            m_q3_q3.phase_crossings.is_empty(),
            "Q3 (arg=-PI) -> Q3 must not emit a crossing: {:?}",
            m_q3_q3.phase_crossings
        );

        // 2. Symmetric Q2 -> Q3 crossing starting at p0 = from_polar(2.0, +PI) (im = +2.45e-16 > 0,
        //    yet arg(p0) == +PI exact).
        let p0_q2 = LoopGainPoint::from_complex(f(10.0), Complex64::from_polar(2.0, PI));
        let p1_q3_from_q2 = LoopGainPoint::from_complex(
            f(100.0),
            Complex64::from_polar(2.0, (190.0_f64).to_radians()),
        );
        assert!(p0_q2.loop_gain.im > 0.0 && p1_q3_from_q2.loop_gain.im < 0.0);
        let m_q2_q3 = compute_stability_margins(&[p0_q2, p1_q3_from_q2]);
        assert_eq!(
            m_q2_q3.phase_crossings.len(),
            1,
            "Q2 (arg=+PI) -> Q3 must detect 1 crossing: {:?}",
            m_q2_q3.phase_crossings
        );
        assert_eq!(m_q2_q3.phase_crossings[0].0, f(10.0));
        assert!((amplitude_db(m_q2_q3.phase_crossings[0].1) - expected_gm_2).abs() < 1e-12);

        // Staying in Q2 (p0_q2 -> -190 deg) must NOT emit a false crossing.
        let m_q2_q2 = compute_stability_margins(&[p0_q2, p1_q2]);
        assert!(
            m_q2_q2.phase_crossings.is_empty(),
            "Q2 (arg=+PI) -> Q2 must not emit a crossing: {:?}",
            m_q2_q2.phase_crossings
        );

        // 3. Turnaround at sub-ULP Q3 point from_polar(2.0, -PI) with -1..-5 ULP drift at -3*PI
        //    must never double-emit, while a genuine Q3 -> Q2 (-541 deg) -> Q3 turnaround emits 2.
        let p_a = LoopGainPoint::from_complex(
            f(10.0),
            Complex64::from_polar(2.0, (-530.0_f64).to_radians()),
        );
        let p_b = LoopGainPoint::from_complex(f(100.0), Complex64::from_polar(2.0, -PI));
        let p_c = LoopGainPoint::from_complex(
            f(1000.0),
            Complex64::from_polar(2.0, (-530.0_f64).to_radians()),
        );
        let phi_a = (-530.0_f64).to_radians();
        let mut phi_b = -3.0 * PI;
        for ulp in 1..=5 {
            phi_b = phi_b.next_down();
            let m = compute_stability_margins_with_unwrapped_phase(
                &[p_a, p_b, p_c],
                &[phi_a, phi_b, phi_a],
            );
            assert_eq!(
                m.phase_crossings.len(),
                1,
                "Q3 sub-ULP turnaround -{ulp} ULP must not double-emit: {:?}",
                m.phase_crossings
            );
        }
        let p_b_real_q2 = LoopGainPoint::from_complex(
            f(100.0),
            Complex64::from_polar(2.0, (-541.0_f64).to_radians()),
        );
        let m_real_turn = compute_stability_margins_with_unwrapped_phase(
            &[p_a, p_b_real_q2, p_c],
            &[phi_a, (-541.0_f64).to_radians(), phi_a],
        );
        assert_eq!(
            m_real_turn.phase_crossings.len(),
            2,
            "genuine Q3 -> Q2 (-541 deg) -> Q3 turnaround must emit 2 crossings: {:?}",
            m_real_turn.phase_crossings
        );

        // 4. Astronomical |phi| >= 2^52 * TAU where 2*k+1 loses f64 integer precision must not
        //    double-emit p1 alongside the span > 64 representative endpoint.
        let p_start = LoopGainPoint::from_complex(f(10.0), Complex64::new(2.0, 0.0));
        let p_exact = LoopGainPoint::from_complex(f(100.0), Complex64::new(-4.0, 0.0));
        let m_huge =
            compute_stability_margins_with_unwrapped_phase(&[p_start, p_exact], &[0.0, -1e17]);
        assert_eq!(
            m_huge.phase_crossings.len(),
            2,
            "huge |phi| = 1e17 must emit 2 representative crossings without duplicating p1: {:?}",
            m_huge.phase_crossings
        );

        // 5. Duplicate frequency f1 == f0: non-neg -> exact neg -> Q2 must emit 1 crossing,
        //    while identical exact neg duplicate must not double-emit.
        let p_pos = LoopGainPoint::from_complex(f(100.0), Complex64::new(2.0, 0.0));
        let p_neg = LoopGainPoint::from_complex(f(100.0), Complex64::new(-2.0, 0.0));
        let p_after = LoopGainPoint::from_complex(
            f(200.0),
            Complex64::from_polar(2.0, (-190.0_f64).to_radians()),
        );
        let m_dup_diff = compute_stability_margins(&[p_pos, p_neg, p_after]);
        assert_eq!(
            m_dup_diff.phase_crossings.len(),
            1,
            "duplicate freq non-neg -> exact neg -> Q2 must emit 1 crossing: {:?}",
            m_dup_diff.phase_crossings
        );
        let m_dup_same = compute_stability_margins(&[p_neg, p_neg, p_after]);
        assert_eq!(
            m_dup_same.phase_crossings.len(),
            1,
            "identical duplicate exact neg must not double-emit: {:?}",
            m_dup_same.phase_crossings
        );

        // 6. Mixed finite / NaN unwrapped_rad transitions with exact negative-real p1.
        let p_m0 = LoopGainPoint::from_complex(
            f(10.0),
            Complex64::from_polar(2.0, (-170.0_f64).to_radians()),
        );
        let p_m2_turn = LoopGainPoint::from_complex(
            f(1000.0),
            Complex64::from_polar(2.0, (-170.0_f64).to_radians()),
        );
        let p_m2_cont = LoopGainPoint::from_complex(
            f(1000.0),
            Complex64::from_polar(2.0, (-190.0_f64).to_radians()),
        );
        let m_nan_in = compute_stability_margins_with_unwrapped_phase(
            &[p_m0, p_neg, p_m2_turn],
            &[f64::NAN, (-PI).next_down(), (-170.0_f64).to_radians()],
        );
        assert_eq!(m_nan_in.phase_crossings.len(), 1);
        let m_nan_mid = compute_stability_margins_with_unwrapped_phase(
            &[p_m0, p_neg, p_m2_cont],
            &[
                (-170.0_f64).to_radians(),
                f64::NAN,
                (-190.0_f64).to_radians(),
            ],
        );
        assert_eq!(m_nan_mid.phase_crossings.len(), 1);
        let m_nan_out = compute_stability_margins_with_unwrapped_phase(
            &[p_m0, p_neg, p_m2_cont],
            &[(-170.0_f64).to_radians(), -PI, f64::NAN],
        );
        assert_eq!(m_nan_out.phase_crossings.len(), 1);
    }
}
