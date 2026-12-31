//! Statistical NRZ eye-diagram and BER vertical-bathtub channel analyzer.
//!
//! Computes Peak Distortion Analysis (worst-case ISI), the distribution of the pre/post ISI
//! cursors for random bits with Gaussian noise, statistical eye height at a target BER, and
//! horizontal eye width across one UI.
use crate::{
    Complex64, Dimensionless, ElectricPotential, ElectricalImpedance, Frequency, Time,
    interconnect::Line, vector_fit::RationalModel,
};
use eunomia::FloatElement;
use std::error::Error;
use std::f64::consts::FRAC_1_SQRT_2;
use std::fmt;

/// Specification for statistical eye-diagram and BER evaluation.
#[derive(Clone, Copy, Debug)]
pub struct EyeSpec {
    /// Signaling bit rate in Hz (`UI = 1 / bit_rate`).
    pub bit_rate: Frequency,
    /// Peak-to-peak launch voltage swing (`±0.5 * swing`).
    pub swing: ElectricPotential,
    /// Input- or output-referred RMS additive Gaussian noise voltage.
    pub rms_noise: ElectricPotential,
    /// Target bit error rate (e.g. `1e-12`).
    pub target_ber: Dimensionless,
    /// Time samples per unit interval (`>= 4`).
    pub samples_per_ui: usize,
    /// Number of pre-cursor ISI taps.
    pub pre_cursors: usize,
    /// Number of post-cursor ISI taps.
    pub post_cursors: usize,
}

/// Eye-diagram opening and vertical BER bathtub metrics.
#[derive(Clone, Debug, PartialEq)]
pub struct EyeMetrics {
    /// Peak single-bit pulse response voltage (`swing * h_0`).
    pub main_cursor: ElectricPotential,
    /// Worst-case Peak Distortion Analysis eye height (`max(0, swing * (h_0 - Σ|h_k|))`).
    pub worst_case_height: ElectricPotential,
    /// Distance of the contours at which a sent one, or a sent zero, is misread with the
    /// probability `target_ber`. Threshold errors of both together give half that rate each.
    pub statistical_height: ElectricPotential,
    /// Bound of the interference of the bits beyond the cursors of the [`EyeSpec`], which the
    /// heights and the width leave out. For a pulse response that is given, it has only the
    /// samples of this.
    pub omitted_interference: ElectricPotential,
    /// Time around the peak in which the contours do not meet, at most one bit.
    pub eye_width: Time,
    /// Sampled vertical bathtub curve `(threshold_voltage, ber)` across the eye opening.
    pub vertical_bathtub: Vec<(ElectricPotential, Dimensionless)>,
}

/// Error returned by the eye-diagram analyzer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EyeError {
    /// Invalid [`EyeSpec`] parameter or sampling interval.
    InvalidSpec,
    /// Empty or insufficient pulse response buffer.
    InsufficientSamples,
    /// The response of the channel to a bit is too long, or has too many reflections, to compute.
    TooLong,
    /// The pulse response has a sample that is not finite.
    NonFinitePulse,
    /// The response of the channel to a bit does not settle or is not finite.
    UnsettledChannel,
}

impl fmt::Display for EyeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidSpec => "invalid eye-diagram analysis specification",
            Self::InsufficientSamples => "insufficient pulse-response samples",
            Self::TooLong => "response of the channel to a bit is too long to compute",
            Self::NonFinitePulse => "pulse response has a sample that is not finite",
            Self::UnsettledChannel => "response of the channel to a bit does not settle",
        })
    }
}

impl Error for EyeError {}

fn validate_spec(spec: &EyeSpec) -> Result<(), EyeError> {
    let br = spec.bit_rate.into_base();
    let sw = spec.swing.into_base();
    let sigma = spec.rms_noise.into_base();
    let ber = spec.target_ber.into_base();
    if !(br.is_finite()
        && br > 0.
        && br.recip().is_finite()
        && (br.recip() / spec.samples_per_ui as f64) > 0.
        && sw.is_finite()
        && sw > 0.
        && sigma.is_finite()
        && sigma >= 0.
        && ber.is_finite()
        && ber > 0.
        && ber < 0.5
        && (4..=LONGEST).contains(&spec.samples_per_ui))
    {
        return Err(EyeError::InvalidSpec);
    }
    Ok(())
}

/// Distribution of the intersymbol interference: positions with their probability and the
/// standard deviation of what was joined there, in ascending order.
struct Interference {
    levels: Vec<[f64; 3]>,
    /// Probability of all levels before each one, and of all.
    below: Vec<f64>,
    /// Exact worst-case interference magnitude (`sum(|taps|)`).
    bound: f64,
    /// Largest merged-bin standard deviation across all levels.
    max_std: f64,
}

impl Interference {
    /// Every tap adds or takes its value with even odds.
    fn new(taps: &[f64], sigma: f64) -> Self {
        // Small ones first, while there are few levels.
        let mut taps = taps.to_vec();
        taps.sort_by(f64::total_cmp);
        let bound: f64 = taps.iter().sum();
        let range: f64 = 2. * bound;
        // Levels this close to each other are joined, which keeps their mean and variance.
        let cell = (sigma / 16.).max(range / 65_536.);
        let mut levels = vec![[0., 1., 0.]];
        for tap in taps {
            let mut next: Vec<[f64; 3]> = Vec::with_capacity(2 * levels.len());
            let shifted = |shift: f64| {
                let half = move |&[x, p, s]: &[f64; 3]| [x + shift, 0.5 * p, s];
                levels.iter().map(half).peekable()
            };
            let (mut low, mut high) = (shifted(-tap), shifted(tap));
            let mut start = f64::NEG_INFINITY;
            loop {
                let first = match (low.peek(), high.peek()) {
                    (Some(a), Some(b)) if a[0] <= b[0] => low.next(),
                    (Some(_), None) => low.next(),
                    _ => high.next(),
                };
                let Some([x, p, std_dev]) = first else { break };
                match next.last_mut() {
                    // Few levels need no joining, unless they are the same.
                    Some(last) if x - start <= if levels.len() > 512 { cell } else { 0. } => {
                        let total = last[1] + p;
                        let gap = x - last[0];
                        // The outermost levels of a thousand bits have no probability left.
                        let share = if total > 0. { p / total } else { 0.5 };
                        let keep = (1. - share).max(0.);
                        last[2] = (keep.sqrt() * last[2])
                            .hypot(share.sqrt() * std_dev)
                            .hypot((share * keep).sqrt() * gap);
                        last[0] += share * gap;
                        last[1] = total;
                    }
                    _ => {
                        start = x;
                        next.push([x, p, std_dev]);
                    }
                }
            }
            levels = next;
        }
        let mut below = Vec::with_capacity(levels.len() + 1);
        let mut sum = 0.;
        let mut max_std = 0_f64;
        below.push(sum);
        for level in &levels {
            sum += level[1];
            max_std = max_std.max(level[2]);
            below.push(sum);
        }
        Self {
            levels,
            below,
            bound,
            max_std,
        }
    }

    /// Probability that `main` with interference and noise lies below `threshold`.
    fn error_rate(&self, main: f64, sigma: f64, threshold: f64) -> f64 {
        let edge_rate = |level: f64| {
            if sigma == 0. {
                if level <= threshold { 1. } else { 0. }
            } else {
                0.5 * FloatElement::erfc(((level - threshold) / sigma) * FRAC_1_SQRT_2)
            }
        };
        let lower = edge_rate(main + self.bound);
        let upper = edge_rate(main - self.bound);
        let before = |x: f64| self.levels.partition_point(|level| main + level[0] <= x);
        let max_sigma = sigma.hypot(self.max_std);
        let raw = if max_sigma == 0. {
            self.below[before(threshold)]
        } else {
            // Beyond this the tail of the noise and merged-bin variance is no number.
            let reach = 40. * max_sigma;
            let [from, to] = [threshold - reach, threshold + reach].map(before);
            let tail = |&[x, p, std_dev]: &[f64; 3]| {
                let deviation = sigma.hypot(std_dev);
                if deviation == 0. {
                    return if main + x <= threshold { p } else { 0. };
                }
                let distance = (main + x - threshold) / deviation;
                p * 0.5 * FloatElement::erfc(distance * FRAC_1_SQRT_2)
            };
            let near: f64 = self.levels[from..to].iter().map(tail).sum();
            self.below[from] + near
        };
        if lower <= upper {
            raw.clamp(lower, upper)
        } else {
            raw.clamp(0., 1.)
        }
    }

    /// Threshold at which the error rate reaches `target`.
    fn contour(&self, main: f64, sigma: f64, target: f64) -> f64 {
        let max_sigma = sigma.hypot(self.max_std);
        let reach = 40. * max_sigma + self.bound;
        let (mut low, mut high) = (main - reach, main + reach);
        if !(low.is_finite() && high.is_finite()) {
            return f64::NAN;
        }
        for _ in 0..80 {
            let middle = 0.5 * low + 0.5 * high;
            if !middle.is_finite() || middle <= low || middle >= high {
                break;
            }
            if self.error_rate(main, sigma, middle) <= target {
                low = middle;
            } else {
                high = middle;
            }
        }
        low
    }
}

/// Evaluate eye opening and vertical BER bathtub from the response `pulse` to a single bit of
/// one volt, sampled each `dt`, with `samples_per_ui` samples per bit.
///
/// The bit is taken where the response is largest. Samples outside `pulse` count as zero.
pub fn analyze_pulse_response(
    pulse: &[f64],
    dt: Time,
    spec: &EyeSpec,
) -> Result<EyeMetrics, EyeError> {
    analyze(pulse, dt.into_base(), spec, |_| 0.)
}

/// Evaluate a pulse response. `beyond` gives the sum of the magnitudes at the sample with this
/// place, which lies after the end, and at the same phase of all later bits.
fn analyze(
    pulse: &[f64],
    dt: f64,
    spec: &EyeSpec,
    beyond: impl Fn(usize) -> f64,
) -> Result<EyeMetrics, EyeError> {
    validate_spec(spec)?;
    let spu = spec.samples_per_ui;
    // The samples of one bit take the time of one bit.
    let bits = dt * spu as f64 * spec.bit_rate.into_base();
    if !(dt > 0. && (bits - 1.).abs() < 1e-6) {
        return Err(EyeError::InvalidSpec);
    }
    if pulse.len() < spu {
        return Err(EyeError::InsufficientSamples);
    }
    if !pulse.iter().all(|value| value.is_finite()) {
        return Err(EyeError::NonFinitePulse);
    }
    // Zeros around the samples, where the eye can close.
    let around = std::iter::repeat_n(0., spu);
    let pulse: Vec<f64> = around
        .clone()
        .chain(pulse.iter().copied())
        .chain(around)
        .collect();
    let sigma = spec.rms_noise.into_base();
    let target = spec.target_ber.into_base();
    let larger = |best: usize, i: usize| {
        if pulse[i].abs() > pulse[best].abs() {
            i
        } else {
            best
        }
    };
    let peak = (0..pulse.len()).fold(0, larger);
    // Half the distance of the levels of a bit, positive for the bit at the peak.
    let half = (0.5 * spec.swing.into_base()).copysign(pulse[peak]);

    // Levels of the bit at `center`, and of its neighbours in and beyond the cursors.
    let cursors = |center: usize| {
        let main = half * pulse[center];
        let (mut taps, mut omitted) = (Vec::new(), 0.);
        let phase = center % spu;
        for (i, value) in pulse.iter().enumerate().skip(phase).step_by(spu) {
            let level = (half * value).abs();
            let limit = if i < center {
                spec.pre_cursors
            } else {
                spec.post_cursors
            };
            if i == center || level == 0. {
                continue;
            }
            if i.abs_diff(center) / spu <= limit {
                taps.push(level);
            } else {
                omitted += level;
            }
        }
        (main, taps, omitted)
    };
    // Distance at which the noise alone gives the target.
    let quantile = Interference::new(&[], sigma).contour(0., sigma, target);
    let margin = |center: usize| {
        let (main, taps, _) = cursors(center);
        Interference::new(&taps, sigma).contour(main, sigma, target)
    };

    let (main, taps, mut omitted) = cursors(peak);
    // The last place of this phase is among the zeros after the end.
    let after = peak + (pulse.len() - 1 - peak) / spu * spu;
    omitted += half.abs() * beyond(after - spu);
    if !(2. * omitted).is_finite() {
        return Err(EyeError::UnsettledChannel);
    }
    let tap_sum: f64 = taps.iter().sum();
    if !(2. * main).is_finite() || !(2. * tap_sum).is_finite() {
        return Err(EyeError::NonFinitePulse);
    }
    let interference = Interference::new(&taps, sigma);
    let opening = interference.contour(main, sigma, target);
    if !opening.is_finite() || !(2. * opening).is_finite() {
        return Err(EyeError::NonFinitePulse);
    }
    let error_rate = |threshold: f64| interference.error_rate(main, sigma, threshold);
    let vertical_bathtub = (0..=32).map(|step| {
        let threshold = main * (f64::from(step) / 16. - 1.);
        // Ones below the threshold and, by symmetry, zeros above it.
        let rate = 0.5 * (error_rate(threshold) + error_rate(-threshold));
        (
            ElectricPotential::from_base(threshold),
            Dimensionless::from_base(rate),
        )
    });

    // Samples from the peak to where the contours meet, at most one bit away.
    let side = |step: isize| {
        for distance in 1..=spu {
            let center = peak.checked_add_signed(step * distance as isize);
            let Some(center) = center.filter(|&center| center < pulse.len()) else {
                return (distance - 1) as f64;
            };
            // The eye is surely open if no bin merging occurred and the noise alone
            // does not close it for the worst bits.
            let (main, taps, _) = cursors(center);
            if taps.len() <= 10 && main - taps.iter().sum::<f64>() + quantile > 0. {
                continue;
            }
            let next = margin(center);
            if next <= 0. {
                let last = margin((center as isize - step) as usize);
                if last <= 0. {
                    return (distance - 1) as f64;
                }
                return (distance - 1) as f64 + (last / (last - next)).clamp(0., 1.);
            }
        }
        spu as f64
    };
    let width = if opening > 0. {
        (side(-1) + side(1)).clamp(0., spu as f64)
    } else {
        0.
    };

    let volts = ElectricPotential::from_base;
    Ok(EyeMetrics {
        main_cursor: volts(2. * main),
        worst_case_height: volts((2. * (main - taps.iter().sum::<f64>())).max(0.)),
        statistical_height: volts((2. * opening).max(0.)),
        omitted_interference: volts(2. * omitted),
        eye_width: Time::from_base(width * dt),
        vertical_bathtub: vertical_bathtub.collect(),
    })
}

/// Longest pulse response that the channels below compute.
const LONGEST: usize = 1 << 22;

/// True if the poles and residues define a real-valued impulse response: every real pole has a
/// real residue, and every complex pole is paired with its exact conjugate and conjugate residue.
fn is_real_conjugate_paired(poles: &[Complex64], residues: &[Complex64]) -> bool {
    if poles.len() != residues.len() {
        return false;
    }
    let mut used = vec![false; poles.len()];
    for i in 0..poles.len() {
        if used[i] {
            continue;
        }
        let (p, r) = (poles[i], residues[i]);
        if p.im == 0. {
            if r.im != 0. {
                return false;
            }
            used[i] = true;
            continue;
        }
        let Some(j) = ((i + 1)..poles.len())
            .find(|&j| !used[j] && poles[j] == p.conj() && residues[j] == r.conj())
        else {
            return false;
        };
        used[i] = true;
        used[j] = true;
    }
    true
}

/// Evaluate eye opening directly from a stable [`RationalModel`] using the closed form of its
/// response to a rectangular bit.
///
/// # Errors
/// [`EyeError::UnsettledChannel`] if a pole does not decay or if the model is not real-valued,
/// finite, or has a proportional term whose response to a bit is not finite.
pub fn analyze_rational_channel(
    model: &RationalModel,
    spec: &EyeSpec,
) -> Result<EyeMetrics, EyeError> {
    validate_spec(spec)?;
    if !model.is_stable()
        || model.proportional != 0.
        || !model.constant.is_finite()
        || model.poles.len() != model.residues.len()
        || !model.residues.iter().all(|r| r.is_finite())
        || !is_real_conjugate_paired(&model.poles, &model.residues)
    {
        return Err(EyeError::UnsettledChannel);
    }
    let ui = spec.bit_rate.into_base().recip();
    let spu = spec.samples_per_ui;
    let dt = ui / spu as f64;
    // During the bit a term is r/p (exp(p t) - 1), and later r/p (1 - exp(-p ui)) exp(p t).
    let gains: Vec<_> = model
        .poles
        .iter()
        .zip(&model.residues)
        .map(|(&p, &r)| {
            let rise = r / p;
            let fall = rise * -(p * ui).exp_m1();
            (p, r, rise, fall)
        })
        .collect();
    if !gains
        .iter()
        .all(|&(_, _, rise, fall)| rise.is_finite() && fall.is_finite())
        || gains.iter().any(|&(p, r, _, fall)| {
            r != Complex64::default()
                && p.im != 0.
                && -(p.re * ui).exp_m1() == 0.
                && (fall.norm() > 0. || !(r.norm() / -p.re).is_finite())
        })
    {
        return Err(EyeError::UnsettledChannel);
    }
    let response = |t: f64| -> f64 {
        if t < ui {
            let term = |&(p, _, rise, _): &(Complex64, Complex64, Complex64, Complex64)| {
                (rise * (p * t).exp_m1()).re
            };
            model.constant + gains.iter().map(term).sum::<f64>()
        } else {
            let term = |&(p, _, _, fall): &(Complex64, Complex64, Complex64, Complex64)| {
                fall * (p * (t - ui)).exp()
            };
            -gains.iter().map(|gain| term(gain).re).sum::<f64>()
        }
    };
    // Once no later sample can exceed the peak, its neighbours complete the response.
    let bound = |t: f64| -> f64 {
        let term = |&(p, _, _, fall): &(Complex64, Complex64, Complex64, Complex64)| {
            fall.norm() * (p.re * (t - ui)).exp()
        };
        gains.iter().map(term).sum()
    };
    let mut pulse = Vec::new();
    let (mut peak, mut bits) = (0_f64, 0);
    loop {
        let found = pulse.len();
        for i in found..found + spu {
            // The phase within a bit is exact, so that edges fall on samples.
            let value = response(bits as f64 * ui + (i - found) as f64 * dt);
            if !value.is_finite() {
                return Err(EyeError::UnsettledChannel);
            }
            peak = peak.max(value.abs());
            pulse.push(value);
        }
        bits += 1;
        let tail_bound = bound(bits as f64 * ui);
        if !tail_bound.is_finite() {
            return Err(EyeError::UnsettledChannel);
        }
        if tail_bound <= peak {
            break;
        }
        if pulse.len() > LONGEST {
            return Err(EyeError::TooLong);
        }
    }
    let rest = spec.post_cursors.saturating_add(8).saturating_mul(spu);
    if rest > LONGEST {
        return Err(EyeError::InvalidSpec);
    }
    let from = pulse.len();
    pulse.extend((0..rest).map(|i| {
        let i = from + i;
        response((i / spu) as f64 * ui + (i % spu) as f64 * dt)
    }));
    // What later bits still get: some of them one by one, and a bound for the others.
    let beyond = |first: usize| {
        let time = |bit: usize| (first / spu + bit) as f64 * ui + (first % spu) as f64 * dt;
        let own: f64 = (0..4096).map(|bit| response(time(bit)).abs()).sum();
        let term = |&(p, r, rise, fall): &(Complex64, Complex64, Complex64, Complex64)| {
            if r == Complex64::default() {
                return 0.;
            }
            let decay = (p.re * (time(4096) - ui)).exp();
            if p.im == 0. {
                return rise.norm() * decay;
            }
            let denom = -(p.re * ui).exp_m1();
            if denom > 0. {
                fall.norm() * decay / denom
            } else if fall.norm() > 0. {
                f64::INFINITY
            } else {
                (r.norm() / -p.re) * decay
            }
        };
        own + gains.iter().map(term).sum::<f64>()
    };
    analyze(&pulse, dt, spec, beyond)
}

/// Evaluate eye opening of a uniform [`Line`] terminated in `reference`.
///
/// Each reflection is inverted from its Laplace transform by itself, so the response is exact
/// to about ten digits for lines of any length and loss.
pub fn analyze_line_channel(
    line: Line,
    reference: ElectricalImpedance,
    spec: &EyeSpec,
) -> Result<EyeMetrics, EyeError> {
    validate_spec(spec)?;
    let reference = reference.into_base();
    if !(reference.is_finite() && reference > 0.) {
        return Err(EyeError::InvalidSpec);
    }
    let ui = spec.bit_rate.into_base().recip();
    let spu = spec.samples_per_ui;
    let dt = ui / spu as f64;
    let response = line.step_response(reference);
    let bits = spec.pre_cursors.saturating_add(spec.post_cursors) as f64 + 8.;
    let samples = (response.settling() / dt).ceil() + bits * spu as f64;
    // The work is at most this for each sample.
    if samples.is_nan() || samples * response.work(samples * dt).max(16.) > 16. * LONGEST as f64 {
        return Err(EyeError::TooLong);
    }
    let steps = (0..samples as usize).map(|i| response.at(i as f64 * dt));
    let mut pulse: Vec<f64> = steps.collect();
    for i in (spu..pulse.len()).rev() {
        pulse[i] -= pulse[i - spu];
    }
    analyze(&pulse, dt, spec, |_| 0.)
}
