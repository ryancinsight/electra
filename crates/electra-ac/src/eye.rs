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
use std::f64::consts::{FRAC_1_SQRT_2, TAU};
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
    /// Largest interference of the samples in the pulse response that lie beyond the cursors
    /// of the [`EyeSpec`], which the heights and the width leave out.
    pub omitted_interference: ElectricPotential,
    /// Time around the peak in which the contours do not meet, at most one bit.
    pub eye_width: Time,
    /// Sampled vertical bathtub curve `(threshold_voltage, ber)` across the eye opening.
    pub vertical_bathtub: Vec<(ElectricPotential, f64)>,
}

/// Error returned by the eye-diagram analyzer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EyeError {
    /// Invalid [`EyeSpec`] parameter or sampling interval.
    InvalidSpec,
    /// Empty or insufficient pulse response buffer.
    InsufficientSamples,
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
        && sw.is_finite()
        && sw > 0.
        && sigma.is_finite()
        && sigma >= 0.
        && ber.is_finite()
        && ber > 0.
        && ber < 0.5
        && spec.samples_per_ui >= 4)
    {
        return Err(EyeError::InvalidSpec);
    }
    Ok(())
}

/// Distribution of the intersymbol interference: positions with their probability and the
/// variance of what was joined there, in ascending order.
struct Interference {
    levels: Vec<[f64; 3]>,
    /// Probability of all levels before each one, and of all.
    below: Vec<f64>,
}

impl Interference {
    /// Every tap adds or takes its value with even odds.
    fn new(taps: &[f64], sigma: f64) -> Self {
        let range: f64 = 2. * taps.iter().sum::<f64>();
        // Levels this close to each other are joined, which keeps their mean and variance.
        let cell = (sigma / 16.).max(range / 65_536.);
        let mut levels = vec![[0., 1., 0.]];
        for &tap in taps {
            let mut next: Vec<[f64; 3]> = Vec::with_capacity(2 * levels.len());
            let shifted = |shift: f64| {
                let half = move |&[x, p, v]: &[f64; 3]| [x + shift, 0.5 * p, v];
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
                let Some([x, p, v]) = first else { break };
                match next.last_mut() {
                    // Few levels need no joining, unless they are the same.
                    Some(last) if x - start <= if levels.len() > 512 { cell } else { 0. } => {
                        let total = last[1] + p;
                        let gap = x - last[0];
                        let share = p / total;
                        last[2] += share * (v - last[2]) + share * (1. - share) * gap * gap;
                        last[0] += share * gap;
                        last[1] = total;
                    }
                    _ => {
                        start = x;
                        next.push([x, p, v]);
                    }
                }
            }
            levels = next;
        }
        let mut below = Vec::with_capacity(levels.len() + 1);
        let mut sum = 0.;
        below.push(sum);
        for level in &levels {
            sum += level[1];
            below.push(sum);
        }
        Self { levels, below }
    }

    /// Probability that `main` with interference and noise lies below `threshold`.
    fn error_rate(&self, main: f64, sigma: f64, threshold: f64) -> f64 {
        let before = |x: f64| self.levels.partition_point(|level| main + level[0] <= x);
        if sigma == 0. {
            return self.below[before(threshold)].min(1.);
        }
        // Beyond this the tail of the noise is no number.
        let reach = 40. * sigma;
        let [from, to] = [threshold - reach, threshold + reach].map(before);
        let tail = |&[x, p, variance]: &[f64; 3]| {
            let deviation = (sigma * sigma + variance).sqrt();
            let distance = (main + x - threshold) / deviation;
            p * 0.5 * FloatElement::erfc(distance * FRAC_1_SQRT_2)
        };
        let near: f64 = self.levels[from..to].iter().map(tail).sum();
        (self.below[from] + near).min(1.)
    }

    /// Threshold at which the error rate reaches `target`.
    fn contour(&self, main: f64, sigma: f64, target: f64) -> f64 {
        let first = self.levels.first().map_or(0., |level| level[0]);
        let reach = 40. * sigma - first;
        let (mut low, mut high) = (main - reach, main + reach);
        for _ in 0..80 {
            let middle = 0.5 * (low + high);
            if middle <= low || middle >= high {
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
    validate_spec(spec)?;
    let spu = spec.samples_per_ui;
    let dt = dt.into_base();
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
    let margin = |center: usize| {
        let (main, taps, _) = cursors(center);
        Interference::new(&taps, sigma).contour(main, sigma, target)
    };

    let (main, taps, omitted) = cursors(peak);
    let interference = Interference::new(&taps, sigma);
    let opening = interference.contour(main, sigma, target);
    let error_rate = |threshold: f64| interference.error_rate(main, sigma, threshold);
    let vertical_bathtub = (0..=32).map(|step| {
        let threshold = main * (f64::from(step) / 16. - 1.);
        // Ones below the threshold and, by symmetry, zeros above it.
        let rate = 0.5 * (error_rate(threshold) + error_rate(-threshold));
        (ElectricPotential::from_base(threshold), rate)
    });

    // Samples from the peak to where the contours meet, at most one bit away.
    let side = |step: isize| {
        let mut last = opening;
        for distance in 1..=spu {
            let center = peak.checked_add_signed(step * distance as isize);
            let Some(center) = center.filter(|&center| center < pulse.len()) else {
                return (distance - 1) as f64;
            };
            let next = margin(center);
            if next <= 0. {
                return (distance - 1) as f64 + last / (last - next);
            }
            last = next;
        }
        spu as f64
    };
    let width = if opening > 0. {
        (side(-1) + side(1)).min(spu as f64)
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

/// Evaluate eye opening directly from a stable [`RationalModel`] using the closed form of its
/// response to a rectangular bit.
///
/// # Errors
/// [`EyeError::UnsettledChannel`] if a pole does not decay or if the model has a proportional
/// term, whose response to a bit is not finite.
pub fn analyze_rational_channel(
    model: &RationalModel,
    spec: &EyeSpec,
) -> Result<EyeMetrics, EyeError> {
    validate_spec(spec)?;
    if !model.is_stable() || model.proportional != 0. {
        return Err(EyeError::UnsettledChannel);
    }
    let ui = spec.bit_rate.into_base().recip();
    let spu = spec.samples_per_ui;
    let dt = ui / spu as f64;
    // During the bit a term is r/p (exp(p t) - 1), and later r/p (1 - exp(-p ui)) exp(p t).
    let gains = model.poles.iter().zip(&model.residues);
    let gains = gains.map(|(&p, &r)| (p, r / p, r / p * -(p * ui).exp_m1()));
    let gains: Vec<_> = gains.collect();
    let response = |t: f64| -> f64 {
        if t < ui {
            let term = |&(p, rise, _): &(Complex64, Complex64, _)| (rise * (p * t).exp_m1()).re;
            model.constant + gains.iter().map(term).sum::<f64>()
        } else {
            let term = |&(p, _, fall): &(Complex64, _, Complex64)| fall * (p * (t - ui)).exp();
            -gains.iter().map(|gain| term(gain).re).sum::<f64>()
        }
    };
    // Once no later sample can exceed the peak, its neighbours complete the response.
    let bound = |t: f64| -> f64 {
        let term =
            |&(p, _, fall): &(Complex64, _, Complex64)| fall.norm() * (p.re * (t - ui)).exp();
        gains.iter().map(term).sum()
    };
    let mut pulse = Vec::new();
    let (mut peak, mut bits) = (0_f64, 0);
    loop {
        let found = pulse.len();
        for i in found..found + spu {
            // The phase within a bit is exact, so that edges fall on samples.
            let value = response(bits as f64 * ui + (i - found) as f64 * dt);
            peak = peak.max(value.abs());
            pulse.push(value);
        }
        bits += 1;
        if bound(bits as f64 * ui) <= peak {
            break;
        }
        if pulse.len() > LONGEST {
            return Err(EyeError::InsufficientSamples);
        }
    }
    let rest = (spec.post_cursors + 8).saturating_mul(spu);
    if rest > LONGEST {
        return Err(EyeError::InvalidSpec);
    }
    let from = pulse.len();
    pulse.extend((0..rest).map(|i| {
        let i = from + i;
        response((i / spu) as f64 * ui + (i % spu) as f64 * dt)
    }));
    analyze_pulse_response(&pulse, Time::from_base(dt), spec)
}

/// Evaluate eye opening of a uniform [`Line`] terminated in `reference`.
///
/// The fronts of the bit and of its reflections are exact in time. The slower rest that the
/// losses leave comes from its Laplace transform on a line right of the imaginary axis, so that
/// neither the delay nor a long tail returns to the start of the window.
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
    let bits = spec.pre_cursors.saturating_add(spec.post_cursors) as f64 + 8.;
    let settling = 4. * line.settling(reference);
    let samples = (settling / dt).ceil() + bits * spu as f64;
    if samples.is_nan() || samples * (512. / spu as f64).max(8.) >= 0.5 * LONGEST as f64 {
        return Err(EyeError::InsufficientSamples);
    }
    let samples = samples as usize;
    let flight = line.flight_time().into_base();
    let [first, kept] = line.fronts(reference);

    // The window is twice as long, and finer to hold the rest beyond the band of the samples.
    let finer = (512 / spu).max(8).next_power_of_two();
    let size = (2 * samples).next_power_of_two() * finer;
    let window = (size / finer) as f64 * dt;
    // Repetitions of the response fall by this in each window.
    let decay = 1e10_f64.ln() / window;
    let mut wave = vec![Complex64::default(); size];
    for (k, value) in wave.iter_mut().enumerate().take(size / 2) {
        let s = Complex64::new(decay, TAU * k as f64 / window);
        let whole = line.scatter(s, reference).ok_or(EyeError::InvalidSpec)?;
        let pass = (s * -flight).exp();
        let fronts = pass * first / (Complex64::from(1.) - pass * pass * kept);
        let bit = -(s * -ui).exp_m1() / s;
        let weight = if k == 0 { 1. } else { 2. };
        *value = (whole.transmission - fronts) * bit * (weight / window);
    }
    inverse_transform(&mut wave);
    let rest = wave.iter().step_by(finer).take(samples).enumerate();
    let rest = rest.map(|(i, value)| value.re * (decay * i as f64 * dt).exp());
    let mut pulse: Vec<f64> = rest.collect();

    let (mut level, mut arrival) = (first, flight / dt);
    while arrival < samples as f64 && level > 1e-17 * first {
        // A sample at an edge has the middle of the step.
        let near = 1e-9 * (1. + arrival);
        let (from, to) = (arrival, arrival + spu as f64);
        let start = (from - near).ceil().max(0.) as usize;
        for (i, value) in pulse.iter_mut().enumerate().skip(start) {
            let i = i as f64;
            if i > to + near {
                break;
            }
            let edge = (i - from).abs() <= near || (i - to).abs() <= near;
            *value += if edge { 0.5 * level } else { level };
        }
        level *= kept;
        arrival += 2. * flight / dt;
    }
    analyze_pulse_response(&pulse, Time::from_base(dt), spec)
}

/// Sums of `values[k] exp(2πi k n / N)` for each n, with N a power of two.
fn inverse_transform(values: &mut [Complex64]) {
    let size = values.len();
    if size < 2 {
        return;
    }
    let shift = usize::BITS - size.trailing_zeros();
    for i in 0..size {
        let j = i.reverse_bits() >> shift;
        if i < j {
            values.swap(i, j);
        }
    }
    let turn = |k: usize| Complex64::from_polar(1., TAU * k as f64 / size as f64);
    let turns: Vec<Complex64> = (0..size / 2).map(turn).collect();
    let mut half = 1;
    while half < size {
        for block in values.chunks_exact_mut(2 * half) {
            let (left, right) = block.split_at_mut(half);
            let turns = turns.iter().step_by(size / (2 * half));
            for ((a, b), &turn) in left.iter_mut().zip(right).zip(turns) {
                let c = *b * turn;
                *b = *a - c;
                *a += c;
            }
        }
        half *= 2;
    }
}
