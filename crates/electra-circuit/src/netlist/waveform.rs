//! Time-domain specifications of independent sources: SIN, PULSE and PWL.
//!
//! A waveform is carried by a V or I card next to its DC value, which is
//! the explicit `DC` value when given and the waveform's value at t = 0
//! otherwise. DC analyses see only the DC value; the transient analysis
//! evaluates the waveform. The semantics follow ngspice: SIN holds its
//! phase value before the delay, PULSE repeats with its period after the
//! delay, and PWL interpolates linearly, holding the end values outside
//! the tabulated range and stepping at repeated time points.
use super::number::magnitude;
use std::f64::consts::TAU;

/// Fallbacks for waveform parameters a deck may omit, supplied by the
/// evaluating analysis. ngspice defaults PULSE rise/fall times to the
/// print step and the period (and the SIN frequency's span) to the stop
/// time. Evaluation at t = 0 never depends on either fallback.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Defaults {
    /// Default PULSE rise and fall time.
    pub edge: f64,
    /// Default PULSE period and width span, and the SIN frequency span.
    pub span: f64,
}

impl Defaults {
    /// Fallbacks for the parse-time value at t = 0, which is independent
    /// of them; the span only has to be finite and positive.
    pub const PARSE: Self = Self { edge: 0., span: 1. };
}

/// A parsed SIN, PULSE or PWL specification, in base SI units.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Waveform {
    /// `SIN(offset amplitude [frequency [delay [damping [phase]]]]])`,
    /// the phase in degrees.
    Sin {
        /// Constant offset.
        offset: f64,
        /// Sine amplitude.
        amplitude: f64,
        /// Carrier frequency, or one cycle per [`Defaults::span`].
        frequency: Option<f64>,
        /// Delay before the carrier starts.
        delay: f64,
        /// Exponential damping factor.
        damping: f64,
        /// Initial phase in degrees.
        phase: f64,
    },
    /// `PULSE(off on [delay [rise [fall [width [period]]]]])`.
    Pulse {
        /// Level before and after the pulse.
        off: f64,
        /// Level during the pulse.
        on: f64,
        /// Delay before the first pulse.
        delay: f64,
        /// Rise time, or [`Defaults::edge`].
        rise: Option<f64>,
        /// Fall time, or [`Defaults::edge`].
        fall: Option<f64>,
        /// On width, or [`Defaults::span`].
        width: Option<f64>,
        /// Repetition period, or [`Defaults::span`].
        period: Option<f64>,
    },
    /// `PWL(t0 v0 t1 v1 ...)` with non-decreasing times.
    Pwl {
        /// Tabulated (time, value) points.
        points: Vec<(f64, f64)>,
    },
}

/// Whether a token opens a waveform specification.
pub(super) fn opens(token: &str) -> bool {
    ["SIN(", "PULSE(", "PWL("].iter().any(|f| {
        token
            .get(..f.len())
            .is_some_and(|head| head.eq_ignore_ascii_case(f))
    })
}

impl Waveform {
    /// Parse a specification at the head of `tokens`, returning the
    /// waveform and the number of tokens it spans. Parentheses may be
    /// surrounded by spaces inside the argument list.
    pub fn parse(name: &str, tokens: &[&str]) -> Result<(Self, usize), String> {
        let head = tokens[0];
        let open = head.find('(').expect("waveform opening checked by caller");
        let kind = head[..open].to_ascii_uppercase();
        let mut joined = String::new();
        let mut used = 0;
        for (i, token) in tokens.iter().enumerate() {
            if i > 0 {
                joined.push(' ');
            }
            joined.push_str(token);
            used = i + 1;
            if token.contains(')') {
                break;
            }
        }
        if !joined.ends_with(')') {
            return Err(format!("{name}: unterminated {kind} specification"));
        }
        let inner = &joined[open + 1..joined.len() - 1];
        if inner.contains(['(', ')']) {
            return Err(format!("{name}: malformed {kind} specification"));
        }
        let mut args = Vec::new();
        for token in inner.split(|c: char| c == ',' || c.is_whitespace()) {
            if token.is_empty() {
                continue;
            }
            let value = magnitude(token)
                .ok_or_else(|| format!("{name}: invalid {kind} argument '{token}'"))?;
            args.push(value);
        }
        let waveform = match kind.as_str() {
            "SIN" => Self::sin(name, &args)?,
            "PULSE" => Self::pulse(name, &args)?,
            _ => Self::pwl(name, &args)?,
        };
        Ok((waveform, used))
    }

    fn sin(name: &str, args: &[f64]) -> Result<Self, String> {
        if !(2..=6).contains(&args.len()) {
            return Err(format!(
                "{name}: SIN expects offset and amplitude, then optional frequency, delay, damping and phase"
            ));
        }
        let get = |i: usize| args.get(i).copied();
        if let Some(f) = get(2)
            && f < 0.
        {
            return Err(format!("{name}: SIN frequency must be nonnegative"));
        }
        if let Some(d) = get(4)
            && d < 0.
        {
            return Err(format!("{name}: SIN damping must be nonnegative"));
        }
        Ok(Self::Sin {
            offset: args[0],
            amplitude: args[1],
            frequency: get(2),
            delay: get(3).unwrap_or(0.),
            damping: get(4).unwrap_or(0.),
            phase: get(5).unwrap_or(0.),
        })
    }

    fn pulse(name: &str, args: &[f64]) -> Result<Self, String> {
        if !(2..=7).contains(&args.len()) {
            return Err(format!(
                "{name}: PULSE expects off and on levels, then optional delay, rise, fall, width and period"
            ));
        }
        let get = |i: usize| args.get(i).copied();
        for (i, what) in [(3, "rise"), (4, "fall"), (5, "width")] {
            if let Some(v) = get(i)
                && v < 0.
            {
                return Err(format!("{name}: PULSE {what} must be nonnegative"));
            }
        }
        if let Some(p) = get(6)
            && p <= 0.
        {
            return Err(format!("{name}: PULSE period must be positive"));
        }
        Ok(Self::Pulse {
            off: args[0],
            on: args[1],
            delay: get(2).unwrap_or(0.),
            rise: get(3),
            fall: get(4),
            width: get(5),
            period: get(6),
        })
    }

    fn pwl(name: &str, args: &[f64]) -> Result<Self, String> {
        if args.len() < 2 || !args.len().is_multiple_of(2) {
            return Err(format!(
                "{name}: PWL expects at least one (time, value) pair"
            ));
        }
        let points: Vec<(f64, f64)> = args.chunks_exact(2).map(|p| (p[0], p[1])).collect();
        if points.windows(2).any(|w| w[1].0 < w[0].0) {
            return Err(format!("{name}: PWL times must not decrease"));
        }
        Ok(Self::Pwl { points })
    }

    /// The waveform's value at time `t` in seconds.
    pub fn at(&self, t: f64, defaults: Defaults) -> f64 {
        match *self {
            Self::Sin {
                offset,
                amplitude,
                frequency,
                delay,
                damping,
                phase,
            } => {
                let phase = phase.to_radians();
                if t < delay {
                    offset + amplitude * phase.sin()
                } else {
                    let frequency = frequency.unwrap_or_else(|| defaults.span.recip());
                    offset
                        + amplitude
                            * (TAU * frequency * (t - delay) + phase).sin()
                            * (-(t - delay) * damping).exp()
                }
            }
            Self::Pulse {
                off,
                on,
                delay,
                rise,
                fall,
                width,
                period,
            } => {
                let period = period.unwrap_or(defaults.span);
                let tau = t - delay;
                if tau < 0. || period <= 0. {
                    return off;
                }
                let tau = tau % period;
                let rise = rise.unwrap_or(defaults.edge);
                let fall = fall.unwrap_or(defaults.edge);
                let width = width.unwrap_or(defaults.span);
                if rise > 0. && tau < rise {
                    off + (on - off) * (tau / rise)
                } else if tau < rise + width {
                    on
                } else if fall > 0. && tau < rise + width + fall {
                    on + (off - on) * ((tau - rise - width) / fall)
                } else {
                    off
                }
            }
            Self::Pwl { ref points } => {
                if t <= points[0].0 {
                    return points[0].1;
                }
                // The last point at or before t: the segment start, or
                // the stepped-to value at a repeated time. Binary search
                // keeps the 42k-point tables of sampled decks cheap at
                // every solver step.
                let i = points.partition_point(|&(time, _)| time <= t) - 1;
                if i + 1 == points.len() {
                    return points[i].1;
                }
                let (t0, v0) = points[i];
                let (t1, v1) = points[i + 1];
                v0 + (v1 - v0) * ((t - t0) / (t1 - t0))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Defaults, Waveform};

    const D: Defaults = Defaults {
        edge: 1e-6,
        span: 0.2,
    };

    fn parse(text: &str) -> Waveform {
        let tokens: Vec<&str> = text.split_whitespace().collect();
        Waveform::parse("V1", &tokens).unwrap().0
    }

    fn close(actual: f64, expected: f64) {
        assert!((actual - expected).abs() <= 1e-12, "{actual} vs {expected}");
    }

    #[test]
    fn sin_starts_at_its_phase_and_repeats() {
        let w = parse("SIN(1 2 1000)");
        close(w.at(0., D), 1.);
        close(w.at(2.5e-4, D), 3.);
        close(w.at(5e-4, D), 1.);
        let shifted = parse("SIN(0 1 1000 0 0 90)");
        close(shifted.at(0., D), 1.);
        let delayed = parse("SIN(0 1 1000 2e-3)");
        close(delayed.at(1e-3, D), 0.);
        close(delayed.at(2.25e-3, D), 1.);
    }

    #[test]
    fn pulse_walks_its_segments_and_wraps() {
        let w = parse("PULSE(0 10 1m 1m 1m 3m 10m)");
        close(w.at(0., D), 0.);
        close(w.at(1.5e-3, D), 5.);
        close(w.at(3e-3, D), 10.);
        close(w.at(5.5e-3, D), 5.);
        close(w.at(8e-3, D), 0.);
        close(w.at(11.5e-3, D), 5.);
    }

    #[test]
    fn pwl_interpolates_holds_and_steps() {
        let w = parse("PWL(0 0 1m 10 2m 10)");
        close(w.at(-1., D), 0.);
        close(w.at(5e-4, D), 5.);
        close(w.at(3e-3, D), 10.);
        let step = parse("PWL(0 1 1m 1 1m 4)");
        close(step.at(9.99e-4, D), 1.);
        close(step.at(1e-3, D), 4.);
    }

    #[test]
    fn omitted_pulse_edges_fall_back_on_the_defaults() {
        let w = parse("PULSE(0 1 0)");
        // edge = 1e-6, span = 0.2: halfway up the default rise at 0.5e-6.
        close(w.at(5e-7, D), 0.5);
        close(w.at(0.1, D), 1.);
    }
}
