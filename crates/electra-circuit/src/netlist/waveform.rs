//! Time-domain specifications of independent sources: SIN, PULSE, EXP, SFFM, AM and PWL.
//!
//! A waveform is carried by a V or I card next to its DC value, which is
//! the explicit `DC` value when given and the waveform's value before t = 0
//! otherwise. DC analyses see only the DC value. A transient analysis follows the
//! waveform as a chain of smooth [`Piece`]s, which meet at its corners.
//!
//! The shapes are those of ngspice: SIN holds its phase value before the delay, PULSE
//! repeats with its period after the delay, a period that ends inside the pulse cuts it
//! off, and PWL interpolates linearly and holds its end values outside the table. A
//! zero that a card states is taken as written: a zero rise is a step, a zero width no
//! plateau and a zero frequency no oscillation, where ngspice puts its default in the place
//! of the zero. Two PWL points at one time are a step too.
use super::{number::magnitude, value::Unit};
use std::f64::consts::TAU;

/// Values of the parameters that a deck may omit, supplied by the evaluating analysis.
/// As in ngspice, PULSE edges take the print step, and its width and one cycle of SIN the
/// stop time.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Defaults {
    /// Default PULSE rise and fall time.
    pub edge: f64,
    /// Default PULSE width, and one cycle of SIN.
    pub span: f64,
}

impl Defaults {
    /// For the value before t = 0 where no analysis is known. Only a waveform with a
    /// negative delay that omits a parameter depends on them.
    pub const PARSE: Self = Self { edge: 0., span: 1. };
}

/// A waveform between two of its corners. Its formula holds beyond them as well, so a
/// solver can take the values on both sides of a step.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Piece {
    Constant(f64),
    /// Straight line through two points of time and value.
    Line([f64; 2], [f64; 2]),
    /// Damped sine from `start` on, with the angles in radians.
    Sine {
        offset: f64,
        amplitude: f64,
        speed: f64,
        phase: f64,
        damping: f64,
        start: f64,
    },
    /// Rising exponential from `td1` with time constant `tau1`, optionally followed
    /// by a falling exponential from `td2` with time constant `tau2`.
    Exp {
        initial: f64,
        pulsed: f64,
        td1: f64,
        tau1: f64,
        td2: f64,
        tau2: Option<f64>,
    },
    /// Single-frequency FM: `vo + va * sin(wc*t + pc + mdi*sin(ws*t + ps))`.
    Sffm {
        offset: f64,
        amplitude: f64,
        carrier_omega: f64,
        mod_index: f64,
        signal_omega: f64,
        carrier_phase: f64,
        signal_phase: f64,
    },
    /// Amplitude modulation from `delay`: `dc_offset + sa * (oc + sin(wm*u + pm)) * sin(wc*u + pc)`.
    Am {
        dc_offset: f64,
        amplitude: f64,
        offset: f64,
        mod_omega: f64,
        carrier_omega: f64,
        delay: f64,
        carrier_phase: f64,
        mod_phase: f64,
    },
}

impl Piece {
    /// Value at a time in seconds.
    pub fn at(&self, t: f64) -> f64 {
        match *self {
            Self::Constant(value) => value,
            Self::Line([t0, v0], [t1, v1]) => v0 + (v1 - v0) * ((t - t0) / (t1 - t0)),
            Self::Sine {
                offset,
                amplitude,
                speed,
                phase,
                damping,
                start,
            } => {
                let t = t - start;
                offset + amplitude * (speed * t + phase).sin() * (-t * damping).exp()
            }
            Self::Exp {
                initial,
                pulsed,
                td1,
                tau1,
                td2,
                tau2,
            } => {
                let rise = if tau1 > 0. {
                    (pulsed - initial) * (1. - (-(t - td1) / tau1).exp())
                } else {
                    pulsed - initial
                };
                match tau2 {
                    None => initial + rise,
                    Some(tau2) => {
                        let fall = if tau2 > 0. {
                            (initial - pulsed) * (1. - (-(t - td2) / tau2).exp())
                        } else {
                            initial - pulsed
                        };
                        initial + rise + fall
                    }
                }
            }
            Self::Sffm {
                offset,
                amplitude,
                carrier_omega,
                mod_index,
                signal_omega,
                carrier_phase,
                signal_phase,
            } => {
                let mod_angle = signal_omega * t + signal_phase;
                offset
                    + amplitude
                        * (carrier_omega * t + carrier_phase + mod_index * mod_angle.sin()).sin()
            }
            Self::Am {
                dc_offset,
                amplitude,
                offset,
                mod_omega,
                carrier_omega,
                delay,
                carrier_phase,
                mod_phase,
            } => {
                let u = t - delay;
                let m = offset + (mod_omega * u + mod_phase).sin();
                let c = (carrier_omega * u + carrier_phase).sin();
                dc_offset + amplitude * m * c
            }
        }
    }

    /// Bound on the magnitude of the value.
    pub fn size(&self) -> f64 {
        match *self {
            Self::Constant(value) => value.abs(),
            Self::Line([_, v0], [_, v1]) => v0.abs().max(v1.abs()),
            Self::Sine {
                offset, amplitude, ..
            } => offset.abs() + amplitude.abs(),
            // A fall much faster than the rise passes the initial level by up to the swing.
            Self::Exp {
                initial, pulsed, ..
            } => pulsed
                .abs()
                .max(initial.abs().max((2. * initial - pulsed).abs())),
            Self::Sffm {
                offset, amplitude, ..
            } => offset.abs() + amplitude.abs(),
            Self::Am {
                dc_offset,
                amplitude,
                offset,
                ..
            } => dc_offset.abs() + amplitude.abs() * (offset.abs() + 1.),
        }
    }

    /// Change of the value per second.
    pub fn slope(&self, t: f64) -> f64 {
        match *self {
            Self::Constant(_) => 0.,
            Self::Line([t0, v0], [t1, v1]) => (v1 - v0) / (t1 - t0),
            Self::Sine {
                amplitude,
                speed,
                phase,
                damping,
                start,
                ..
            } => {
                let t = t - start;
                let (sin, cos) = (speed * t + phase).sin_cos();
                amplitude * (speed * cos - damping * sin) * (-t * damping).exp()
            }
            Self::Exp {
                initial,
                pulsed,
                td1,
                tau1,
                td2,
                tau2,
            } => {
                let rise = if tau1 > 0. {
                    (pulsed - initial) / tau1 * (-(t - td1) / tau1).exp()
                } else {
                    0.
                };
                let fall = match tau2 {
                    Some(tau2) if tau2 > 0. => {
                        (initial - pulsed) / tau2 * (-(t - td2) / tau2).exp()
                    }
                    _ => 0.,
                };
                rise + fall
            }
            Self::Sffm {
                amplitude,
                carrier_omega,
                mod_index,
                signal_omega,
                carrier_phase,
                signal_phase,
                ..
            } => {
                let (mod_sin, mod_cos) = (signal_omega * t + signal_phase).sin_cos();
                let carrier_arg = carrier_omega * t + carrier_phase + mod_index * mod_sin;
                amplitude * carrier_arg.cos() * (carrier_omega + mod_index * signal_omega * mod_cos)
            }
            Self::Am {
                dc_offset: _,
                amplitude,
                offset,
                mod_omega,
                carrier_omega,
                delay,
                carrier_phase,
                mod_phase,
            } => {
                let u = t - delay;
                let (m_sin, m_cos) = (mod_omega * u + mod_phase).sin_cos();
                let (c_sin, c_cos) = (carrier_omega * u + carrier_phase).sin_cos();
                let m = offset + m_sin;
                amplitude * (mod_omega * m_cos * c_sin + m * carrier_omega * c_cos)
            }
        }
    }
}

/// A parsed SIN, PULSE, EXP, SFFM, AM or PWL specification, in base SI units.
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
        /// Repetition period. Without one the pulse comes once.
        period: Option<f64>,
    },
    /// `EXP(initial pulsed [td1 [tau1 [td2 [tau2]]]]])`.
    Exp {
        /// Initial level before `td1`.
        initial: f64,
        /// Pulsed target level.
        pulsed: f64,
        /// Rise delay time, or [`Defaults::edge`], which ngspice takes in place of the zero
        /// of its manual.
        rise_delay: Option<f64>,
        /// Rise time constant, or [`Defaults::edge`].
        rise_tau: Option<f64>,
        /// Fall delay time, or `rise_delay + Defaults::edge`.
        fall_delay: Option<f64>,
        /// Fall time constant, or [`Defaults::edge`].
        fall_tau: Option<f64>,
    },
    /// `SFFM(vo va [fc [mdi [fs [phasec [phases]]]]])`, phases in degrees.
    Sffm {
        /// Constant offset.
        offset: f64,
        /// Carrier amplitude.
        amplitude: f64,
        /// Carrier frequency, or one cycle per [`Defaults::span`].
        carrier_frequency: Option<f64>,
        /// Modulation index.
        mod_index: f64,
        /// Signal frequency, or one cycle per [`Defaults::span`].
        signal_frequency: Option<f64>,
        /// Carrier phase in degrees.
        carrier_phase: f64,
        /// Signal phase in degrees.
        signal_phase: f64,
    },
    /// `AM(sa oc fm fc [td [phasec [phasem]]])`, phases in degrees.
    Am {
        /// Additive DC shift applied by tolerance perturbations (`0` for parsed SPICE `AM`).
        dc_offset: f64,
        /// Carrier amplitude.
        amplitude: f64,
        /// Modulating offset.
        offset: f64,
        /// Modulating frequency.
        mod_frequency: f64,
        /// Carrier frequency.
        carrier_frequency: f64,
        /// Delay before modulation starts.
        delay: f64,
        /// Carrier phase in degrees.
        carrier_phase: f64,
        /// Modulating phase in degrees.
        mod_phase: f64,
    },
    /// `PWL(t0 v0 t1 v1 ...)` with non-decreasing times.
    Pwl {
        /// Tabulated (time, value) points.
        points: Vec<(f64, f64)>,
    },
}

const KINDS: [&str; 6] = ["SIN", "PULSE", "EXP", "SFFM", "AM", "PWL"];

/// The kind of specification that a token opens, and the rest of the token.
fn kind(token: &str) -> Option<(&'static str, &str)> {
    KINDS.into_iter().find_map(|kind| {
        let (head, rest) = token.split_at_checked(kind.len())?;
        let opens = head.eq_ignore_ascii_case(kind) && (rest.is_empty() || rest.starts_with('('));
        opens.then_some((kind, rest))
    })
}

/// Whether a token opens a waveform specification.
pub(super) fn opens(token: &str) -> bool {
    kind(token).is_some()
}

/// What an argument measures, which tells the unit that can follow it.
#[derive(Clone, Copy)]
enum Quantity {
    /// The output of the source.
    Level,
    Time,
    Frequency,
    /// A damping or an angle, as a bare number.
    Number,
}

impl Quantity {
    fn read(self, token: &str, level: Unit) -> Option<f64> {
        match self {
            Self::Level => level.number(token).ok(),
            Self::Time => Unit::Second.number(token).ok(),
            Self::Frequency => {
                let (number, unit) = token.split_at_checked(token.len().saturating_sub(2))?;
                let named = unit.eq_ignore_ascii_case("hz");
                magnitude(if named { number } else { token })
            }
            Self::Number => magnitude(token),
        }
    }
}

impl Waveform {
    /// Return a copy whose output levels are mapped by `value -> factor * value + offset`.
    pub(crate) fn scaled(&self, factor: f64, offset: f64) -> Self {
        let map = |v: f64| factor.mul_add(v, offset);
        match self {
            Self::Sin {
                offset: base,
                amplitude,
                frequency,
                delay,
                damping,
                phase,
            } => Self::Sin {
                offset: map(*base),
                amplitude: amplitude * factor,
                frequency: *frequency,
                delay: *delay,
                damping: *damping,
                phase: *phase,
            },
            Self::Pulse {
                off,
                on,
                delay,
                rise,
                fall,
                width,
                period,
            } => Self::Pulse {
                off: map(*off),
                on: map(*on),
                delay: *delay,
                rise: *rise,
                fall: *fall,
                width: *width,
                period: *period,
            },
            Self::Exp {
                initial,
                pulsed,
                rise_delay,
                rise_tau,
                fall_delay,
                fall_tau,
            } => Self::Exp {
                initial: map(*initial),
                pulsed: map(*pulsed),
                rise_delay: *rise_delay,
                rise_tau: *rise_tau,
                fall_delay: *fall_delay,
                fall_tau: *fall_tau,
            },
            Self::Sffm {
                offset: base,
                amplitude,
                carrier_frequency,
                mod_index,
                signal_frequency,
                carrier_phase,
                signal_phase,
            } => Self::Sffm {
                offset: map(*base),
                amplitude: amplitude * factor,
                carrier_frequency: *carrier_frequency,
                mod_index: *mod_index,
                signal_frequency: *signal_frequency,
                carrier_phase: *carrier_phase,
                signal_phase: *signal_phase,
            },
            Self::Am {
                dc_offset,
                amplitude,
                offset: base,
                mod_frequency,
                carrier_frequency,
                delay,
                carrier_phase,
                mod_phase,
            } => Self::Am {
                dc_offset: map(*dc_offset),
                amplitude: amplitude * factor,
                offset: *base,
                mod_frequency: *mod_frequency,
                carrier_frequency: *carrier_frequency,
                delay: *delay,
                carrier_phase: *carrier_phase,
                mod_phase: *mod_phase,
            },
            Self::Pwl { points } => Self::Pwl {
                points: points.iter().map(|&(t, v)| (t, map(v))).collect(),
            },
        }
    }

    /// Parse a specification at the head of `tokens`, returning the
    /// waveform and the number of tokens it spans. The parentheses can stand apart from the
    /// name and the arguments, or be left out. `level` is the unit of the source.
    pub(super) fn parse(tokens: &[&str], level: Unit) -> Result<(Self, usize), String> {
        let (kind, rest) = kind(tokens[0]).ok_or("expected SIN, PULSE, EXP, SFFM, AM or PWL")?;
        let mut fields = (0..).zip(std::iter::once(rest).chain(tokens[1..].iter().copied()));
        let mut next = fields.find(|(_, field)| !field.is_empty());
        let mut opening = next.is_some_and(|(_, field)| field.starts_with('('));
        let enclosed = opening;
        let (mut args, mut used, mut closed) = (Vec::new(), 1, !enclosed);
        while let Some((at, mut field)) = next {
            let number = |c: char| c.is_ascii_digit() || matches!(c, '+' | '-' | '.' | ',');
            if !enclosed && !field.starts_with(number) {
                break;
            }
            used = at + 1;
            if std::mem::take(&mut opening) {
                field = &field[1..];
            }
            if enclosed && let Some(inner) = field.strip_suffix(')') {
                (field, closed) = (inner, true);
            }
            if field.contains(['(', ')']) {
                return Err(format!("malformed {kind} specification"));
            }
            for token in field.split(',').filter(|token| !token.is_empty()) {
                let quantity = match (kind, args.len()) {
                    ("SIN" | "PULSE" | "EXP" | "SFFM", 0 | 1) => Quantity::Level,
                    ("AM", 0) => Quantity::Level,
                    ("AM", 2 | 3) => Quantity::Frequency,
                    ("AM", 4) => Quantity::Time,
                    ("AM", _) => Quantity::Number,
                    ("SFFM", 2 | 4) => Quantity::Frequency,
                    ("SFFM", _) => Quantity::Number,
                    ("SIN", 2) => Quantity::Frequency,
                    ("SIN", 3) | ("PULSE" | "EXP", _) => Quantity::Time,
                    ("SIN", _) => Quantity::Number,
                    (_, count) if count % 2 == 0 => Quantity::Time,
                    _ => Quantity::Level,
                };
                let value = quantity
                    .read(token, level)
                    .ok_or_else(|| format!("invalid {kind} argument '{token}'"))?;
                args.push(value);
            }
            if enclosed && closed {
                break;
            }
            next = fields.next();
        }
        if !closed {
            return Err(format!("unterminated {kind} specification"));
        }
        let waveform = match kind {
            "SIN" => Self::sin(&args)?,
            "PULSE" => Self::pulse(&args)?,
            "EXP" => Self::exp(&args)?,
            "SFFM" => Self::sffm(&args)?,
            "AM" => Self::am(&args)?,
            _ => Self::pwl(&args)?,
        };
        Ok((waveform, used))
    }

    fn sin(args: &[f64]) -> Result<Self, String> {
        if !(2..=6).contains(&args.len()) {
            return Err("SIN expects offset and amplitude, then optional frequency, delay, damping and phase".into());
        }
        let get = |i: usize| args.get(i).copied();
        if let Some(f) = get(2)
            && f < 0.
        {
            return Err("SIN frequency must be nonnegative".into());
        }
        if let Some(d) = get(4)
            && d < 0.
        {
            return Err("SIN damping must be nonnegative".into());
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

    fn pulse(args: &[f64]) -> Result<Self, String> {
        if !(2..=7).contains(&args.len()) {
            return Err("PULSE expects off and on levels, then optional delay, rise, fall, width and period".into());
        }
        let get = |i: usize| args.get(i).copied();
        for (i, what) in [(3, "rise"), (4, "fall"), (5, "width")] {
            if let Some(v) = get(i)
                && v < 0.
            {
                return Err(format!("PULSE {what} must be nonnegative"));
            }
        }
        if let Some(p) = get(6)
            && p <= 0.
        {
            return Err("PULSE period must be positive".into());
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

    fn exp(args: &[f64]) -> Result<Self, String> {
        if !(2..=6).contains(&args.len()) {
            return Err(
                "EXP expects initial and pulsed levels, then optional td1, tau1, td2 and tau2"
                    .into(),
            );
        }
        let get = |i: usize| args.get(i).copied();
        for (i, what) in [(3, "tau1"), (5, "tau2")] {
            if let Some(v) = get(i)
                && v < 0.
            {
                return Err(format!("EXP {what} must be nonnegative"));
            }
        }
        let td1 = get(2);
        if let (Some(td1), Some(td2)) = (td1, get(4))
            && td2 < td1
        {
            return Err("EXP td2 must not precede td1".into());
        }
        Ok(Self::Exp {
            initial: args[0],
            pulsed: args[1],
            rise_delay: td1,
            rise_tau: get(3),
            fall_delay: get(4),
            fall_tau: get(5),
        })
    }

    fn sffm(args: &[f64]) -> Result<Self, String> {
        if !(2..=7).contains(&args.len()) {
            return Err(
                "SFFM expects offset and amplitude, then optional fc, mdi, fs, phasec and phases"
                    .into(),
            );
        }
        let get = |i: usize| args.get(i).copied();
        for (i, what) in [(2, "fc"), (4, "fs")] {
            if let Some(v) = get(i)
                && v < 0.
            {
                return Err(format!("SFFM {what} must be nonnegative"));
            }
        }
        Ok(Self::Sffm {
            offset: args[0],
            amplitude: args[1],
            carrier_frequency: get(2),
            mod_index: get(3).unwrap_or(0.),
            signal_frequency: get(4),
            carrier_phase: get(5).unwrap_or(0.),
            signal_phase: get(6).unwrap_or(0.),
        })
    }

    fn am(args: &[f64]) -> Result<Self, String> {
        if !(4..=7).contains(&args.len()) {
            return Err("AM expects sa, oc, fm and fc, then optional td, phasec and phasem".into());
        }
        if args[2] < 0. || args[3] < 0. {
            return Err("AM frequencies must be nonnegative".into());
        }
        // The phases of ngspice 42 differ from its manual: the last one serves both waves.
        if args.iter().skip(5).any(|&phase| phase != 0.) {
            return Err("AM phases are not supported, because simulators disagree on them".into());
        }
        let get = |i: usize| args.get(i).copied();
        Ok(Self::Am {
            dc_offset: 0.,
            amplitude: args[0],
            offset: args[1],
            mod_frequency: args[2],
            carrier_frequency: args[3],
            delay: get(4).unwrap_or(0.),
            carrier_phase: get(5).unwrap_or(0.),
            mod_phase: get(6).unwrap_or(0.),
        })
    }

    fn pwl(args: &[f64]) -> Result<Self, String> {
        if args.len() < 2 || !args.len().is_multiple_of(2) {
            return Err("PWL expects at least one (time, value) pair".into());
        }
        let points: Vec<(f64, f64)> = args.chunks_exact(2).map(|p| (p[0], p[1])).collect();
        if points.windows(2).any(|w| w[1].0 < w[0].0) {
            return Err("PWL times must not decrease".into());
        }
        Ok(Self::Pwl { points })
    }

    /// Value before t = 0, from which a circuit starts.
    pub fn start(&self, defaults: Defaults) -> f64 {
        self.piece(0., true, defaults).at(0.)
    }

    /// Value at a time in seconds. At a step after t = 0 it is the later one.
    pub fn at(&self, t: f64, defaults: Defaults) -> f64 {
        self.piece(t, t <= 0., defaults).at(t)
    }

    /// The piece at a time, which at a corner is the one that ends there if `before`.
    pub fn piece(&self, t: f64, before: bool, defaults: Defaults) -> Piece {
        let past = |time: f64, end: f64| if before { time > end } else { time >= end };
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
                if past(t, delay) {
                    Piece::Sine {
                        offset,
                        amplitude,
                        speed: TAU * frequency.unwrap_or_else(|| defaults.span.recip()),
                        phase,
                        damping,
                        start: delay,
                    }
                } else {
                    Piece::Constant(offset + amplitude * phase.sin())
                }
            }
            Self::Pulse { off, on, delay, .. } => {
                if !past(t, delay) {
                    return Piece::Constant(off);
                }
                let mut start = self.cycle(t);
                let corners = self.corners(defaults);
                if !past(t, start) {
                    start -= corners[4];
                }
                let [_, top, bend, bottom, _] = corners.map(|corner| start + corner);
                if !past(t, top) {
                    Piece::Line([start, off], [top, on])
                } else if !past(t, bend) {
                    Piece::Constant(on)
                } else if !past(t, bottom) {
                    Piece::Line([bend, on], [bottom, off])
                } else {
                    Piece::Constant(off)
                }
            }
            Self::Exp {
                initial,
                pulsed,
                rise_delay,
                rise_tau,
                fall_delay,
                fall_tau,
            } => {
                let td1 = rise_delay.unwrap_or(defaults.edge);
                let tau1 = rise_tau.unwrap_or(defaults.edge);
                let td2 = fall_delay.unwrap_or(td1 + defaults.edge);
                let tau2 = fall_tau.unwrap_or(defaults.edge);
                if !past(t, td1) {
                    Piece::Constant(initial)
                } else if !past(t, td2) {
                    Piece::Exp {
                        initial,
                        pulsed,
                        td1,
                        tau1,
                        td2,
                        tau2: None,
                    }
                } else {
                    Piece::Exp {
                        initial,
                        pulsed,
                        td1,
                        tau1,
                        td2,
                        tau2: Some(tau2),
                    }
                }
            }
            Self::Sffm {
                offset,
                amplitude,
                carrier_frequency,
                mod_index,
                signal_frequency,
                carrier_phase,
                signal_phase,
            } => Piece::Sffm {
                offset,
                amplitude,
                carrier_omega: TAU * carrier_frequency.unwrap_or_else(|| defaults.span.recip()),
                mod_index,
                signal_omega: TAU * signal_frequency.unwrap_or_else(|| defaults.span.recip()),
                carrier_phase: carrier_phase.to_radians(),
                signal_phase: signal_phase.to_radians(),
            },
            Self::Am {
                dc_offset,
                amplitude,
                offset,
                mod_frequency,
                carrier_frequency,
                delay,
                carrier_phase,
                mod_phase,
            } => {
                if past(t, delay) {
                    Piece::Am {
                        dc_offset,
                        amplitude,
                        offset,
                        mod_omega: TAU * mod_frequency,
                        carrier_omega: TAU * carrier_frequency,
                        delay,
                        carrier_phase: carrier_phase.to_radians(),
                        mod_phase: mod_phase.to_radians(),
                    }
                } else {
                    Piece::Constant(dc_offset)
                }
            }
            Self::Pwl { ref points } => {
                // A binary search keeps the long tables of sampled decks cheap.
                let next = points.partition_point(|&(time, _)| past(t, time));
                match (next.checked_sub(1).map(|i| points[i]), points.get(next)) {
                    (Some((t0, v0)), Some(&(t1, v1))) => Piece::Line([t0, v0], [t1, v1]),
                    (Some((_, end)), None) | (None, Some(&(_, end))) => Piece::Constant(end),
                    (None, None) => Piece::Constant(0.),
                }
            }
        }
    }

    /// The course that this waveform settles to, for an analysis in which all repeats after
    /// `period` seconds, or why it does not repeat.
    ///
    /// A delay moves into the periods before t = 0. A frequency becomes the whole number of
    /// cycles that it is next to. A pulse without a period, or a table that ends within the
    /// period, repeats what it does there.
    pub fn steady(&self, period: f64) -> Result<Self, &'static str> {
        const APART: &str = "does not repeat after the period of the analysis";
        let early = |delay: f64| delay - (delay / period).ceil() * period;
        // Beyond this the last and the first value of a sine differ by a jump.
        let near = |cycles: f64| (cycles - cycles.round()).abs() <= 1e-6 * cycles;
        let whole = |frequency: f64| {
            let cycles = frequency * period;
            let count = cycles.round();
            (frequency == 0. || (count > 0. && near(cycles)))
                .then_some(count / period)
                .ok_or(APART)
        };
        let whole_or_one = |frequency: Option<f64>| whole(frequency.unwrap_or(period.recip()));
        let mut steady = self.clone();
        match &mut steady {
            Self::Sin {
                amplitude,
                frequency,
                delay,
                damping,
                ..
            } => {
                if *amplitude != 0. {
                    if *damping != 0. {
                        return Err("decays, so it does not repeat");
                    }
                    *frequency = Some(whole_or_one(*frequency)?);
                    *delay = early(*delay);
                }
            }
            Self::Pulse {
                off,
                on,
                delay,
                period: own,
                ..
            } => {
                if on != off {
                    let cycles = period / own.unwrap_or(period);
                    if cycles.round() < 1. || !near(cycles) {
                        return Err(APART);
                    }
                    *own = Some(period / cycles.round());
                    *delay = early(*delay);
                }
            }
            Self::Exp {
                initial, pulsed, ..
            } => {
                if initial != pulsed {
                    return Err("does not repeat");
                }
            }
            Self::Sffm {
                amplitude,
                carrier_frequency,
                mod_index,
                signal_frequency,
                ..
            } => {
                if *amplitude != 0. {
                    *carrier_frequency = Some(whole_or_one(*carrier_frequency)?);
                    if *mod_index != 0. {
                        *signal_frequency = Some(whole_or_one(*signal_frequency)?);
                    }
                }
            }
            Self::Am {
                amplitude,
                mod_frequency,
                carrier_frequency,
                delay,
                ..
            } => {
                if *amplitude != 0. {
                    *mod_frequency = whole(*mod_frequency)?;
                    *carrier_frequency = whole(*carrier_frequency)?;
                    *delay = early(*delay);
                }
            }
            Self::Pwl { points } => {
                let last = points.last().map_or((0., 0.), |point| *point);
                let after = |(t, v): &(f64, f64)| *t > period * (1. + 1e-9) && *v != last.1;
                let first_after = points.iter().position(|(t, _)| *t > period * (1. + 1e-9));
                let before = first_after.and_then(|at| points.get(at.checked_sub(1)?));
                if points.iter().any(after) || before.is_some_and(|(_, v)| *v != last.1) {
                    return Err("goes on after the period of the analysis");
                }
            }
        }
        Ok(steady)
    }

    /// Bound on the magnitude over a period, as [`Piece::size`] gives it.
    pub fn largest(&self, period: f64, defaults: Defaults) -> f64 {
        let (mut from, mut largest) = (0., 0.);
        while from < period {
            let to = self.corner(from + 1e-12 * period, defaults).min(period);
            let piece = self.piece(from + 0.5 * (to - from), false, defaults);
            largest = f64::max(largest, piece.size());
            from = to;
        }
        largest
    }

    /// Mean over the period of a waveform that [`steady`](Self::steady) has made.
    pub fn mean(&self, period: f64, defaults: Defaults) -> f64 {
        // Equal steps give the mean of a sum of sines below the sampling rate exactly.
        let sampled = |fastest: f64| {
            let count = (2. * fastest * period).ceil().clamp(16., 1e6);
            let piece = self.piece(0.5 * period, false, defaults);
            let values = (0..count as usize).map(|n| piece.at(period * n as f64 / count));
            values.sum::<f64>() / count
        };
        match self {
            Self::Sin {
                offset,
                amplitude,
                frequency,
                phase,
                ..
            } => match frequency {
                Some(0.) => offset + amplitude * phase.to_radians().sin(),
                _ => *offset,
            },
            Self::Sffm {
                carrier_frequency,
                mod_index,
                signal_frequency,
                ..
            } => {
                // Beyond the index by this much the sidebands are below the rounding.
                let bands = mod_index.abs() + 20. + 2. * mod_index.abs().cbrt();
                sampled(carrier_frequency.unwrap_or(0.) + bands * signal_frequency.unwrap_or(0.))
            }
            Self::Am {
                mod_frequency,
                carrier_frequency,
                ..
            } => sampled(mod_frequency + carrier_frequency),
            Self::Exp { .. } | Self::Pulse { .. } | Self::Pwl { .. } => {
                // The value in the middle is the mean of a straight line.
                let (mut from, mut area) = (0., 0.);
                while from < period {
                    let to = self.corner(from + 1e-12 * period, defaults).min(period);
                    let middle = from + 0.5 * (to - from);
                    area += self.piece(middle, false, defaults).at(middle) * (to - from);
                    from = to;
                }
                area / period
            }
        }
    }

    /// Time from one pulse to the next, for a waveform that has one.
    pub fn period(&self) -> Option<f64> {
        match *self {
            Self::Pulse { period, .. } => period,
            _ => None,
        }
    }

    /// First corner after `t`, or infinity.
    pub fn corner(&self, t: f64, defaults: Defaults) -> f64 {
        match *self {
            Self::Sin { delay, .. } if delay > t => delay,
            Self::Sin { .. } => f64::INFINITY,
            Self::Pulse { delay, .. } if delay > t => delay,
            Self::Pulse { .. } => {
                let start = self.cycle(t);
                let corners = self.corners(defaults);
                let period = corners[4];
                // Those of the next cycle count when rounding puts `t` at the end of one.
                let mut later = [start, start + period].into_iter().flat_map(|start| {
                    let inside = corners.into_iter().filter(move |&corner| corner <= period);
                    inside.map(move |corner| start + corner)
                });
                later.find(|&corner| corner > t).unwrap_or(f64::INFINITY)
            }
            Self::Exp {
                rise_delay,
                fall_delay,
                ..
            } => {
                let td1 = rise_delay.unwrap_or(defaults.edge);
                let td2 = fall_delay.unwrap_or(td1 + defaults.edge);
                if td1 > t {
                    td1
                } else if td2 > t {
                    td2
                } else {
                    f64::INFINITY
                }
            }
            Self::Sffm { .. } => f64::INFINITY,
            Self::Am { delay, .. } if delay > t => delay,
            Self::Am { .. } => f64::INFINITY,
            Self::Pwl { ref points } => points
                .get(points.partition_point(|&(time, _)| time <= t))
                .map_or(f64::INFINITY, |&(time, _)| time),
        }
    }

    /// Times of the corners of a pulse after the start of its cycle, the period last. Those
    /// beyond the period do not occur.
    fn corners(&self, defaults: Defaults) -> [f64; 5] {
        let Self::Pulse {
            rise,
            fall,
            width,
            period,
            ..
        } = *self
        else {
            return [f64::INFINITY; 5];
        };
        let top = rise.unwrap_or(defaults.edge);
        let bend = top + width.unwrap_or(defaults.span);
        let bottom = bend + fall.unwrap_or(defaults.edge);
        [0., top, bend, bottom, period.unwrap_or(f64::INFINITY)]
    }

    /// Start of the pulse cycle that holds `t`, up to rounding.
    fn cycle(&self, t: f64) -> f64 {
        let Self::Pulse { delay, period, .. } = *self else {
            return 0.;
        };
        period.map_or(delay, |period| {
            delay + ((t - delay) / period).floor() * period
        })
    }
}

#[cfg(test)]
mod tests {
    use super::{Defaults, Unit, Waveform};

    const D: Defaults = Defaults {
        edge: 1e-6,
        span: 0.2,
    };

    fn parse(text: &str) -> Waveform {
        let tokens: Vec<&str> = text.split_whitespace().collect();
        Waveform::parse(&tokens, Unit::Volt).unwrap().0
    }

    fn close(actual: f64, expected: f64) {
        assert!((actual - expected).abs() <= 1e-12, "{actual} vs {expected}");
    }

    #[test]
    fn means_over_a_period_match_closed_forms() {
        let mean = |text: &str| parse(text).steady(1e-3).unwrap().mean(1e-3, D);
        close(mean("SIN(0.25 2 3k 1u 0 30)"), 0.25);
        close(mean("SIN(0.25 2 0 0 0 30)"), 1.25);
        // Trapezoids of half the sum of top and bottom, also with a delay and several cycles.
        close(mean("PULSE(-1 3 0.9m 10u 30u 100u 1m)"), -1. + 4. * 0.12);
        close(mean("PULSE(-1 3 0.9m 1u 3u 10u 100u)"), -1. + 4. * 0.12);
        close(mean("PWL(0 0 0.5m 2 1m 0)"), 1.);
        // The mean of sin(6000t·2π + 2 sin(1000t·2π)) is J6(2), here with the sign of n = -6.
        close(
            mean("SFFM(0.5 1 6k 2 1k 90)"),
            0.5 + 0.001_202_428_971_789_993,
        );
        // Equal frequencies leave half the product.
        close(mean("AM(1 2 5k 5k 0)"), 0.5);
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

    #[test]
    fn a_pulse_without_a_period_comes_once() {
        let w = parse("PULSE(0 1 0 1m 1m 10m)");
        close(w.at(5e-3, D), 1.);
        // The span is no period either.
        for t in [0.02, 0.2, 0.205, 10.] {
            close(w.at(t, D), 0.);
        }
        assert_eq!(w.corner(0.02, D), f64::INFINITY);
        let open = parse("PULSE(0 1)");
        close(open.at(0.2, D), 1.);
    }

    #[test]
    fn exp_follows_ngspice_rise_and_fall() {
        let w = parse("EXP(0 5 1m 2m 6m 3m)");
        close(w.at(0., D), 0.);
        close(w.at(1e-3, D), 0.);
        let v_rise = 5. * (1. - (-2e-3_f64 / 2e-3).exp());
        close(w.at(3e-3, D), v_rise);
        let t = 8e-3_f64;
        let v_fall =
            5. * (1. - (-(t - 1e-3) / 2e-3).exp()) - 5. * (1. - (-(t - 6e-3) / 3e-3).exp());
        close(w.at(t, D), v_fall);
        assert_eq!(w.corner(0., D), 1e-3);
        assert_eq!(w.corner(1e-3, D), 6e-3);
        assert_eq!(w.corner(6e-3, D), f64::INFINITY);
    }

    #[test]
    fn omitted_exp_times_and_a_fast_fall() {
        let w = parse("EXP(0 5)");
        // The rise begins one edge after zero, as in ngspice, and the fall one edge later.
        close(w.at(1e-6, D), 0.);
        close(w.at(2e-6, D), 5. * (1. - (-1_f64).exp()));
        assert_eq!((w.corner(0., D), w.corner(1e-6, D)), (1e-6, 2e-6));
        let fast = parse("EXP(1 5 0 20 3 .1)");
        let low = fast.at(4., D);
        assert!(low < -2., "{low}");
        assert!(fast.piece(4., false, D).size() >= low.abs());
    }

    #[test]
    fn sffm_and_am_match_analytic_values_and_slopes() {
        let sffm = parse("SFFM(0.5 2 1k 1.5 100 30 45)");
        let wc = std::f64::consts::TAU * 1e3;
        let ws = std::f64::consts::TAU * 100.;
        let pc = 30_f64.to_radians();
        let ps = 45_f64.to_radians();
        let t = 1.2e-3_f64;
        let want = 0.5 + 2. * (wc * t + pc + 1.5 * (ws * t + ps).sin()).sin();
        close(sffm.at(t, D), want);
        let h = 1e-8;
        let fd = (sffm.at(t + h, D) - sffm.at(t - h, D)) / (2. * h);
        let slope = sffm.piece(t, false, D).slope(t);
        assert!(
            (fd - slope).abs() <= 1e-3 * slope.abs().max(1.),
            "{fd} vs {slope}"
        );

        let am = parse("AM(2 1 100 1k 1m 0 0)");
        close(am.at(0.5e-3, D), 0.);
        assert_eq!(am.corner(0., D), 1e-3);
        assert_eq!(am.corner(1e-3, D), f64::INFINITY);
        let t_am = 1.25e-3_f64;
        let u = t_am - 1e-3;
        let want_am = 2. * (1. + (ws * u).sin()) * (wc * u).sin();
        close(am.at(t_am, D), want_am);
        let fd_am = (am.at(t_am + h, D) - am.at(t_am - h, D)) / (2. * h);
        let slope_am = am.piece(t_am, false, D).slope(t_am);
        assert!(
            (fd_am - slope_am).abs() <= 1e-3 * slope_am.abs().max(1.),
            "{fd_am} vs {slope_am}"
        );
    }
}
