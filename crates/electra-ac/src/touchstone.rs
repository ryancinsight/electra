//! Touchstone v1 (`.s1p` and `.s2p`) scattering-parameter parser, writer, and network checks.
//!
//! Frequencies and port reference impedances are typed with Aequitas SI quantities
//! ([`Frequency`] and [`ElectricalImpedance`]).
use crate::{Complex64, ElectricalImpedance, Frequency, interconnect::Line};
use std::error::Error;
use std::fmt;
use std::io::{self, Write};

/// Frequency scaling unit in a Touchstone `#` option line.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FreqUnit {
    /// Hertz (`1 Hz`).
    Hz,
    /// Kilohertz (`1e3 Hz`).
    KHz,
    /// Megahertz (`1e6 Hz`).
    MHz,
    /// Gigahertz (`1e9 Hz`, Touchstone v1 default).
    #[default]
    GHz,
}

impl FreqUnit {
    /// Multiplier that converts a value in this unit to hertz.
    #[must_use]
    pub const fn factor(self) -> f64 {
        match self {
            Self::Hz => 1.,
            Self::KHz => 1e3,
            Self::MHz => 1e6,
            Self::GHz => 1e9,
        }
    }

    /// Touchstone option keyword for this unit.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Hz => "HZ",
            Self::KHz => "KHZ",
            Self::MHz => "MHZ",
            Self::GHz => "GHZ",
        }
    }

    fn parse(token: &str) -> Option<Self> {
        if token.eq_ignore_ascii_case("HZ") {
            Some(Self::Hz)
        } else if token.eq_ignore_ascii_case("KHZ") {
            Some(Self::KHz)
        } else if token.eq_ignore_ascii_case("MHZ") {
            Some(Self::MHz)
        } else if token.eq_ignore_ascii_case("GHZ") {
            Some(Self::GHz)
        } else {
            None
        }
    }
}

/// Complex number encoding in a Touchstone `#` option line.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DataFormat {
    /// Real and imaginary parts (`RI`).
    Ri,
    /// Linear magnitude and angle in degrees (`MA`, Touchstone v1 default).
    #[default]
    Ma,
    /// Magnitude in decibels (`20 log10 |S|`) and angle in degrees (`DB`).
    Db,
}

impl DataFormat {
    /// Touchstone option keyword for this format.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Ri => "RI",
            Self::Ma => "MA",
            Self::Db => "DB",
        }
    }

    fn parse(token: &str) -> Option<Self> {
        if token.eq_ignore_ascii_case("RI") {
            Some(Self::Ri)
        } else if token.eq_ignore_ascii_case("MA") {
            Some(Self::Ma)
        } else if token.eq_ignore_ascii_case("DB") {
            Some(Self::Db)
        } else {
            None
        }
    }

    fn decode(self, a: f64, b: f64) -> Option<Complex64> {
        if !a.is_finite() || !b.is_finite() {
            return None;
        }
        let z = match self {
            Self::Ri => Complex64::new(a, b),
            Self::Ma => {
                if a < 0. {
                    return None;
                }
                let rad = b.to_radians();
                Complex64::new(a * rad.cos(), a * rad.sin())
            }
            Self::Db => {
                let mag = 10_f64.powf(a / 20.);
                let rad = b.to_radians();
                Complex64::new(mag * rad.cos(), mag * rad.sin())
            }
        };
        (z.re.is_finite() && z.im.is_finite()).then_some(z)
    }

    fn encode(self, z: Complex64) -> (f64, f64) {
        match self {
            Self::Ri => (z.re, z.im),
            Self::Ma => {
                let mag = z.re.hypot(z.im);
                let deg = if mag == 0. {
                    0.
                } else {
                    z.im.atan2(z.re).to_degrees()
                };
                (mag, deg)
            }
            Self::Db => {
                let mag = z.re.hypot(z.im);
                let db = if mag > 0. { 20. * mag.log10() } else { -300. };
                let deg = if mag == 0. {
                    0.
                } else {
                    z.im.atan2(z.re).to_degrees()
                };
                (db, deg)
            }
        }
    }
}

/// Failure while parsing or building a Touchstone network.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TouchstoneError {
    /// Invalid or malformed `#` option line.
    InvalidOption,
    /// Only scattering (`S`) parameters are supported.
    UnsupportedParameter,
    /// Reference impedance must be finite and strictly positive.
    InvalidReference,
    /// Data tokens were malformed, non-finite, or did not form complete records.
    MalformedData,
    /// Frequencies must be finite and strictly positive.
    NonPositiveFrequency,
    /// Frequencies must be strictly increasing.
    NonIncreasingFrequency,
    /// No frequency points were present.
    Empty,
}

impl fmt::Display for TouchstoneError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidOption => "invalid Touchstone option line",
            Self::UnsupportedParameter => "only S parameters are supported",
            Self::InvalidReference => "reference impedance must be finite and positive",
            Self::MalformedData => "malformed Touchstone data",
            Self::NonPositiveFrequency => "frequency must be finite and positive",
            Self::NonIncreasingFrequency => "frequencies must be strictly increasing",
            Self::Empty => "Touchstone file contains no frequency points",
        })
    }
}

impl Error for TouchstoneError {}

#[derive(Clone, Copy, Debug)]
struct Options {
    freq_unit: FreqUnit,
    format: DataFormat,
    reference: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            freq_unit: FreqUnit::GHz,
            format: DataFormat::Ma,
            reference: 50.,
        }
    }
}

fn parse_option_line(line: &str) -> Result<Options, TouchstoneError> {
    let mut opts = Options::default();
    let mut tokens = line[1..].split_ascii_whitespace();
    let mut seen_unit = false;
    let mut seen_param = false;
    let mut seen_format = false;
    let mut seen_r = false;
    while let Some(tok) = tokens.next() {
        if !seen_unit && let Some(unit) = FreqUnit::parse(tok) {
            opts.freq_unit = unit;
            seen_unit = true;
            continue;
        }
        if !seen_param
            && (tok.eq_ignore_ascii_case("S")
                || tok.eq_ignore_ascii_case("Y")
                || tok.eq_ignore_ascii_case("Z")
                || tok.eq_ignore_ascii_case("H")
                || tok.eq_ignore_ascii_case("G"))
        {
            if !tok.eq_ignore_ascii_case("S") {
                return Err(TouchstoneError::UnsupportedParameter);
            }
            seen_param = true;
            continue;
        }
        if !seen_format && let Some(fmt) = DataFormat::parse(tok) {
            opts.format = fmt;
            seen_format = true;
            continue;
        }
        if !seen_r && tok.eq_ignore_ascii_case("R") {
            let val = tokens
                .next()
                .ok_or(TouchstoneError::InvalidOption)?
                .parse::<f64>()
                .map_err(|_| TouchstoneError::InvalidReference)?;
            if !val.is_finite() || val <= 0. {
                return Err(TouchstoneError::InvalidReference);
            }
            opts.reference = val;
            seen_r = true;
            continue;
        }
        return Err(TouchstoneError::InvalidOption);
    }
    Ok(opts)
}

fn tokenize(source: &str) -> Result<(Options, Vec<&str>), TouchstoneError> {
    let mut opts = None;
    let mut tokens = Vec::new();
    for raw in source.lines() {
        let stripped = raw.split('!').next().unwrap_or("").trim();
        if stripped.is_empty() {
            continue;
        }
        if stripped.starts_with('#') {
            if opts.is_some() {
                return Err(TouchstoneError::InvalidOption);
            }
            opts = Some(parse_option_line(stripped)?);
            continue;
        }
        if stripped.starts_with('[') {
            return Err(TouchstoneError::InvalidOption);
        }
        tokens.extend(stripped.split_ascii_whitespace());
    }
    Ok((opts.unwrap_or_default(), tokens))
}

fn parse_float(tok: &str) -> Result<f64, TouchstoneError> {
    let v = tok
        .parse::<f64>()
        .map_err(|_| TouchstoneError::MalformedData)?;
    v.is_finite()
        .then_some(v)
        .ok_or(TouchstoneError::MalformedData)
}

fn check_reference(reference: ElectricalImpedance) -> Result<f64, TouchstoneError> {
    let z0 = reference.into_base();
    (z0.is_finite() && z0 > 0.)
        .then_some(z0)
        .ok_or(TouchstoneError::InvalidReference)
}

fn check_freq(f_hz: f64, prev: Option<f64>) -> Result<Frequency, TouchstoneError> {
    if !f_hz.is_finite() || f_hz <= 0. {
        return Err(TouchstoneError::NonPositiveFrequency);
    }
    if prev.is_some_and(|p| f_hz <= p) {
        return Err(TouchstoneError::NonIncreasingFrequency);
    }
    Ok(Frequency::from_base(f_hz))
}

/// One-port Touchstone (`.s1p`) scattering-parameter table.
#[derive(Clone, Debug, PartialEq)]
pub struct Touchstone1P {
    /// Real positive port reference impedance.
    pub reference: ElectricalImpedance,
    /// `(frequency, S11)` samples ordered by strictly increasing frequency.
    pub points: Vec<(Frequency, Complex64)>,
}

impl Touchstone1P {
    /// Parse a Touchstone v1 `.s1p` document.
    pub fn parse(source: &str) -> Result<Self, TouchstoneError> {
        let (opts, tokens) = tokenize(source)?;
        if tokens.is_empty() {
            return Err(TouchstoneError::Empty);
        }
        if !tokens.len().is_multiple_of(3) {
            return Err(TouchstoneError::MalformedData);
        }
        let mut points = Vec::with_capacity(tokens.len() / 3);
        let mut prev = None;
        for chunk in tokens.chunks_exact(3) {
            let f_hz = parse_float(chunk[0])? * opts.freq_unit.factor();
            let freq = check_freq(f_hz, prev)?;
            prev = Some(f_hz);
            let a = parse_float(chunk[1])?;
            let b = parse_float(chunk[2])?;
            let s11 = opts
                .format
                .decode(a, b)
                .ok_or(TouchstoneError::MalformedData)?;
            points.push((freq, s11));
        }
        Ok(Self {
            reference: ElectricalImpedance::from_base(opts.reference),
            points,
        })
    }

    /// Build a `.s1p` table from complex driving-point impedances `Z(f)` via
    /// `S11 = (Z - Z0) / (Z + Z0)`.
    pub fn from_impedances(
        reference: ElectricalImpedance,
        samples: &[(Frequency, ElectricalImpedance<Complex64>)],
    ) -> Result<Self, TouchstoneError> {
        let z0 = check_reference(reference)?;
        if samples.is_empty() {
            return Err(TouchstoneError::Empty);
        }
        let z0c = Complex64::from(z0);
        let mut points = Vec::with_capacity(samples.len());
        let mut prev = None;
        for &(freq, z_qty) in samples {
            let f_hz = freq.into_base();
            let f = check_freq(f_hz, prev)?;
            prev = Some(f_hz);
            let z = z_qty.into_base();
            if !z.re.is_finite() || !z.im.is_finite() {
                return Err(TouchstoneError::MalformedData);
            }
            let s11 = (z - z0c) / (z + z0c);
            if !s11.re.is_finite() || !s11.im.is_finite() {
                return Err(TouchstoneError::MalformedData);
            }
            points.push((f, s11));
        }
        Ok(Self { reference, points })
    }

    /// True if `|S11| <= 1 + tol` at every frequency point.
    #[must_use]
    pub fn is_passive(&self, tol: f64) -> bool {
        let limit = 1. + tol.max(0.);
        self.points
            .iter()
            .all(|&(_, s11)| s11.re.hypot(s11.im) <= limit)
    }

    /// Write a Touchstone v1 `.s1p` document.
    pub fn write(
        &self,
        freq_unit: FreqUnit,
        format: DataFormat,
        out: &mut impl Write,
    ) -> io::Result<()> {
        writeln!(
            out,
            "# {} S {} R {}",
            freq_unit.as_str(),
            format.as_str(),
            self.reference.into_base()
        )?;
        let scale = freq_unit.factor();
        for &(freq, s11) in &self.points {
            let (a, b) = format.encode(s11);
            writeln!(out, "{} {} {}", freq.into_base() / scale, a, b)?;
        }
        Ok(())
    }
}

/// Two-port Touchstone (`.s2p`) scattering-parameter table.
#[derive(Clone, Debug, PartialEq)]
pub struct Touchstone2P {
    /// Real positive port reference impedance (shared by both ports).
    pub reference: ElectricalImpedance,
    /// `(frequency, [[S11, S12], [S21, S22]])` samples ordered by strictly increasing frequency.
    pub points: Vec<(Frequency, [[Complex64; 2]; 2])>,
}

impl Touchstone2P {
    /// Parse a Touchstone v1 `.s2p` document.
    ///
    /// Follows the Touchstone v1 column order: `freq S11 S21 S12 S22`.
    pub fn parse(source: &str) -> Result<Self, TouchstoneError> {
        let (opts, tokens) = tokenize(source)?;
        if tokens.is_empty() {
            return Err(TouchstoneError::Empty);
        }
        if !tokens.len().is_multiple_of(9) {
            return Err(TouchstoneError::MalformedData);
        }
        let mut points = Vec::with_capacity(tokens.len() / 9);
        let mut prev = None;
        for chunk in tokens.chunks_exact(9) {
            let f_hz = parse_float(chunk[0])? * opts.freq_unit.factor();
            let freq = check_freq(f_hz, prev)?;
            prev = Some(f_hz);
            let pair = |i: usize| -> Result<Complex64, TouchstoneError> {
                let a = parse_float(chunk[i])?;
                let b = parse_float(chunk[i + 1])?;
                opts.format
                    .decode(a, b)
                    .ok_or(TouchstoneError::MalformedData)
            };
            let s11 = pair(1)?;
            let s21 = pair(3)?;
            let s12 = pair(5)?;
            let s22 = pair(7)?;
            points.push((freq, [[s11, s12], [s21, s22]]));
        }
        Ok(Self {
            reference: ElectricalImpedance::from_base(opts.reference),
            points,
        })
    }

    /// Evaluate uniform distributed [`Line`] models across their frequencies into a `.s2p` table.
    pub fn from_lines(
        reference: ElectricalImpedance,
        samples: &[(Frequency, Line)],
    ) -> Result<Self, TouchstoneError> {
        check_reference(reference)?;
        if samples.is_empty() {
            return Err(TouchstoneError::Empty);
        }
        let mut points = Vec::with_capacity(samples.len());
        let mut prev = None;
        for &(freq, line) in samples {
            let f_hz = freq.into_base();
            let f = check_freq(f_hz, prev)?;
            prev = Some(f_hz);
            let tp = line
                .at(f, reference)
                .ok_or(TouchstoneError::MalformedData)?;
            points.push((
                f,
                [
                    [tp.reflection, tp.transmission],
                    [tp.transmission, tp.reflection],
                ],
            ));
        }
        Ok(Self { reference, points })
    }

    /// True if the largest singular value of `S(f)` is at most `1 + tol` at every point.
    #[must_use]
    pub fn is_passive(&self, tol: f64) -> bool {
        let limit = 1. + tol.max(0.);
        self.points.iter().all(|&(_, s)| {
            let s11 = s[0][0];
            let s12 = s[0][1];
            let s21 = s[1][0];
            let s22 = s[1][1];
            let norm_sq = |z: Complex64| z.re * z.re + z.im * z.im;
            let frob2 = norm_sq(s11) + norm_sq(s12) + norm_sq(s21) + norm_sq(s22);
            let det = s11 * s22 - s12 * s21;
            let det2 = norm_sq(det);
            let disc = (frob2 * frob2 - 4. * det2).max(0.).sqrt();
            let sigma_max = (0.5 * (frob2 + disc)).sqrt();
            sigma_max <= limit
        })
    }

    /// Maximum reciprocity mismatch `|S12 - S21|` across all frequency points.
    #[must_use]
    pub fn max_reciprocity_error(&self) -> f64 {
        self.points
            .iter()
            .map(|&(_, s)| {
                let d = s[0][1] - s[1][0];
                d.re.hypot(d.im)
            })
            .fold(0., f64::max)
    }

    /// Write a Touchstone v1 `.s2p` document using the standard `freq S11 S21 S12 S22` ordering.
    pub fn write(
        &self,
        freq_unit: FreqUnit,
        format: DataFormat,
        out: &mut impl Write,
    ) -> io::Result<()> {
        writeln!(
            out,
            "# {} S {} R {}",
            freq_unit.as_str(),
            format.as_str(),
            self.reference.into_base()
        )?;
        let scale = freq_unit.factor();
        for &(freq, s) in &self.points {
            let (a11, b11) = format.encode(s[0][0]);
            let (a21, b21) = format.encode(s[1][0]);
            let (a12, b12) = format.encode(s[0][1]);
            let (a22, b22) = format.encode(s[1][1]);
            writeln!(
                out,
                "{} {} {} {} {} {} {} {} {}",
                freq.into_base() / scale,
                a11,
                b11,
                a21,
                b21,
                a12,
                b12,
                a22,
                b22
            )?;
        }
        Ok(())
    }
}
