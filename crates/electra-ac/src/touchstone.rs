//! Touchstone (`.s1p`, `.s2p` and `.sNp`) scattering-parameter parser, writer, and network checks.
//!
//! Every record begins on a line of its own, as the format requires, so a file with another
//! number of ports is refused. A frequency of zero is a valid point. The noise parameters that
//! can follow the network data of a two-port are checked for their form and left out.
//!
//! Frequencies and port reference impedances are typed with Aequitas SI quantities
//! ([`Frequency`] and [`ElectricalImpedance`]).
use crate::{
    AmplitudeLevel, Complex64, Dimensionless, ElectricConductance, ElectricalImpedance, Frequency,
    Neper, interconnect::Line,
};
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

    /// Decimal exponent of [`FreqUnit::factor`].
    const fn exponent(self) -> i32 {
        match self {
            Self::Hz => 0,
            Self::KHz => 3,
            Self::MHz => 6,
            Self::GHz => 9,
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
        // Zero has a level of minus infinity.
        let level = self == Self::Db && a == f64::NEG_INFINITY;
        if !(a.is_finite() || level) || !b.is_finite() {
            return None;
        }
        let z = match self {
            Self::Ri => Complex64::new(a, b),
            // A negative magnitude turns the angle by half a turn.
            Self::Ma => {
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
                let db = 20. * mag.log10();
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
    /// Frequencies must be finite and not negative.
    NegativeFrequency,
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
            Self::NegativeFrequency => "frequency must be finite and not negative",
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

/// Lines without their comments and without the mark that some editors put before a text.
fn cards(source: &str) -> impl Iterator<Item = &str> {
    let source = source.strip_prefix('\u{feff}').unwrap_or(source);
    let bare = source
        .lines()
        .map(|line| line.split('!').next().unwrap_or("").trim());
    bare.filter(|card| !card.is_empty())
}

/// Option line and the fields of every data line of a version 1 file.
fn tokenize(source: &str) -> Result<(Options, Vec<Vec<&str>>), TouchstoneError> {
    let mut opts = None;
    let mut lines = Vec::new();
    for stripped in cards(source) {
        if stripped.starts_with('#') {
            // The first option line holds. One after data would change what was read.
            if opts.is_none() {
                if !lines.is_empty() {
                    return Err(TouchstoneError::InvalidOption);
                }
                opts = Some(parse_option_line(stripped)?);
            }
            continue;
        }
        if stripped.starts_with('[') {
            return Err(TouchstoneError::InvalidOption);
        }
        lines.push(stripped.split_ascii_whitespace().collect());
    }
    Ok((opts.unwrap_or_default(), lines))
}

/// Join the lines of each record of `stride` fields. A record begins and ends with a line.
///
/// `noise` tells whether noise parameters can follow, which begin where a line of five fields
/// does not raise the frequency.
fn records<'a>(
    lines: &[Vec<&'a str>],
    stride: usize,
    noise: bool,
) -> Result<Vec<Vec<&'a str>>, TouchstoneError> {
    let mut found: Vec<Vec<&str>> = Vec::new();
    let mut open: Vec<&str> = Vec::with_capacity(stride);
    for (at, line) in lines.iter().enumerate() {
        if noise
            && open.is_empty()
            && line.len() == 5
            && let Some(last) = found.last()
        {
            let first = parse_float(line[0])?;
            if first <= parse_float(last[0])? {
                return check_noise(&lines[at..]).map(|()| found);
            }
        }
        // A frequency and pairs begin a record, and only whole pairs continue it.
        if line.len() % 2 != usize::from(open.is_empty()) {
            return Err(TouchstoneError::MalformedData);
        }
        open.extend(line);
        if open.len() > stride {
            return Err(TouchstoneError::MalformedData);
        }
        if open.len() == stride {
            found.push(std::mem::replace(&mut open, Vec::with_capacity(stride)));
        }
    }
    if open.is_empty() {
        Ok(found)
    } else {
        Err(TouchstoneError::MalformedData)
    }
}

/// Check the form of the noise parameters, five numbers a line with rising frequencies.
fn check_noise(lines: &[Vec<&str>]) -> Result<(), TouchstoneError> {
    let mut before = None;
    for line in lines {
        if line.len() != 5 {
            return Err(TouchstoneError::MalformedData);
        }
        let values: Vec<f64> = line
            .iter()
            .map(|token| parse_float(token))
            .collect::<Result<_, _>>()?;
        check_freq(values[0], before)?;
        before = Some(values[0]);
    }
    Ok(())
}

fn parse_float(tok: &str) -> Result<f64, TouchstoneError> {
    let v = tok
        .parse::<f64>()
        .map_err(|_| TouchstoneError::MalformedData)?;
    v.is_finite()
        .then_some(v)
        .ok_or(TouchstoneError::MalformedData)
}

/// Read a number that may be the level of zero.
fn parse_value(tok: &str) -> Result<f64, TouchstoneError> {
    tok.parse().map_err(|_| TouchstoneError::MalformedData)
}

/// Read a frequency in hertz. The unit moves the decimal exponent, which is exact.
fn parse_frequency(tok: &str, unit: FreqUnit) -> Result<f64, TouchstoneError> {
    parse_float(tok)?;
    let (digits, exponent) = tok.split_once(['e', 'E']).unwrap_or((tok, "0"));
    let exponent: i32 = exponent
        .parse()
        .map_err(|_| TouchstoneError::MalformedData)?;
    let shifted = exponent
        .checked_add(unit.exponent())
        .ok_or(TouchstoneError::MalformedData)?;
    parse_float(&format!("{digits}e{shifted}"))
}

/// Write a frequency so that [`parse_frequency`] gives the same number.
fn format_frequency(frequency: Frequency, unit: FreqUnit) -> String {
    let text = format!("{:e}", frequency.into_base());
    let (digits, exponent) = text.split_once('e').unwrap_or((&text, "0"));
    let exponent = exponent.parse::<i32>().unwrap_or(0) - unit.exponent();
    if exponent == 0 {
        digits.into()
    } else {
        format!("{digits}e{exponent}")
    }
}

/// Refuse to write what [`TouchstoneNP::parse`] would not read.
fn check_table<'a>(
    references: impl IntoIterator<Item = ElectricalImpedance>,
    ports: usize,
    points: impl IntoIterator<Item = (Frequency, &'a [Complex64])>,
    format: DataFormat,
) -> io::Result<()> {
    let check = || {
        let mut count = 0;
        for reference in references {
            check_reference(reference)?;
            count += 1;
        }
        if count != ports || ports == 0 {
            return Err(TouchstoneError::InvalidReference);
        }
        let mut before = None;
        for (frequency, matrix) in points {
            check_freq(frequency.into_base(), before)?;
            before = Some(frequency.into_base());
            // The magnitude of a finite value can leave the range of numbers.
            let readable = |z: &Complex64| {
                let (a, b) = format.encode(*z);
                format.decode(a, b).is_some()
            };
            if matrix.len() != ports * ports || !matrix.iter().all(readable) {
                return Err(TouchstoneError::MalformedData);
            }
        }
        before.map(|_| ()).ok_or(TouchstoneError::Empty)
    };
    check().map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))
}

fn finite(matrix: &[Complex64]) -> bool {
    matrix.iter().all(|z| z.re.is_finite() && z.im.is_finite())
}

fn write_options(
    out: &mut impl Write,
    unit: FreqUnit,
    format: DataFormat,
    reference: ElectricalImpedance,
) -> io::Result<()> {
    let (unit, format) = (unit.as_str(), format.as_str());
    writeln!(out, "# {unit} S {format} R {}", reference.into_base())
}

/// Write one record of a frequency and its matrix elements.
fn write_record<'a>(
    out: &mut impl Write,
    frequency: Frequency,
    unit: FreqUnit,
    format: DataFormat,
    elements: impl IntoIterator<Item = &'a Complex64>,
) -> io::Result<()> {
    write!(out, "{}", format_frequency(frequency, unit))?;
    for &z in elements {
        let (a, b) = format.encode(z);
        write!(out, " {a} {b}")?;
    }
    writeln!(out)
}

fn check_reference(reference: ElectricalImpedance) -> Result<f64, TouchstoneError> {
    let z0 = reference.into_base();
    (z0.is_finite() && z0 > 0.)
        .then_some(z0)
        .ok_or(TouchstoneError::InvalidReference)
}

fn check_freq(f_hz: f64, prev: Option<f64>) -> Result<Frequency, TouchstoneError> {
    if !f_hz.is_finite() || f_hz < 0. {
        return Err(TouchstoneError::NegativeFrequency);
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
        let (reference, points) = parse_v1(source, 1)?;
        Ok(Self {
            reference,
            points: points.into_iter().map(|(f, s)| (f, s[0])).collect(),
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

    /// Renormalize `S11` to a new real positive port reference impedance `new_reference`.
    #[must_use]
    pub fn renormalize(&self, new_reference: ElectricalImpedance) -> Option<Self> {
        let z0 = self.reference.into_base();
        let z1 = new_reference.into_base();
        if !(z0.is_finite() && z0 > 0. && z1.is_finite() && z1 > 0.) {
            return None;
        }
        let gamma = (z1 - z0) / (z1 + z0);
        let one = Complex64::new(1., 0.);
        let mut points = Vec::with_capacity(self.points.len());
        for &(f, s) in &self.points {
            let denom = one - s * gamma;
            if denom.re.hypot(denom.im) <= 1e-15 {
                return None;
            }
            let s_new = (s - Complex64::new(gamma, 0.)) / denom;
            if !(s_new.re.is_finite() && s_new.im.is_finite()) {
                return None;
            }
            points.push((f, s_new));
        }
        Some(Self {
            reference: new_reference,
            points,
        })
    }

    /// Write a Touchstone v1 `.s1p` document.
    pub fn write(
        &self,
        freq_unit: FreqUnit,
        format: DataFormat,
        out: &mut impl Write,
    ) -> io::Result<()> {
        let points = self.points.iter();
        let points = points.map(|(f, z)| (*f, std::slice::from_ref(z)));
        check_table([self.reference], 1, points, format)?;
        write_options(out, freq_unit, format, self.reference)?;
        for (freq, s11) in &self.points {
            write_record(out, *freq, freq_unit, format, [s11])?;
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
        let (reference, points) = parse_v1(source, 2)?;
        let square = |s: Vec<Complex64>| [[s[0], s[1]], [s[2], s[3]]];
        Ok(Self {
            reference,
            points: points.into_iter().map(|(f, s)| (f, square(s))).collect(),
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
        self.points.iter().all(|(_, [[s11, s12], [s21, s22]])| {
            // Larger eigenvalue of the Hermitian matrix of S. Its form loses no digits where
            // both are equal, as for a network without losses.
            let square = |z: &Complex64| z.re * z.re + z.im * z.im;
            let (a, d) = (square(s11) + square(s21), square(s12) + square(s22));
            let c = s11.conj() * *s12 + s21.conj() * *s22;
            let spread = (0.5 * (a - d)).hypot(c.re.hypot(c.im));
            (0.5 * (a + d) + spread).sqrt() <= limit
        })
    }

    /// Maximum reciprocity mismatch `|S12 - S21|` across all frequency points. Not a number
    /// if a parameter is none.
    #[must_use]
    pub fn max_reciprocity_error(&self) -> f64 {
        largest(self.points.iter().map(|(_, s)| s[0][1] - s[1][0]))
    }

    /// Write a Touchstone v1 `.s2p` document using the standard `freq S11 S21 S12 S22` ordering.
    pub fn write(
        &self,
        freq_unit: FreqUnit,
        format: DataFormat,
        out: &mut impl Write,
    ) -> io::Result<()> {
        let points = self.points.iter();
        check_table(
            [self.reference; 2],
            2,
            points.map(|(f, z)| (*f, z.as_flattened())),
            format,
        )?;
        write_options(out, freq_unit, format, self.reference)?;
        for (freq, [[s11, s12], [s21, s22]]) in &self.points {
            write_record(out, *freq, freq_unit, format, [s11, s21, s12, s22])?;
        }
        Ok(())
    }

    /// Cascade `self` followed by `rhs` using the exact Redheffer star product.
    pub fn cascade(&self, rhs: &Self) -> Result<Self, TouchstoneError> {
        check_pair_compat(self, rhs)?;
        let one = Complex64::new(1., 0.);
        let mut points = Vec::with_capacity(self.points.len());
        for (&(f, a), &(_, b)) in self.points.iter().zip(&rhs.points) {
            let d = one - a[1][1] * b[0][0];
            if d.re.hypot(d.im) <= 1e-15 {
                return Err(TouchstoneError::MalformedData);
            }
            let s11 = a[0][0] + a[0][1] * b[0][0] * a[1][0] / d;
            let s21 = b[1][0] * a[1][0] / d;
            let s12 = a[0][1] * b[0][1] / d;
            let s22 = b[1][1] + b[1][0] * a[1][1] * b[0][1] / d;
            points.push((f, [[s11, s12], [s21, s22]]));
        }
        Ok(Self {
            reference: self.reference,
            points,
        })
    }

    /// Remove `fixture` from the left (port 1) side of `self` via transfer-matrix inversion
    /// `T_dut = T_fixture^{-1} T_meas`.
    pub fn deembed_left(&self, fixture: &Self) -> Result<Self, TouchstoneError> {
        check_pair_compat(self, fixture)?;
        let mut points = Vec::with_capacity(self.points.len());
        for (&(f, meas), &(_, fix)) in self.points.iter().zip(&fixture.points) {
            let t_meas = s_to_t(meas).ok_or(TouchstoneError::MalformedData)?;
            let t_fix = s_to_t(fix).ok_or(TouchstoneError::MalformedData)?;
            let t_inv = inv_2x2(t_fix).ok_or(TouchstoneError::MalformedData)?;
            let t_dut = mul_2x2(t_inv, t_meas);
            let s_dut = t_to_s(t_dut).ok_or(TouchstoneError::MalformedData)?;
            points.push((f, s_dut));
        }
        Ok(Self {
            reference: self.reference,
            points,
        })
    }

    /// Remove `fixture` from the right (port 2) side of `self` via transfer-matrix inversion
    /// `T_dut = T_meas T_fixture^{-1}`.
    pub fn deembed_right(&self, fixture: &Self) -> Result<Self, TouchstoneError> {
        check_pair_compat(self, fixture)?;
        let mut points = Vec::with_capacity(self.points.len());
        for (&(f, meas), &(_, fix)) in self.points.iter().zip(&fixture.points) {
            let t_meas = s_to_t(meas).ok_or(TouchstoneError::MalformedData)?;
            let t_fix = s_to_t(fix).ok_or(TouchstoneError::MalformedData)?;
            let t_inv = inv_2x2(t_fix).ok_or(TouchstoneError::MalformedData)?;
            let t_dut = mul_2x2(t_meas, t_inv);
            let s_dut = t_to_s(t_dut).ok_or(TouchstoneError::MalformedData)?;
            points.push((f, s_dut));
        }
        Ok(Self {
            reference: self.reference,
            points,
        })
    }

    /// Renormalize both ports to `new_reference` using the exact Kurokawa power-wave transform.
    #[must_use]
    pub fn renormalize(&self, new_reference: ElectricalImpedance) -> Option<Self> {
        let np = TouchstoneNP::from(self.clone()).renormalize(&[new_reference, new_reference])?;
        let points = np
            .points
            .into_iter()
            .map(|(f, m)| (f, [[m[0], m[1]], [m[2], m[3]]]))
            .collect();
        Some(Self {
            reference: new_reference,
            points,
        })
    }
}

/// One frequency sample of a mixed-mode 4-port scattering matrix (`[[SDD, SDC], [SCD, SCC]]`).
#[derive(Clone, Debug, PartialEq)]
pub struct MixedModePoint {
    /// Sample frequency.
    pub frequency: Frequency,
    /// Differential-to-differential 2×2 block `[[SDD11, SDD12], [SDD21, SDD22]]`.
    pub sdd: [[Complex64; 2]; 2],
    /// Common-to-differential mode-conversion 2×2 block.
    pub sdc: [[Complex64; 2]; 2],
    /// Differential-to-common mode-conversion 2×2 block.
    pub scd: [[Complex64; 2]; 2],
    /// Common-to-common 2×2 block.
    pub scc: [[Complex64; 2]; 2],
}

/// Mixed-mode 4-port scattering-parameter network derived from a single-ended 4-port [`TouchstoneNP`].
#[derive(Clone, Debug, PartialEq)]
pub struct MixedMode4P {
    /// Differential-mode reference impedance (`2 * Z0`).
    pub differential_reference: ElectricalImpedance,
    /// Common-mode reference impedance (`Z0 / 2`).
    pub common_reference: ElectricalImpedance,
    /// Frequency-by-frequency mixed-mode blocks.
    pub points: Vec<MixedModePoint>,
}

impl MixedMode4P {
    /// Transform back to a single-ended 4-port [`TouchstoneNP`] with port pairing `(pair1, pair2)`.
    pub fn to_single_ended(
        &self,
        pair1: (usize, usize),
        pair2: (usize, usize),
    ) -> Result<TouchstoneNP, TouchstoneError> {
        let perm = validate_port_pairs(pair1, pair2)?;
        let z0 = ElectricalImpedance::from_base(0.5 * self.differential_reference.into_base());
        check_reference(z0)?;
        let mut points = Vec::with_capacity(self.points.len());
        for pt in &self.points {
            let mut smm = [Complex64::new(0., 0.); 16];
            for r in 0..2 {
                for c in 0..2 {
                    smm[r * 4 + c] = pt.sdd[r][c];
                    smm[r * 4 + (c + 2)] = pt.sdc[r][c];
                    smm[(r + 2) * 4 + c] = pt.scd[r][c];
                    smm[(r + 2) * 4 + (c + 2)] = pt.scc[r][c];
                }
            }
            // Inverse Bockelman-Eisenstadt transform: S_perm = M^T * S_mm * M.
            let m = mixed_mode_matrix();
            let mt = transpose_4x4(m);
            let s_perm = mul_4x4(mt, mul_4x4_right(smm, m));
            let mut s = vec![Complex64::new(0., 0.); 16];
            for i in 0..4 {
                for j in 0..4 {
                    s[perm[i] * 4 + perm[j]] = s_perm[i * 4 + j];
                }
            }
            points.push((pt.frequency, s));
        }
        Ok(TouchstoneNP {
            ports: 4,
            references: vec![z0; 4],
            points,
        })
    }

    /// Extract the differential-mode 2-port network (`SDD`) referenced to `2 * Z0`.
    #[must_use]
    pub fn to_differential_2p(&self) -> Touchstone2P {
        Touchstone2P {
            reference: self.differential_reference,
            points: self
                .points
                .iter()
                .map(|pt| (pt.frequency, pt.sdd))
                .collect(),
        }
    }

    /// Extract the common-mode 2-port network (`SCC`) referenced to `Z0 / 2`.
    #[must_use]
    pub fn to_common_2p(&self) -> Touchstone2P {
        Touchstone2P {
            reference: self.common_reference,
            points: self
                .points
                .iter()
                .map(|pt| (pt.frequency, pt.scc))
                .collect(),
        }
    }

    /// Differential insertion loss (`-20 log10 |SDD21|`) as an [`AmplitudeLevel`].
    #[must_use]
    pub fn differential_insertion_loss(&self) -> Vec<(Frequency, AmplitudeLevel)> {
        self.points
            .iter()
            .map(|pt| {
                let mag = pt.sdd[1][0].re.hypot(pt.sdd[1][0].im);
                let level = -AmplitudeLevel::from_ratio(
                    Dimensionless::from_base(mag),
                    Dimensionless::from_base(1.),
                )
                .unwrap_or_else(|| AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY));
                (pt.frequency, level)
            })
            .collect()
    }

    /// Differential return loss (`-20 log10 |SDD11|`) as an [`AmplitudeLevel`].
    #[must_use]
    pub fn differential_return_loss(&self) -> Vec<(Frequency, AmplitudeLevel)> {
        self.points
            .iter()
            .map(|pt| {
                let mag = pt.sdd[0][0].re.hypot(pt.sdd[0][0].im);
                let level = -AmplitudeLevel::from_ratio(
                    Dimensionless::from_base(mag),
                    Dimensionless::from_base(1.),
                )
                .unwrap_or_else(|| AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY));
                (pt.frequency, level)
            })
            .collect()
    }

    /// Differential-to-common mode conversion (`20 log10 |SCD21|`) as an [`AmplitudeLevel`].
    #[must_use]
    pub fn mode_conversion(&self) -> Vec<(Frequency, AmplitudeLevel)> {
        self.points
            .iter()
            .map(|pt| {
                let mag = pt.scd[1][0].re.hypot(pt.scd[1][0].im);
                let level = AmplitudeLevel::from_ratio(
                    Dimensionless::from_base(mag),
                    Dimensionless::from_base(1.),
                )
                .unwrap_or_else(|| AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY));
                (pt.frequency, level)
            })
            .collect()
    }
}

fn check_pair_compat(a: &Touchstone2P, b: &Touchstone2P) -> Result<(), TouchstoneError> {
    check_reference(a.reference)?;
    check_reference(b.reference)?;
    let za = a.reference.into_base();
    let zb = b.reference.into_base();
    if (za - zb).abs() > 1e-12 * za.max(zb) {
        return Err(TouchstoneError::InvalidReference);
    }
    if a.points.len() != b.points.len() {
        return Err(TouchstoneError::MalformedData);
    }
    for ((fa, _), (fb, _)) in a.points.iter().zip(&b.points) {
        let ha = fa.into_base();
        let hb = fb.into_base();
        if (ha - hb).abs() > 1e-12 * ha.max(hb) {
            return Err(TouchstoneError::MalformedData);
        }
    }
    Ok(())
}

fn s_to_t(s: [[Complex64; 2]; 2]) -> Option<[[Complex64; 2]; 2]> {
    let s21 = s[1][0];
    if s21.re.hypot(s21.im) <= 1e-15 {
        return None;
    }
    let det = s[0][0] * s[1][1] - s[0][1] * s21;
    Some([
        [-det / s21, s[0][0] / s21],
        [-s[1][1] / s21, Complex64::new(1., 0.) / s21],
    ])
}

fn t_to_s(t: [[Complex64; 2]; 2]) -> Option<[[Complex64; 2]; 2]> {
    let t22 = t[1][1];
    if t22.re.hypot(t22.im) <= 1e-15 {
        return None;
    }
    let det = t[0][0] * t22 - t[0][1] * t[1][0];
    Some([
        [t[0][1] / t22, det / t22],
        [Complex64::new(1., 0.) / t22, -t[1][0] / t22],
    ])
}

fn mul_2x2(a: [[Complex64; 2]; 2], b: [[Complex64; 2]; 2]) -> [[Complex64; 2]; 2] {
    [
        [
            a[0][0] * b[0][0] + a[0][1] * b[1][0],
            a[0][0] * b[0][1] + a[0][1] * b[1][1],
        ],
        [
            a[1][0] * b[0][0] + a[1][1] * b[1][0],
            a[1][0] * b[0][1] + a[1][1] * b[1][1],
        ],
    ]
}

fn inv_2x2(a: [[Complex64; 2]; 2]) -> Option<[[Complex64; 2]; 2]> {
    let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    if det.re.hypot(det.im) <= 1e-15 {
        return None;
    }
    Some([
        [a[1][1] / det, -a[0][1] / det],
        [-a[1][0] / det, a[0][0] / det],
    ])
}

fn validate_port_pairs(
    pair1: (usize, usize),
    pair2: (usize, usize),
) -> Result<[usize; 4], TouchstoneError> {
    let perm = [pair1.0, pair1.1, pair2.0, pair2.1];
    let mut seen = [false; 4];
    for &p in &perm {
        if p >= 4 || seen[p] {
            return Err(TouchstoneError::InvalidOption);
        }
        seen[p] = true;
    }
    Ok(perm)
}

fn mixed_mode_matrix() -> [f64; 16] {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    [
        s, -s, 0., 0., // D1
        0., 0., s, -s, // D2
        s, s, 0., 0., // C1
        0., 0., s, s, // C2
    ]
}

fn transpose_4x4(m: [f64; 16]) -> [f64; 16] {
    let mut out = [0.; 16];
    for r in 0..4 {
        for c in 0..4 {
            out[c * 4 + r] = m[r * 4 + c];
        }
    }
    out
}

fn mul_4x4(a: [f64; 16], b: [Complex64; 16]) -> [Complex64; 16] {
    let mut out = [Complex64::new(0., 0.); 16];
    for r in 0..4 {
        for c in 0..4 {
            let mut sum = Complex64::new(0., 0.);
            for k in 0..4 {
                sum += b[k * 4 + c] * a[r * 4 + k];
            }
            out[r * 4 + c] = sum;
        }
    }
    out
}

fn mul_4x4_right(a: [Complex64; 16], b: [f64; 16]) -> [Complex64; 16] {
    let mut out = [Complex64::new(0., 0.); 16];
    for r in 0..4 {
        for c in 0..4 {
            let mut sum = Complex64::new(0., 0.);
            for k in 0..4 {
                sum += a[r * 4 + k] * b[k * 4 + c];
            }
            out[r * 4 + c] = sum;
        }
    }
    out
}

/// Matrix storage layout for Touchstone v2.0 `[Matrix Format]`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum MatrixFormat {
    /// Full `N × N` matrix stored row-major.
    #[default]
    Full,
    /// Lower triangle stored row-by-row (`j <= i`), mirrored symmetrically.
    Lower,
    /// Upper triangle stored row-by-row (`j >= i`), mirrored symmetrically.
    Upper,
}

impl MatrixFormat {
    /// Touchstone v2 keyword for this layout.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Full => "Full",
            Self::Lower => "Lower",
            Self::Upper => "Upper",
        }
    }

    fn parse(token: &str) -> Option<Self> {
        if token.eq_ignore_ascii_case("Full") {
            Some(Self::Full)
        } else if token.eq_ignore_ascii_case("Lower") {
            Some(Self::Lower)
        } else if token.eq_ignore_ascii_case("Upper") {
            Some(Self::Upper)
        } else {
            None
        }
    }
}

/// Two-port column ordering for Touchstone v2.0 `[Two-Port Data Order]`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TwoPortOrder {
    /// Standard Touchstone v1 order: `S11 S21 S12 S22`.
    #[default]
    S21S12,
    /// Row-major order: `S11 S12 S21 S22`.
    S12S21,
}

/// General N-port Touchstone (v1 `.sNp` and v2.0) scattering-parameter network.
#[derive(Clone, Debug, PartialEq)]
pub struct TouchstoneNP {
    /// Number of ports `N >= 1`.
    pub ports: usize,
    /// Per-port real positive reference impedances (length `ports`).
    pub references: Vec<ElectricalImpedance>,
    /// `(frequency, S)` samples where `S` is row-major of length `ports * ports`.
    pub points: Vec<(Frequency, Vec<Complex64>)>,
}

impl From<Touchstone1P> for TouchstoneNP {
    fn from(t: Touchstone1P) -> Self {
        Self {
            ports: 1,
            references: vec![t.reference],
            points: t.points.into_iter().map(|(f, s)| (f, vec![s])).collect(),
        }
    }
}

impl From<Touchstone2P> for TouchstoneNP {
    fn from(t: Touchstone2P) -> Self {
        Self {
            ports: 2,
            references: vec![t.reference, t.reference],
            points: t
                .points
                .into_iter()
                .map(|(f, s)| (f, vec![s[0][0], s[0][1], s[1][0], s[1][1]]))
                .collect(),
        }
    }
}

impl TouchstoneNP {
    /// Parse a Touchstone v1 `.sNp` file (using `v1_ports`) or a Touchstone v2.0 file
    /// (whose `[Number of Ports]` header overrides `v1_ports`).
    pub fn parse(source: &str, v1_ports: usize) -> Result<Self, TouchstoneError> {
        let is_v2 = cards(source).any(|card| card.to_ascii_lowercase().starts_with("[version]"));
        if is_v2 {
            Self::parse_v2(source)
        } else {
            Self::parse_v1(source, v1_ports)
        }
    }

    fn parse_v1(source: &str, ports: usize) -> Result<Self, TouchstoneError> {
        if ports == 0 {
            return Err(TouchstoneError::InvalidOption);
        }
        let (reference, points) = parse_v1(source, ports)?;
        Ok(Self {
            ports,
            references: vec![reference; ports],
            points,
        })
    }

    fn parse_v2(source: &str) -> Result<Self, TouchstoneError> {
        /// What the lines without a keyword hold.
        #[derive(PartialEq)]
        enum Section {
            Head,
            Reference,
            Information,
            Network,
            Noise,
        }
        let mut opts = None;
        let mut ports: Option<usize> = None;
        let mut expected_freqs: Option<usize> = None;
        let mut matrix_format = MatrixFormat::Full;
        let mut order = None;
        let mut references: Vec<ElectricalImpedance> = Vec::new();
        let mut section = Section::Head;
        let mut lines: Vec<Vec<&str>> = Vec::new();
        let mut noise: Vec<Vec<&str>> = Vec::new();
        let count = |text: &str| {
            text.parse::<usize>()
                .map_err(|_| TouchstoneError::InvalidOption)
        };
        let mut refer = |text: &str| {
            for token in text.split_ascii_whitespace() {
                let reference = ElectricalImpedance::from_base(parse_float(token)?);
                check_reference(reference)?;
                references.push(reference);
            }
            Ok::<_, TouchstoneError>(())
        };

        for stripped in cards(source) {
            let keyword = stripped.strip_prefix('[').map(|rest| {
                let (key, value) = rest.split_once(']').ok_or(TouchstoneError::InvalidOption)?;
                Ok::<_, TouchstoneError>((key.trim().to_ascii_lowercase(), value.trim()))
            });
            if section == Section::Information {
                if matches!(&keyword, Some(Ok((key, _))) if key == "end information") {
                    section = Section::Head;
                }
                continue;
            }
            if let Some(keyword) = keyword {
                let (key, val) = keyword?;
                let before = std::mem::replace(&mut section, Section::Head);
                match key.as_str() {
                    "version" if val.starts_with("2.") => {}
                    "number of ports" => ports = Some(count(val)?),
                    "number of frequencies" => expected_freqs = Some(count(val)?),
                    "two-port data order" => {
                        order = Some(match val {
                            "21_12" => TwoPortOrder::S21S12,
                            "12_21" => TwoPortOrder::S12S21,
                            _ => return Err(TouchstoneError::InvalidOption),
                        });
                    }
                    "matrix format" => {
                        matrix_format =
                            MatrixFormat::parse(val).ok_or(TouchstoneError::InvalidOption)?;
                    }
                    "reference" => {
                        refer(val)?;
                        section = Section::Reference;
                    }
                    "network data" if val.is_empty() => section = Section::Network,
                    "end" => break,
                    "number of noise frequencies" => {}
                    "noise data" if val.is_empty() => section = Section::Noise,
                    "begin information" if before != Section::Network => {
                        section = Section::Information;
                    }
                    // Another keyword, such as the order of mixed modes, changes the data.
                    _ => return Err(TouchstoneError::InvalidOption),
                }
                continue;
            }
            if stripped.starts_with('#') {
                if opts.is_none() {
                    if !lines.is_empty() {
                        return Err(TouchstoneError::InvalidOption);
                    }
                    opts = Some(parse_option_line(stripped)?);
                }
                continue;
            }
            let fields = || stripped.split_ascii_whitespace().collect();
            match section {
                Section::Network => lines.push(fields()),
                Section::Noise => noise.push(fields()),
                Section::Reference => refer(stripped)?,
                Section::Head | Section::Information => {
                    return Err(TouchstoneError::MalformedData);
                }
            }
        }

        let opts = opts.unwrap_or_default();
        let ports = ports
            .filter(|ports| *ports > 0)
            .ok_or(TouchstoneError::InvalidOption)?;
        if lines.is_empty() {
            return Err(TouchstoneError::Empty);
        }
        // The format demands the order of a two-port, and files with either exist.
        let order = match order {
            Some(order) => order,
            None if ports == 2 => return Err(TouchstoneError::InvalidOption),
            None => TwoPortOrder::S21S12,
        };
        check_noise(&noise)?;
        let points = decode_points(
            &lines,
            ports,
            opts.freq_unit,
            opts.format,
            matrix_format,
            order,
        )?;
        if let Some(expect) = expected_freqs
            && points.len() != expect
        {
            return Err(TouchstoneError::MalformedData);
        }
        if references.is_empty() {
            // The data have shown that so many ports exist.
            references = vec![ElectricalImpedance::from_base(opts.reference); ports];
        } else if references.len() != ports {
            return Err(TouchstoneError::InvalidReference);
        }
        Ok(Self {
            ports,
            references,
            points,
        })
    }

    /// Write a Touchstone v2.0 `.sNp` document.
    pub fn write_v2(
        &self,
        freq_unit: FreqUnit,
        format: DataFormat,
        matrix_format: MatrixFormat,
        out: &mut impl Write,
    ) -> io::Result<()> {
        let n = self.ports;
        let points = self.points.iter();
        check_table(
            self.references.iter().copied(),
            n,
            points.map(|(f, z)| (*f, z.as_slice())),
            format,
        )?;
        let mirrored = |matrix: &[Complex64]| {
            (0..n).all(|row| (0..row).all(|col| matrix[row * n + col] == matrix[col * n + row]))
        };
        if matrix_format != MatrixFormat::Full && !self.points.iter().all(|(_, z)| mirrored(z)) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "half of a matrix cannot hold a network that is not reciprocal",
            ));
        }
        writeln!(out, "[Version] 2.0")?;
        write_options(out, freq_unit, format, self.references[0])?;
        writeln!(out, "[Number of Ports] {n}")?;
        if n == 2 {
            writeln!(out, "[Two-Port Data Order] 21_12")?;
        }
        writeln!(out, "[Number of Frequencies] {}", self.points.len())?;
        write!(out, "[Reference]")?;
        for r in &self.references {
            write!(out, " {}", r.into_base())?;
        }
        writeln!(out)?;
        if n > 1 && matrix_format != MatrixFormat::Full {
            writeln!(out, "[Matrix Format] {}", matrix_format.as_str())?;
        }
        writeln!(out, "[Network Data]")?;
        let places = places(n, matrix_format, TwoPortOrder::S21S12);
        for (freq, matrix) in &self.points {
            let element = |&(row, column): &(usize, usize)| &matrix[row * n + column];
            write_record(out, *freq, freq_unit, format, places.iter().map(element))?;
        }
        writeln!(out, "[End]")
    }

    /// Largest singular value of `S(f)` across all tabulated frequencies and the frequency
    /// where it occurs (`None` if empty or non-finite).
    #[must_use]
    pub fn max_singular_value(&self) -> Option<(f64, Frequency)> {
        let n = self.ports;
        let mut worst: Option<(f64, Frequency)> = None;
        for &(freq, ref s) in &self.points {
            if !finite(s) {
                return None;
            }
            let sv = matrix_max_singular_value(n, s);
            if !sv.is_finite() {
                return None;
            }
            if worst.is_none_or(|(best, _)| sv > best) {
                worst = Some((sv, freq));
            }
        }
        worst
    }

    /// True if the largest singular value of `S(f)` is at most `1 + tol` at every frequency.
    #[must_use]
    pub fn is_passive(&self, tol: f64) -> bool {
        let limit = 1. + tol.max(0.);
        self.points.is_empty() || self.max_singular_value().is_some_and(|(sv, _)| sv <= limit)
    }

    /// Maximum reciprocity mismatch `|S_ij - S_ji|` across all `i < j` and all frequencies.
    #[must_use]
    pub fn max_reciprocity_error(&self) -> f64 {
        let n = self.ports;
        let pairs = move |i: usize| (i + 1..n).map(move |j| (i * n + j, j * n + i));
        largest(self.points.iter().flat_map(|(_, s)| {
            let pairs = (0..n).flat_map(pairs);
            pairs.map(|(upper, lower)| s[upper] - s[lower])
        }))
    }

    /// Convert scattering parameters to impedance parameters `Z = R^{1/2} (I+S)(I-S)^{-1} R^{1/2}`.
    #[must_use]
    pub fn to_z_parameters(&self) -> Option<Vec<(Frequency, Vec<ElectricalImpedance<Complex64>>)>> {
        self.immittance(1., f64::sqrt, ElectricalImpedance::from_base)
    }

    /// Convert scattering parameters to admittance parameters `Y = R^{-1/2} (I-S)(I+S)^{-1} R^{-1/2}`.
    #[must_use]
    pub fn to_y_parameters(&self) -> Option<Vec<(Frequency, Vec<ElectricConductance<Complex64>>)>> {
        self.immittance(-1., |r| r.sqrt().recip(), ElectricConductance::from_base)
    }

    /// Transform a single-ended 4-port network into mixed-mode `[[SDD, SDC], [SCD, SCC]]` form
    /// using the orthogonal Bockelman-Eisenstadt transform.
    pub fn to_mixed_mode(
        &self,
        pair1: (usize, usize),
        pair2: (usize, usize),
    ) -> Result<MixedMode4P, TouchstoneError> {
        if self.ports != 4 || self.references.len() != 4 {
            return Err(TouchstoneError::InvalidOption);
        }
        let perm = validate_port_pairs(pair1, pair2)?;
        let z0 = self.references[0].into_base();
        if !(z0.is_finite() && z0 > 0.) {
            return Err(TouchstoneError::InvalidReference);
        }
        for r in &self.references[1..] {
            let rv = r.into_base();
            if !(rv.is_finite() && rv > 0.) || (rv - z0).abs() > 1e-12 * z0.max(rv) {
                return Err(TouchstoneError::InvalidReference);
            }
        }
        let m = mixed_mode_matrix();
        let mt = transpose_4x4(m);
        let mut points = Vec::with_capacity(self.points.len());
        for (freq, s) in &self.points {
            let mut s_perm = [Complex64::new(0., 0.); 16];
            for i in 0..4 {
                for j in 0..4 {
                    s_perm[i * 4 + j] = s[perm[i] * 4 + perm[j]];
                }
            }
            let smm = mul_4x4(m, mul_4x4_right(s_perm, mt));
            let block = |r0: usize, c0: usize| {
                [
                    [smm[r0 * 4 + c0], smm[r0 * 4 + c0 + 1]],
                    [smm[(r0 + 1) * 4 + c0], smm[(r0 + 1) * 4 + c0 + 1]],
                ]
            };
            points.push(MixedModePoint {
                frequency: *freq,
                sdd: block(0, 0),
                sdc: block(0, 2),
                scd: block(2, 0),
                scc: block(2, 2),
            });
        }
        Ok(MixedMode4P {
            differential_reference: ElectricalImpedance::from_base(2. * z0),
            common_reference: ElectricalImpedance::from_base(0.5 * z0),
            points,
        })
    }

    /// Renormalize port reference impedances via the exact Kurokawa power-wave transform
    /// `S' = A^{-1} (S - Γ)(I - Γ S)^{-1} A`.
    #[must_use]
    pub fn renormalize(&self, new_refs: &[ElectricalImpedance]) -> Option<Self> {
        let n = self.ports;
        if new_refs.len() != n || self.references.len() != n {
            return None;
        }
        let mut gamma = Vec::with_capacity(n);
        let mut a_scale = Vec::with_capacity(n);
        for (old, new) in self.references.iter().zip(new_refs) {
            let z0 = old.into_base();
            let z1 = new.into_base();
            if !(z0.is_finite() && z0 > 0. && z1.is_finite() && z1 > 0.) {
                return None;
            }
            let g = (z1 - z0) / (z1 + z0);
            let a = (1. - g * g).sqrt();
            if !(a.is_finite() && a > 0.) {
                return None;
            }
            gamma.push(g);
            a_scale.push(a);
        }
        let mut points = Vec::with_capacity(self.points.len());
        for (freq, s) in &self.points {
            let mut left = vec![Complex64::new(0., 0.); n * n];
            let mut right = vec![Complex64::new(0., 0.); n * n];
            for i in 0..n {
                for j in 0..n {
                    let delta = if i == j { 1. } else { 0. };
                    left[i * n + j] = Complex64::new(delta, 0.) - s[i * n + j] * gamma[i];
                    right[i * n + j] = s[i * n + j] - Complex64::new(delta * gamma[i], 0.);
                }
            }
            let mut lt = transpose_c(n, &left);
            let mut rt = transpose_c(n, &right);
            solve_complex_multi(n, &mut lt, &mut rt)?;
            let mut s_new = transpose_c(n, &rt);
            for i in 0..n {
                for j in 0..n {
                    s_new[i * n + j] *= a_scale[j] / a_scale[i];
                }
            }
            points.push((*freq, s_new));
        }
        Some(Self {
            ports: n,
            references: new_refs.to_vec(),
            points,
        })
    }

    /// `D (I + sign S)(I - sign S)^{-1} D` with the diagonal `D` from the references.
    fn immittance<Q>(
        &self,
        sign: f64,
        scale: fn(f64) -> f64,
        wrap: fn(Complex64) -> Q,
    ) -> Option<Vec<(Frequency, Vec<Q>)>> {
        let n = self.ports;
        let scales = self.references.iter().map(|r| scale(r.into_base()));
        let scales: Vec<f64> = scales.collect();
        let convert = |(frequency, s): &(Frequency, Vec<Complex64>)| {
            let sum = |sign: f64| {
                let mut sum: Vec<_> = s.iter().map(|z| *z * sign).collect();
                for port in 0..n {
                    sum[port * (n + 1)] += Complex64::new(1., 0.);
                }
                // X (I - S) = I + S is solved in its transposed form.
                transpose_c(n, &sum)
            };
            let (mut left, mut right) = (sum(-sign), sum(sign));
            solve_complex_multi(n, &mut left, &mut right)?;
            let mut result = transpose_c(n, &right);
            for (row, values) in result.chunks_exact_mut(n).enumerate() {
                for (value, column) in values.iter_mut().zip(&scales) {
                    *value *= scales[row] * column;
                }
            }
            Some((*frequency, result.into_iter().map(wrap).collect()))
        };
        self.points.iter().map(convert).collect()
    }
}

/// Largest magnitude, which is not a number if one of them is none.
fn largest(values: impl Iterator<Item = Complex64>) -> f64 {
    values.map(|z| z.re.hypot(z.im)).fold(0., |worst, size| {
        if size.is_nan() || worst.is_nan() {
            f64::NAN
        } else {
            worst.max(size)
        }
    })
}

type Points = Vec<(Frequency, Vec<Complex64>)>;

/// Read a version 1 file as its reference and its matrices in the order of their rows.
fn parse_v1(source: &str, ports: usize) -> Result<(ElectricalImpedance, Points), TouchstoneError> {
    let (opts, lines) = tokenize(source)?;
    if lines.is_empty() {
        return Err(TouchstoneError::Empty);
    }
    let points = decode_points(
        &lines,
        ports,
        opts.freq_unit,
        opts.format,
        MatrixFormat::Full,
        TwoPortOrder::S21S12,
    )?;
    Ok((ElectricalImpedance::from_base(opts.reference), points))
}

/// Row and column of every element of a record, in its order.
fn places(ports: usize, format: MatrixFormat, order: TwoPortOrder) -> Vec<(usize, usize)> {
    if ports == 2 && format == MatrixFormat::Full && order == TwoPortOrder::S21S12 {
        return vec![(0, 0), (1, 0), (0, 1), (1, 1)];
    }
    let all = (0..ports).flat_map(|row| (0..ports).map(move |column| (row, column)));
    all.filter(|(row, column)| match format {
        MatrixFormat::Full => true,
        MatrixFormat::Lower => column <= row,
        MatrixFormat::Upper => column >= row,
    })
    .collect()
}

fn decode_points(
    lines: &[Vec<&str>],
    ports: usize,
    freq_unit: FreqUnit,
    format: DataFormat,
    matrix_format: MatrixFormat,
    order: TwoPortOrder,
) -> Result<Points, TouchstoneError> {
    // A number of ports beyond the data must not reserve memory.
    let fields: usize = lines.iter().map(Vec::len).sum();
    if ports.checked_mul(ports).is_none_or(|all| all > fields) {
        return Err(TouchstoneError::MalformedData);
    }
    let places = places(ports, matrix_format, order);
    let records = records(lines, 1 + 2 * places.len(), ports == 2)?;
    let mut points = Vec::with_capacity(records.len());
    let mut before = None;
    for record in records {
        let frequency = parse_frequency(record[0], freq_unit)?;
        let point = check_freq(frequency, before)?;
        before = Some(frequency);
        let mut matrix = vec![Complex64::new(0., 0.); ports * ports];
        for (&(row, column), pair) in places.iter().zip(record[1..].chunks_exact(2)) {
            let value = format
                .decode(parse_value(pair[0])?, parse_value(pair[1])?)
                .ok_or(TouchstoneError::MalformedData)?;
            matrix[row * ports + column] = value;
            if matrix_format != MatrixFormat::Full {
                matrix[column * ports + row] = value;
            }
        }
        points.push((point, matrix));
    }
    Ok(points)
}

fn transpose_c(n: usize, m: &[Complex64]) -> Vec<Complex64> {
    let mut out = vec![Complex64::new(0., 0.); n * n];
    for i in 0..n {
        for j in 0..n {
            out[j * n + i] = m[i * n + j];
        }
    }
    out
}

fn solve_complex_multi(n: usize, a: &mut [Complex64], b: &mut [Complex64]) -> Option<()> {
    for k in 0..n {
        let mut pivot = k;
        let mut best = a[k * n + k].re.hypot(a[k * n + k].im);
        for i in (k + 1)..n {
            let v = a[i * n + k].re.hypot(a[i * n + k].im);
            if v > best {
                best = v;
                pivot = i;
            }
        }
        if !best.is_finite() || best <= 1e-15 {
            return None;
        }
        if pivot != k {
            for j in 0..n {
                a.swap(k * n + j, pivot * n + j);
                b.swap(k * n + j, pivot * n + j);
            }
        }
        let diag = a[k * n + k];
        for i in (k + 1)..n {
            let factor = a[i * n + k] / diag;
            a[i * n + k] = Complex64::new(0., 0.);
            for j in (k + 1)..n {
                let v = a[k * n + j];
                a[i * n + j] -= factor * v;
            }
            for j in 0..n {
                let v = b[k * n + j];
                b[i * n + j] -= factor * v;
            }
        }
    }
    for k in (0..n).rev() {
        let diag = a[k * n + k];
        for col in 0..n {
            let mut sum = b[k * n + col];
            for j in (k + 1)..n {
                sum -= a[k * n + j] * b[j * n + col];
            }
            b[k * n + col] = sum / diag;
        }
    }
    Some(())
}

/// Largest singular value `σ_max(S)` of an `n × n` complex matrix via cyclic Jacobi
/// eigendecomposition of the real symmetric `2n × 2n` representation of `(S / scale)^H (S / scale)`.
pub(crate) fn matrix_max_singular_value(n: usize, s: &[Complex64]) -> f64 {
    if n == 0 || s.len() != n * n || !finite(s) {
        return f64::NAN;
    }
    let scale = s
        .iter()
        .map(|z| z.re.abs().max(z.im.abs()))
        .fold(0.0_f64, f64::max);
    if scale == 0.0 {
        return 0.0;
    }
    let m = 2 * n;
    let mut h = vec![0.; m * m];
    for i in 0..n {
        for j in 0..n {
            let mut sum = Complex64::new(0., 0.);
            for k in 0..n {
                let sik = s[k * n + i];
                let skj = s[k * n + j];
                let sik_s = Complex64::new(sik.re / scale, -sik.im / scale);
                let skj_s = Complex64::new(skj.re / scale, skj.im / scale);
                sum += sik_s * skj_s;
            }
            h[i * m + j] = sum.re;
            h[(i + n) * m + (j + n)] = sum.re;
            h[i * m + (j + n)] = -sum.im;
            h[(i + n) * m + j] = sum.im;
        }
    }
    let max_ev = jacobi_max_eigenvalue(m, &mut h);
    if max_ev.is_nan() {
        return f64::NAN;
    }
    max_ev.max(0.0).sqrt() * scale
}

/// Cyclic Jacobi eigensolver returning the largest eigenvalue of a real symmetric `n × n` matrix.
fn jacobi_max_eigenvalue(n: usize, a: &mut [f64]) -> f64 {
    let mut diag_scale = 0.0_f64;
    for i in 0..n {
        let d = a[i * n + i];
        if d.is_nan() {
            return f64::NAN;
        }
        diag_scale = diag_scale.max(d.abs());
    }
    let off_tol = 1e-14 * diag_scale.max(f64::MIN_POSITIVE);
    for _ in 0..(12 * n * n).max(32) {
        let mut p = 0;
        let mut q = 1;
        let mut max_off = 0_f64;
        for i in 0..n {
            for j in (i + 1)..n {
                let v = a[i * n + j].abs();
                if v.is_nan() {
                    return f64::NAN;
                }
                if v > max_off {
                    max_off = v;
                    p = i;
                    q = j;
                }
            }
        }
        if max_off <= off_tol {
            break;
        }
        let app = a[p * n + p];
        let aqq = a[q * n + q];
        let apq = a[p * n + q];
        let phi = 0.5 * (2. * apq).atan2(aqq - app);
        let (s, c) = phi.sin_cos();
        for i in 0..n {
            if i != p && i != q {
                let aip = a[i * n + p];
                let aiq = a[i * n + q];
                a[i * n + p] = c * aip - s * aiq;
                a[p * n + i] = a[i * n + p];
                a[i * n + q] = s * aip + c * aiq;
                a[q * n + i] = a[i * n + q];
            }
        }
        a[p * n + p] = c * c * app - 2. * s * c * apq + s * s * aqq;
        a[q * n + q] = s * s * app + 2. * s * c * apq + c * c * aqq;
        a[p * n + q] = 0.;
        a[q * n + p] = 0.;
    }
    let mut max_ev = f64::NEG_INFINITY;
    for i in 0..n {
        let v = a[i * n + i];
        if v.is_nan() {
            return f64::NAN;
        }
        if v > max_ev {
            max_ev = v;
        }
    }
    max_ev
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn r8_1_jacobi_propagates_diagonal_nan_and_handles_mixed_scale_singular_values() {
        let mut mat = [f64::NAN, 0.0, 0.0, 1.0];
        assert!(jacobi_max_eigenvalue(2, &mut mat).is_nan());

        let mixed = [
            Complex64::new(1e150, 0.0),
            Complex64::new(1e-150, 0.0),
            Complex64::new(1e-150, 0.0),
            Complex64::new(1e-150, 0.0),
        ];
        let sv = matrix_max_singular_value(2, &mixed);
        assert!(
            sv.is_finite() && (sv - 1e150).abs() / 1e150 < 1e-12,
            "expected sigma_max = 1e150 for mixed-scale matrix, got {sv}"
        );
    }
}
