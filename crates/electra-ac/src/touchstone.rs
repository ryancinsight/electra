//! Touchstone (`.s1p`, `.s2p` and `.sNp`) scattering-parameter parser, writer, and network checks.
//!
//! Every record begins on a line of its own, as the format requires, so a file with another
//! number of ports is refused. A frequency of zero is a valid point. The noise parameters that
//! can follow the network data of a two-port are checked for their form and left out.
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

/// Option line and the fields of every data line of a version 1 file.
fn tokenize(source: &str) -> Result<(Options, Vec<Vec<&str>>), TouchstoneError> {
    let mut opts = None;
    let mut lines = Vec::new();
    for raw in source.lines() {
        let stripped = raw.split('!').next().unwrap_or("").trim();
        if stripped.is_empty() {
            continue;
        }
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
            if matrix.len() != ports * ports || !finite(matrix) {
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

    /// Write a Touchstone v1 `.s1p` document.
    pub fn write(
        &self,
        freq_unit: FreqUnit,
        format: DataFormat,
        out: &mut impl Write,
    ) -> io::Result<()> {
        let points = self.points.iter();
        let points = points.map(|(f, z)| (*f, std::slice::from_ref(z)));
        check_table([self.reference], 1, points)?;
        writeln!(
            out,
            "# {} S {} R {}",
            freq_unit.as_str(),
            format.as_str(),
            self.reference.into_base()
        )?;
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
        )?;
        writeln!(
            out,
            "# {} S {} R {}",
            freq_unit.as_str(),
            format.as_str(),
            self.reference.into_base()
        )?;
        for (freq, [[s11, s12], [s21, s22]]) in &self.points {
            write_record(out, *freq, freq_unit, format, [s11, s21, s12, s22])?;
        }
        Ok(())
    }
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
        let is_v2 = source.lines().any(|raw| {
            let s = raw.split('!').next().unwrap_or("").trim();
            s.starts_with('[') && s.to_ascii_lowercase().starts_with("[version]")
        });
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
        let mut opts = Options::default();
        let mut seen_opts = false;
        let mut ports: Option<usize> = None;
        let mut expected_freqs: Option<usize> = None;
        let mut matrix_format = MatrixFormat::Full;
        let mut order = TwoPortOrder::S21S12;
        let mut refs: Option<Vec<f64>> = None;
        let mut in_data = false;
        let mut lines: Vec<Vec<&str>> = Vec::new();
        let mut pending_key: Option<String> = None;

        for raw in source.lines() {
            let stripped = raw.split('!').next().unwrap_or("").trim();
            if stripped.is_empty() {
                continue;
            }
            if stripped.starts_with('[') {
                pending_key = None;
                let Some(close) = stripped.find(']') else {
                    return Err(TouchstoneError::InvalidOption);
                };
                let key = stripped[1..close].trim().to_ascii_lowercase();
                let val = stripped[close + 1..].trim();
                match key.as_str() {
                    "version" => {
                        if !val.starts_with("2.") {
                            return Err(TouchstoneError::InvalidOption);
                        }
                    }
                    "number of ports" => {
                        let p = val
                            .parse::<usize>()
                            .map_err(|_| TouchstoneError::InvalidOption)?;
                        if p == 0 {
                            return Err(TouchstoneError::InvalidOption);
                        }
                        ports = Some(p);
                    }
                    "number of frequencies" => {
                        expected_freqs = Some(
                            val.parse::<usize>()
                                .map_err(|_| TouchstoneError::InvalidOption)?,
                        );
                    }
                    "two-port data order" => {
                        order = if val == "21_12" {
                            TwoPortOrder::S21S12
                        } else if val == "12_21" {
                            TwoPortOrder::S12S21
                        } else {
                            return Err(TouchstoneError::InvalidOption);
                        };
                    }
                    "matrix format" => {
                        matrix_format =
                            MatrixFormat::parse(val).ok_or(TouchstoneError::InvalidOption)?;
                    }
                    "reference" => {
                        if val.is_empty() {
                            pending_key = Some("reference".to_owned());
                            refs = Some(Vec::new());
                        } else {
                            let mut rv = Vec::new();
                            for tok in val.split_ascii_whitespace() {
                                let z = parse_float(tok)?;
                                if z <= 0. {
                                    return Err(TouchstoneError::InvalidReference);
                                }
                                rv.push(z);
                            }
                            refs = Some(rv);
                        }
                    }
                    "network data" => in_data = true,
                    "end" => break,
                    "number of noise frequencies" | "noise data" => {
                        in_data = false;
                    }
                    "begin information" | "end information" => {}
                    // Another keyword, such as the order of mixed modes, changes the data.
                    _ => return Err(TouchstoneError::InvalidOption),
                }
                continue;
            }
            if stripped.starts_with('#') {
                if !seen_opts {
                    opts = parse_option_line(stripped)?;
                    seen_opts = true;
                }
                continue;
            }
            if in_data {
                lines.push(stripped.split_ascii_whitespace().collect());
            } else if pending_key.as_deref() == Some("reference") {
                let rv = refs.get_or_insert_with(Vec::new);
                for tok in stripped.split_ascii_whitespace() {
                    let z = parse_float(tok)?;
                    if z <= 0. {
                        return Err(TouchstoneError::InvalidReference);
                    }
                    rv.push(z);
                }
            }
        }

        let ports = ports.ok_or(TouchstoneError::InvalidOption)?;
        let references = match refs {
            Some(rv) => {
                if rv.len() != ports {
                    return Err(TouchstoneError::InvalidReference);
                }
                rv.into_iter().map(ElectricalImpedance::from_base).collect()
            }
            None => vec![ElectricalImpedance::from_base(opts.reference); ports],
        };
        if lines.is_empty() {
            return Err(TouchstoneError::Empty);
        }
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
        )?;
        writeln!(out, "[Version] 2.0")?;
        writeln!(
            out,
            "# {} S {} R {}",
            freq_unit.as_str(),
            format.as_str(),
            self.references.first().map_or(50., |r| r.into_base())
        )?;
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
        for (freq, matrix) in &self.points {
            let element = |(row, column): (usize, usize)| &matrix[row * n + column];
            let record = places(n, matrix_format, TwoPortOrder::S21S12);
            write_record(
                out,
                *freq,
                freq_unit,
                format,
                record.into_iter().map(element),
            )?;
        }
        writeln!(out, "[End]")
    }

    /// True if the largest singular value of `S(f)` is at most `1 + tol` at every frequency.
    #[must_use]
    pub fn is_passive(&self, tol: f64) -> bool {
        let limit_sq = (1. + tol.max(0.)).powi(2);
        let n = self.ports;
        self.points.iter().all(|(_, s)| {
            if !finite(s) {
                return false;
            }
            // Form real symmetric 2N x 2N matrix representing Hermitian S^H S.
            let m = 2 * n;
            let mut h = vec![0.; m * m];
            for i in 0..n {
                for j in 0..n {
                    let mut sum = Complex64::new(0., 0.);
                    for k in 0..n {
                        let sik = s[k * n + i];
                        let skj = s[k * n + j];
                        sum += Complex64::new(sik.re, -sik.im) * skj;
                    }
                    h[i * m + j] = sum.re;
                    h[(i + n) * m + (j + n)] = sum.re;
                    h[i * m + (j + n)] = -sum.im;
                    h[(i + n) * m + j] = sum.im;
                }
            }
            let max_eig = jacobi_max_eigenvalue(m, &mut h);
            max_eig <= limit_sq
        })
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
    pub fn to_z_parameters(&self) -> Option<Vec<(Frequency, Vec<Complex64>)>> {
        let n = self.ports;
        let sq: Vec<f64> = self
            .references
            .iter()
            .map(|r| r.into_base().sqrt())
            .collect();
        let mut out = Vec::with_capacity(self.points.len());
        for (freq, s) in &self.points {
            let mut a = vec![Complex64::new(0., 0.); n * n];
            let mut b = vec![Complex64::new(0., 0.); n * n];
            for i in 0..n {
                for j in 0..n {
                    let delta = if i == j { 1. } else { 0. };
                    a[i * n + j] = Complex64::new(delta, 0.) - s[i * n + j];
                    b[i * n + j] = Complex64::new(delta, 0.) + s[i * n + j];
                }
            }
            // Solve X (I - S) = (I + S) via transpose: (I - S)^T X^T = (I + S)^T.
            let mut at = transpose_c(n, &a);
            let mut bt = transpose_c(n, &b);
            solve_complex_multi(n, &mut at, &mut bt)?;
            let mut z = transpose_c(n, &bt);
            for i in 0..n {
                for j in 0..n {
                    z[i * n + j] *= sq[i] * sq[j];
                }
            }
            out.push((*freq, z));
        }
        Some(out)
    }

    /// Convert scattering parameters to admittance parameters `Y = R^{-1/2} (I-S)(I+S)^{-1} R^{-1/2}`.
    #[must_use]
    pub fn to_y_parameters(&self) -> Option<Vec<(Frequency, Vec<Complex64>)>> {
        let n = self.ports;
        let inv_sq: Vec<f64> = self
            .references
            .iter()
            .map(|r| r.into_base().sqrt().recip())
            .collect();
        let mut out = Vec::with_capacity(self.points.len());
        for (freq, s) in &self.points {
            let mut a = vec![Complex64::new(0., 0.); n * n];
            let mut b = vec![Complex64::new(0., 0.); n * n];
            for i in 0..n {
                for j in 0..n {
                    let delta = if i == j { 1. } else { 0. };
                    a[i * n + j] = Complex64::new(delta, 0.) + s[i * n + j];
                    b[i * n + j] = Complex64::new(delta, 0.) - s[i * n + j];
                }
            }
            let mut at = transpose_c(n, &a);
            let mut bt = transpose_c(n, &b);
            solve_complex_multi(n, &mut at, &mut bt)?;
            let mut y = transpose_c(n, &bt);
            for i in 0..n {
                for j in 0..n {
                    y[i * n + j] *= inv_sq[i] * inv_sq[j];
                }
            }
            out.push((*freq, y));
        }
        Some(out)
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

/// Cyclic Jacobi eigensolver returning the largest eigenvalue of a real symmetric `n × n` matrix.
fn jacobi_max_eigenvalue(n: usize, a: &mut [f64]) -> f64 {
    for _ in 0..(12 * n * n).max(32) {
        let mut p = 0;
        let mut q = 1;
        let mut max_off = 0_f64;
        for i in 0..n {
            for j in (i + 1)..n {
                let v = a[i * n + j].abs();
                if v > max_off {
                    max_off = v;
                    p = i;
                    q = j;
                }
            }
        }
        if max_off < 1e-14 {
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
    (0..n)
        .map(|i| a[i * n + i])
        .fold(f64::NEG_INFINITY, f64::max)
}
