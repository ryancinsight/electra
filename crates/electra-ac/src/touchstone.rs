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
        let (opts, tokens) = tokenize(source)?;
        if tokens.is_empty() {
            return Err(TouchstoneError::Empty);
        }
        let order = TwoPortOrder::S21S12;
        let points = decode_points(
            &tokens,
            ports,
            opts.freq_unit,
            opts.format,
            MatrixFormat::Full,
            order,
        )?;
        Ok(Self {
            ports,
            references: vec![ElectricalImpedance::from_base(opts.reference); ports],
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
        let mut tokens: Vec<&str> = Vec::new();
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
                    _ => {}
                }
                continue;
            }
            if stripped.starts_with('#') {
                if seen_opts {
                    return Err(TouchstoneError::InvalidOption);
                }
                opts = parse_option_line(stripped)?;
                seen_opts = true;
                continue;
            }
            if in_data {
                tokens.extend(stripped.split_ascii_whitespace());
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
        if tokens.is_empty() {
            return Err(TouchstoneError::Empty);
        }
        let points = decode_points(
            &tokens,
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
        let scale = freq_unit.factor();
        for (freq, mat) in &self.points {
            write!(out, "{}", freq.into_base() / scale)?;
            if n == 2 && matrix_format == MatrixFormat::Full {
                for &(r, c) in &[(0, 0), (1, 0), (0, 1), (1, 1)] {
                    let (a, b) = format.encode(mat[r * n + c]);
                    write!(out, " {a} {b}")?;
                }
            } else {
                for r in 0..n {
                    for c in 0..n {
                        let keep = match matrix_format {
                            MatrixFormat::Full => true,
                            MatrixFormat::Lower => c <= r,
                            MatrixFormat::Upper => c >= r,
                        };
                        if keep {
                            let (a, b) = format.encode(mat[r * n + c]);
                            write!(out, " {a} {b}")?;
                        }
                    }
                }
            }
            writeln!(out)?;
        }
        writeln!(out, "[End]")
    }

    /// True if the largest singular value of `S(f)` is at most `1 + tol` at every frequency.
    #[must_use]
    pub fn is_passive(&self, tol: f64) -> bool {
        let limit_sq = (1. + tol.max(0.)).powi(2);
        let n = self.ports;
        self.points.iter().all(|(_, s)| {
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
        let mut worst = 0_f64;
        for (_, s) in &self.points {
            for i in 0..n {
                for j in (i + 1)..n {
                    let d = s[i * n + j] - s[j * n + i];
                    worst = worst.max(d.re.hypot(d.im));
                }
            }
        }
        worst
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

fn decode_points(
    tokens: &[&str],
    ports: usize,
    freq_unit: FreqUnit,
    format: DataFormat,
    matrix_format: MatrixFormat,
    order: TwoPortOrder,
) -> Result<Vec<(Frequency, Vec<Complex64>)>, TouchstoneError> {
    let entries = match matrix_format {
        MatrixFormat::Full => ports * ports,
        MatrixFormat::Lower | MatrixFormat::Upper => ports * (ports + 1) / 2,
    };
    let stride = 1 + 2 * entries;
    if !tokens.len().is_multiple_of(stride) {
        return Err(TouchstoneError::MalformedData);
    }
    let mut points = Vec::with_capacity(tokens.len() / stride);
    let mut prev = None;
    for chunk in tokens.chunks_exact(stride) {
        let f_hz = parse_float(chunk[0])? * freq_unit.factor();
        let freq = check_freq(f_hz, prev)?;
        prev = Some(f_hz);
        let mut mat = vec![Complex64::new(0., 0.); ports * ports];
        let mut idx = 1usize;
        let mut next_c = || -> Result<Complex64, TouchstoneError> {
            let a = parse_float(chunk[idx])?;
            let b = parse_float(chunk[idx + 1])?;
            idx += 2;
            format.decode(a, b).ok_or(TouchstoneError::MalformedData)
        };
        if ports == 2 && matrix_format == MatrixFormat::Full && order == TwoPortOrder::S21S12 {
            mat[0] = next_c()?; // S11
            mat[2] = next_c()?; // S21
            mat[1] = next_c()?; // S12
            mat[3] = next_c()?; // S22
        } else {
            for r in 0..ports {
                for c in 0..ports {
                    let take = match matrix_format {
                        MatrixFormat::Full => true,
                        MatrixFormat::Lower => c <= r,
                        MatrixFormat::Upper => c >= r,
                    };
                    if take {
                        let z = next_c()?;
                        mat[r * ports + c] = z;
                        if matrix_format != MatrixFormat::Full && r != c {
                            mat[c * ports + r] = z;
                        }
                    }
                }
            }
        }
        points.push((freq, mat));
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
