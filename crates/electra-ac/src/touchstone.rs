//! Touchstone (`.s1p`, `.s2p` and `.sNp`) scattering-parameter parser, writer, and network checks.
//!
//! Every record begins on a line of its own, as the format requires, so a file with another
//! number of ports is refused. A frequency of zero is a valid point. The noise parameters that
//! can follow the network data of a two-port are checked for their form and left out.
//!
//! Frequencies and port reference impedances are typed with Aequitas SI quantities
//! ([`Frequency`] and [`ElectricalImpedance`]).
use crate::{Complex64, ElectricalImpedance, Frequency};
use std::error::Error;
use std::fmt;

mod calibration;
pub use calibration::SolStandards;
mod codec;
mod mixed;
mod network;
mod parameters;
mod spectrum;
mod validation;
mod writer;

pub(crate) use spectrum::matrix_max_singular_value;
use validation::{check_freq, check_reference, finite};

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

/// One-port Touchstone (`.s1p`) scattering-parameter table.
#[derive(Clone, Debug, PartialEq)]
pub struct Touchstone1P {
    /// Real positive port reference impedance.
    pub reference: ElectricalImpedance,
    /// `(frequency, S11)` samples ordered by strictly increasing frequency.
    pub points: Vec<(Frequency, Complex64)>,
}

/// Two-port Touchstone (`.s2p`) scattering-parameter table.
#[derive(Clone, Debug, PartialEq)]
pub struct Touchstone2P {
    /// Real positive port reference impedance (shared by both ports).
    pub reference: ElectricalImpedance,
    /// `(frequency, [[S11, S12], [S21, S22]])` samples ordered by strictly increasing frequency.
    pub points: Vec<(Frequency, [[Complex64; 2]; 2])>,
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
