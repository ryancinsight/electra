//! Board length in integer nanometres, with one bridge into SI metres.
use std::ops::{Add, AddAssign, Neg, Sub};

use aequitas::systems::si::dimensions;
use aequitas::systems::si::quantities::Length;
use aequitas::systems::si::units::{Meter, Millimeter, Nanometer};
use aequitas::unit::LinearUnit;
use aequitas::unit::prefixes::{Micro, Prefixed};

/// Micrometre, `10⁻⁶ m`.
type Micrometre = Prefixed<Micro, Meter>;

/// Metres per one of unit `U`.
///
/// Millimetre and nanometre also read a position, so `U::SCALE` needs the
/// length dimension named.
fn metres_per<U: LinearUnit<dimensions::Length>>() -> f64 {
    U::SCALE
}

/// A length in **nanometres**. `#[repr(transparent)]` so it is zero-overhead over
/// `i64` — a 1:1 match for KiCad's internal board-coordinate integer. Re-exported
/// by [`crate::geom`] so all `crate::geom::Nm` references compile unchanged.
#[repr(transparent)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub struct Nm(pub i64);

impl Nm {
    /// Construct from millimetres, rounding to the nearest nanometre.
    ///
    /// The scale is `Millimeter::SCALE / Nanometer::SCALE`, which is the exact
    /// binary64 value `10⁶`. Half-nanometre ties round away from zero, the
    /// same way `f64::round` does.
    #[inline]
    #[must_use]
    pub fn from_mm(mm: f64) -> Self {
        let nanometres_per_millimetre = metres_per::<Millimeter>() / metres_per::<Nanometer>();
        Nm((mm * nanometres_per_millimetre).round() as i64)
    }

    /// Construct from microns, rounding to the nearest nanometre.
    ///
    /// One micrometre is one thousand nanometres. The direct quotient of the
    /// micrometre and nanometre scales is `999.9999999999999` in binary64, so
    /// halfway cases would move. `(nm per mm) × (m per mm)` recovers the exact
    /// integer `1000` because `10⁶ × 10⁻³ = 10³` is exact.
    #[inline]
    #[must_use]
    pub fn from_um(um: f64) -> Self {
        let nanometres_per_micrometre =
            (metres_per::<Millimeter>() / metres_per::<Nanometer>()) * metres_per::<Millimeter>();
        Nm((um * nanometres_per_micrometre).round() as i64)
    }

    /// This coordinate as an SI [`Length`] in metres.
    ///
    /// The conversion is one multiply by [`Nanometer::SCALE`](LinearUnit::SCALE).
    #[inline]
    #[must_use]
    pub fn length(self) -> Length {
        Length::from_unit::<Nanometer>(self.0 as f64)
    }

    /// Value in millimetres (f64). The escape hatch for display / emission /
    /// plotting / division by a non-`Nm` quantity.
    #[inline]
    #[must_use]
    pub fn to_mm(self) -> f64 {
        (self.0 as f64) * (metres_per::<Nanometer>() / metres_per::<Millimeter>())
    }

    /// Value in microns (f64).
    #[inline]
    #[must_use]
    pub fn to_um(self) -> f64 {
        (self.0 as f64) * (metres_per::<Nanometer>() / metres_per::<Micrometre>())
    }

    /// Absolute value.
    #[inline]
    #[must_use]
    pub fn abs(self) -> Self {
        Nm(self.0.abs())
    }
}

impl Add for Nm {
    type Output = Nm;
    #[inline]
    fn add(self, rhs: Nm) -> Nm {
        Nm(self.0 + rhs.0)
    }
}
impl Sub for Nm {
    type Output = Nm;
    #[inline]
    fn sub(self, rhs: Nm) -> Nm {
        Nm(self.0 - rhs.0)
    }
}
impl std::ops::Mul<i64> for Nm {
    type Output = Nm;
    #[inline]
    fn mul(self, rhs: i64) -> Nm {
        Nm(self.0 * rhs)
    }
}
impl Neg for Nm {
    type Output = Nm;
    #[inline]
    fn neg(self) -> Nm {
        Nm(-self.0)
    }
}

/// A Euclidean distance stored in nanometres.
///
/// Geometry kernels stay in this unit so integer-nanometre predicates are not
/// rescaled. [`NmF64::length`](Self::length) is the only conversion into metres.
/// A bare `f64` scale is not implemented: `distance * 1e-9` must not compile.
#[repr(transparent)]
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct NmF64(f64);

impl NmF64 {
    /// Zero nanometres.
    pub const ZERO: Self = Self(0.0);

    /// A distance that is already expressed in nanometres.
    #[inline]
    #[must_use]
    pub const fn from_nanometres(nanometres: f64) -> Self {
        Self(nanometres)
    }

    /// The stored nanometre count.
    #[inline]
    #[must_use]
    pub const fn nanometres(self) -> f64 {
        self.0
    }

    /// This distance as an SI [`Length`] in metres.
    #[inline]
    #[must_use]
    pub fn length(self) -> Length {
        Length::from_unit::<Nanometer>(self.0)
    }

    /// The smaller of the two distances. `NaN` follows `f64::min`.
    #[inline]
    #[must_use]
    pub fn min(self, other: Self) -> Self {
        Self(self.0.min(other.0))
    }

    /// The larger of the two distances. `NaN` follows `f64::max`.
    #[inline]
    #[must_use]
    pub fn max(self, other: Self) -> Self {
        Self(self.0.max(other.0))
    }

    /// Absolute value.
    #[inline]
    #[must_use]
    pub fn abs(self) -> Self {
        Self(self.0.abs())
    }
}

impl std::fmt::Display for NmF64 {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Display::fmt(&self.0, formatter)
    }
}

impl Add for NmF64 {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self(self.0 + rhs.0)
    }
}
impl AddAssign for NmF64 {
    #[inline]
    fn add_assign(&mut self, rhs: Self) {
        self.0 += rhs.0;
    }
}
impl Sub for NmF64 {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self(self.0 - rhs.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn millimetre_and_micrometre_counts_match_the_previous_rounding() {
        let millimetres: [f64; 9] = [
            -1.5,
            -0.5,
            0.0,
            0.5,
            60.0,
            80.0,
            0.000_000_5,
            1234.567,
            -0.499_999_5,
        ];
        for mm in millimetres {
            let historical = (mm * 1.0e6).round() as i64;
            assert_eq!(Nm::from_mm(mm).0, historical, "mm {mm}");
        }
        let microns: [f64; 7] = [-1999.9995, -0.5, 0.0, 0.5, 35.0, 1_234.5, 1.0e6];
        for um in microns {
            let historical = (um * 1.0e3).round() as i64;
            assert_eq!(Nm::from_um(um).0, historical, "um {um}");
        }
    }

    #[test]
    fn display_units_and_si_length_match_one_scale_multiply() {
        let samples = [0, 1, -1, 3, 500_000, 1_234_567, 60_000_000, 100_000_000];
        for nm in samples {
            let coordinate = Nm(nm);
            let nanometres = nm as f64;
            assert_eq!(coordinate.to_mm(), nanometres * 1.0e-6, "mm {nm}");
            assert_eq!(coordinate.to_um(), nanometres * 1.0e-3, "um {nm}");
            assert_eq!(
                coordinate.length().into_base(),
                nanometres * 1.0e-9,
                "m {nm}"
            );
            assert_eq!(
                NmF64::from_nanometres(nanometres).length().into_base(),
                nanometres * 1.0e-9
            );
        }
    }

    #[test]
    fn micrometre_composition_is_exactly_one_thousand_nanometres() {
        let nanometres_per_micrometre =
            (metres_per::<Millimeter>() / metres_per::<Nanometer>()) * metres_per::<Millimeter>();
        assert_eq!(nanometres_per_micrometre, 1_000.0);
        assert_eq!(
            metres_per::<Millimeter>() / metres_per::<Nanometer>(),
            1.0e6
        );
        assert_eq!(
            metres_per::<Nanometer>() / metres_per::<Millimeter>(),
            1.0e-6
        );
        assert_eq!(
            metres_per::<Nanometer>() / metres_per::<Micrometre>(),
            1.0e-3
        );
    }
}
