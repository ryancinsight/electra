//! Board length in integer nanometres.
use aequitas::systems::si::{quantities::Length, units::Nanometer};
use std::ops::{Add, Mul, Neg, Sub};

/// A length in **nanometres**. `#[repr(transparent)]` so it is zero-overhead over
/// `i64` — a 1:1 match for KiCad's internal board-coordinate integer. Re-exported
/// by [`crate::geom`] so all `crate::geom::Nm` references compile unchanged.
#[repr(transparent)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub struct Nm(pub i64);

impl Nm {
    /// Construct from millimetres, rounding to the nearest nanometre.
    #[inline]
    #[must_use]
    pub fn from_mm(mm: f64) -> Self {
        Nm((mm * 1.0e6).round() as i64)
    }

    /// Construct from microns, rounding to the nearest nanometre.
    #[inline]
    #[must_use]
    pub fn from_um(um: f64) -> Self {
        Nm((um * 1.0e3).round() as i64)
    }

    /// Value in millimetres (f64). The escape hatch for display / emission /
    /// plotting / division by a non-`Nm` quantity.
    #[inline]
    #[must_use]
    pub fn to_mm(self) -> f64 {
        (self.0 as f64) * 1.0e-6
    }

    /// Value in microns (f64).
    #[inline]
    #[must_use]
    pub fn to_um(self) -> f64 {
        (self.0 as f64) * 1.0e-3
    }

    /// The same length as a physical quantity.
    #[inline]
    #[must_use]
    pub fn length(self) -> Length {
        length_from_nm(self.0 as f64)
    }

    /// Round a physical length to the nearest nanometre. A length that is not finite
    /// or does not fit the coordinate range returns `None`.
    #[inline]
    #[must_use]
    pub fn from_length(length: Length) -> Option<Self> {
        let nm = length.in_unit::<Nanometer>().round();
        // 2^63 is exact in f64. The largest i64 is not.
        (nm >= i64::MIN as f64 && nm < -(i64::MIN as f64)).then_some(Nm(nm as i64))
    }

    /// Absolute value.
    #[inline]
    #[must_use]
    pub fn abs(self) -> Self {
        Nm(self.0.abs())
    }
}

/// Measured distances stay in nanometres until the result, so that comparisons with an
/// integer rule are exact.
#[inline]
pub(crate) fn length_from_nm(nm: f64) -> Length {
    Length::from_unit::<Nanometer>(nm)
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
impl Mul<i64> for Nm {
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
