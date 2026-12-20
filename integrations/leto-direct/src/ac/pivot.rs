//! Shared eligibility rule for unpivoted complex Schur elimination.
use electra_ac::Complex64;

/// Decide whether a scalar Schur pivot is usable in row-scaled coordinates.
/// Reject zero or nonfinite pivots and pivots smaller than half any incoming
/// column coefficient (the coefficient in the *neighbor's* scaled row).
/// A rejected pivot is deferred to the pivoted core, not regularized.
#[inline]
pub(super) fn accepts(pivot: Complex64, incoming: impl IntoIterator<Item = Complex64>) -> bool {
    let magnitude = pivot.re.abs().max(pivot.im.abs());
    pivot.re.is_finite()
        && pivot.im.is_finite()
        && magnitude != 0.
        && incoming.into_iter().all(|z| {
            z.re.is_finite() && z.im.is_finite() && magnitude >= 0.5 * z.re.abs().max(z.im.abs())
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn threshold_is_column_relative_and_inclusive() {
        for scale in [1e-200, 1., 1e200] {
            let incoming = Complex64::new(scale, -scale);
            assert!(accepts(Complex64::new(0., 0.5 * scale), [incoming]));
            assert!(!accepts(Complex64::new(0., 0.49 * scale), [incoming]));
        }
        assert!(!accepts(Complex64::default(), []));
        assert!(accepts(Complex64::from(1e-200), []));
        assert!(!accepts(
            Complex64::from(1.),
            [Complex64::from(1.), Complex64::from(4.)]
        ));
        assert!(!accepts(
            Complex64::new(f64::NAN, 1.),
            [Complex64::from(1.)]
        ));
        assert!(!accepts(
            Complex64::from(1.),
            [Complex64::new(f64::INFINITY, 0.)]
        ));
    }
}
