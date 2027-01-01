//! Two-sided calibration against independent ideal one-port standards.
use super::{Complex64, DataFormat, Touchstone1P, Touchstone2P, TouchstoneError, finite};

/// Reflections measured at the instrument port with the named
/// termination **at the device plane**. The load matches the reference.
#[derive(Clone, Copy, Debug)]
pub struct SolStandards<'a> {
    /// Ideal short, reflection −1.
    pub short: &'a Touchstone1P,
    /// Ideal open, reflection +1.
    pub open: &'a Touchstone1P,
    /// Matched load, reflection 0.
    pub load: &'a Touchstone1P,
}

impl Touchstone2P {
    /// Recover two distinct passive reciprocal fixtures from a thru (`self`)
    /// and independent short/open/load observations on **each** side.
    /// Returns the pair oriented for `left.cascade(&device)?.cascade(&right)?`.
    ///
    /// All seven tables must have the same reference and exact grid starting
    /// at DC. Each fixture must have positive real transmission at DC and
    /// less than a quarter turn of unwrapped phase per interval. The caller
    /// must ensure adequate sampling. Simultaneous sign flips of both
    /// transmissions leave all seven observations invariant, so the data
    /// cannot detect every violation of that sampling assumption.
    ///
    /// `tolerance` is an absolute complex S-parameter resolution and
    /// acceptance limit for all standard residuals and excess singular value.
    /// This is an ideal-standard extraction, without fitting or resampling.
    /// Returns an error for a malformed table, unresolved contrast or
    /// phase choice, active fixture, or inconsistent standards.
    pub fn extract_fixtures(
        &self,
        left: SolStandards<'_>,
        right: SolStandards<'_>,
        tolerance: f64,
    ) -> Result<(Self, Self), TouchstoneError> {
        self.validate(DataFormat::Ri)?;
        if !(0.0..1.0).contains(&tolerance)
            || self.points[0].0.into_base() != 0.
            || !self.is_passive(tolerance)
            || self.max_reciprocity_error() > 2. * tolerance
        {
            return Err(TouchstoneError::MalformedData);
        }

        let left = left.extract::<false>(self, tolerance)?;
        let right = right.extract::<true>(self, tolerance)?;
        // Individual reflection standards do not constrain the relative
        // signs of the halves. The independent thru ties the two together.
        let predicted = left.cascade(&right)?;
        for ((_, a), (_, b)) in predicted.points.iter().zip(&self.points) {
            for (x, y) in a.as_flattened().iter().zip(b.as_flattened()) {
                if (*x - *y).norm() > tolerance {
                    return Err(TouchstoneError::MalformedData);
                }
            }
        }
        Ok((left, right))
    }
}

impl SolStandards<'_> {
    fn extract<const RIGHT: bool>(
        &self,
        thru: &Touchstone2P,
        tol: f64,
    ) -> Result<Touchstone2P, TouchstoneError> {
        for sample in [self.short, self.open, self.load] {
            sample.validate(DataFormat::Ri)?;
            if sample.reference != thru.reference {
                return Err(TouchstoneError::InvalidReference);
            }
            if sample.points.len() != thru.points.len() || !sample.is_passive(tol) {
                return Err(TouchstoneError::MalformedData);
            }
        }
        let mut points = Vec::with_capacity(thru.points.len());
        let mut previous = Complex64::from(1.);
        let mut prior_angle = 0.;
        for (i, (freq, _)) in thru.points.iter().enumerate() {
            let [(fs, short), (fo, open), (fl, a)] =
                [self.short, self.open, self.load].map(|table| table.points[i]);
            if [fs, fo, fl].iter().any(|f| f != freq)
                || (i == 0 && [short, open, a].iter().any(|v| v.im != 0.))
            {
                return Err(TouchstoneError::MalformedData);
            }
            // The observed reflection for load Γ is a + t² Γ/(1-bΓ).
            // p=t²/(1-b), q=t²/(1+b), so b=(p-q)/(p+q).
            // Form p+q directly (load error cancels), divide before
            // multiplying to keep small but resolved t² representable.
            let p = open - a;
            let q = a - short;
            let sum = open - short;
            let mut angle = 0.;
            for contrast in [p, q, sum] {
                // Each contrast has an error disk of radius 2 tol. Its
                // maximum angle is asin(radius/magnitude). The square
                // root halves the total phase uncertainty of 2pq/(p+q).
                let radius = 2. * tol;
                let mag = contrast.norm();
                if mag <= radius {
                    return Err(TouchstoneError::MalformedData);
                }
                angle += 0.5 * (radius / mag).asin();
            }
            // Compute b using the nearer pole when one contrast dominates.
            // Rounding p±q separately there can lose an ulp in b and many
            // significant bits in the replay denominator 1∓b.
            let one = Complex64::from(1.);
            let b = if q.norm() * 2. < p.norm() {
                one - q * 2. / sum
            } else if p.norm() * 2. < q.norm() {
                p * 2. / sum - one
            } else {
                (p - q) / sum
            };
            // Double before multiplication so 2pq/(p+q) survives even
            // when p=q is the smallest positive binary64 subnormal.
            let square = (p * 2. / sum) * q;
            if !finite(&[b, square]) || square == Complex64::from(0.) {
                return Err(TouchstoneError::MalformedData);
            }
            let mut t = square.sqrt();
            let magnitude = t.norm();
            if !finite(&[t]) || magnitude == 0. || (i == 0 && t.im != 0.) {
                return Err(TouchstoneError::MalformedData);
            }
            // Load is a by construction. The thru alone cannot detect a
            // rounded internal reflection at an open or short pole.
            for (denominator, measured) in [(one - b, open), (-one - b, short)] {
                if denominator == Complex64::from(0.) {
                    return Err(TouchstoneError::MalformedData);
                }
                let replay = a + (t * t) / denominator;
                if !finite(&[replay]) || (replay - measured).norm() > tol {
                    return Err(TouchstoneError::MalformedData);
                }
            }
            let mut unit = t / magnitude;
            let dot = (previous.conj() * unit).re;
            // Include roundoff from two complex ratios, products, square
            // root and normalization (at most 64 unit roundoffs per root).
            let uncertainty = angle + prior_angle + 64. * f64::EPSILON;
            if uncertainty >= std::f64::consts::FRAC_PI_2 || dot.abs() <= uncertainty.sin() {
                return Err(TouchstoneError::MalformedData);
            }
            if dot < 0. {
                t = -t;
                unit = -unit;
            }
            previous = unit;
            prior_angle = angle;
            let matrix = if RIGHT {
                [[b, t], [t, a]]
            } else {
                [[a, t], [t, b]]
            };
            points.push((*freq, matrix));
        }
        let fixture = Touchstone2P {
            reference: thru.reference,
            points,
        };
        if !fixture.is_passive(tol) {
            return Err(TouchstoneError::MalformedData);
        }
        Ok(fixture)
    }
}
