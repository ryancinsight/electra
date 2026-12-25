//! The `.ac` small-signal frequency sweep request.
use crate::netlist::number::magnitude;
use electra_ac::Frequency;

/// Largest number of points in one sweep.
const MAX_POINTS: usize = 1_000_000;

/// Spacing of frequencies in a `.ac` sweep, matching SPICE `DEC`, `OCT` and `LIN`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AcSweepKind {
    /// Points per decade (logarithmic, base 10).
    Decade,
    /// Points per octave (logarithmic, base 2).
    Octave,
    /// Total points linearly spaced from `start` through `stop`.
    Linear,
}

/// A `.ac {DEC|OCT|LIN} NP FSTART FSTOP` request using Aequitas [`Frequency`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AcSpec {
    /// Sweep spacing rule.
    pub kind: AcSweepKind,
    /// Points per decade/octave (`DEC`/`OCT`) or total points (`LIN`).
    pub points: usize,
    /// Starting frequency.
    pub start: Frequency,
    /// Stopping frequency.
    pub stop: Frequency,
}

impl AcSpec {
    /// Parse a `.ac` directive's arguments: `DEC|OCT|LIN NP FSTART FSTOP`.
    pub(crate) fn from_tokens(
        kind_str: &str,
        np_str: &str,
        fstart_str: &str,
        fstop_str: &str,
    ) -> Result<Self, String> {
        let kind = if kind_str.eq_ignore_ascii_case("dec") {
            AcSweepKind::Decade
        } else if kind_str.eq_ignore_ascii_case("oct") {
            AcSweepKind::Octave
        } else if kind_str.eq_ignore_ascii_case("lin") {
            AcSweepKind::Linear
        } else {
            return Err(format!(
                ".ac expects DEC, OCT or LIN sweep kind, got '{kind_str}'"
            ));
        };
        let points_f =
            magnitude(np_str).ok_or_else(|| format!(".ac: invalid point count '{np_str}'"))?;
        if !(points_f.is_finite() && points_f >= 1. && points_f.fract() == 0.) {
            return Err(".ac: point count must be a positive integer".into());
        }
        let points = points_f as usize;
        let start = Self::parse_freq(fstart_str)?;
        let stop = Self::parse_freq(fstop_str)?;
        let spec = Self {
            kind,
            points,
            start: Frequency::from_base(start),
            stop: Frequency::from_base(stop),
        };
        if !spec.is_valid() {
            return Err(".ac needs 0 < first <= last frequency, or 0 <= first for LIN, and at most a million points".into());
        }
        Ok(spec)
    }

    fn parse_freq(token: &str) -> Result<f64, String> {
        let stripped = token
            .split_at_checked(token.len().saturating_sub(2))
            .filter(|(_, u)| u.eq_ignore_ascii_case("hz"))
            .map_or(token, |(n, _)| n);
        magnitude(stripped).ok_or_else(|| format!(".ac: invalid frequency '{token}'"))
    }

    /// Whether the specification satisfies domain constraints, among them at most a million
    /// points.
    #[must_use]
    pub fn is_valid(&self) -> bool {
        let f0 = self.start.into_base();
        let f1 = self.stop.into_base();
        if self.points == 0 || !f0.is_finite() || !f1.is_finite() || f1 < f0 {
            return false;
        }
        let logarithmic = self.kind != AcSweepKind::Linear;
        (f0 > 0. || f0 == 0. && !logarithmic) && self.count() <= MAX_POINTS
    }

    /// Expand the sweep into its sequence of Aequitas [`Frequency`] points.
    ///
    /// As in ngspice, the steps of a decade sweep widen a little where that makes the last
    /// point the stop frequency. An octave sweep keeps its step and can end below it.
    #[must_use]
    pub fn frequencies(&self) -> Vec<Frequency> {
        if !self.is_valid() {
            return Vec::new();
        }
        let f0 = self.start.into_base();
        let f1 = self.stop.into_base();
        if f0 == f1 {
            return vec![self.start];
        }
        match self.kind {
            AcSweepKind::Linear => {
                if self.points == 1 {
                    return vec![self.start];
                }
                let last = (self.points - 1) as f64;
                (0..self.points)
                    .map(|i| Frequency::from_base(f0 + (f1 - f0) * (i as f64 / last)))
                    .collect()
            }
            AcSweepKind::Decade => {
                let last = self.count() - 1;
                (0..last)
                    .map(|k| f0 * (f1 / f0).powf(k as f64 / last as f64))
                    .chain([f1])
                    .map(Frequency::from_base)
                    .collect()
            }
            AcSweepKind::Octave => (0..self.count())
                .map(|k| f0 * (k as f64 / self.points as f64).exp2())
                .map(|f| Frequency::from_base(f.min(f1)))
                .collect(),
        }
    }

    /// Number of points of a sweep between two frequencies.
    fn count(&self) -> usize {
        let ratio = self.stop.into_base() / self.start.into_base();
        // Rounding must not lose a last point that lies on the grid.
        let steps = |span: f64| (span * self.points as f64 * (1. + 1e-12) + 1e-9) as usize;
        match self.kind {
            AcSweepKind::Linear => self.points,
            AcSweepKind::Decade => steps(ratio.log10()).max(1) + 1,
            AcSweepKind::Octave => steps(ratio.log2()) + 1,
        }
    }
}
