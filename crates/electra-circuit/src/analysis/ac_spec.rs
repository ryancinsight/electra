//! The `.ac` small-signal frequency sweep request.
use crate::netlist::number::magnitude;
use electra_ac::Frequency;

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
            return Err(".ac: requires finite 0 < fstart <= fstop (or >= 0 for LIN)".into());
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

    /// Whether the specification satisfies domain constraints.
    #[must_use]
    pub fn is_valid(&self) -> bool {
        let f0 = self.start.into_base();
        let f1 = self.stop.into_base();
        if self.points == 0 || !f0.is_finite() || !f1.is_finite() || f1 < f0 {
            return false;
        }
        match self.kind {
            AcSweepKind::Decade | AcSweepKind::Octave => f0 > 0.,
            AcSweepKind::Linear => f0 >= 0.,
        }
    }

    /// Expand the sweep into its sequence of Aequitas [`Frequency`] points.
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
                let factor = 10_f64.powf(1. / self.points as f64);
                let mut out = Vec::new();
                let mut k = 0_i32;
                loop {
                    let f = f0 * factor.powi(k);
                    if f > f1 * (1. + 1e-12) {
                        break;
                    }
                    out.push(Frequency::from_base(f.min(f1)));
                    k += 1;
                    if out.len() > 100_000 {
                        break;
                    }
                }
                out
            }
            AcSweepKind::Octave => {
                let factor = 2_f64.powf(1. / self.points as f64);
                let mut out = Vec::new();
                let mut k = 0_i32;
                loop {
                    let f = f0 * factor.powi(k);
                    if f > f1 * (1. + 1e-12) {
                        break;
                    }
                    out.push(Frequency::from_base(f.min(f1)));
                    k += 1;
                    if out.len() > 100_000 {
                        break;
                    }
                }
                out
            }
        }
    }
}
