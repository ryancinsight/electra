//! Manufacturing-package export and independent KiCad output readback.
mod assembly;
mod error;
mod excellon;
mod export;
pub mod gdsii;
mod gerber;
pub mod ipc2581;
pub mod kicad_cli;
mod nearby;
pub mod readiness;
mod snapshot;
mod verify;

pub use assembly::{PlacementSummary, inspect_placement};
pub use error::FabricationError;
pub use excellon::{DrillSummary, inspect_excellon};
pub use export::export_package;
pub use gerber::{GerberSummary, inspect_gerber};
pub use kicad_cli::{DrcDefectCount, DrcOptions, DrcReport, FabBundle, KiCadCli};
pub use readiness::{FabReadiness, fabrication_readiness, is_exact_footprint};
pub use snapshot::{BoardSnapshot, Component, CopperFeature, Hole, Pad, Plating, Side};
pub use verify::{PackageSummary, inspect_package, verify_package};

use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct Point {
    x_nm: i64,
    y_nm: i64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct Segment {
    start: Point,
    end: Point,
}

impl Segment {
    fn new(start: Point, end: Point) -> Self {
        if start <= end {
            Self { start, end }
        } else {
            Self {
                start: end,
                end: start,
            }
        }
    }

    fn near(self, other: Self, tick_nm: i64) -> bool {
        (self.start.near(other.start, tick_nm) && self.end.near(other.end, tick_nm))
            || (self.start.near(other.end, tick_nm) && self.end.near(other.start, tick_nm))
    }
}

impl Point {
    const fn new(x_nm: i64, y_nm: i64) -> Self {
        Self { x_nm, y_nm }
    }

    fn near(self, other: Self, tick_nm: i64) -> bool {
        self.x_nm.abs_diff(other.x_nm) <= tick_nm.unsigned_abs()
            && self.y_nm.abs_diff(other.y_nm) <= tick_nm.unsigned_abs()
    }
}

fn invalid(artifact: impl std::fmt::Display, reason: impl Into<String>) -> FabricationError {
    FabricationError::Invalid {
        artifact: artifact.to_string(),
        reason: reason.into(),
    }
}

fn read_text(path: &Path) -> Result<String, FabricationError> {
    std::fs::read_to_string(path).map_err(|source| FabricationError::Io {
        path: path.to_path_buf(),
        source,
    })
}

fn decimal_scaled(text: &str, scale: i64, artifact: &str) -> Result<i64, FabricationError> {
    if scale <= 0 {
        return Err(invalid(artifact, "decimal scale must be positive"));
    }
    let negative = text.starts_with('-');
    let unsigned = text.strip_prefix(['+', '-']).unwrap_or(text);
    let (whole, raw_fraction) = unsigned.split_once('.').unwrap_or((unsigned, ""));
    if (whole.is_empty() && raw_fraction.is_empty())
        || !whole.bytes().all(|byte| byte.is_ascii_digit())
        || !raw_fraction.bytes().all(|byte| byte.is_ascii_digit())
    {
        return Err(invalid(artifact, format!("invalid decimal `{text}`")));
    }
    let whole_trimmed = whole.trim_start_matches('0');
    let whole_val = if whole_trimmed.is_empty() {
        0_i128
    } else {
        whole_trimmed
            .parse::<i128>()
            .map_err(|_| invalid(artifact, format!("decimal out of range `{text}`")))?
    };
    let whole_scaled = whole_val
        .checked_mul(i128::from(scale))
        .ok_or_else(|| invalid(artifact, format!("decimal out of range `{text}`")))?;

    // Trim trailing fractional zeros so e.g. `100.00000000000` never overflows.
    let fraction = raw_fraction.trim_end_matches('0');
    let frac_scaled = if fraction.is_empty() {
        0_i128
    } else {
        let mut rem_scale = i128::from(scale);
        let mut rem_digits = fraction.len();
        while rem_digits > 0 && rem_scale % 10 == 0 {
            rem_scale /= 10;
            rem_digits -= 1;
        }
        let frac_trimmed = fraction.trim_start_matches('0');
        let frac_val = frac_trimmed.parse::<i128>().map_err(|_| {
            invalid(
                artifact,
                format!("`{text}` is below the one-nanometre representation"),
            )
        })?;
        let numerator = frac_val.checked_mul(rem_scale).ok_or_else(|| {
            invalid(
                artifact,
                format!("`{text}` is below the one-nanometre representation"),
            )
        })?;
        if rem_digits == 0 {
            numerator
        } else {
            let divisor = u32::try_from(rem_digits)
                .ok()
                .and_then(|d| 10_i128.checked_pow(d))
                .ok_or_else(|| {
                    invalid(
                        artifact,
                        format!("`{text}` is below the one-nanometre representation"),
                    )
                })?;
            if numerator % divisor != 0 {
                return Err(invalid(
                    artifact,
                    format!("`{text}` is below the one-nanometre representation"),
                ));
            }
            numerator / divisor
        }
    };

    let total = whole_scaled
        .checked_add(frac_scaled)
        .ok_or_else(|| invalid(artifact, format!("decimal out of range `{text}`")))?;
    let signed = if negative { -total } else { total };
    i64::try_from(signed).map_err(|_| invalid(artifact, format!("decimal out of range `{text}`")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn r11_6_decimal_scaled_trailing_zeros_and_leading_dot() {
        // Trailing fractional zeros must not overflow i64.
        assert_eq!(
            decimal_scaled("100.00000000000", 1_000_000, "test").unwrap(),
            100_000_000
        );
        assert_eq!(
            decimal_scaled("12345.67890000000000000000", 1_000_000, "test").unwrap(),
            12_345_678_900
        );
        // Leading-dot decimals are valid.
        assert_eq!(decimal_scaled(".5", 1_000_000, "test").unwrap(), 500_000);
        assert_eq!(decimal_scaled("-.25", 1_000_000, "test").unwrap(), -250_000);
        assert_eq!(decimal_scaled("+.125", 1_000_000, "test").unwrap(), 125_000);
        assert_eq!(
            decimal_scaled(".00000000000", 1_000_000, "test").unwrap(),
            0
        );
        // Degenerate or sub-nm values remain rejected.
        for bad in [
            "",
            ".",
            "-.",
            "+.",
            "0.0000001",
            "100.000000000000000000001",
        ] {
            assert!(decimal_scaled(bad, 1_000_000, "test").is_err(), "{bad}");
        }
    }
}
