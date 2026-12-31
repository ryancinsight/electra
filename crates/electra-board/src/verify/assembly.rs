//! Assembly — component-to-component overlap, 3D model envelope, and assembly-side checks.

use aequitas::systems::si::{quantities::Length, units::Millimeter};

use crate::board::LayerId;
use crate::geom::Nm;
use crate::place::component::{
    Component, ComponentClearanceViolation, component_clearance_violations,
};
use crate::place::footprint::FootprintDef;

/// A footprint whose 3D model exceeds its courtyard:
/// `(footprint name, model (w, h), courtyard (w, h))`.
pub type OversizedModel = (String, (Length, Length), (Length, Length));

/// Component mounted in a way that adds avoidable assembly process steps.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AssemblySideViolation {
    /// Reference designator of the offending component.
    pub refdes: String,
    /// Footprint name.
    pub footprint: String,
    /// Violated side-placement rule.
    pub reason: String,
}

/// Assembly/manufacturing findings over placed component bodies.
#[derive(Debug, Clone, Default)]
pub struct AssemblyReport {
    /// Component pairs whose clearance-inflated courtyards overlap.
    pub clearance_violations: Vec<ComponentClearanceViolation>,
    /// Footprints whose 3D model body is larger than the declared courtyard — the overlap check
    /// runs on courtyards, so an oversized model can collide in the render while the check passes.
    pub oversized_models: Vec<OversizedModel>,
    /// Components whose pad layer set violates the top-side assembly policy.
    pub side_violations: Vec<AssemblySideViolation>,
    /// Whether every assembly check passed.
    pub pass: bool,
}

/// Parse a `…<w>x<h>mm…` or `…<w>x<h>x<z>mm…` body size out of a KiCad 3D-model filename (e.g.
/// `LQFP-100_14x14mm_P0.5mm` → `(14.0, 14.0)`, `…_5.0x3.2x1.5mm.STEP` → `(5.0, 3.2)`). Returns the
/// first valid positive finite `AxBmm` / `AxBxCmm` token found, or `None` if the name carries no
/// valid size.
#[must_use]
pub fn model_dims_mm(path: &str) -> Option<(f64, f64)> {
    fn strip_ext<'a>(s: &'a str, ext: &str) -> Option<&'a str> {
        let i = s.len().checked_sub(ext.len())?;
        (s.is_char_boundary(i) && s[i..].eq_ignore_ascii_case(ext)).then(|| &s[..i])
    }
    let stem = strip_ext(path, ".step")
        .or_else(|| strip_ext(path, ".stp"))
        .or_else(|| strip_ext(path, ".wrl"))
        .unwrap_or(path);
    let bytes = stem.as_bytes();
    let mut start = 0;
    let mut i = 0;
    while i <= bytes.len() {
        let is_sep = if i == bytes.len() {
            true
        } else {
            match bytes[i] {
                b'_' | b'/' | b'\\' => true,
                b'-' => {
                    let is_unary_sign = i == start || matches!(bytes[i - 1], b'x' | b'X');
                    let is_sci_exp = i >= start + 2
                        && matches!(bytes[i - 1], b'e' | b'E')
                        && bytes[i - 2].is_ascii_digit();
                    !is_unary_sign && !is_sci_exp
                }
                _ => false,
            }
        };
        if is_sep {
            let token = &stem[start..i];
            start = i + 1;
            let Some(dims) = strip_ext(token, "mm") else {
                i += 1;
                continue;
            };
            let mut parts = dims.split(['x', 'X']);
            let (Some(a), Some(b)) = (parts.next(), parts.next()) else {
                i += 1;
                continue;
            };
            let third_ok = match parts.next() {
                None => true,
                Some(c) => {
                    parts.next().is_none()
                        && c.parse::<f64>().is_ok_and(|z| z.is_finite() && z > 0.0)
                }
            };
            if third_ok
                && let (Ok(w), Ok(h)) = (a.parse::<f64>(), b.parse::<f64>())
                && w.is_finite()
                && w > 0.0
                && h.is_finite()
                && h > 0.0
            {
                return Some((w, h));
            }
        }
        i += 1;
    }
    None
}

/// Validate package assembly:
/// 1. Courtyard spacing using `courtyard_clearance`.
/// 2. Each footprint's courtyard encloses its 3D model body (from explicit envelope or filename)
///    in at least one 90° orientation.
/// 3. SMD parts sit on the top layer and through-hole parts include the top assembly layer.
#[must_use]
pub fn assembly(
    comps: &[Component],
    lib: &[FootprintDef],
    courtyard_clearance: Nm,
) -> AssemblyReport {
    let clearance_violations = component_clearance_violations(comps, lib, courtyard_clearance);
    let mut oversized_models = Vec::new();
    let mut side_violations = Vec::new();
    for fp in lib {
        if let Some((path, _, _, envelope)) = &fp.model {
            let model_dims = envelope.or_else(|| {
                model_dims_mm(path).map(|(w, h)| {
                    (
                        Length::from_unit::<Millimeter>(w),
                        Length::from_unit::<Millimeter>(h),
                    )
                })
            });
            if let Some((mw_len, mh_len)) = model_dims {
                let (mw, mh) = (
                    mw_len.in_unit::<Millimeter>(),
                    mh_len.in_unit::<Millimeter>(),
                );
                let (cw, ch) = (fp.courtyard.0.to_mm(), fp.courtyard.1.to_mm());
                let fits =
                    (cw + 1e-9 >= mw && ch + 1e-9 >= mh) || (cw + 1e-9 >= mh && ch + 1e-9 >= mw);
                if !fits {
                    oversized_models.push((
                        fp.name.clone(),
                        (mw_len, mh_len),
                        (fp.courtyard.0.length(), fp.courtyard.1.length()),
                    ));
                }
            }
        }
    }
    for c in comps {
        if c.fp >= lib.len() {
            continue;
        }
        let fp = &lib[c.fp];
        if fp.pads.is_empty() {
            continue;
        }
        let has_bottom_smd = fp
            .pads
            .iter()
            .any(|pad| pad.layers.len() == 1 && pad.layers[0] != LayerId(0));
        let is_through_hole = fp.pads.iter().any(|pad| pad.layers.len() > 1);
        if has_bottom_smd {
            side_violations.push(AssemblySideViolation {
                refdes: c.refdes.clone(),
                footprint: fp.name.clone(),
                reason: "SMD pads must be on the top assembly side".into(),
            });
        }
        if is_through_hole
            && fp
                .pads
                .iter()
                .filter(|pad| pad.layers.len() > 1)
                .any(|pad| !pad.layers.contains(&LayerId(0)))
        {
            side_violations.push(AssemblySideViolation {
                refdes: c.refdes.clone(),
                footprint: fp.name.clone(),
                reason: "through-hole pads must include the top assembly side".into(),
            });
        }
    }
    AssemblyReport {
        pass: clearance_violations.is_empty()
            && oversized_models.is_empty()
            && side_violations.is_empty(),
        clearance_violations,
        oversized_models,
        side_violations,
    }
}
