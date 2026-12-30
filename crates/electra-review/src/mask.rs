//! Design review of MEMS and superconducting quantum GDSII masks.
//!
//! Bridges [`electra_board::rules::mask_drc::check_mask_drc`] into honest [`Finding`] and
//! [`Report`] structures with Aequitas-typed [`Evidence`] compatible with text, JSON, and
//! SARIF 2.1.0 reporting.

use crate::{Basis, Evidence, Finding, Level, Measure, Report, Verdict};
use aequitas::systems::si::quantities::{Angle, Length};
use aequitas::systems::si::units::{Degree, Millimeter, Nanometer};
use electra_board::fabrication::gdsii::GdsCell;
use electra_board::rules::mask_drc::{MaskDesignRules, MaskViolationKind, check_mask_drc};

/// Review a GDSII mask [`GdsCell`] against a MEMS / superconducting quantum [`MaskDesignRules`]
/// deck and emit honest [`Finding`] entries in a [`Report`] ready for text, JSON, or SARIF output.
#[must_use]
pub fn review_mask(cell: &GdsCell, rules: &MaskDesignRules) -> Report {
    let violations = check_mask_drc(cell, rules);
    let mut findings = Vec::with_capacity(violations.len());

    for v in violations {
        let (rule, level, advice) = match v.kind {
            MaskViolationKind::MinWidth => (
                "mask-drc-min-width",
                Level::Error,
                "Widen the mask feature to at least the minimum lithography width.",
            ),
            MaskViolationKind::MinSpace => (
                "mask-drc-min-space",
                Level::Error,
                "Increase edge-to-edge spacing between disjoint same-layer mask features.",
            ),
            MaskViolationKind::MinEnclosure => (
                "mask-drc-min-enclosure",
                Level::Error,
                "Expand the outer enclosing polygon or shrink/re-center the inner feature to restore minimum enclosure margin.",
            ),
            MaskViolationKind::EtchUndercutExceeded => (
                "mask-drc-etch-undercut",
                Level::Error,
                "Add sacrificial etch-release holes so every suspended membrane point lies within max_undercut.",
            ),
            MaskViolationKind::AcuteAngle => (
                "mask-drc-acute-angle",
                Level::Warning,
                "Bevel or round sharp polygon corners above min_angle_deg to avoid resist lift-off tearing and stress concentration.",
            ),
            MaskViolationKind::AirbridgeClearance => (
                "mask-drc-airbridge-clearance",
                Level::Error,
                "Shift airbridge piers away from underpass conductors to satisfy minimum airbridge clearance.",
            ),
        };

        let mut evidence = Vec::with_capacity(4);
        match v.kind {
            MaskViolationKind::AcuteAngle => {
                let measured_ang = Angle::from_unit::<Degree>(v.measured);
                let required_ang = Angle::from_unit::<Degree>(v.required);
                evidence.push(Evidence {
                    what: format!(
                        "measured vertex angle: {:.2}° ({:.4} rad)",
                        measured_ang.in_unit::<Degree>(),
                        measured_ang.into_base()
                    ),
                    value: None,
                    basis: Basis::Calculated,
                });
                evidence.push(Evidence {
                    what: format!(
                        "minimum allowed vertex angle: {:.2}° ({:.4} rad)",
                        required_ang.in_unit::<Degree>(),
                        required_ang.into_base()
                    ),
                    value: None,
                    basis: Basis::Limit("MaskDesignRules"),
                });
                if v.required > 0.0 && v.measured.is_finite() {
                    evidence.push(Evidence {
                        what: "angle compliance ratio (measured / required)".into(),
                        value: Some(Measure::share(v.measured / v.required)),
                        basis: Basis::Calculated,
                    });
                }
            }
            _ => {
                let required_len = Length::from_base(v.required);
                let measured_desc = if v.measured.is_finite() {
                    let measured_len = Length::from_base(v.measured);
                    let um = measured_len.in_unit::<Millimeter>() * 1e3;
                    format!(
                        "measured geometry: {um:.3} µm ({:.1} nm)",
                        measured_len.in_unit::<Nanometer>()
                    )
                } else {
                    match v.kind {
                        MaskViolationKind::MinEnclosure => {
                            "measured geometry: none (no enclosing outer-layer feature found)"
                                .into()
                        }
                        MaskViolationKind::EtchUndercutExceeded => {
                            "measured geometry: infinite (no releasing etch holes found)".into()
                        }
                        _ => "measured geometry: unbounded".into(),
                    }
                };
                evidence.push(Evidence {
                    what: measured_desc,
                    value: None,
                    basis: Basis::Calculated,
                });
                let required_um = required_len.in_unit::<Millimeter>() * 1e3;
                evidence.push(Evidence {
                    what: format!(
                        "rule limit: {required_um:.3} µm ({:.1} nm)",
                        required_len.in_unit::<Nanometer>()
                    ),
                    value: None,
                    basis: Basis::Limit("MaskDesignRules"),
                });
                if v.measured.is_finite() && v.required > 0.0 {
                    evidence.push(Evidence {
                        what: "geometry ratio (measured / limit)".into(),
                        value: Some(Measure::share(v.measured / v.required)),
                        basis: Basis::Calculated,
                    });
                }
            }
        }
        if let Ok(layer_usize) = usize::try_from(v.layer) {
            evidence.push(Evidence {
                what: "GDSII mask layer".into(),
                value: Some(Measure::count(layer_usize)),
                basis: Basis::Calculated,
            });
        } else {
            evidence.push(Evidence {
                what: format!("GDSII mask layer {}", v.layer),
                value: None,
                basis: Basis::Calculated,
            });
        }

        let finding = Finding {
            rule,
            level,
            verdict: Verdict::Found,
            parts: vec![format!("{}@L{}", cell.name, v.layer)],
            nets: Vec::new(),
            message: format!("Mask DRC violation in cell '{}': {}.", cell.name, v.message),
            advice: advice.to_owned(),
            evidence,
            gains: Vec::new(),
        };
        debug_assert!(finding.honest(), "{finding:?}");
        findings.push(finding);
    }

    Report {
        findings,
        accepted: Vec::new(),
        unknown_nets: Vec::new(),
        unknown_parts: Vec::new(),
        parts: cell.elements.len(),
        nets: 0,
    }
}
