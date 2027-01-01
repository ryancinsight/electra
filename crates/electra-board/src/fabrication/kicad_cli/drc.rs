//! KiCad DRC report model and version-tolerant JSON parser.

/// Result of an external KiCad DRC run.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct DrcReport {
    /// Number of `violations[]` (hard errors) in the DRC report.
    pub violations: usize,
    /// Number of `unconnected_items[]` (open pins / dangling copper).
    pub unconnected_items: usize,
    /// Number of `schematic_parity[]` hard errors (KiCad 8/9/10).
    pub schematic_parity: usize,
    /// Number of `warnings[]` (best-practice hits, not hard rejects).
    pub warnings: usize,
    /// Per-KiCad defect-type counts from `type` fields in `violations[]` and `unconnected_items[]`.
    pub defect_counts: Vec<DrcDefectCount>,
    /// Full DRC JSON, preserved for diagnostic inspection.
    pub raw_json: String,
}

/// Count of one KiCad DRC defect `type`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DrcDefectCount {
    /// The string identifier or category of the DRC defect type.
    pub kind: String,
    /// The number of occurrences of this defect type.
    pub count: usize,
}

impl DrcReport {
    /// True iff hard-error `violations`, `unconnected_items`, and `schematic_parity` are all zero.
    #[must_use]
    pub fn passes(&self) -> bool {
        self.violations == 0 && self.unconnected_items == 0 && self.schematic_parity == 0
    }
}

/// Parse a `kicad-cli pcb drc --format json` payload across KiCad 7/8/9/10 formats without
/// external JSON dependencies.
#[must_use]
pub fn parse_drc_json(text: &str) -> DrcReport {
    try_parse(text).unwrap_or_else(|| DrcReport {
        violations: 1,
        defect_counts: vec![DrcDefectCount {
            kind: "drc_json_parse_error".to_owned(),
            count: 1,
        }],
        raw_json: text.to_owned(),
        ..DrcReport::default()
    })
}

mod json;
use json::JsonVal;
use std::collections::BTreeMap;

fn count(value: &JsonVal) -> Option<usize> {
    match value {
        JsonVal::Array(items) => Some(items.len()),
        JsonVal::Number(n) => *n,
        _ => None,
    }
}

pub(super) fn try_parse(text: &str) -> Option<DrcReport> {
    let root = json::parse(text)?;
    // Multiple spellings for one category make precedence ambiguous.
    let unique = |a: &str, b: &str| match (root.get(a), root.get(b)) {
        (Some(_), Some(_)) => None,
        (x, y) => Some(x.or(y)),
    };
    let violations = unique("violations", "violation_count")?;
    let opens = unique("unconnected_items", "unconnected")?;
    let parity = root.get("schematic_parity");
    if violations.is_none() && opens.is_none() && parity.is_none() {
        return None;
    }
    let mut warnings = match unique("warnings", "warning_count")? {
        Some(value) => count(value)?,
        None => 0,
    };
    let mut defects = BTreeMap::new();
    let mut classify = |field: Option<&JsonVal>, record_type: bool| -> Option<usize> {
        let Some(value) = field else {
            return Some(0);
        };
        let JsonVal::Array(items) = value else {
            return count(value);
        };
        let mut errors = 0;
        for item in items {
            let JsonVal::Object(fields) = item else {
                errors += 1;
                continue;
            };
            let severity = match fields.get("severity") {
                Some(JsonVal::Str(s)) => Some(s.to_ascii_lowercase()),
                _ => None,
            };
            match severity.as_deref() {
                Some("exclusion" | "ignore") => continue,
                Some("warning") => warnings = warnings.checked_add(1)?,
                _ => errors += 1,
            }
            if record_type && let Some(JsonVal::Str(kind)) = fields.get("type") {
                *defects.entry(kind.clone()).or_insert(0) += 1;
            }
        }
        Some(errors)
    };
    Some(DrcReport {
        violations: classify(violations, true)?,
        unconnected_items: classify(opens, true)?,
        schematic_parity: classify(parity, false)?,
        warnings,
        defect_counts: defects
            .into_iter()
            .map(|(kind, count)| DrcDefectCount { kind, count })
            .collect(),
        raw_json: text.to_owned(),
    })
}
