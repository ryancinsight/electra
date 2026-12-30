use super::{BoardSnapshot, FabricationError, Point, Side, decimal_scaled, invalid};
use crate::fabrication::snapshot::csv_row;
use crate::geom::Nm;
use std::collections::BTreeMap;
use std::path::Path;

/// Counts recovered from one KiCad ASCII placement file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PlacementSummary {
    /// Placement row count across both board sides.
    pub placement_count: usize,
    /// Position grid emitted by KiCad's ASCII writer.
    pub grid_nm: Nm,
}

/// Independently inspect one millimetre/degrees KiCad placement file.
pub fn inspect_placement(path: &Path) -> Result<PlacementSummary, FabricationError> {
    let source = std::fs::read_to_string(path).map_err(|source| FabricationError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    Ok(placement_summary(parse_placements(
        &source,
        &path.display().to_string(),
    )?))
}

fn placement_summary(placements: Vec<Placement>) -> PlacementSummary {
    PlacementSummary {
        placement_count: placements.len(),
        grid_nm: Nm(100),
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct Placement {
    pub(crate) reference: String,
    pub(crate) value: String,
    pub(crate) footprint: String,
    pub(crate) position: Point,
    pub(crate) rotation_units: i64,
    pub(crate) side: Side,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct BomGroup {
    pub(crate) designators: Vec<String>,
    pub(crate) value: String,
    pub(crate) footprint: String,
}

pub(crate) fn parse_placements(
    source: &str,
    artifact: &str,
) -> Result<Vec<Placement>, FabricationError> {
    let mut metric_degrees = false;
    let mut all_sides = false;
    let mut header = false;
    let mut ended = false;
    let mut placements = Vec::new();
    for line in source.lines() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if ended {
            return Err(invalid(artifact, "content after placement end marker"));
        }
        if line.starts_with("###") {
            continue;
        }
        if line == "## Unit = mm, Angle = deg." {
            metric_degrees = true;
        } else if line == "## Side : All" {
            all_sides = true;
        } else if line.starts_with("# Ref") {
            header = true;
        } else if line == "## End" {
            ended = true;
        } else if line.starts_with('#') {
            return Err(invalid(
                artifact,
                format!("unsupported placement header `{line}`"),
            ));
        } else {
            let mut fields = line.split_whitespace().collect::<Vec<_>>();
            // The columns are padded with spaces, so an empty value leaves no field. The board
            // snapshot requires every other name.
            if fields.len() == 6 {
                fields.insert(1, "");
            }
            if fields.len() != 7 || !header {
                return Err(invalid(
                    artifact,
                    "placement row must have seven fields after its header",
                ));
            }
            if !fields[3..=5]
                .iter()
                .all(|value| decimal_places(value) == Some(4))
            {
                return Err(invalid(
                    artifact,
                    "KiCad ASCII placement coordinates and angles require four decimal places",
                ));
            }
            placements.push(Placement {
                reference: fields[0].to_owned(),
                value: fields[1].to_owned(),
                footprint: fields[2].to_owned(),
                position: Point::new(
                    decimal_scaled(fields[3], 1_000_000, artifact)?,
                    decimal_scaled(fields[4], 1_000_000, artifact)?,
                ),
                rotation_units: decimal_scaled(fields[5], 10_000, artifact)?,
                side: match fields[6] {
                    "top" => Side::Front,
                    "bottom" => Side::Back,
                    _ => return Err(invalid(artifact, "placement side must be top or bottom")),
                },
            });
        }
    }
    if !metric_degrees || !all_sides || !header || !ended {
        return Err(invalid(
            artifact,
            "placement lacks the mm/degree, both-side, header, or end declaration",
        ));
    }
    Ok(placements)
}

fn decimal_places(value: &str) -> Option<usize> {
    value.split_once('.').map(|(_, fraction)| fraction.len())
}

pub(crate) fn bom_from_snapshot(snapshot: &BoardSnapshot) -> Vec<BomGroup> {
    let mut groups = BTreeMap::<(String, String), Vec<String>>::new();
    for component in &snapshot.components {
        if component.exclude_bom || component.dnp {
            continue;
        }
        groups
            .entry((component.value.clone(), component.footprint.clone()))
            .or_default()
            .push(component.reference.clone());
    }
    let mut result = groups
        .into_iter()
        .map(|((value, footprint), mut designators)| {
            designators.sort();
            BomGroup {
                designators,
                value,
                footprint,
            }
        })
        .collect::<Vec<_>>();
    result.sort();
    result
}

pub(crate) fn write_bom(groups: &[BomGroup]) -> Result<String, FabricationError> {
    let mut output = String::from("Designators,Value,Footprint,Quantity\n");
    for group in groups {
        if group.designators.is_empty() {
            return Err(invalid("bom.csv", "BOM group has no designators"));
        }
        for d in &group.designators {
            if d.is_empty() || d.contains(';') || d.chars().any(char::is_control) {
                return Err(invalid(
                    "bom.csv",
                    format!(
                        "invalid BOM designator `{d}`: must be non-empty and free of `;` and control characters"
                    ),
                ));
            }
        }
        if group.value.chars().any(char::is_control)
            || group.footprint.chars().any(char::is_control)
        {
            return Err(invalid(
                "bom.csv",
                "BOM value and footprint must not contain control characters",
            ));
        }
        let fields = [
            group.designators.join(";"),
            group.value.clone(),
            group.footprint.clone(),
            group.designators.len().to_string(),
        ];
        output.push_str(
            &fields
                .iter()
                .map(|field| csv_field(field))
                .collect::<Vec<_>>()
                .join(","),
        );
        output.push('\n');
    }
    Ok(output)
}

pub(crate) fn parse_bom(source: &str, artifact: &str) -> Result<Vec<BomGroup>, FabricationError> {
    let mut lines = source.lines();
    if lines.next() != Some("Designators,Value,Footprint,Quantity") {
        return Err(invalid(artifact, "unexpected BOM header"));
    }
    let mut groups = Vec::new();
    let mut row = Vec::new();
    for (index, line) in lines.enumerate() {
        csv_row(line, &artifact, &mut row)?;
        if row.len() != 4 {
            return Err(invalid(
                artifact,
                format!("BOM row {} needs four fields", index + 2),
            ));
        }
        let mut designators = row[0].split(';').map(str::to_owned).collect::<Vec<_>>();
        if designators.iter().any(String::is_empty) {
            return Err(invalid(artifact, "BOM designator is empty"));
        }
        designators.sort();
        let quantity = row[3]
            .parse::<usize>()
            .map_err(|_| invalid(artifact, "invalid BOM quantity"))?;
        if quantity != designators.len() {
            return Err(invalid(
                artifact,
                "BOM quantity differs from its designator count",
            ));
        }
        groups.push(BomGroup {
            designators,
            value: row[1].to_string(),
            footprint: row[2].to_string(),
        });
    }
    groups.sort();
    Ok(groups)
}

fn csv_field(value: &str) -> String {
    format!("\"{}\"", value.replace('"', "\"\""))
}

#[cfg(test)]
mod tests {
    use super::*;

    const POS: &str = "### Printed by KiCad version 9.0.2\n## Unit = mm, Angle = deg.\n## Side : All\n# Ref Val Package PosX PosY Rot Side\nJ3 Dual Dual 32.0000 -18.0000 90.0000 bottom\n## End\n";

    /// KiCad pads its columns with spaces, so an empty value leaves no field.
    #[test]
    fn a_row_without_a_value_keeps_its_other_fields() {
        let named = parse_placements(POS, "placement.pos").unwrap();
        let empty = POS.replace("J3 Dual Dual", "J3      Dual");
        let empty = parse_placements(&empty, "placement.pos").unwrap();
        assert_eq!(empty[0].value, "");
        let restored = Placement {
            value: "Dual".to_owned(),
            ..empty[0].clone()
        };
        assert_eq!(restored, named[0]);
        for fields in ["J3", "J3 Dual Dual Dual"] {
            let row = POS.replace("J3 Dual Dual", fields);
            assert!(parse_placements(&row, "placement.pos").is_err());
        }
    }

    #[test]
    fn rejects_wrong_units_side_and_bom_quantity() {
        let inches = POS.replace("Unit = mm", "Unit = inches");
        assert!(matches!(
            parse_placements(&inches, "placement.pos"),
            Err(FabricationError::Invalid { .. })
        ));
        let wrong_side = POS.replace("bottom", "left");
        assert!(matches!(
            parse_placements(&wrong_side, "placement.pos"),
            Err(FabricationError::Invalid { .. })
        ));
        let bom = "Designators,Value,Footprint,Quantity\n\"J1;J2\",\"Dual\",\"Dual\",\"1\"\n";
        assert!(matches!(
            parse_bom(bom, "bom.csv"),
            Err(FabricationError::Invalid { .. })
        ));
    }

    #[test]
    fn r11_7_placement_rejects_after_end_and_bom_validates_roundtrip() {
        // Content after `## End` must be rejected.
        let trailing_row = format!("{POS}J4 Dual Dual 10.0000 20.0000 0.0000 top\n");
        assert!(parse_placements(&trailing_row, "placement.pos").is_err());
        let trailing_comment = format!("{POS}### late comment\n");
        assert!(parse_placements(&trailing_comment, "placement.pos").is_err());
        // Blank lines after `## End` remain valid.
        let blank_after = format!("{POS}\n   \n");
        assert_eq!(
            parse_placements(&blank_after, "placement.pos")
                .unwrap()
                .len(),
            1
        );

        // `write_bom` must reject `;` in designators and control characters (`\n`, `\r`, `\0`).
        let bad_semi = vec![BomGroup {
            designators: vec!["U1;A".into()],
            value: "10k".into(),
            footprint: "R_0603".into(),
        }];
        assert!(write_bom(&bad_semi).is_err());

        for bad_group in [
            BomGroup {
                designators: vec!["R1\nR2".into()],
                value: "10k".into(),
                footprint: "R_0603".into(),
            },
            BomGroup {
                designators: vec!["R1".into()],
                value: "10k\r\n20k".into(),
                footprint: "R_0603".into(),
            },
            BomGroup {
                designators: vec!["R1".into()],
                value: "10k".into(),
                footprint: "R_0603\x00".into(),
            },
            BomGroup {
                designators: vec![],
                value: "10k".into(),
                footprint: "R_0603".into(),
            },
        ] {
            assert!(write_bom(&[bad_group]).is_err());
        }

        // Valid BOM with quotes, commas, and semicolons in value/footprint round-trips exactly.
        let good = vec![BomGroup {
            designators: vec!["R1".into(), "R2".into()],
            value: "10k, \"1%\"; thin-film".into(),
            footprint: "R_0603".into(),
        }];
        let csv = write_bom(&good).unwrap();
        assert_eq!(parse_bom(&csv, "bom.csv").unwrap(), good);
    }
}
