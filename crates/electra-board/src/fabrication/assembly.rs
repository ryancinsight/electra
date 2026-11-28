use super::{FabricationError, Point, Side, decimal_scaled, invalid};
use std::path::Path;

/// Counts recovered from one KiCad ASCII placement file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PlacementSummary {
    /// Placement row count across both board sides.
    pub placement_count: usize,
    /// Position grid emitted by KiCad's ASCII writer, in nanometres.
    pub grid_nm: i64,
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
        grid_nm: 100,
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
        if line.is_empty() || line.starts_with("###") {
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
            let fields = line.split_whitespace().collect::<Vec<_>>();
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
