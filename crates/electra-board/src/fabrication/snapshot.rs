use super::{FabricationError, Point, Segment, invalid};
use std::collections::{BTreeMap, BTreeSet};

/// Copper-hole plating class.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Plating {
    /// A plated through, blind, or buried hole.
    Plated,
    /// A mechanically drilled hole without plating.
    NonPlated,
}

/// Component side in board coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Side {
    /// Front copper side.
    Front,
    /// Back copper side.
    Back,
}

/// One component as saved in the KiCad board.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Component {
    pub(crate) reference: String,
    pub(crate) value: String,
    pub(crate) footprint: String,
    pub(crate) position: Point,
    pub(crate) rotation_units: i64,
    pub(crate) side: Side,
    pub(crate) exclude_bom: bool,
    pub(crate) exclude_position: bool,
    pub(crate) dnp: bool,
}

/// One copper pad and its saved net assignment.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Pad {
    pub(crate) layer: String,
    pub(crate) reference: String,
    pub(crate) number: String,
    pub(crate) net: String,
    pub(crate) position: Point,
}

/// One drilled hole in the saved board.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Hole {
    pub(crate) plating: Plating,
    pub(crate) position: Point,
    pub(crate) diameter_nm: i64,
}

/// A saved copper position that must survive plotting.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct CopperFeature {
    pub(crate) layer: String,
    pub(crate) net: String,
    pub(crate) position: Point,
}

/// Raw facts independently extracted from one saved KiCad board.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BoardSnapshot {
    pub(crate) grid_nm: i64,
    pub(crate) layers: Vec<String>,
    pub(crate) components: Vec<Component>,
    pub(crate) pads: Vec<Pad>,
    pub(crate) holes: Vec<Hole>,
    pub(crate) features: Vec<CopperFeature>,
    pub(crate) edges: Vec<Segment>,
}

impl BoardSnapshot {
    /// Parse the bounded CSV protocol emitted by the KiCad integration.
    pub fn parse(source: &str) -> Result<Self, FabricationError> {
        let mut snapshot = Self {
            grid_nm: 0,
            layers: Vec::new(),
            components: Vec::new(),
            pads: Vec::new(),
            holes: Vec::new(),
            features: Vec::new(),
            edges: Vec::new(),
        };
        for (line_index, line) in source.lines().enumerate() {
            if line.trim().is_empty() {
                continue;
            }
            let artifact = format!("board snapshot line {}", line_index + 1);
            let row = csv_row(line, &artifact)?;
            match row.first().map(String::as_str) {
                Some("grid") if row.len() == 2 && snapshot.grid_nm == 0 => {
                    snapshot.grid_nm = positive(&row[1], &artifact)?;
                }
                Some("layer") if row.len() == 2 => snapshot.layers.push(row[1].clone()),
                Some("component") if row.len() == 12 => {
                    snapshot.components.push(Component {
                        reference: required(&row[1], &artifact)?.to_owned(),
                        value: row[2].clone(),
                        footprint: required(&row[3], &artifact)?.to_owned(),
                        position: Point::new(
                            integer(&row[4], &artifact)?,
                            integer(&row[5], &artifact)?,
                        ),
                        rotation_units: integer(&row[6], &artifact)?,
                        side: side(&row[7], &artifact)?,
                        exclude_bom: boolean(&row[8], &artifact)?,
                        exclude_position: boolean(&row[9], &artifact)?,
                        dnp: boolean(&row[10], &artifact)?,
                    });
                    if row[11] != "board" {
                        return Err(invalid(
                            artifact,
                            "component coordinate system must be `board`",
                        ));
                    }
                }
                Some("pad") if row.len() == 8 && row[7] == "board" => {
                    snapshot.pads.push(Pad {
                        layer: required(&row[1], &artifact)?.to_owned(),
                        reference: required(&row[2], &artifact)?.to_owned(),
                        number: row[3].clone(),
                        net: row[4].clone(),
                        position: Point::new(
                            integer(&row[5], &artifact)?,
                            integer(&row[6], &artifact)?,
                        ),
                    });
                }
                Some("hole") if row.len() == 6 && row[5] == "board" => {
                    snapshot.holes.push(Hole {
                        plating: plating(&row[1], &artifact)?,
                        position: Point::new(
                            integer(&row[2], &artifact)?,
                            integer(&row[3], &artifact)?,
                        ),
                        diameter_nm: positive(&row[4], &artifact)?,
                    });
                }
                Some("feature") if row.len() == 6 && row[5] == "board" => {
                    snapshot.features.push(CopperFeature {
                        layer: required(&row[1], &artifact)?.to_owned(),
                        net: row[2].clone(),
                        position: Point::new(
                            integer(&row[3], &artifact)?,
                            integer(&row[4], &artifact)?,
                        ),
                    });
                }
                Some("edge") if row.len() == 6 && row[5] == "board" => {
                    let edge = Segment::new(
                        Point::new(integer(&row[1], &artifact)?, integer(&row[2], &artifact)?),
                        Point::new(integer(&row[3], &artifact)?, integer(&row[4], &artifact)?),
                    );
                    if edge.start == edge.end {
                        return Err(invalid(artifact, "outline edge must have nonzero length"));
                    }
                    snapshot.edges.push(edge);
                }
                _ => return Err(invalid(artifact, "unknown or malformed snapshot record")),
            }
        }
        if snapshot.grid_nm <= 0 || snapshot.layers.is_empty() || snapshot.edges.is_empty() {
            return Err(invalid(
                "board snapshot",
                "grid, copper layers, and outline edges are required",
            ));
        }
        let layer_set = snapshot.layers.iter().collect::<BTreeSet<_>>();
        if layer_set.len() != snapshot.layers.len()
            || snapshot
                .pads
                .iter()
                .any(|pad| !layer_set.contains(&pad.layer))
            || snapshot
                .features
                .iter()
                .any(|feature| !layer_set.contains(&feature.layer))
        {
            return Err(invalid(
                "board snapshot",
                "layers must be unique and contain every feature",
            ));
        }
        validate_edges(&snapshot.edges)?;
        Ok(snapshot)
    }
}

fn validate_edges(edges: &[Segment]) -> Result<(), FabricationError> {
    if edges.iter().copied().collect::<BTreeSet<_>>().len() != edges.len() {
        return Err(invalid(
            "board snapshot",
            "outline contains a duplicate edge",
        ));
    }
    let mut adjacent = BTreeMap::<Point, Vec<Point>>::new();
    for edge in edges {
        adjacent.entry(edge.start).or_default().push(edge.end);
        adjacent.entry(edge.end).or_default().push(edge.start);
    }
    if adjacent.values().any(|neighbors| neighbors.len() != 2) {
        return Err(invalid(
            "board snapshot",
            "outline segments must form one closed non-branching loop",
        ));
    }
    let Some(first) = adjacent.keys().next().copied() else {
        return Err(invalid("board snapshot", "outline is empty"));
    };
    let mut pending = vec![first];
    let mut visited = BTreeSet::new();
    while let Some(point) = pending.pop() {
        if visited.insert(point) {
            pending.extend(
                adjacent
                    .get(&point)
                    .expect("invariant: traversal points come from the adjacency map")
                    .iter()
                    .copied(),
            );
        }
    }
    if visited.len() != adjacent.len() {
        return Err(invalid(
            "board snapshot",
            "outline contains more than one closed loop",
        ));
    }
    Ok(())
}

pub(crate) fn csv_row(line: &str, artifact: &str) -> Result<Vec<String>, FabricationError> {
    let mut fields = Vec::new();
    let mut field = String::new();
    let mut chars = line.chars().peekable();
    let mut quoted = false;
    while let Some(character) = chars.next() {
        match character {
            '"' if quoted && chars.peek() == Some(&'"') => {
                field.push('"');
                chars.next();
            }
            '"' => quoted = !quoted,
            ',' if !quoted => {
                fields.push(std::mem::take(&mut field));
            }
            value if value.is_control() => {
                return Err(invalid(artifact, "control character in CSV"));
            }
            value => field.push(value),
        }
    }
    if quoted {
        return Err(invalid(artifact, "unterminated quoted CSV field"));
    }
    fields.push(field);
    Ok(fields)
}

fn required<'a>(value: &'a str, artifact: &str) -> Result<&'a str, FabricationError> {
    (!value.is_empty())
        .then_some(value)
        .ok_or_else(|| invalid(artifact, "required field is empty"))
}

fn integer(value: &str, artifact: &str) -> Result<i64, FabricationError> {
    value
        .parse()
        .map_err(|_| invalid(artifact, format!("invalid integer `{value}`")))
}

fn positive(value: &str, artifact: &str) -> Result<i64, FabricationError> {
    let parsed = integer(value, artifact)?;
    (parsed > 0)
        .then_some(parsed)
        .ok_or_else(|| invalid(artifact, "value must be positive"))
}

fn boolean(value: &str, artifact: &str) -> Result<bool, FabricationError> {
    match value {
        "true" => Ok(true),
        "false" => Ok(false),
        _ => Err(invalid(artifact, "boolean must be true or false")),
    }
}

fn side(value: &str, artifact: &str) -> Result<Side, FabricationError> {
    match value {
        "front" => Ok(Side::Front),
        "back" => Ok(Side::Back),
        _ => Err(invalid(artifact, "side must be front or back")),
    }
}

fn plating(value: &str, artifact: &str) -> Result<Plating, FabricationError> {
    match value {
        "plated" => Ok(Plating::Plated),
        "nonplated" => Ok(Plating::NonPlated),
        _ => Err(invalid(artifact, "plating must be plated or nonplated")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const RECTANGLE: &str = "grid,1\nlayer,F.Cu\nedge,0,0,10,0,board\nedge,10,0,10,5,board\nedge,10,5,0,5,board\nedge,0,5,0,0,board\n";

    #[test]
    fn requires_one_closed_linear_profile() {
        let snapshot = BoardSnapshot::parse(RECTANGLE)
            .expect("invariant: four rectangle edges form one closed profile");
        assert_eq!(snapshot.edges.len(), 4);

        let open = RECTANGLE.replace("edge,0,5,0,0,board\n", "");
        assert!(matches!(
            BoardSnapshot::parse(&open),
            Err(FabricationError::Invalid { .. })
        ));

        let second_loop = format!(
            "{RECTANGLE}edge,20,0,30,0,board\nedge,30,0,30,5,board\nedge,30,5,20,5,board\nedge,20,5,20,0,board\n"
        );
        assert!(matches!(
            BoardSnapshot::parse(&second_loop),
            Err(FabricationError::Invalid { .. })
        ));
    }

    #[test]
    fn rejects_unknown_coordinate_systems() {
        let shifted = RECTANGLE.replace("edge,0,0,10,0,board", "edge,0,0,10,0,plot");
        assert!(matches!(
            BoardSnapshot::parse(&shifted),
            Err(FabricationError::Invalid { .. })
        ));
    }
}
