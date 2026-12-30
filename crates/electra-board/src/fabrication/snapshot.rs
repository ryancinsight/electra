use super::{FabricationError, Point, Segment, invalid};
use std::{
    borrow::Cow,
    collections::{BTreeMap, BTreeSet, HashSet},
    fmt::Display,
    sync::Arc,
};

/// One shared copy of each name. Boards repeat a few net, layer and pad names many times.
#[derive(Default)]
pub(crate) struct Names(HashSet<Arc<str>>);

impl Names {
    pub(crate) fn share(&mut self, name: &str) -> Arc<str> {
        if let Some(shared) = self.0.get(name) {
            return shared.clone();
        }
        let shared = Arc::<str>::from(name);
        self.0.insert(shared.clone());
        shared
    }
}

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
    pub(crate) layer: Arc<str>,
    pub(crate) reference: Arc<str>,
    pub(crate) number: Arc<str>,
    pub(crate) net: Arc<str>,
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
    pub(crate) layer: Arc<str>,
    pub(crate) net: Arc<str>,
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
        let mut names = Names::default();
        let mut row = Vec::new();
        for (line_index, line) in source.lines().enumerate() {
            if line.trim().is_empty() {
                continue;
            }
            let artifact = format_args!("board snapshot line {}", line_index + 1);
            csv_row(line, &artifact, &mut row)?;
            match row.first().map(Cow::as_ref) {
                Some("grid") if row.len() == 2 && snapshot.grid_nm == 0 => {
                    snapshot.grid_nm = positive(&row[1], &artifact)?;
                }
                Some("layer") if row.len() == 2 => {
                    snapshot
                        .layers
                        .push(required(&row[1], &artifact)?.to_owned());
                }
                Some("component") if row.len() == 12 => {
                    snapshot.components.push(Component {
                        reference: required(&row[1], &artifact)?.to_owned(),
                        value: row[2].to_string(),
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
                        layer: names.share(required(&row[1], &artifact)?),
                        reference: names.share(required(&row[2], &artifact)?),
                        number: names.share(&row[3]),
                        net: names.share(&row[4]),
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
                        layer: names.share(required(&row[1], &artifact)?),
                        net: names.share(&row[2]),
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
        let layer_set = snapshot
            .layers
            .iter()
            .map(String::as_str)
            .collect::<BTreeSet<_>>();
        if layer_set.len() != snapshot.layers.len()
            || snapshot
                .pads
                .iter()
                .any(|pad| !layer_set.contains(&*pad.layer))
            || snapshot
                .features
                .iter()
                .any(|feature| !layer_set.contains(&*feature.layer))
        {
            return Err(invalid(
                "board snapshot",
                "layers must be unique and contain every feature",
            ));
        }
        validate_edges(&snapshot.edges)?;
        // These lists dominate a routed board. Growth leaves up to half of them unused.
        snapshot.pads.shrink_to_fit();
        snapshot.features.shrink_to_fit();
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

/// Split one CSV line into `fields`, replacing its content. Fields without quotes are borrowed.
pub(crate) fn csv_row<'a>(
    line: &'a str,
    artifact: &impl Display,
    fields: &mut Vec<Cow<'a, str>>,
) -> Result<(), FabricationError> {
    fields.clear();
    if line.chars().any(char::is_control) {
        return Err(invalid(artifact, "control character in CSV"));
    }
    let (mut start, mut quoted, mut quotes) = (0, false, false);
    for (at, byte) in line.bytes().enumerate() {
        match byte {
            // An escaped quote toggles twice.
            b'"' => (quoted, quotes) = (!quoted, true),
            b',' if !quoted => {
                fields.push(csv_value(&line[start..at], quotes));
                (start, quotes) = (at + 1, false);
            }
            _ => {}
        }
    }
    if quoted {
        return Err(invalid(artifact, "unterminated quoted CSV field"));
    }
    fields.push(csv_value(&line[start..], quotes));
    Ok(())
}

fn csv_value(field: &str, quotes: bool) -> Cow<'_, str> {
    if !quotes {
        return Cow::Borrowed(field);
    }
    let mut value = String::with_capacity(field.len());
    let mut chars = field.chars().peekable();
    let mut quoted = false;
    while let Some(character) = chars.next() {
        match character {
            '"' if quoted && chars.next_if_eq(&'"').is_some() => value.push('"'),
            '"' => quoted = !quoted,
            other => value.push(other),
        }
    }
    Cow::Owned(value)
}

fn required<'a>(value: &'a str, artifact: &impl Display) -> Result<&'a str, FabricationError> {
    (!value.is_empty())
        .then_some(value)
        .ok_or_else(|| invalid(artifact, "required field is empty"))
}

fn integer(value: &str, artifact: &impl Display) -> Result<i64, FabricationError> {
    value
        .parse()
        .map_err(|_| invalid(artifact, format!("invalid integer `{value}`")))
}

fn positive(value: &str, artifact: &impl Display) -> Result<i64, FabricationError> {
    let parsed = integer(value, artifact)?;
    (parsed > 0)
        .then_some(parsed)
        .ok_or_else(|| invalid(artifact, "value must be positive"))
}

fn boolean(value: &str, artifact: &impl Display) -> Result<bool, FabricationError> {
    match value {
        "true" => Ok(true),
        "false" => Ok(false),
        _ => Err(invalid(artifact, "boolean must be true or false")),
    }
}

fn side(value: &str, artifact: &impl Display) -> Result<Side, FabricationError> {
    match value {
        "front" => Ok(Side::Front),
        "back" => Ok(Side::Back),
        _ => Err(invalid(artifact, "side must be front or back")),
    }
}

fn plating(value: &str, artifact: &impl Display) -> Result<Plating, FabricationError> {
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

    #[test]
    fn csv_fields_borrow_plain_text_and_decode_quotes() {
        let mut row = Vec::new();
        csv_row("a,,\"b,\"\"c\"\"\",d\"e,\"f,µm", &"row", &mut row)
            .expect("invariant: every quoted section is closed");
        assert_eq!(row, ["a", "", "b,\"c\"", "de,f", "µm"]);
        assert!(matches!(row[0], Cow::Borrowed("a")));
        // The buffer keeps nothing of the previous line.
        csv_row("", &"row", &mut row).expect("invariant: an empty line is one empty field");
        assert_eq!(row, [""]);
        for line in ["a,\"b", "a,\u{7}"] {
            assert!(csv_row(line, &"row", &mut row).is_err());
        }
    }

    #[test]
    fn repeated_names_share_one_allocation() {
        let source = format!(
            "{RECTANGLE}pad,F.Cu,R1,1,N1,0,0,board\nfeature,F.Cu,N1,1,1,board\nfeature,F.Cu,N1,2,2,board\n"
        );
        let snapshot = BoardSnapshot::parse(&source).expect("invariant: valid snapshot");
        let [first, second] = &snapshot.features[..] else {
            panic!("two features");
        };
        assert!(Arc::ptr_eq(&first.net, &second.net));
        assert!(Arc::ptr_eq(&first.net, &snapshot.pads[0].net));
        assert!(Arc::ptr_eq(&first.layer, &snapshot.pads[0].layer));
    }
}
