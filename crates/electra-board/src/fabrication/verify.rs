use super::{
    BoardSnapshot, FabricationError, Point, Segment, assembly, excellon, gerber, invalid,
    nearby::Nearby, read_text,
};
use crate::fabrication::{Plating, gerber::FileFunction};
use crate::geom::Nm;
use std::{path::Path, sync::Arc};

const GERBER_TICK_NM: i64 = 1;
const EXCELLON_TICK_NM: i64 = 1_000;
const PLACEMENT_TICK_NM: i64 = 100;

/// Counts and layer identities recovered from a manufacturing package.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PackageSummary {
    /// KiCad copper layers in physical order.
    pub copper_layers: Vec<String>,
    /// Copper pad/net entries recovered from Gerber X2 attributes.
    pub pad_count: usize,
    /// Plated hole count recovered from Excellon.
    pub plated_hole_count: usize,
    /// Non-plated hole count recovered from Excellon.
    pub non_plated_hole_count: usize,
    /// BOM designator count.
    pub bom_designator_count: usize,
    /// Pick-and-place row count.
    pub placement_count: usize,
    /// Coarsest position grid used by the package.
    pub grid_nm: Nm,
}

#[derive(Debug)]
struct Package {
    summary: PackageSummary,
    pads: Vec<(Arc<str>, gerber::GerberPad)>,
    features: Vec<(Arc<str>, Arc<str>, Point)>,
    holes: Vec<excellon::DrillHit>,
    outline: Vec<Segment>,
    placements: Vec<assembly::Placement>,
    bom: Vec<assembly::BomGroup>,
}

/// Read a package independently and compare it with facts extracted from its saved board.
pub fn verify_package(
    path: &Path,
    expected: &BoardSnapshot,
) -> Result<PackageSummary, FabricationError> {
    validate_board_coordinates(expected)?;
    let package = read_package(path)?;
    let mut differences = Vec::new();
    if package.summary.copper_layers != expected.layers {
        differences.push(format!(
            "copper layers {:?} != {:?}",
            package.summary.copper_layers, expected.layers
        ));
    }
    compare_pads(&package, expected, &mut differences);
    compare_holes(&package, expected, &mut differences);
    compare_outline(&package, expected, &mut differences);
    compare_features(&package, expected, &mut differences);
    compare_assembly(&package, expected, &mut differences);
    if differences.is_empty() {
        Ok(package.summary)
    } else {
        Err(FabricationError::Mismatch { differences })
    }
}

fn validate_board_coordinates(snapshot: &BoardSnapshot) -> Result<(), FabricationError> {
    let invalid_y = |point: Point| point.y_nm == i64::MIN;
    if snapshot
        .components
        .iter()
        .any(|item| invalid_y(item.position))
        || snapshot.pads.iter().any(|item| invalid_y(item.position))
        || snapshot.holes.iter().any(|item| invalid_y(item.position))
        || snapshot
            .features
            .iter()
            .any(|item| invalid_y(item.position))
        || snapshot
            .edges
            .iter()
            .any(|edge| invalid_y(edge.start) || invalid_y(edge.end))
    {
        return Err(invalid(
            "board snapshot",
            "coordinate cannot be transformed to fabrication coordinates",
        ));
    }
    Ok(())
}

/// Read and validate the internal contracts of an existing package.
pub fn inspect_package(path: &Path) -> Result<PackageSummary, FabricationError> {
    Ok(read_package(path)?.summary)
}

fn read_package(path: &Path) -> Result<Package, FabricationError> {
    let layer_map = read_layer_map(path)?;
    let gerbers = gerber_files(path)?;
    let copper_files = gerbers
        .iter()
        .filter_map(|(file, layer)| match layer.function {
            FileFunction::Copper { index } => Some((index, file.as_str())),
            FileFunction::Profile => None,
        })
        .collect::<Vec<_>>();
    if !layer_bindings_match(&layer_map, &copper_files) {
        return Err(invalid("layer-map.csv", "copper rows and Gerbers differ"));
    }
    let mut pads = Vec::new();
    let mut features = Vec::new();
    let mut profile = None;
    for (file, layer) in gerbers {
        match layer.function {
            FileFunction::Copper { index } => {
                let name = layer_map
                    .iter()
                    .find(|(mapped, _, mapped_file)| *mapped == index && mapped_file == &file)
                    .map(|(_, name, _)| Arc::<str>::from(name.as_str()))
                    .ok_or_else(|| invalid("layer-map.csv", format!("no entry for `{file}`")))?;
                pads.extend(layer.pads.into_iter().map(|pad| (name.clone(), pad)));
                features.extend(
                    layer
                        .features
                        .into_iter()
                        .map(|(net, point)| (name.clone(), net, point)),
                );
            }
            FileFunction::Profile => {
                if profile.replace(layer.profile_segments).is_some() {
                    return Err(invalid("Gerber package", "multiple profile files"));
                }
            }
        }
    }
    let outline = profile.ok_or_else(|| invalid("Gerber package", "missing profile file"))?;
    if outline.is_empty() {
        return Err(invalid("profile Gerber", "profile has no line segments"));
    }
    let mut holes = Vec::new();
    for entry in std::fs::read_dir(path).map_err(|source| FabricationError::Io {
        path: path.to_path_buf(),
        source,
    })? {
        let entry = entry.map_err(|source| FabricationError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        if entry.path().extension().and_then(|value| value.to_str()) == Some("drl") {
            holes.extend(excellon::parse(
                &read_text(&entry.path())?,
                &entry.file_name().to_string_lossy(),
            )?);
        }
    }
    let placements =
        assembly::parse_placements(&read_text(&path.join("placement.pos"))?, "placement.pos")?;
    let bom = assembly::parse_bom(&read_text(&path.join("bom.csv"))?, "bom.csv")?;
    let copper_layers = layer_map
        .into_iter()
        .map(|(_, name, _)| name)
        .collect::<Vec<_>>();
    let summary = PackageSummary {
        copper_layers,
        pad_count: pads.len(),
        plated_hole_count: holes
            .iter()
            .filter(|hole| hole.plating == Plating::Plated)
            .count(),
        non_plated_hole_count: holes
            .iter()
            .filter(|hole| hole.plating == Plating::NonPlated)
            .count(),
        bom_designator_count: bom.iter().map(|group| group.designators.len()).sum(),
        placement_count: placements.len(),
        grid_nm: Nm(EXCELLON_TICK_NM),
    };
    Ok(Package {
        summary,
        pads,
        features,
        holes,
        outline,
        placements,
        bom,
    })
}

fn layer_bindings_match(
    layer_map: &[(usize, String, String)],
    copper_files: &[(usize, &str)],
) -> bool {
    layer_map.len() == copper_files.len()
        && layer_map.iter().all(|(index, _, file)| {
            copper_files
                .iter()
                .filter(|(actual_index, actual_file)| actual_index == index && actual_file == file)
                .count()
                == 1
        })
}

pub(crate) fn gerber_files(
    path: &Path,
) -> Result<Vec<(String, gerber::GerberLayer)>, FabricationError> {
    let mut files = Vec::new();
    for entry in std::fs::read_dir(path).map_err(|source| FabricationError::Io {
        path: path.to_path_buf(),
        source,
    })? {
        let entry = entry.map_err(|source| FabricationError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        if entry.path().extension().and_then(|value| value.to_str()) == Some("gbr") {
            let name = entry.file_name().to_string_lossy().into_owned();
            files.push((
                name.clone(),
                gerber::parse(&read_text(&entry.path())?, &name)?,
            ));
        }
    }
    if files.is_empty() {
        Err(invalid("Gerber package", "no Gerber files"))
    } else {
        Ok(files)
    }
}

fn read_layer_map(path: &Path) -> Result<Vec<(usize, String, String)>, FabricationError> {
    let source = read_text(&path.join("layer-map.csv"))?;
    let mut lines = source.lines();
    if lines.next() != Some("Index,Layer,File") {
        return Err(invalid("layer-map.csv", "unexpected header"));
    }
    let mut rows = Vec::new();
    let mut fields = Vec::new();
    let mut seen_layers = std::collections::BTreeSet::new();
    for line in lines {
        crate::fabrication::snapshot::csv_row(line, &"layer-map.csv", &mut fields)?;
        if fields.len() != 3 {
            return Err(invalid("layer-map.csv", "row needs three fields"));
        }
        let index = fields[0]
            .parse::<usize>()
            .map_err(|_| invalid("layer-map.csv", "invalid layer index"))?;
        let layer = fields[1].trim();
        let file = fields[2].trim();
        if layer.is_empty() || file.is_empty() {
            return Err(invalid(
                "layer-map.csv",
                "layer name and file name must be non-empty",
            ));
        }
        if !seen_layers.insert(layer.to_owned()) {
            return Err(invalid("layer-map.csv", "duplicate copper layer name"));
        }
        rows.push((index, fields[1].to_string(), fields[2].to_string()));
    }
    if rows.is_empty() {
        return Err(invalid("layer-map.csv", "no copper layers listed"));
    }
    rows.sort_by_key(|row| row.0);
    if rows
        .iter()
        .enumerate()
        .any(|(position, row)| row.0 != position + 1)
    {
        return Err(invalid("layer-map.csv", "layer indices must be contiguous"));
    }
    Ok(rows)
}

/// Maximum-cardinality bipartite matching (greedy seed + Kuhn augmenting paths) so nearby
/// identical-type features within `2 * tick_nm` cannot fail matching due to traversal order.
fn bipartite_match(adj: &[Vec<usize>], right_count: usize) -> Vec<Option<usize>> {
    let mut match_right: Vec<Option<usize>> = vec![None; right_count];
    let mut match_left: Vec<Option<usize>> = vec![None; adj.len()];
    for (u, neighbors) in adj.iter().enumerate() {
        if let Some(&v) = neighbors.iter().find(|&&v| match_right[v].is_none()) {
            match_left[u] = Some(v);
            match_right[v] = Some(u);
        }
    }
    fn dfs(
        u: usize,
        adj: &[Vec<usize>],
        seen: &mut [u32],
        stamp: u32,
        match_right: &mut [Option<usize>],
        match_left: &mut [Option<usize>],
    ) -> bool {
        for &v in &adj[u] {
            if seen[v] == stamp {
                continue;
            }
            seen[v] = stamp;
            if match_right[v]
                .is_none_or(|prev| dfs(prev, adj, seen, stamp, match_right, match_left))
            {
                match_right[v] = Some(u);
                match_left[u] = Some(v);
                return true;
            }
        }
        false
    }
    let mut seen = vec![0u32; right_count];
    let mut stamp = 0u32;
    for u in 0..adj.len() {
        if match_left[u].is_none() && !adj[u].is_empty() {
            stamp += 1;
            dfs(u, adj, &mut seen, stamp, &mut match_right, &mut match_left);
        }
    }
    match_left
}

fn compare_pads(package: &Package, expected: &BoardSnapshot, differences: &mut Vec<String>) {
    if package.pads.len() != expected.pads.len() {
        differences.push(format!(
            "pad/net count {} != {}",
            package.pads.len(),
            expected.pads.len()
        ));
    }
    let positions = package.pads.iter().map(|(_, pad)| pad.position);
    let nearby = Nearby::new(positions.enumerate(), GERBER_TICK_NM);
    let adj: Vec<Vec<usize>> = expected
        .pads
        .iter()
        .map(|pad| {
            let expected_position = board_point(pad.position);
            nearby.candidates(expected_position, |index| {
                let (layer, actual) = &package.pads[index];
                actual.position.near(expected_position, GERBER_TICK_NM)
                    && layer == &pad.layer
                    && actual.reference == pad.reference
                    && actual.number == pad.number
                    && actual.net == pad.net
            })
        })
        .collect();
    let matched = bipartite_match(&adj, package.pads.len());
    for (pad, hit) in expected.pads.iter().zip(matched) {
        if hit.is_none() {
            let expected_position = board_point(pad.position);
            differences.push(format!(
                "missing pad {}.{} net `{}` on {} at {},{}",
                pad.reference,
                pad.number,
                pad.net,
                pad.layer,
                expected_position.x_nm,
                expected_position.y_nm
            ));
        }
    }
}

fn compare_holes(package: &Package, expected: &BoardSnapshot, differences: &mut Vec<String>) {
    if package.holes.len() != expected.holes.len() {
        differences.push(format!(
            "hole count {} != {}",
            package.holes.len(),
            expected.holes.len()
        ));
    }
    let positions = package.holes.iter().map(|hole| hole.position);
    let nearby = Nearby::new(positions.enumerate(), EXCELLON_TICK_NM);
    let adj: Vec<Vec<usize>> = expected
        .holes
        .iter()
        .map(|hole| {
            let position = board_point(hole.position);
            nearby.candidates(position, |index| {
                let actual = &package.holes[index];
                actual.plating == hole.plating
                    && actual.diameter_nm.abs_diff(hole.diameter_nm)
                        <= EXCELLON_TICK_NM.unsigned_abs()
                    && actual.position.near(position, EXCELLON_TICK_NM)
            })
        })
        .collect();
    let matched = bipartite_match(&adj, package.holes.len());
    for (hole, hit) in expected.holes.iter().zip(matched) {
        if hit.is_none() {
            let position = board_point(hole.position);
            differences.push(format!(
                "missing {:?} {} nm hole at {},{}",
                hole.plating, hole.diameter_nm, position.x_nm, position.y_nm
            ));
        }
    }
}

fn compare_outline(package: &Package, expected: &BoardSnapshot, differences: &mut Vec<String>) {
    if package.outline.len() != expected.edges.len() {
        differences.push(format!(
            "outline segment count {} != {}",
            package.outline.len(),
            expected.edges.len()
        ));
        return;
    }
    // Rounding can swap the ends of a segment, so either end can lie at the start of an edge.
    let ends = package.outline.iter().enumerate();
    let nearby = Nearby::new(
        ends.flat_map(|(index, actual)| [(index, actual.start), (index, actual.end)]),
        GERBER_TICK_NM,
    );
    let adj: Vec<Vec<usize>> = expected
        .edges
        .iter()
        .map(|edge| {
            let edge = Segment::new(board_point(edge.start), board_point(edge.end));
            nearby.candidates(edge.start, |index| {
                package.outline[index].near(edge, GERBER_TICK_NM)
            })
        })
        .collect();
    let matched = bipartite_match(&adj, package.outline.len());
    for (edge, hit) in expected.edges.iter().zip(matched) {
        if hit.is_none() {
            let edge = Segment::new(board_point(edge.start), board_point(edge.end));
            differences.push(format!("missing outline segment {edge:?}"));
        }
    }
}

fn compare_features(package: &Package, expected: &BoardSnapshot, differences: &mut Vec<String>) {
    if package.features.len() != expected.features.len() {
        differences.push(format!(
            "routed feature count {} != {}",
            package.features.len(),
            expected.features.len()
        ));
    }
    let positions = package.features.iter().map(|&(_, _, position)| position);
    let nearby = Nearby::new(positions.enumerate(), GERBER_TICK_NM);
    let adj: Vec<Vec<usize>> = expected
        .features
        .iter()
        .map(|feature| {
            let point = board_point(feature.position);
            nearby.candidates(point, |index| {
                let (layer, net, actual) = &package.features[index];
                actual.near(point, GERBER_TICK_NM) && layer == &feature.layer && net == &feature.net
            })
        })
        .collect();
    let matched = bipartite_match(&adj, package.features.len());
    for (feature, hit) in expected.features.iter().zip(matched) {
        if hit.is_none() {
            let point = board_point(feature.position);
            differences.push(format!(
                "missing {} feature for `{}` at {},{}",
                feature.layer, feature.net, point.x_nm, point.y_nm
            ));
        }
    }
}

fn compare_assembly(package: &Package, expected: &BoardSnapshot, differences: &mut Vec<String>) {
    let expected_placements = expected
        .components
        .iter()
        .filter(|item| !item.exclude_position && !item.dnp)
        .collect::<Vec<_>>();
    if package.placements.len() != expected_placements.len() {
        differences.push(format!(
            "placement count {} != {}",
            package.placements.len(),
            expected_placements.len()
        ));
    }
    let mut matched = vec![false; package.placements.len()];
    let positions = package.placements.iter().map(|part| part.position);
    let nearby = Nearby::new(positions.enumerate(), PLACEMENT_TICK_NM);
    for component in expected_placements {
        let point = board_point(component.position);
        let found = nearby.first(point, |index| {
            let actual = &package.placements[index];
            !matched[index]
                && actual.position.near(point, PLACEMENT_TICK_NM)
                && actual.reference == component.reference
                && actual.value == token(&component.value)
                && actual.footprint == token(&component.footprint)
                && same_rotation(actual.rotation_units, component.rotation_units)
                && actual.side == component.side
        });
        if let Some(index) = found {
            matched[index] = true;
        } else {
            differences.push(format!(
                "placement {} position/rotation/side differs",
                component.reference
            ));
        }
    }
    let expected_bom = assembly::bom_from_snapshot(expected);
    if package.bom != expected_bom {
        differences.push("BOM groups or designators differ".to_owned());
    }
}

fn board_point(point: Point) -> Point {
    Point::new(point.x_nm, -point.y_nm)
}
/// Whether two angles in 0.0001° point the same way to within one unit.
fn same_rotation(a: i64, b: i64) -> bool {
    const TURN: i64 = 3_600_000;
    let apart = (a.rem_euclid(TURN) - b.rem_euclid(TURN)).rem_euclid(TURN);
    apart.min(TURN - apart) <= 1
}
fn token(value: &str) -> String {
    value.replace(' ', "_")
}

#[cfg(test)]
mod tests;
