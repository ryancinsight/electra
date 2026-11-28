use super::{FabricationError, assembly, excellon, gerber, invalid, read_text};
use crate::fabrication::{Plating, gerber::FileFunction};
use std::path::Path;

const EXCELLON_TICK_NM: i64 = 1_000;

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
    /// Coarsest position grid used by the package, in nanometres.
    pub grid_nm: i64,
}

/// Read and validate the internal contracts of an existing package.
pub fn inspect_package(path: &Path) -> Result<PackageSummary, FabricationError> {
    read_package(path)
}

fn read_package(path: &Path) -> Result<PackageSummary, FabricationError> {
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
                    .map(|(_, name, _)| name.clone())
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
    Ok(PackageSummary {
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
        grid_nm: EXCELLON_TICK_NM,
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

fn gerber_files(path: &Path) -> Result<Vec<(String, gerber::GerberLayer)>, FabricationError> {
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
    for line in lines {
        let fields = crate::fabrication::snapshot::csv_row(line, "layer-map.csv")?;
        if fields.len() != 3 {
            return Err(invalid("layer-map.csv", "row needs three fields"));
        }
        let index = fields[0]
            .parse::<usize>()
            .map_err(|_| invalid("layer-map.csv", "invalid layer index"))?;
        rows.push((index, fields[1].clone(), fields[2].clone()));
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

#[cfg(test)]
mod tests;
