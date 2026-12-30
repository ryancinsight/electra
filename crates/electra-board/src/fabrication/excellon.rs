use super::{FabricationError, Plating, Point, decimal_scaled, invalid};
use crate::geom::Nm;
use std::collections::BTreeMap;
use std::path::Path;

/// Counts recovered from one metric decimal Excellon drill file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DrillSummary {
    /// Hole count in the file.
    pub hole_count: usize,
    /// Plating class declared by the XNC file function attribute.
    pub plating: Plating,
    /// KiCad's metric Excellon coordinate grid.
    pub grid_nm: Nm,
}

/// Independently inspect one metric decimal Excellon drill file.
pub fn inspect_excellon(path: &Path) -> Result<DrillSummary, FabricationError> {
    let source = std::fs::read_to_string(path).map_err(|source| FabricationError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    let hits = parse(&source, &path.display().to_string())?;
    summary(hits, &path.display().to_string())
}

fn summary(hits: Vec<DrillHit>, artifact: &str) -> Result<DrillSummary, FabricationError> {
    let plating = hits
        .first()
        .map(|hit| hit.plating)
        .ok_or_else(|| invalid(artifact, "drill file contains no holes"))?;
    Ok(DrillSummary {
        hole_count: hits.len(),
        plating,
        grid_nm: Nm(1_000),
    })
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct DrillHit {
    pub(crate) plating: Plating,
    pub(crate) position: Point,
    pub(crate) diameter_nm: i64,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Section {
    BeforeHeader,
    Header,
    Body,
}

pub(crate) fn parse(source: &str, artifact: &str) -> Result<Vec<DrillHit>, FabricationError> {
    let mut section = Section::BeforeHeader;
    let mut metric = false;
    let mut decimal_format = false;
    let mut absolute = false;
    let mut drill_mode = false;
    let mut ended = false;
    let mut saw_end_percent = false;
    let mut plating = None;
    let mut tools = BTreeMap::<u32, i64>::new();
    let mut selected = None;
    let mut hits = Vec::new();
    for raw in source.lines() {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        // A single trailing percent sign is a common end mark after M30.
        if ended {
            if line == "%" && !saw_end_percent {
                saw_end_percent = true;
                continue;
            }
            return Err(invalid(artifact, "command after the end of the file"));
        }
        if let Some(comment) = line.strip_prefix(';') {
            if comment.trim() == "FORMAT={-:-/ absolute / metric / decimal}" {
                decimal_format = true;
            }
            if let Some(value) = comment.trim().strip_prefix("#@! TF.FileFunction,") {
                if plating.is_some() {
                    return Err(invalid(artifact, "duplicate drill file function"));
                }
                plating = Some(if value.starts_with("Plated,") {
                    Plating::Plated
                } else if value.starts_with("NonPlated,") {
                    Plating::NonPlated
                } else {
                    return Err(invalid(artifact, "drill file has mixed or unknown plating"));
                });
            }
            continue;
        }
        match line {
            "M48" if section == Section::BeforeHeader => section = Section::Header,
            "FMAT,2" if section == Section::Header => {}
            "METRIC" if section == Section::Header => metric = true,
            "%" if section == Section::Header => section = Section::Body,
            "G90" if section == Section::Body => absolute = true,
            "G05" if section == Section::Body => drill_mode = true,
            "M30" if section == Section::Body => ended = true,
            _ if line.starts_with('T') && line.contains('C') && section == Section::Header => {
                let (tool, diameter) = line[1..]
                    .split_once('C')
                    .ok_or_else(|| invalid(artifact, "malformed drill tool"))?;
                let tool = tool
                    .parse::<u32>()
                    .map_err(|_| invalid(artifact, "invalid drill tool number"))?;
                let diameter = decimal_scaled(diameter, 1_000_000, artifact)?;
                if tool == 0 || diameter <= 0 || tools.insert(tool, diameter).is_some() {
                    return Err(invalid(artifact, "duplicate or invalid drill tool"));
                }
            }
            _ if line.starts_with('T') && !line.contains('C') && section == Section::Body => {
                let tool = line[1..]
                    .parse::<u32>()
                    .map_err(|_| invalid(artifact, "invalid selected drill tool"))?;
                selected = Some(tool);
            }
            _ if line.starts_with('X') && section == Section::Body => {
                if !metric || !absolute || !drill_mode {
                    return Err(invalid(
                        artifact,
                        "drill hit before metric absolute drill mode",
                    ));
                }
                let (x, y) = line[1..]
                    .split_once('Y')
                    .ok_or_else(|| invalid(artifact, "drill hit lacks Y coordinate"))?;
                let tool =
                    selected.ok_or_else(|| invalid(artifact, "drill hit has no selected tool"))?;
                let diameter_nm = *tools
                    .get(&tool)
                    .ok_or_else(|| invalid(artifact, "selected drill tool was not declared"))?;
                hits.push(DrillHit {
                    plating: plating
                        .ok_or_else(|| invalid(artifact, "missing drill plating attribute"))?,
                    position: Point::new(
                        decimal_scaled(x, 1_000_000, artifact)?,
                        decimal_scaled(y, 1_000_000, artifact)?,
                    ),
                    diameter_nm,
                });
            }
            _ => {
                return Err(invalid(
                    artifact,
                    format!("unsupported Excellon command `{line}`"),
                ));
            }
        }
    }
    if section != Section::Body
        || !metric
        || !decimal_format
        || !absolute
        || !drill_mode
        || !ended
        || plating.is_none()
    {
        return Err(invalid(
            artifact,
            "incomplete metric absolute Excellon file",
        ));
    }
    Ok(hits)
}

#[cfg(test)]
mod tests {
    use super::*;

    const XNC_EXAMPLE: &str = "M48\n; FORMAT={-:-/ absolute / metric / decimal}\n; #@! TF.FileFunction,Plated,1,4,PTH\nFMAT,2\nMETRIC\nT01C0.6\n%\nG90\nG05\nT01\nX9.01Y3.3375\nX9.01Y4.3125\nM30\n";

    #[test]
    fn reads_published_metric_tool_and_drill_hits() {
        let holes = parse(XNC_EXAMPLE, "XNC 2021.11 sections 2.8 and 3")
            .expect("invariant: published XNC subset is valid");
        assert_eq!(holes.len(), 2);
        assert_eq!(holes[0].diameter_nm, 600_000);
        assert_eq!(holes[0].position, Point::new(9_010_000, 3_337_500));
        assert_eq!(
            summary(holes, "fixture")
                .expect("invariant: published drill example contains holes")
                .hole_count,
            2
        );
    }

    #[test]
    fn nothing_follows_the_end_and_a_number_has_one_sign() {
        for (from, to) in [
            ("M30\n", "M30\nX1.0Y1.0\n"),
            ("M30\n", "M30\n; note\n"),
            ("X9.01Y3.3375", "X-+9.01Y3.3375"),
            ("X9.01Y3.3375", "X+-9.01Y3.3375"),
            ("PTH\n", "PTH\n; #@! TF.FileFunction,NonPlated,1,4,NPTH\n"),
        ] {
            let source = XNC_EXAMPLE.replace(from, to);
            assert!(parse(&source, "fixture").is_err(), "{to}");
        }
        let signed = XNC_EXAMPLE.replace("X9.01Y3.3375", "X+9.01Y-3.3375");
        let holes = parse(&signed, "signs").unwrap();
        assert_eq!(holes[0].position, Point::new(9_010_000, -3_337_500));
        // Some writers close the file with a percent sign.
        assert!(parse(&format!("{XNC_EXAMPLE}%\n \n"), "end mark").is_ok());
    }

    #[test]
    fn rejects_unknown_tools_and_inch_units() {
        let unknown = XNC_EXAMPLE.replace("T01\nX", "T02\nX");
        assert!(matches!(
            parse(&unknown, "fixture"),
            Err(FabricationError::Invalid { .. })
        ));
        let inches = XNC_EXAMPLE.replace("METRIC", "INCH");
        assert!(matches!(
            parse(&inches, "fixture"),
            Err(FabricationError::Invalid { .. })
        ));
    }

    #[test]
    fn r11_5_enforces_header_close_and_command_ordering() {
        // Missing `%` header terminator.
        let missing_percent = XNC_EXAMPLE.replace("%\n", "");
        assert!(parse(&missing_percent, "missing %").is_err());

        // Tool definition `T..C..` after `%` header close.
        let late_tool = XNC_EXAMPLE.replace("G90\n", "G90\nT02C0.8\n");
        assert!(parse(&late_tool, "late tool").is_err());

        // `METRIC` after `%` header close.
        let late_metric = XNC_EXAMPLE
            .replace("METRIC\n", "")
            .replace("G90\n", "METRIC\nG90\n");
        assert!(parse(&late_metric, "late metric").is_err());

        // Drill hit before `G90` (absolute mode).
        let hit_before_g90 = XNC_EXAMPLE.replace(
            "G90\nG05\nT01\nX9.01Y3.3375\n",
            "G05\nT01\nX9.01Y3.3375\nG90\n",
        );
        assert!(parse(&hit_before_g90, "hit before G90").is_err());

        // Drill hit before `METRIC` (missing METRIC entirely).
        let no_metric = XNC_EXAMPLE.replace("METRIC\n", "");
        assert!(parse(&no_metric, "no metric").is_err());

        // Body command `G90` inside header before `%`.
        let g90_in_header = XNC_EXAMPLE.replace("T01C0.6\n%\nG90\n", "T01C0.6\nG90\n%\n");
        assert!(parse(&g90_in_header, "G90 in header").is_err());
    }
}
