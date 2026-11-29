use super::{FabricationError, Point, Segment, invalid};
use std::path::Path;

/// Counts and physical role recovered from one Gerber file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GerberSummary {
    /// One-based copper layer index, or `None` for a profile file.
    pub copper_layer: Option<usize>,
    /// Pads carrying X2 component and pin attributes.
    pub pad_count: usize,
    /// Net-attributed plotted positions.
    pub feature_count: usize,
    /// Linear profile segments.
    pub profile_segment_count: usize,
    /// Coordinate grid declared by format 4.6, in nanometres.
    pub grid_nm: i64,
}

/// Independently inspect one metric Gerber X2 copper or profile file.
pub fn inspect_gerber(path: &Path) -> Result<GerberSummary, FabricationError> {
    let source = std::fs::read_to_string(path).map_err(|source| FabricationError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    Ok(summarize(parse(&source, &path.display().to_string())?))
}

fn summarize(layer: GerberLayer) -> GerberSummary {
    GerberSummary {
        copper_layer: match layer.function {
            FileFunction::Copper { index } => Some(index),
            FileFunction::Profile => None,
        },
        pad_count: layer.pads.len(),
        feature_count: layer.features.len(),
        profile_segment_count: layer.profile_segments.len(),
        grid_nm: 1,
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum FileFunction {
    Copper { index: usize },
    Profile,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct GerberPad {
    pub(crate) reference: String,
    pub(crate) number: String,
    pub(crate) net: String,
    pub(crate) position: Point,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct GerberLayer {
    pub(crate) function: FileFunction,
    pub(crate) pads: Vec<GerberPad>,
    pub(crate) features: Vec<(String, Point)>,
    pub(crate) profile_segments: Vec<Segment>,
}

pub(crate) fn parse(source: &str, artifact: &str) -> Result<GerberLayer, FabricationError> {
    let mut function = None;
    let mut metric = false;
    let mut format = false;
    let mut ended = false;
    let mut in_region = false;
    let mut current = None;
    let mut net = None::<String>;
    let mut pin = None::<(String, String)>;
    let mut pads = Vec::new();
    let mut features = Vec::new();
    let mut profile_segments = Vec::new();
    let mut lines = source.lines();
    while let Some(raw) = lines.next() {
        if let Some(declaration) = raw.trim_start().strip_prefix("%AM") {
            aperture_macro(declaration, &mut lines, artifact)?;
            continue;
        }
        let token = raw.trim().trim_matches('%').trim_end_matches('*');
        if token.is_empty()
            || token.starts_with("G04")
            || token.starts_with("TA.")
            || token.starts_with("ADD")
            || token == "LPD"
            || token == "G01"
            || token.starts_with('D')
        {
            continue;
        }
        if let Some(value) = token.strip_prefix("TF.FileFunction,") {
            if function.is_some() {
                return Err(invalid(artifact, "duplicate file function"));
            }
            function = Some(parse_function(value, artifact)?);
        } else if token.starts_with("TF.") {
            continue;
        } else if token == "FSLAX46Y46" {
            format = true;
        } else if token.starts_with("FS") {
            return Err(invalid(
                artifact,
                "only absolute metric 4.6 coordinates are supported",
            ));
        } else if token == "MOMM" {
            metric = true;
        } else if token.starts_with("MO") {
            return Err(invalid(artifact, "Gerber unit must be millimetres"));
        } else if token == "G36" {
            if in_region || matches!(function.as_ref(), Some(FileFunction::Profile)) {
                return Err(invalid(
                    artifact,
                    "profile regions and nested Gerber regions are unsupported",
                ));
            }
            in_region = true;
        } else if token == "G37" {
            if !in_region {
                return Err(invalid(artifact, "Gerber region end lacks a region start"));
            }
            in_region = false;
        } else if token == "TD" {
            net = None;
            pin = None;
        } else if token.starts_with("TD.") {
            continue;
        } else if let Some(value) = token.strip_prefix("TO.N,") {
            net = Some(if value == "N/C" {
                String::new()
            } else {
                value.to_owned()
            });
        } else if let Some(value) = token.strip_prefix("TO.P,") {
            let (reference, number) = value
                .split_once(',')
                .ok_or_else(|| invalid(artifact, "pad attribute needs reference and number"))?;
            pin = Some((reference.to_owned(), number.to_owned()));
        } else if token == "M02" {
            ended = true;
        } else if token.starts_with('X') || token.starts_with('Y') {
            let (point, operation) = coordinate(token, current, artifact)?;
            match operation {
                1 => {
                    if let Some(start) = current {
                        if !in_region && let Some(name) = &net {
                            features.push((name.clone(), start));
                            features.push((name.clone(), point));
                        }
                        if !in_region {
                            profile_segments.push(Segment::new(start, point));
                        }
                    }
                }
                2 => {}
                3 => {
                    if let Some((reference, number)) = &pin {
                        pads.push(GerberPad {
                            reference: reference.clone(),
                            number: number.clone(),
                            net: net.clone().unwrap_or_default(),
                            position: point,
                        });
                    }
                    if !in_region && let Some(name) = &net {
                        features.push((name.clone(), point));
                    }
                }
                _ => return Err(invalid(artifact, "unsupported Gerber operation")),
            }
            current = Some(point);
        } else {
            return Err(invalid(
                artifact,
                format!("unsupported Gerber command `{token}`"),
            ));
        }
    }
    if !metric || !format || !ended || in_region {
        return Err(invalid(artifact, "missing metric format or end command"));
    }
    Ok(GerberLayer {
        function: function.ok_or_else(|| invalid(artifact, "missing file function"))?,
        pads,
        features,
        profile_segments,
    })
}

/// Consume a percent-delimited aperture template. This reader compares flash
/// locations and X2 attributes. Rendering the template's image is outside its
/// contract. The closing delimiter can share the opening or a later line.
fn aperture_macro<'a>(
    declaration: &'a str,
    lines: &mut std::str::Lines<'a>,
    artifact: &str,
) -> Result<(), FabricationError> {
    let (name, first) = declaration
        .split_once('*')
        .ok_or_else(|| invalid(artifact, "aperture macro lacks a name terminator"))?;
    if name.is_empty() || name.contains(['%', ' ', '\t']) {
        return Err(invalid(artifact, "invalid aperture macro name"));
    }
    let mut saw_block = false;
    let mut end_of_block = true;
    for line in std::iter::once(first).chain(lines.by_ref()) {
        let (body, suffix) = line
            .split_once('%')
            .map_or((line, None), |(b, s)| (b, Some(s)));
        for part in body.split_inclusive('*') {
            let part = part.trim();
            if part.is_empty() {
                continue;
            }
            if end_of_block {
                let Some(start) = part.as_bytes().first() else {
                    continue;
                };
                if !start.is_ascii_digit() && *start != b'$' {
                    return Err(invalid(artifact, "invalid aperture macro block"));
                }
                saw_block = true;
            }
            end_of_block = part.ends_with('*');
        }
        if let Some(rest) = suffix {
            return if rest.trim().is_empty() && saw_block && end_of_block {
                Ok(())
            } else {
                Err(invalid(artifact, "invalid aperture macro delimiter"))
            };
        }
    }
    Err(invalid(artifact, "unterminated aperture macro"))
}

fn parse_function(value: &str, artifact: &str) -> Result<FileFunction, FabricationError> {
    if value == "Profile,NP" || value == "Profile,P" {
        return Ok(FileFunction::Profile);
    }
    let mut fields = value.split(',');
    if fields.next() != Some("Copper") {
        return Err(invalid(
            artifact,
            "package contains a non-copper, non-profile Gerber",
        ));
    }
    let index = fields
        .next()
        .and_then(|field| field.strip_prefix('L'))
        .ok_or_else(|| invalid(artifact, "copper file function lacks a layer index"))?
        .parse::<usize>()
        .map_err(|_| invalid(artifact, "invalid copper layer index"))?;
    if index == 0 {
        return Err(invalid(artifact, "copper layer indices start at one"));
    }
    Ok(FileFunction::Copper { index })
}

fn coordinate(
    token: &str,
    current: Option<Point>,
    artifact: &str,
) -> Result<(Point, u8), FabricationError> {
    let operation_at = token
        .rfind('D')
        .ok_or_else(|| invalid(artifact, "coordinate lacks an operation"))?;
    let operation = token[operation_at + 1..]
        .parse::<u8>()
        .map_err(|_| invalid(artifact, "invalid coordinate operation"))?;
    let fields = &token[..operation_at];
    let x_at = fields.find('X');
    let y_at = fields.find('Y');
    if fields.contains('I') || fields.contains('J') {
        return Err(invalid(
            artifact,
            "circular Gerber interpolation is unsupported",
        ));
    }
    let x = match (x_at, y_at) {
        (Some(x), Some(y)) if x < y => Some(&fields[x + 1..y]),
        (Some(x), None) => Some(&fields[x + 1..]),
        _ => None,
    };
    let y = y_at.map(|index| &fields[index + 1..]);
    let prior = current.unwrap_or(Point::new(0, 0));
    let x_nm = x.map_or(Ok(prior.x_nm), |value| fixed(value, artifact))?;
    let y_nm = y.map_or(Ok(prior.y_nm), |value| fixed(value, artifact))?;
    Ok((Point::new(x_nm, y_nm), operation))
}

fn fixed(value: &str, artifact: &str) -> Result<i64, FabricationError> {
    value
        .parse::<i64>()
        .map_err(|_| invalid(artifact, format!("invalid fixed coordinate `{value}`")))
}

#[cfg(test)]
mod tests {
    use super::*;

    const PAD_EXAMPLE: &str = "%TF.FileFunction,Copper,L1,Top*%\n%FSLAX46Y46*%\n%MOMM*%\n%TO.P,U1,4*%\n%TO.N,Clk3*%\nX5600000Y1200000D03*\nM02*\n";
    const PROFILE_EXAMPLE: &str = "%TF.FileFunction,Profile,NP*%\n%FSLAX46Y46*%\n%MOMM*%\nX0Y0D02*\nX10000000Y0D01*\nX10000000Y-5000000D01*\nX0Y-5000000D01*\nX0Y0D01*\nM02*\n";

    #[test]
    fn reads_published_x2_pad_and_net_attributes() {
        let layer = parse(PAD_EXAMPLE, "Ucamco 2024.05 sections 4.2 and 5.6")
            .expect("invariant: published Gerber subset is valid");
        assert_eq!(layer.function, FileFunction::Copper { index: 1 });
        assert_eq!(layer.pads[0].reference, "U1");
        assert_eq!(layer.pads[0].number, "4");
        assert_eq!(layer.pads[0].net, "Clk3");
        assert_eq!(layer.pads[0].position, Point::new(5_600_000, 1_200_000));
        assert_eq!(summarize(layer).pad_count, 1);
    }

    #[test]
    fn rejects_imperial_or_missing_coordinate_contracts() {
        let imperial = PAD_EXAMPLE.replace("MOMM", "MOIN");
        assert!(matches!(
            parse(&imperial, "fixture"),
            Err(FabricationError::Invalid { .. })
        ));
        let no_format = PAD_EXAMPLE.replace("%FSLAX46Y46*%\n", "");
        assert!(matches!(
            parse(&no_format, "fixture"),
            Err(FabricationError::Invalid { .. })
        ));
    }

    #[test]
    fn preserves_each_undirected_profile_segment() {
        let layer = parse(PROFILE_EXAMPLE, "Ucamco 2024.05 section 4.2")
            .expect("invariant: published Gerber line operations are valid");
        assert_eq!(layer.profile_segments.len(), 4);
        assert_eq!(
            layer.profile_segments[0],
            Segment::new(Point::new(0, 0), Point::new(10_000_000, 0))
        );
    }

    #[test]
    fn rejects_profile_regions_and_excludes_copper_region_contours() {
        let profile_region = PROFILE_EXAMPLE
            .replace("X0Y0D02*\n", "G36*\nX0Y0D02*\n")
            .replace("M02*", "G37*\nM02*");
        assert!(matches!(
            parse(&profile_region, "profile region"),
            Err(FabricationError::Invalid { .. })
        ));

        let copper_region = PAD_EXAMPLE.replace(
            "X5600000Y1200000D03*",
            "G36*\nX0Y0D02*\nX5600000Y1200000D01*\nX0Y0D01*\nG37*",
        );
        let layer = parse(&copper_region, "copper region")
            .expect("invariant: a closed copper region is a supported non-feature contour");
        assert_eq!(layer.features, Vec::new());
        assert_eq!(layer.profile_segments, Vec::new());
    }

    #[test]
    fn reads_macro_defined_roundrect_flashes() {
        let rounded_pad = "%TF.FileFunction,Copper,L1,Top*%\n%FSLAX46Y46*%\n%MOMM*%\n%AMRoundRect*\n0 rectangle*\n1,1,1*%\n%ADD10RoundRect*%\n%TO.P,R1,1*%\n%TO.N,DRAIN*%\nD10*\nX5600000Y1200000D03*\nM02*\n";
        let layer = parse(rounded_pad, "KiCad 9 X2 macro flash")
            .expect("invariant: macro-defined flash is valid");
        assert_eq!(layer.pads.len(), 1);
        assert_eq!(layer.pads[0].reference, "R1");
        assert_eq!(layer.pads[0].position, Point::new(5_600_000, 1_200_000));
    }

    #[test]
    fn macro_delimiters_are_independent_of_newlines() {
        let pad = parse(PAD_EXAMPLE, "single pad").unwrap();
        for definition in ["%AMCircle*1,1,0.5,0,0*%", "%AMCircle*\n1,1,0.5,0,0*\n%"] {
            let valid = format!("{definition}\n{PAD_EXAMPLE}");
            assert_eq!(parse(&valid, "macro pad").unwrap(), pad);
        }
        for definition in [
            "%AMOuter*\n%AMInner*\n1,1,0.5,0,0*%",
            "%AMEmpty*%",
            "%AMBad*1,1,0,0%",
        ] {
            let invalid = format!("{definition}\n{PAD_EXAMPLE}");
            assert!(matches!(
                parse(&invalid, "invalid template"),
                Err(FabricationError::Invalid { .. })
            ));
        }
    }

    #[test]
    fn rejects_unterminated_macros_and_arc_interpolation() {
        let unterminated = PAD_EXAMPLE.replace("%TO.P,U1,4*%", "%AMBad*\n1,1,1*");
        assert!(matches!(
            parse(&unterminated, "unterminated macro"),
            Err(FabricationError::Invalid { .. })
        ));
        let arc = PAD_EXAMPLE.replace(
            "X5600000Y1200000D03*",
            "G75*\nG02*\nX5600000Y1200000I1J1D01*",
        );
        assert!(matches!(
            parse(&arc, "unsupported arc"),
            Err(FabricationError::Invalid { .. })
        ));
    }
}
