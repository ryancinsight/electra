mod aperture;
mod attribute;
use super::{FabricationError, Point, Segment, invalid, snapshot::Names};
use crate::geom::Nm;
use std::{borrow::Cow, path::Path, sync::Arc};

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
    /// Coordinate grid declared by format 4.6.
    pub grid_nm: Nm,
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
        grid_nm: Nm(1),
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum FileFunction {
    Copper { index: usize },
    Profile,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct GerberPad {
    pub(crate) reference: Arc<str>,
    pub(crate) number: Arc<str>,
    pub(crate) net: Arc<str>,
    pub(crate) position: Point,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct GerberLayer {
    pub(crate) function: FileFunction,
    pub(crate) pads: Vec<GerberPad>,
    pub(crate) features: Vec<(Arc<str>, Point)>,
    pub(crate) profile_segments: Vec<Segment>,
}

pub(crate) fn parse(source: &str, artifact: &str) -> Result<GerberLayer, FabricationError> {
    let mut function = None;
    let mut metric = false;
    let mut format = false;
    let mut ended = false;
    let mut in_region = false;
    // The specification starts there.
    let mut current = Point::new(0, 0);
    let mut names = Names::default();
    let mut net = None::<Arc<str>>;
    let mut pin = None::<(Arc<str>, Arc<str>)>;
    let mut pads = Vec::new();
    let mut features = Vec::new();
    let mut profile_segments = Vec::new();
    let mut lines = source.lines();
    let mut rest = "";
    while let Some(line) = next_text(rest, &mut lines) {
        let late = || invalid(artifact, "command after the end of the file");
        if let Some(declaration) = line.strip_prefix("%AM") {
            if ended {
                return Err(late());
            }
            rest = aperture::consume(declaration, &mut lines, artifact)?;
            continue;
        }
        let command = line.trim_start_matches('%');
        let (token, after) = match command.split_once('*') {
            Some((token, after)) => (token, after.strip_prefix('%').unwrap_or(after)),
            None => return Err(invalid(artifact, format!("`{line}` lacks its end `*`"))),
        };
        rest = after;
        if token.is_empty() {
            continue;
        }
        if ended {
            return Err(late());
        }
        if token.starts_with("G04")
            || token.starts_with("TA.")
            || token.starts_with("ADD")
            || token == "LPD"
            || token == "G01"
        {
            continue;
        }
        if let Some(value) = token.strip_prefix("TF.FileFunction,") {
            if function.is_some() {
                return Err(invalid(artifact, "duplicate file function"));
            }
            function = Some(parse_function(value, artifact)?);
        } else if token == "TF.FilePolarity,Negative" {
            return Err(invalid(
                artifact,
                "a negative file shows the absence of copper",
            ));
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
        } else if token == "TD.N" || token == "TO.N" {
            net = None;
        } else if token == "TD.P" || token == "TO.P" {
            pin = None;
        } else if token.starts_with("TD.") {
            // Other attributes are not kept, so their deletion changes nothing.
            continue;
        } else if let Some(value) = token.strip_prefix("TO.N,") {
            let value = if value == "N/C" { "" } else { value };
            net = Some(names.share(&attribute(value, artifact)?));
        } else if let Some(value) = token.strip_prefix("TO.P,") {
            let (reference, number) = value
                .split_once(',')
                .ok_or_else(|| invalid(artifact, "pad attribute needs reference and number"))?;
            // A third field holds the function of the pin.
            let number = number.split_once(',').map_or(number, |(number, _)| number);
            pin = Some((
                names.share(&attribute(reference, artifact)?),
                names.share(&attribute(number, artifact)?),
            ));
        } else if token.starts_with("TO.") {
            // Other object attributes are not kept.
            continue;
        } else if token == "M02" {
            ended = true;
        } else if token.starts_with(['X', 'Y', 'D']) {
            let (fields, code) = token.rsplit_once('D').unwrap_or((token, ""));
            let code = number(code).ok_or_else(|| invalid(artifact, "invalid operation code"))?;
            if fields.is_empty() && code >= 10 {
                // An aperture has no effect on positions.
                continue;
            }
            let point = coordinate(fields, current, artifact)?;
            match code {
                1 => {
                    if !in_region {
                        if let Some(name) = &net {
                            features.push((name.clone(), current));
                            features.push((name.clone(), point));
                        }
                        if !matches!(function.as_ref(), Some(FileFunction::Copper { .. })) {
                            profile_segments.push(Segment::new(current, point));
                        }
                    }
                }
                2 => {}
                3 if in_region => return Err(invalid(artifact, "flash inside a region")),
                3 => {
                    if let Some((reference, number)) = &pin {
                        pads.push(GerberPad {
                            reference: reference.clone(),
                            number: number.clone(),
                            net: net.clone().unwrap_or_default(),
                            position: point,
                        });
                    }
                    if let Some(name) = &net {
                        features.push((name.clone(), point));
                    }
                }
                _ => return Err(invalid(artifact, "unsupported Gerber operation")),
            }
            current = point;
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
    let function = function.ok_or_else(|| invalid(artifact, "missing file function"))?;
    if !matches!(function, FileFunction::Profile) {
        profile_segments.clear();
    }
    Ok(GerberLayer {
        function,
        pads,
        features,
        profile_segments,
    })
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

/// Text up to the end of the line, starting with the next command.
fn next_text<'a>(rest: &'a str, lines: &mut std::str::Lines<'a>) -> Option<&'a str> {
    std::iter::once(rest)
        .chain(lines)
        .map(str::trim)
        .find(|text| text.bytes().any(|byte| byte != b'%'))
}

fn attribute<'a>(field: &'a str, artifact: &str) -> Result<Cow<'a, str>, FabricationError> {
    attribute::unescape(field)
        .ok_or_else(|| invalid(artifact, format!("invalid escape in attribute `{field}`")))
}

/// Unsigned decimal number without a sign.
fn number(digits: &str) -> Option<u32> {
    (digits.bytes().all(|byte| byte.is_ascii_digit()))
        .then(|| digits.parse().ok())
        .flatten()
}

/// Position of an operation. An absent coordinate keeps its last value.
fn coordinate(fields: &str, current: Point, artifact: &str) -> Result<Point, FabricationError> {
    if fields.contains(['I', 'J']) {
        return Err(invalid(
            artifact,
            "circular Gerber interpolation is unsupported",
        ));
    }
    let (x, y) = match (fields.strip_prefix('X'), fields.strip_prefix('Y')) {
        (Some(rest), _) => rest
            .split_once('Y')
            .map_or((Some(rest), None), |(x, y)| (Some(x), Some(y))),
        (None, None) if !fields.is_empty() => {
            return Err(invalid(artifact, format!("invalid coordinates `{fields}`")));
        }
        (None, y) => (None, y),
    };
    let value = |field: Option<&str>, last| field.map_or(Ok(last), |v| fixed(v, artifact));
    Ok(Point::new(value(x, current.x_nm)?, value(y, current.y_nm)?))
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

    fn refused(source: &str) -> String {
        match parse(source, "fixture") {
            Err(FabricationError::Invalid { reason, .. }) => reason,
            other => panic!("{other:?} from {source}"),
        }
    }

    /// Gerber 2016.01 section 4.2: an operation without coordinates acts at the current point.
    #[test]
    fn an_operation_without_coordinates_acts_at_the_current_point() {
        let flash = "X5600000Y1200000D03*";
        let plain = parse(PAD_EXAMPLE, "plain").unwrap();
        for bare in ["D03*", "D3*"] {
            let split = format!("X5600000Y1200000D02*\n{bare}");
            let layer = parse(&PAD_EXAMPLE.replace(flash, &split), "bare flash").unwrap();
            assert_eq!(layer, plain);
        }
        // Aperture codes start at ten, and selecting one plots nothing.
        let selected = PAD_EXAMPLE.replace(flash, &format!("D10*\n{flash}\nD123*"));
        assert_eq!(parse(&selected, "aperture").unwrap(), plain);
        let dot = "X5600000Y1200000D02*\nD01*";
        let layer = parse(&PAD_EXAMPLE.replace(flash, dot), "bare draw").unwrap();
        assert_eq!(layer.features.len(), 2);
        assert_eq!(layer.features[0], layer.features[1]);

        for code in [
            "D00", "D04", "D9", "D", "D+3", "D3X", "D10D03", "DabcD03", "DD03", "D03D03",
        ] {
            let split = format!("X5600000Y1200000D02*\n{code}*");
            refused(&PAD_EXAMPLE.replace(flash, &split));
        }
        // Gerber 2016.01 starts with the current point at the origin.
        for (first, position) in [
            ("D03*", (0, 0)),
            ("D02*\nD03*", (0, 0)),
            ("X5600000D03*", (5_600_000, 0)),
            ("Y1200000D02*\nD03*", (0, 1_200_000)),
        ] {
            let layer = parse(&PAD_EXAMPLE.replace(flash, first), first).unwrap();
            assert_eq!(layer.pads.len(), 1, "{first}");
            assert_eq!(layer.pads[0].position, Point::new(position.0, position.1));
        }
        let layer = parse(&PAD_EXAMPLE.replace(flash, "X5Y7D01*"), "first line").unwrap();
        assert_eq!(layer.features[0].1, Point::new(0, 0));
        assert_eq!(layer.features[1].1, Point::new(5, 7));
    }

    /// KiCad clears one attribute by writing it without a value.
    #[test]
    fn an_attribute_without_a_value_is_cleared() {
        let after = |clear: &str| {
            let flashes = format!("{clear}\nX0Y0D03*\nM02*");
            parse(&PAD_EXAMPLE.replace("M02*", &flashes), clear).unwrap()
        };
        let layer = after("%TO.P*%");
        assert_eq!((layer.pads.len(), layer.features.len()), (1, 2));
        let layer = after("%TO.N*%");
        assert_eq!((layer.pads.len(), layer.features.len()), (2, 1));
        assert_eq!(&*layer.pads[1].net, "");
    }

    #[test]
    fn nothing_is_left_out_without_an_error() {
        let flash = "X5600000Y1200000D03*";
        // The file ends at M02.
        for late in [flash, "G04 late*", "M02*", "%TO.N,VCC*%"] {
            refused(&format!("{PAD_EXAMPLE}{late}\n"));
        }
        assert!(parse(&format!("{PAD_EXAMPLE}\n \n"), "trailing space").is_ok());
        // An empty block holds no command.
        let expected = parse(PAD_EXAMPLE, "lines").unwrap();
        for (from, to) in [
            ("D03*", "D03**"),
            ("M02*", "*\n**\nM02*\n*"),
            ("X5", "%*%\n%%\nX5"),
        ] {
            let source = PAD_EXAMPLE.replace(from, to);
            assert_eq!(parse(&source, to).unwrap(), expected);
        }
        // Several commands on one line all count.
        let one_line = PAD_EXAMPLE.replace('\n', "");
        assert_eq!(parse(&one_line, "one line").unwrap(), expected);
        for before in [
            "G04 comment*",
            "%ADD10C,0.5*%D10*",
            "D10*",
            "%TA.AperFunction,Via*%",
        ] {
            let source = PAD_EXAMPLE.replace(flash, &format!("{before}{flash}"));
            assert_eq!(parse(&source, before).unwrap(), expected);
        }
        refused(&PAD_EXAMPLE.replace(flash, "X5600000Y1200000D03"));
        // A region is a contour, and a flash cannot be a part of one.
        refused(&PAD_EXAMPLE.replace(flash, &format!("G36*\n{flash}\nG37*")));
        // The image of a negative file shows where copper is absent.
        let polarity = |value: &str| format!("%TF.FilePolarity,{value}*%\n{PAD_EXAMPLE}");
        assert_eq!(parse(&polarity("Positive"), "positive").unwrap(), expected);
        refused(&polarity("Negative"));
    }

    /// The characters that end a field or a command are written as escapes.
    #[test]
    fn attribute_values_are_unescaped_and_split_first() {
        let source = PAD_EXAMPLE
            .replace("TO.P,U1,4", r"TO.P,U\u002C1,4\u002A,CLK\u002CIN")
            .replace("TO.N,Clk3", r"TO.N,3\u00B5\u0025\u005C\U0001F600");
        let layer = parse(&source, "escapes").unwrap();
        assert_eq!(&*layer.pads[0].reference, "U,1");
        // The third field of a pad is the function of the pin.
        assert_eq!(&*layer.pads[0].number, "4*");
        assert_eq!(&*layer.pads[0].net, "3µ%\\😀");
        let pair = PAD_EXAMPLE.replace("Clk3", r"a\uD83D\uDE00b");
        assert_eq!(&*parse(&pair, "pair").unwrap().pads[0].net, "a😀b");
        // An object attribute that is not used changes nothing.
        let component = PAD_EXAMPLE.replace("%TO.N", "%TO.C,U1*%\n%TO.N");
        assert_eq!(
            parse(&component, "component").unwrap(),
            parse(PAD_EXAMPLE, "plain").unwrap()
        );
        for broken in [
            r"\u00",
            r"\uZZZZ",
            r"\n",
            r"\",
            r"\uD800",
            r"\u+123",
            r"\uD83Dx",
            r"\uD83D\u0041",
            r"\uDE00",
        ] {
            refused(&PAD_EXAMPLE.replace("Clk3", broken));
        }
    }

    /// Ucamco 2024.05 section 5.4: a named deletion removes that attribute only.
    #[test]
    fn a_named_deletion_clears_one_attribute() {
        let flashes = "X6000000Y1200000D03*\n%TD.N*%\nX7000000Y1200000D03*\nM02*";
        let source = PAD_EXAMPLE.replace("M02*", &format!("%TD.P*%\n%TD.C*%\n{flashes}"));
        let layer = parse(&source, "named deletion").unwrap();
        assert_eq!(layer.pads.len(), 1);
        assert_eq!(layer.features.len(), 2);
        // The pad outlives the net.
        let source = PAD_EXAMPLE.replace("M02*", "%TD.N*%\nX6000000Y1200000D03*\nM02*");
        let layer = parse(&source, "net deletion").unwrap();
        assert_eq!(layer.features.len(), 1);
        assert_eq!(&*layer.pads[1].net, "");
        assert_eq!(&*layer.pads[1].number, "4");
    }

    #[test]
    fn reads_published_x2_pad_and_net_attributes() {
        let layer = parse(PAD_EXAMPLE, "Ucamco 2024.05 sections 4.2 and 5.6")
            .expect("invariant: published Gerber subset is valid");
        assert_eq!(layer.function, FileFunction::Copper { index: 1 });
        assert_eq!(&*layer.pads[0].reference, "U1");
        assert_eq!(&*layer.pads[0].number, "4");
        assert_eq!(&*layer.pads[0].net, "Clk3");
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
        let rounded_pad = "%TF.FileFunction,Copper,L1,Top*%\n%FSLAX46Y46*%\n%MOMM*%\n%AMRoundRect*\n0 rectangle*\n1,1,1,0,0*%\n%ADD10RoundRect*%\n%TO.P,R1,1*%\n%TO.N,DRAIN*%\nD10*\nX5600000Y1200000D03*\nM02*\n";
        let layer = parse(rounded_pad, "KiCad 9 X2 macro flash")
            .expect("invariant: macro-defined flash is valid");
        assert_eq!(layer.pads.len(), 1);
        assert_eq!(&*layer.pads[0].reference, "R1");
        assert_eq!(layer.pads[0].position, Point::new(5_600_000, 1_200_000));
    }

    #[test]
    fn macro_delimiters_are_independent_of_newlines() {
        let pad = parse(PAD_EXAMPLE, "single pad").unwrap();
        for definition in [
            "%AMCircle*1,1,0.5,0,0*%",
            "%AMCircle*$1=2x(1+0.5)*1,1,$1,\n0,0*%",
            "%AMCircle*\n1,1,0.5,0,0*\n%",
        ] {
            let valid = format!("{definition}\n{PAD_EXAMPLE}");
            assert_eq!(parse(&valid, "macro pad").unwrap(), pad);
        }
        for definition in [
            "%AMOuter*\n%AMInner*\n1,1,0.5,0,0*%",
            "%AMEmpty*%",
            "%AMBad*1*%",
            "%AMBad*$1*%",
            "%AMBad*20,1,1,1,1,1,1,$1+*%",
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

    #[test]
    fn copper_tracks_do_not_populate_profile_segments() {
        let copper_tracks = "%TF.FileFunction,Copper,L1,Top*%\n%FSLAX46Y46*%\n%MOMM*%\n%TO.N,SIG1*%\nX0Y0D02*\nX5000000Y0D01*\nX5000000Y3000000D01*\nM02*\n";
        let layer = parse(copper_tracks, "copper tracks").expect("valid copper Gerber");
        assert_eq!(layer.function, FileFunction::Copper { index: 1 });
        assert_eq!(layer.features.len(), 4);
        assert!(
            layer.profile_segments.is_empty(),
            "copper D01* draws must not be reported as profile segments"
        );
        let summary = summarize(layer);
        assert_eq!(summary.profile_segment_count, 0);
        assert_eq!(summary.feature_count, 4);
    }

    #[test]
    fn r11_4_macro_same_line_trailing_commands_and_spaced_var_assignment() {
        let pad = parse(PAD_EXAMPLE, "single pad").unwrap();
        // Same-line trailing Gerber commands after `%AM...*%` and spaces before `=` in `$1 = ...`.
        for prefix in [
            "%AMCircle*$1 = 0.5*1,1,$1,0,0*%%ADD10Circle*%",
            "%AMCircle*$1\t= 2x0.25*1,1,$1,0,0*% %ADD10Circle*%",
            "%AMCircle*1,1,0.5,0,0*%%AMRect*$1 = 1.0*21,1,$1,$1,0,0,0*%",
        ] {
            let valid = format!("{prefix}\n{PAD_EXAMPLE}");
            assert_eq!(parse(&valid, "r11-4 macro").unwrap(), pad, "{prefix}");
        }
        // Same-line trailing feature command directly after `%AM...*%` must be parsed, not dropped!
        let inline = "%TF.FileFunction,Copper,L1,Top*%\n%FSLAX46Y46*%\n%MOMM*%\n%AMPad*$1 = 0.5*1,1,$1,0,0*%%ADD10Pad*%%TO.P,U1,4*%%TO.N,Clk3*%D10*X5600000Y1200000D03*M02*\n";
        assert_eq!(parse(inline, "r11-4 inline").unwrap(), pad);
        // Space between `$` and variable index (`$ 1 = 0.5`) remains invalid.
        let bad_var = format!("%AMBad*$ 1 = 0.5*1,1,$1,0,0*%\n{PAD_EXAMPLE}");
        assert!(parse(&bad_var, "r11-4 bad var").is_err());
        // Trailing malformed token after `%AM...*%` is still rejected.
        let bad_trail = format!("%AMBad*1,1,0.5,0,0*%GARBAGE\n{PAD_EXAMPLE}");
        assert!(parse(&bad_trail, "r11-4 bad trail").is_err());
    }
}
