//! Import manufacturer footprints from KiCad `.kicad_mod` files into [`FootprintDef`].

use std::fmt;
use std::path::{Path, PathBuf};

use super::sexpr::{SexprError, child, num, parse_sexpr, xyz_child};
use crate::board::LayerId;
use crate::geom::{Nm, Point};
use crate::place::footprint::{DielectricGrade, FootprintDef, Model3D, PackageFormFactor, PadDef};
use crate::place::{Role, RotationPolicy};

/// Error returned when importing or parsing a `.kicad_mod` footprint file.
#[derive(Debug)]
pub enum ImportError {
    /// Reading the `.kicad_mod` file from disk failed.
    Io {
        /// File path that failed to read.
        path: PathBuf,
        /// Underlying standard library I/O error.
        source: std::io::Error,
    },
    /// S-expression parse error with exact UTF-8 byte offset.
    Parse(SexprError),
    /// Root S-expression was not a `(footprint ...)` list.
    InvalidRoot {
        /// Description of the unexpected root shape.
        message: String,
    },
    /// Parsed footprint contained no pad definitions.
    NoPads {
        /// File path when imported from disk, or `None` when parsed from a string.
        path: Option<PathBuf>,
    },
}

impl From<SexprError> for ImportError {
    fn from(err: SexprError) -> Self {
        Self::Parse(err)
    }
}

impl fmt::Display for ImportError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io { path, source } => {
                write!(f, "failed to read {}: {source}", path.display())
            }
            Self::Parse(err) => err.fmt(f),
            Self::InvalidRoot { message } => write!(f, "invalid footprint root: {message}"),
            Self::NoPads { path: Some(path) } => {
                write!(f, "footprint has no pads ({})", path.display())
            }
            Self::NoPads { path: None } => write!(f, "footprint has no pads"),
        }
    }
}

impl std::error::Error for ImportError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io { source, .. } => Some(source),
            Self::Parse(err) => Some(err),
            Self::InvalidRoot { .. } | Self::NoPads { .. } => None,
        }
    }
}

/// Parse a `.kicad_mod` footprint string into a [`FootprintDef`] with exact pads.
///
/// `role` tags the part for placement; `power_pins` lists the pin names/numbers that carry power or
/// ground. Courtyard bounds are taken from `F.CrtYd` graphics (falling back to the pad bounding
/// box plus a 0.25 mm ring on every side). Pad offsets and any 3D model offset are recentred to the
/// courtyard centre.
///
/// # Errors
///
/// Returns [`ImportError::Parse`] on malformed S-expressions, [`ImportError::InvalidRoot`] if the
/// top-level form is not a list, or [`ImportError::NoPads`] if zero pads are present.
pub fn parse_kicad_mod(
    source: &str,
    role: Role,
    power_pins: &[&str],
) -> Result<FootprintDef, ImportError> {
    let root = parse_sexpr(source)?;
    let items = root.as_list().ok_or_else(|| ImportError::InvalidRoot {
        message: "root s-expression is an atom, expected a list".to_owned(),
    })?;
    let name = items
        .get(1)
        .and_then(|s| s.as_atom())
        .unwrap_or("imported")
        .to_string();

    let mut pads = Vec::new();
    let mut pad_names = Vec::new();
    let mut crtyd_min = (f64::INFINITY, f64::INFINITY);
    let mut crtyd_max = (f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut pad_min = (f64::INFINITY, f64::INFINITY);
    let mut pad_max = (f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut model: Option<Model3D> = None;

    for item in items {
        match item.head() {
            Some("pad") => {
                let Some(list) = item.as_list() else {
                    continue;
                };
                let pad_type = list.get(2).and_then(|s| s.as_atom()).unwrap_or("smd");
                let pad_name = if pad_type == "np_thru_hole" {
                    String::new()
                } else {
                    list.get(1)
                        .and_then(|s| s.as_atom())
                        .unwrap_or("")
                        .to_string()
                };
                let at = child(item, "at").and_then(|a| {
                    let l = a.as_list()?;
                    Some((num(l, 1)?, num(l, 2)?, num(l, 3).unwrap_or(0.0)))
                });
                let size = child(item, "size").and_then(|a| {
                    let l = a.as_list()?;
                    Some((num(l, 1)?, num(l, 2)?))
                });
                let (Some((x, y, rot)), Some((w0, h0))) = (at, size) else {
                    continue;
                };
                let quarter_turned = {
                    let r = rot.rem_euclid(180.0);
                    (45.0..135.0).contains(&r)
                };
                let (w, h) = if quarter_turned { (h0, w0) } else { (w0, h0) };
                let layers = if pad_type.contains("thru") || pad_type == "np_thru_hole" {
                    vec![LayerId(0), LayerId(1)]
                } else {
                    let layer_atoms: Vec<&str> = child(item, "layers")
                        .and_then(|l| l.as_list())
                        .map(|l| l.iter().skip(1).filter_map(|s| s.as_atom()).collect())
                        .unwrap_or_default();
                    let has_all = layer_atoms.iter().any(|s| *s == "*.Cu" || *s == "F&B.Cu");
                    let has_front = layer_atoms.contains(&"F.Cu");
                    let has_back = layer_atoms.contains(&"B.Cu");
                    if has_all || (has_front && has_back) {
                        vec![LayerId(0), LayerId(1)]
                    } else if has_back {
                        vec![LayerId(1)]
                    } else {
                        vec![LayerId(0)]
                    }
                };
                pad_min = (pad_min.0.min(x - w / 2.0), pad_min.1.min(y - h / 2.0));
                pad_max = (pad_max.0.max(x + w / 2.0), pad_max.1.max(y + h / 2.0));
                pads.push(PadDef {
                    offset: Point::new(Nm::from_mm(x), Nm::from_mm(y)),
                    size: (Nm::from_mm(w), Nm::from_mm(h)),
                    layers,
                    power_pin: power_pins.contains(&pad_name.as_str()),
                });
                pad_names.push(pad_name);
            }
            Some("fp_line" | "fp_poly" | "fp_rect")
                if child(item, "layer")
                    .and_then(|l| l.as_list()?.get(1)?.as_atom())
                    .is_some_and(|s| s.contains("CrtYd")) =>
            {
                for key in ["start", "end"] {
                    if let Some(p) = child(item, key).and_then(|n| n.as_list())
                        && let (Some(px), Some(py)) = (num(p, 1), num(p, 2))
                    {
                        crtyd_min = (crtyd_min.0.min(px), crtyd_min.1.min(py));
                        crtyd_max = (crtyd_max.0.max(px), crtyd_max.1.max(py));
                    }
                }
                if let Some(pts) = child(item, "pts").and_then(|n| n.as_list()) {
                    for pt in pts.iter().skip(1) {
                        if pt.head() == Some("xy")
                            && let Some(xy) = pt.as_list()
                            && let (Some(px), Some(py)) = (num(xy, 1), num(xy, 2))
                        {
                            crtyd_min = (crtyd_min.0.min(px), crtyd_min.1.min(py));
                            crtyd_max = (crtyd_max.0.max(px), crtyd_max.1.max(py));
                        }
                    }
                }
            }
            Some("model") => {
                if let Some(p) = item
                    .as_list()
                    .and_then(|l| l.get(1))
                    .and_then(|s| s.as_atom())
                {
                    let offset = xyz_child(item, "offset").unwrap_or((0.0, 0.0, 0.0));
                    let rotate = xyz_child(item, "rotate").unwrap_or((0.0, 0.0, 0.0));
                    model = Some((p.to_string(), offset, rotate, None));
                }
            }
            _ => {}
        }
    }

    if pads.is_empty() {
        return Err(ImportError::NoPads { path: None });
    }

    let (w, h, cx, cy) = if crtyd_min.0.is_finite()
        && crtyd_min.1.is_finite()
        && crtyd_max.0 > crtyd_min.0
        && crtyd_max.1 > crtyd_min.1
    {
        (
            crtyd_max.0 - crtyd_min.0,
            crtyd_max.1 - crtyd_min.1,
            (crtyd_min.0 + crtyd_max.0) / 2.0,
            (crtyd_min.1 + crtyd_max.1) / 2.0,
        )
    } else {
        (
            pad_max.0 - pad_min.0 + 0.5,
            pad_max.1 - pad_min.1 + 0.5,
            (pad_min.0 + pad_max.0) / 2.0,
            (pad_min.1 + pad_max.1) / 2.0,
        )
    };
    for pad in &mut pads {
        pad.offset = Point::new(
            Nm::from_mm(pad.offset.x.to_mm() - cx),
            Nm::from_mm(pad.offset.y.to_mm() - cy),
        );
    }
    if let Some((_, offset, _, _)) = &mut model {
        offset.0 -= cx;
        offset.1 -= cy;
    }

    Ok(FootprintDef {
        name,
        courtyard: (Nm::from_mm(w), Nm::from_mm(h)),
        role,
        rotation_policy: RotationPolicy::for_role(role),
        pads,
        pad_names,
        model,
        ball_pitch: None,
        i_dd: Default::default(),
        capacitance: Default::default(),
        dielectric_grade: DielectricGrade::Unknown,
        package_form_factor: PackageFormFactor::Unknown,
    })
}

/// Import a real footprint from a `.kicad_mod` file on disk into a [`FootprintDef`].
///
/// # Errors
///
/// Returns [`ImportError::Io`] if the file cannot be read, or delegates errors from
/// [`parse_kicad_mod`] (annotating [`ImportError::NoPads`] with `path`).
pub fn import_kicad_mod(
    path: impl AsRef<Path>,
    role: Role,
    power_pins: &[&str],
) -> Result<FootprintDef, ImportError> {
    let path_buf = path.as_ref().to_path_buf();
    let text = std::fs::read_to_string(&path_buf).map_err(|source| ImportError::Io {
        path: path_buf.clone(),
        source,
    })?;
    parse_kicad_mod(&text, role, power_pins).map_err(|err| match err {
        ImportError::NoPads { .. } => ImportError::NoPads {
            path: Some(path_buf),
        },
        other => other,
    })
}
