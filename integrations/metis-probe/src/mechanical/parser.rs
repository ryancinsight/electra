//! Strict parser for the OCCT-to-preview facet exchange.

use std::collections::HashSet;

use super::{FacetMesh, MeshBody, MeshError, Millimetre, Point3, Triangle};

pub(super) fn parse(source: &str) -> Result<FacetMesh, MeshError> {
    let mut header_seen = false;
    let mut bodies = Vec::new();
    let mut names = HashSet::new();
    let mut current: Option<(usize, MeshBody)> = None;

    for (index, raw) in source.lines().enumerate() {
        let line_number = index + 1;
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<_> = line.split_ascii_whitespace().collect();
        if !header_seen {
            if fields != ["mesh", "mm", "1"] {
                return Err(MeshError::new(line_number, "expected `mesh mm 1` header"));
            }
            header_seen = true;
            continue;
        }

        match fields.as_slice() {
            ["body", name] => {
                if current.is_some() {
                    return Err(MeshError::new(
                        line_number,
                        "previous body is missing `end`",
                    ));
                }
                if !valid_name(name) {
                    return Err(MeshError::new(line_number, "invalid body name"));
                }
                if !names.insert((*name).to_owned()) {
                    return Err(MeshError::new(line_number, "duplicate body name"));
                }
                current = Some((
                    line_number,
                    MeshBody {
                        name: (*name).to_owned(),
                        triangles: Vec::new(),
                    },
                ));
            }
            ["tri", coordinates @ ..] => {
                let Some((_, body)) = current.as_mut() else {
                    return Err(MeshError::new(line_number, "triangle outside a body"));
                };
                if coordinates.len() != 9 {
                    return Err(MeshError::new(
                        line_number,
                        "triangle requires nine coordinates",
                    ));
                }
                let mut values = [0.0; 9];
                for (slot, source) in values.iter_mut().zip(coordinates.iter()) {
                    *slot = source
                        .parse::<f64>()
                        .map_err(|_| MeshError::new(line_number, "invalid triangle coordinate"))?;
                    if !slot.is_finite() {
                        return Err(MeshError::new(
                            line_number,
                            "triangle coordinates must be finite",
                        ));
                    }
                }
                let triangle = Triangle {
                    vertices: [
                        point(&values[0..3]),
                        point(&values[3..6]),
                        point(&values[6..9]),
                    ],
                };
                if super::area::collinear(triangle) {
                    return Err(MeshError::new(line_number, "triangle is degenerate"));
                }
                body.triangles.push(triangle);
            }
            ["end"] => {
                let Some((body_line, body)) = current.take() else {
                    return Err(MeshError::new(line_number, "`end` outside a body"));
                };
                if body.triangles.is_empty() {
                    return Err(MeshError::new(body_line, "body contains no triangles"));
                }
                bodies.push(body);
            }
            _ => return Err(MeshError::new(line_number, "unknown facet record")),
        }
    }

    if !header_seen {
        return Err(MeshError::new(0, "missing `mesh mm 1` header"));
    }
    if current.is_some() {
        return Err(MeshError::new(0, "final body is missing `end`"));
    }
    if bodies.is_empty() {
        return Err(MeshError::new(0, "mesh contains no bodies"));
    }
    Ok(FacetMesh { bodies })
}

fn point(values: &[f64]) -> Point3 {
    let [x, y, z] = values else {
        unreachable!("invariant: point receives exactly three parsed coordinates")
    };
    Point3 {
        x: Millimetre::from_millimetres(*x),
        y: Millimetre::from_millimetres(*y),
        z: Millimetre::from_millimetres(*z),
    }
}

fn valid_name(name: &str) -> bool {
    !name.is_empty() && name.is_ascii() && name.bytes().all(|byte| byte.is_ascii_graphic())
}
