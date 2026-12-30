//! Parametric 2D array floorplanner for CMUT/PMUT ultrasonic transducer arrays and
//! superconducting qubit / resonator lattices, with direct GDSII export.
//!
//! Supports rectangular, hexagonal close-packed, concentric-ring, and Fermat-spiral array
//! topologies with Aequitas-typed pitch, element aperture, kerf validation, acoustic
//! half-wavelength grating-lobe checks, perimeter bond-pad allocation, and hierarchical
//! [`GdsLibrary`] generation (`SREF` / `AREF` + fanout traces).
use crate::fabrication::gdsii::{GdsCell, GdsElement, GdsLibrary, GdsPathType, GdsTransform};
use crate::geom::{Nm, Point, length_from_nm};
use aequitas::systems::si::quantities::Length;
use std::f64::consts::{PI, TAU};

/// Array lattice topology.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ArrayTopology {
    /// Regular `columns x rows` Cartesian grid (ideal for 2D ultrasound matrix probes and
    /// surface-code qubit lattices).
    Rectangular {
        /// Number of columns along X.
        columns: usize,
        /// Number of rows along Y.
        rows: usize,
    },
    /// Hexagonal close-packed lattice (15% higher fill factor for circular CMUT/PMUT cells).
    Hexagonal {
        /// Number of columns per row.
        columns: usize,
        /// Number of rows.
        rows: usize,
    },
    /// Concentric annular rings (for 2D phased-array focusing with suppressed side lobes).
    ConcentricRings {
        /// Number of concentric rings around the central element (`>= 1`).
        rings: usize,
    },
    /// Golden-angle Fermat spiral (aperiodic sparse array eliminating periodic grating lobes).
    FermatSpiral {
        /// Total number of elements (`>= 1`).
        count: usize,
    },
}

/// Parametric specification for an ultrasonic transducer or superconducting quantum chip array.
#[derive(Clone, Copy, Debug)]
pub struct ArrayFloorplanSpec {
    /// Spatial lattice topology.
    pub topology: ArrayTopology,
    /// Nominal center-to-center element pitch.
    pub pitch: Length,
    /// Active circular/square element diameter (must be strictly less than `pitch`).
    pub element_diameter: Length,
    /// Perimeter bond-pad ring offset outside the active array bounding box.
    pub bond_pad_margin: Length,
    /// Optional operating acoustic/EM wavelength `lambda` for grating-lobe margin check (`pitch <= lambda/2`).
    pub wavelength: Option<Length>,
}

/// Placed array element center and assigned perimeter bond-pad coordinate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FloorplannedElement {
    /// Zero-based element index.
    pub index: usize,
    /// Element center coordinate on the integer nanometre grid.
    pub center: Point,
    /// Assigned perimeter bond-pad coordinate for fanout wiring.
    pub bond_pad: Point,
}

/// Resulting parametric array floorplan with geometry metrics and grating-lobe diagnostics.
#[derive(Clone, Debug)]
pub struct ArrayFloorplan {
    /// Placed elements and perimeter bond pads.
    pub elements: Vec<FloorplannedElement>,
    /// Minimum center-to-center distance between any two elements.
    pub min_center_spacing: Length,
    /// Minimum edge-to-edge kerf (`min_center_spacing - element_diameter`).
    pub min_kerf: Length,
    /// Overall die bounding box `[min_x, min_y, max_x, max_y]` including perimeter bond pads (`Nm`).
    pub die_bounds: [Nm; 4],
    /// `true` if `wavelength` was provided and `min_center_spacing > 0.5 * wavelength` (grating-lobe risk).
    pub grating_lobe_warning: bool,
    /// Element diameter stored for GDSII cell synthesis (`Nm`).
    element_diameter_nm: Nm,
}

/// Failure during parametric array floorplanning.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FloorplanError {
    /// Element count is zero, pitch/diameter/margin is non-positive, or diameter >= pitch.
    InvalidSpec,
}

impl std::fmt::Display for FloorplanError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("invalid parametric array floorplan specification")
    }
}

impl std::error::Error for FloorplanError {}

/// Generate a parametric 2D array floorplan with perimeter bond-pad allocation.
pub fn floorplan_array(spec: ArrayFloorplanSpec) -> Result<ArrayFloorplan, FloorplanError> {
    let pitch_nm = spec.pitch.into_base() * 1e9;
    let diam_nm = spec.element_diameter.into_base() * 1e9;
    let margin_nm = spec.bond_pad_margin.into_base() * 1e9;
    const MAX_COORD_NM: f64 = (i64::MAX / 4) as f64;
    if !(pitch_nm.is_finite()
        && pitch_nm > 0.0
        && pitch_nm <= MAX_COORD_NM
        && diam_nm.is_finite()
        && diam_nm >= 1.0
        && diam_nm < pitch_nm
        && margin_nm.is_finite()
        && (0.0..=MAX_COORD_NM).contains(&margin_nm))
    {
        return Err(FloorplanError::InvalidSpec);
    }
    if let Some(lam) = spec.wavelength {
        let lam_nm = lam.into_base() * 1e9;
        if !(lam_nm.is_finite() && lam_nm > 0.0) {
            return Err(FloorplanError::InvalidSpec);
        }
    }

    let mut raw_centers: Vec<(f64, f64)> = Vec::new();
    match spec.topology {
        ArrayTopology::Rectangular { columns, rows } => {
            if columns == 0 || rows == 0 {
                return Err(FloorplanError::InvalidSpec);
            }
            let x0 = -0.5 * (columns - 1) as f64 * pitch_nm;
            let y0 = -0.5 * (rows - 1) as f64 * pitch_nm;
            for r in 0..rows {
                for c in 0..columns {
                    raw_centers.push((x0 + c as f64 * pitch_nm, y0 + r as f64 * pitch_nm));
                }
            }
        }
        ArrayTopology::Hexagonal { columns, rows } => {
            if columns == 0 || rows == 0 {
                return Err(FloorplanError::InvalidSpec);
            }
            let dy = pitch_nm * (3.0_f64.sqrt() / 2.0);
            let x_span = if rows > 1 {
                columns as f64 - 0.5
            } else {
                (columns - 1) as f64
            };
            let x0 = -0.5 * x_span * pitch_nm;
            let y0 = -0.5 * (rows - 1) as f64 * dy;
            for r in 0..rows {
                let x_shift = if r % 2 == 1 { 0.5 * pitch_nm } else { 0.0 };
                for c in 0..columns {
                    raw_centers.push((x0 + x_shift + c as f64 * pitch_nm, y0 + r as f64 * dy));
                }
            }
        }
        ArrayTopology::ConcentricRings { rings } => {
            if rings == 0 {
                return Err(FloorplanError::InvalidSpec);
            }
            raw_centers.push((0.0, 0.0));
            for ring in 1..=rings {
                let rad = ring as f64 * pitch_nm;
                let n_el = ((TAU * rad) / pitch_nm).floor().max(6.0) as usize;
                for k in 0..n_el {
                    let ang = TAU * (k as f64 / n_el as f64);
                    raw_centers.push((rad * ang.cos(), rad * ang.sin()));
                }
            }
        }
        ArrayTopology::FermatSpiral { count } => {
            if count == 0 {
                return Err(FloorplanError::InvalidSpec);
            }
            // Golden angle = pi * (3 - sqrt(5)); normalize by the exact unit Vogel spiral minimum
            // nearest-neighbor spacing (pair 0 and 3) so min_center_spacing >= pitch for all count >= 2.
            const UNIT_VOGEL_MIN_DIST: f64 = 1.546_034_309_406_66;
            let golden = PI * (3.0 - 5.0_f64.sqrt());
            let scale = pitch_nm / UNIT_VOGEL_MIN_DIST;
            for k in 0..count {
                let rad = scale * (k as f64 + 0.5).sqrt();
                let ang = k as f64 * golden;
                raw_centers.push((rad * ang.cos(), rad * ang.sin()));
            }
        }
    }

    let mut centers = Vec::with_capacity(raw_centers.len());
    for &(x, y) in &raw_centers {
        if !(x.is_finite() && y.is_finite() && x.abs() <= MAX_COORD_NM && y.abs() <= MAX_COORD_NM) {
            return Err(FloorplanError::InvalidSpec);
        }
        centers.push(Point::new(Nm(x.round() as i64), Nm(y.round() as i64)));
    }

    // Compute active array bounding box and minimum nearest-neighbor distance.
    let mut min_x = i64::MAX;
    let mut max_x = i64::MIN;
    let mut min_y = i64::MAX;
    let mut max_y = i64::MIN;
    let half_d = (0.5 * diam_nm).ceil() as i64;
    for &p in &centers {
        min_x = min_x.min(
            p.x.0
                .checked_sub(half_d)
                .ok_or(FloorplanError::InvalidSpec)?,
        );
        max_x = max_x.max(
            p.x.0
                .checked_add(half_d)
                .ok_or(FloorplanError::InvalidSpec)?,
        );
        min_y = min_y.min(
            p.y.0
                .checked_sub(half_d)
                .ok_or(FloorplanError::InvalidSpec)?,
        );
        max_y = max_y.max(
            p.y.0
                .checked_add(half_d)
                .ok_or(FloorplanError::InvalidSpec)?,
        );
    }

    let mut min_sep_nm = f64::INFINITY;
    for i in 0..centers.len() {
        for j in (i + 1)..centers.len() {
            let d = centers[i].euclid_nm(centers[j]);
            if d < min_sep_nm {
                min_sep_nm = d;
            }
        }
    }
    if !min_sep_nm.is_finite() {
        min_sep_nm = pitch_nm;
    }
    if min_sep_nm <= diam_nm {
        return Err(FloorplanError::InvalidSpec);
    }

    // Allocate bond pads evenly around the 4 die perimeter edges, ordered by polar angle so fanout
    // traces remain radially non-crossing!
    let margin_i64 = margin_nm.round() as i64;
    let pad_min_x = min_x
        .checked_sub(margin_i64)
        .ok_or(FloorplanError::InvalidSpec)?;
    let pad_max_x = max_x
        .checked_add(margin_i64)
        .ok_or(FloorplanError::InvalidSpec)?;
    let pad_min_y = min_y
        .checked_sub(margin_i64)
        .ok_or(FloorplanError::InvalidSpec)?;
    let pad_max_y = max_y
        .checked_add(margin_i64)
        .ok_or(FloorplanError::InvalidSpec)?;

    let mut order: Vec<usize> = (0..centers.len()).collect();
    order.sort_by(|&a, &b| {
        let aa = (centers[a].y.0 as f64).atan2(centers[a].x.0 as f64);
        let ab = (centers[b].y.0 as f64).atan2(centers[b].x.0 as f64);
        aa.total_cmp(&ab)
    });

    let n = centers.len();
    let span_x = pad_max_x
        .checked_sub(pad_min_x)
        .ok_or(FloorplanError::InvalidSpec)?;
    let span_y = pad_max_y
        .checked_sub(pad_min_y)
        .ok_or(FloorplanError::InvalidSpec)?;
    let perim_w = span_x.max(1) as f64;
    let perim_h = span_y.max(1) as f64;
    let half_h = 0.5 * perim_h;
    let mid_y = 0.5 * (pad_min_y as f64 + pad_max_y as f64);
    let perim = 2.0 * (perim_w + perim_h);
    let mut pads = vec![Point::default(); n];
    for (rank, &elem_idx) in order.iter().enumerate() {
        // Walk perimeter counter-clockwise starting from middle of left edge (angle -pi),
        // aligned directly with `atan2(y, x)` ordering in `[-pi, +pi]` to minimize fanout skew:
        //   [0, half_h):                     left edge going down from mid_y to pad_min_y
        //   [half_h, half_h + w):            bottom edge going right to pad_max_x
        //   [half_h + w, half_h + w + h):    right edge going up to pad_max_y
        //   [half_h + w + h, half_h + 2w + h): top edge going left to pad_min_x
        //   [half_h + 2w + h, perim):        left edge going down from pad_max_y back to mid_y
        let s = perim * ((rank as f64 + 0.5) / n as f64);
        let (px, py) = if s < half_h {
            (pad_min_x as f64, mid_y - s)
        } else if s < half_h + perim_w {
            (pad_min_x as f64 + (s - half_h), pad_min_y as f64)
        } else if s < half_h + perim_w + perim_h {
            (pad_max_x as f64, pad_min_y as f64 + (s - half_h - perim_w))
        } else if s < half_h + 2.0 * perim_w + perim_h {
            (
                pad_max_x as f64 - (s - half_h - perim_w - perim_h),
                pad_max_y as f64,
            )
        } else {
            (
                pad_min_x as f64,
                pad_max_y as f64 - (s - half_h - 2.0 * perim_w - perim_h),
            )
        };
        let ix = (px.round() as i64).clamp(pad_min_x, pad_max_x);
        let iy = (py.round() as i64).clamp(pad_min_y, pad_max_y);
        pads[elem_idx] = Point::new(Nm(ix), Nm(iy));
    }

    let elements = centers
        .into_iter()
        .zip(pads)
        .enumerate()
        .map(|(index, (center, bond_pad))| FloorplannedElement {
            index,
            center,
            bond_pad,
        })
        .collect();

    let grating_lobe_warning = spec
        .wavelength
        .is_some_and(|lam| min_sep_nm > 0.5 * lam.into_base() * 1e9);

    Ok(ArrayFloorplan {
        elements,
        min_center_spacing: length_from_nm(min_sep_nm),
        min_kerf: length_from_nm((min_sep_nm - diam_nm).max(0.0)),
        die_bounds: [Nm(pad_min_x), Nm(pad_min_y), Nm(pad_max_x), Nm(pad_max_y)],
        grating_lobe_warning,
        element_diameter_nm: Nm(diam_nm.round() as i64),
    })
}

impl ArrayFloorplan {
    /// Export the parametric array as a hierarchical [`GdsLibrary`] containing a reusable
    /// `"ELEMENT"` unit cell (octagon/circle cavity on `element_layer`) instanced via `SREF`
    /// plus fanout traces on `fanout_layer`.
    pub fn to_gdsii(
        &self,
        lib_name: &str,
        element_layer: i16,
        fanout_layer: i16,
        fanout_width: Nm,
    ) -> Result<GdsLibrary, crate::fabrication::gdsii::GdsError> {
        let mut lib = GdsLibrary::new_nm(lib_name);

        // Unit element cell (16-gon approximating circular transducer / qubit pad).
        let mut unit = GdsCell::new("ELEMENT");
        let r = 0.5 * self.element_diameter_nm.0 as f64;
        let sides = 16usize;
        let mut poly = Vec::with_capacity(sides + 1);
        for k in 0..=sides {
            let ang = TAU * (k as f64 / sides as f64);
            let vx = i32::try_from((r * ang.cos()).round() as i64).map_err(|_| {
                crate::fabrication::gdsii::GdsError::InvalidFormat(
                    "unit cell vertex exceeds 32-bit GDSII dbu".into(),
                )
            })?;
            let vy = i32::try_from((r * ang.sin()).round() as i64).map_err(|_| {
                crate::fabrication::gdsii::GdsError::InvalidFormat(
                    "unit cell vertex exceeds 32-bit GDSII dbu".into(),
                )
            })?;
            poly.push((vx, vy));
        }
        unit.elements.push(GdsElement::Boundary {
            layer: element_layer,
            datatype: 0,
            points: poly,
        });

        let mut top = GdsCell::new("ARRAY_TOP");
        for el in &self.elements {
            let ox = i32::try_from(el.center.x.0).map_err(|_| {
                crate::fabrication::gdsii::GdsError::InvalidFormat(
                    "element coordinate exceeds 32-bit GDSII dbu".into(),
                )
            })?;
            let oy = i32::try_from(el.center.y.0).map_err(|_| {
                crate::fabrication::gdsii::GdsError::InvalidFormat(
                    "element coordinate exceeds 32-bit GDSII dbu".into(),
                )
            })?;
            top.elements.push(GdsElement::CellRef {
                cell_name: "ELEMENT".into(),
                origin: (ox, oy),
                transform: GdsTransform::default(),
            });
            top.add_nm_path(
                fanout_layer,
                0,
                fanout_width,
                GdsPathType::Flush,
                &[el.center, el.bond_pad],
            )?;
        }

        lib.cells.push(unit);
        lib.cells.push(top);
        Ok(lib)
    }
}
