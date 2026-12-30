//! Pure-Rust GDSII Stream Format (v6.0) binary mask layout writer and reader.
//!
//! Supports zero-dependency, `#![forbid(unsafe_code)]` serialization and round-trip parsing of
//! mask libraries for MEMS, CMUT/PMUT, photonic, and superconducting quantum chip fabrication:
//! - Exact **IBM System/360 64-bit Excess-64 floating-point** (`REAL8`) encoding and decoding
//!   for `UNITS`, `MAG`, and `ANGLE` records as mandated by the Calma GDSII specification.
//! - Hierarchical cells (`BGNSTR` / `ENDSTR`), closed polygons (`BOUNDARY`), constant-width
//!   polylines (`PATH` with `PATHTYPE`), cell references (`SREF` with reflection/magnification/angle),
//!   and 2D stepped arrays (`AREF` with `COLROW`).
//! - Direct conversion from [`Board`] tracks and pads into a [`GdsLibrary`] (`1 dbu = 1 nm`,
//!   `1 user unit = 1 µm` by default).
//!
//! Reference: Calma Company, *GDSII Stream Format Manual*, Release 6.0 (1987).
use crate::board::Board;
use crate::geom::{Nm, Point};
use aequitas::systems::si::quantities::{Angle, Dimensionless, Length};
use aequitas::systems::si::units::{Degree, Nanometer};
use std::error::Error;
use std::fmt;

// GDSII 2-byte record header codes (type << 8 | data_type).
const REC_HEADER: u16 = 0x0002;
const REC_BGNLIB: u16 = 0x0102;
const REC_LIBNAME: u16 = 0x0206;
const REC_UNITS: u16 = 0x0305;
const REC_ENDLIB: u16 = 0x0400;
const REC_BGNSTR: u16 = 0x0502;
const REC_STRNAME: u16 = 0x0606;
const REC_ENDSTR: u16 = 0x0700;
const REC_BOUNDARY: u16 = 0x0800;
const REC_PATH: u16 = 0x0900;
const REC_SREF: u16 = 0x0A00;
const REC_AREF: u16 = 0x0B00;
const REC_LAYER: u16 = 0x0D02;
const REC_DATATYPE: u16 = 0x0E02;
const REC_WIDTH: u16 = 0x0F03;
const REC_XY: u16 = 0x1003;
const REC_ENDEL: u16 = 0x1100;
const REC_SNAME: u16 = 0x1206;
const REC_COLROW: u16 = 0x1302;
const REC_STRANS: u16 = 0x1A01;
const REC_MAG: u16 = 0x1B05;
const REC_ANGLE: u16 = 0x1C05;
const REC_PATHTYPE: u16 = 0x2102;

/// Failure during GDSII encoding or decoding.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum GdsError {
    /// Binary stream ended unexpectedly or had an invalid record length.
    TruncatedRecord,
    /// Encountered malformed structure, missing required record, or invalid coordinate range.
    InvalidFormat(String),
}

impl fmt::Display for GdsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TruncatedRecord => f.write_str("truncated or invalid GDSII record length"),
            Self::InvalidFormat(msg) => write!(f, "invalid GDSII stream: {msg}"),
        }
    }
}

impl Error for GdsError {}

/// GDSII `PATH` end-cap style (`PATHTYPE`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GdsPathType {
    /// Flush square ends stopping exactly at the endpoints (`0`).
    #[default]
    Flush = 0,
    /// Round semicircular ends extending by half-width (`1`).
    Round = 1,
    /// Square ends extending past endpoints by half-width (`2`).
    HalfWidthExtend = 2,
}

/// Transform applied to a cell reference (`SREF` or `AREF`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GdsTransform {
    /// Reflect across the X-axis before rotation (`STRANS` bit 15).
    pub reflect_x: bool,
    /// Magnification factor (`1.0` for unscaled).
    pub magnification: Dimensionless,
    /// Counter-clockwise rotation angle.
    pub angle: Angle,
}

impl Default for GdsTransform {
    fn default() -> Self {
        Self {
            reflect_x: false,
            magnification: Dimensionless::from_base(1.0),
            angle: Angle::default(),
        }
    }
}

/// One mask geometry or hierarchy element inside a [`GdsCell`].
#[derive(Clone, Debug, PartialEq)]
pub enum GdsElement {
    /// Closed polygon (`BOUNDARY`). The writer automatically closes the ring if the last vertex
    /// differs from the first.
    Boundary {
        /// GDSII layer number.
        layer: i16,
        /// GDSII datatype number.
        datatype: i16,
        /// Polygon vertices in database units (`1 dbu = 1 nm` by default).
        points: Vec<(i32, i32)>,
    },
    /// Constant-width polyline (`PATH`).
    Path {
        /// GDSII layer number.
        layer: i16,
        /// GDSII datatype number.
        datatype: i16,
        /// Trace width in database units.
        width: i32,
        /// Path end-cap style.
        path_type: GdsPathType,
        /// Ordered centerline vertices in database units.
        points: Vec<(i32, i32)>,
    },
    /// Single cell instance (`SREF`).
    CellRef {
        /// Name of the referenced cell.
        cell_name: String,
        /// Placement origin in database units.
        origin: (i32, i32),
        /// Placement transform.
        transform: GdsTransform,
    },
    /// 2D stepped array of cell instances (`AREF`).
    ArrayRef {
        /// Name of the referenced cell.
        cell_name: String,
        /// Number of columns (`>= 1`).
        columns: i16,
        /// Number of rows (`>= 1`).
        rows: i16,
        /// Array origin `(x0, y0)`, column-extent point `(x_col, y_col)`, and row-extent point `(x_row, y_row)`.
        reference_points: [(i32, i32); 3],
        /// Array transform.
        transform: GdsTransform,
    },
}

/// Named GDSII cell (`STRUCTURE`) containing mask elements and child references.
#[derive(Clone, Debug, PartialEq)]
pub struct GdsCell {
    /// Structure name (ASCII).
    pub name: String,
    /// Ordered elements in this cell.
    pub elements: Vec<GdsElement>,
}

impl GdsCell {
    /// Create a new empty GDSII cell.
    #[must_use]
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            elements: Vec::new(),
        }
    }

    /// Add an axis-aligned rectangle `(x0, y0) .. (x1, y1)` in database units as a `BOUNDARY`.
    pub fn add_rect(&mut self, layer: i16, datatype: i16, x0: i32, y0: i32, x1: i32, y1: i32) {
        self.elements.push(GdsElement::Boundary {
            layer,
            datatype,
            points: vec![(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)],
        });
    }

    /// Add a polyline from [`Point`] coordinates (nanometres) at `1 dbu = 1 nm`.
    pub fn add_nm_path(
        &mut self,
        layer: i16,
        datatype: i16,
        width: Nm,
        path_type: GdsPathType,
        points: &[Point],
    ) -> Result<(), GdsError> {
        let width_i32 = i32::try_from(width.0)
            .map_err(|_| GdsError::InvalidFormat("path width exceeds 32-bit GDSII dbu".into()))?;
        let mut xy = Vec::with_capacity(points.len());
        for p in points {
            let x = i32::try_from(p.x.0).map_err(|_| {
                GdsError::InvalidFormat("coordinate exceeds 32-bit GDSII dbu".into())
            })?;
            let y = i32::try_from(p.y.0).map_err(|_| {
                GdsError::InvalidFormat("coordinate exceeds 32-bit GDSII dbu".into())
            })?;
            xy.push((x, y));
        }
        self.elements.push(GdsElement::Path {
            layer,
            datatype,
            width: width_i32,
            path_type,
            points: xy,
        });
        Ok(())
    }
}

/// Complete GDSII Stream Format v6.0 mask library.
#[derive(Clone, Debug, PartialEq)]
pub struct GdsLibrary {
    /// Library name.
    pub name: String,
    /// Size of one database unit in user units (default `1e-3`, i.e. `1 nm` per `1 µm`).
    pub dbu_in_user_units: f64,
    /// Size of one database unit (default `1 nm`, matching Electra's [`Nm`]).
    pub dbu: Length,
    /// Cells belonging to this library.
    pub cells: Vec<GdsCell>,
}

impl GdsLibrary {
    /// Create a new GDSII library using `1 dbu = 1 nm` and `1 user unit = 1 µm`.
    #[must_use]
    pub fn new_nm(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            dbu_in_user_units: 1e-3,
            dbu: Length::from_unit::<Nanometer>(1.0),
            cells: Vec::new(),
        }
    }

    /// Build a single-cell GDSII library from all copper tracks, vias, and zones in an Electra [`Board`].
    /// Copper layer `k` maps to GDSII layer `k as i16` (datatype `0` for tracks, `1` for vias, `2` for zones).
    pub fn from_board<S>(name: impl Into<String>, board: &Board<S>) -> Result<Self, GdsError> {
        let mut lib = Self::new_nm(name);
        let mut top = GdsCell::new("TOP");
        let layer_i16 = |lyr: u16| {
            i16::try_from(lyr).map_err(|_| {
                GdsError::InvalidFormat("layer index exceeds 16-bit GDSII layer".into())
            })
        };
        for track in &board.tracks {
            if track.width.0 < 0 {
                return Err(GdsError::InvalidFormat(
                    "track width must be non-negative".into(),
                ));
            }
            top.add_nm_path(
                layer_i16(track.layer.0)?,
                0,
                track.width,
                GdsPathType::Round,
                &[track.start, track.end],
            )?;
        }
        for via in &board.vias {
            if via.diameter.0 <= 0 {
                return Err(GdsError::InvalidFormat(
                    "via diameter must be positive".into(),
                ));
            }
            let r_lo = via.diameter.0 / 2;
            let r_hi = via.diameter.0 - r_lo;
            let x0 = via
                .pos
                .x
                .0
                .checked_sub(r_lo)
                .and_then(|v| i32::try_from(v).ok())
                .ok_or_else(|| GdsError::InvalidFormat("via coordinate exceeds i32".into()))?;
            let y0 = via
                .pos
                .y
                .0
                .checked_sub(r_lo)
                .and_then(|v| i32::try_from(v).ok())
                .ok_or_else(|| GdsError::InvalidFormat("via coordinate exceeds i32".into()))?;
            let x1 = via
                .pos
                .x
                .0
                .checked_add(r_hi)
                .and_then(|v| i32::try_from(v).ok())
                .ok_or_else(|| GdsError::InvalidFormat("via coordinate exceeds i32".into()))?;
            let y1 = via
                .pos
                .y
                .0
                .checked_add(r_hi)
                .and_then(|v| i32::try_from(v).ok())
                .ok_or_else(|| GdsError::InvalidFormat("via coordinate exceeds i32".into()))?;
            let lo = via.from.0.min(via.to.0);
            let hi = via.from.0.max(via.to.0);
            for lyr in lo..=hi {
                top.add_rect(layer_i16(lyr)?, 1, x0, y0, x1, y1);
            }
        }
        for zone in &board.zones {
            if zone.polygon.len() >= 3 {
                let mut pts = Vec::with_capacity(zone.polygon.len() + 1);
                for p in &zone.polygon {
                    let x = i32::try_from(p.x.0).map_err(|_| {
                        GdsError::InvalidFormat("zone coordinate exceeds i32".into())
                    })?;
                    let y = i32::try_from(p.y.0).map_err(|_| {
                        GdsError::InvalidFormat("zone coordinate exceeds i32".into())
                    })?;
                    pts.push((x, y));
                }
                top.elements.push(GdsElement::Boundary {
                    layer: layer_i16(zone.layer.0)?,
                    datatype: 2,
                    points: pts,
                });
            }
        }
        lib.cells.push(top);
        Ok(lib)
    }

    /// Serialize the library into GDSII v6.0 binary stream bytes.
    pub fn to_bytes(&self) -> Result<Vec<u8>, GdsError> {
        let dbu_m = self.dbu.into_base();
        if !(is_positive_ibm_real8(self.dbu_in_user_units) && is_positive_ibm_real8(dbu_m)) {
            return Err(GdsError::InvalidFormat(
                "units must be positive, finite, and representable in IBM REAL8 (16^-65 <= v < 16^63)"
                    .into(),
            ));
        }
        let mut buf = Vec::with_capacity(256);
        // HEADER (version 600 = v6.0)
        write_i16_rec(&mut buf, REC_HEADER, &[600]);
        // BGNLIB (12 i16 timestamp fields: mod + acc Y/M/D/H/M/S)
        write_i16_rec(
            &mut buf,
            REC_BGNLIB,
            &[2026, 1, 1, 0, 0, 0, 2026, 1, 1, 0, 0, 0],
        );
        write_ascii_rec(&mut buf, REC_LIBNAME, &self.name)?;
        write_real8_rec(&mut buf, REC_UNITS, &[self.dbu_in_user_units, dbu_m]);

        for cell in &self.cells {
            if cell.name.is_empty() {
                return Err(GdsError::InvalidFormat(
                    "cell STRNAME must be non-empty".into(),
                ));
            }
            write_i16_rec(
                &mut buf,
                REC_BGNSTR,
                &[2026, 1, 1, 0, 0, 0, 2026, 1, 1, 0, 0, 0],
            );
            write_ascii_rec(&mut buf, REC_STRNAME, &cell.name)?;
            for elem in &cell.elements {
                match elem {
                    GdsElement::Boundary {
                        layer,
                        datatype,
                        points,
                    } => {
                        let mut ring = points.clone();
                        if ring.first() != ring.last() {
                            ring.push(ring[0]);
                        }
                        if ring.len() < 4 {
                            return Err(GdsError::InvalidFormat(
                                "BOUNDARY requires >= 3 distinct vertices (4 closed XY points)"
                                    .into(),
                            ));
                        }
                        write_empty_rec(&mut buf, REC_BOUNDARY);
                        write_i16_rec(&mut buf, REC_LAYER, &[*layer]);
                        write_i16_rec(&mut buf, REC_DATATYPE, &[*datatype]);
                        write_xy_rec(&mut buf, &ring)?;
                        write_empty_rec(&mut buf, REC_ENDEL);
                    }
                    GdsElement::Path {
                        layer,
                        datatype,
                        width,
                        path_type,
                        points,
                    } => {
                        if points.len() < 2 {
                            return Err(GdsError::InvalidFormat(
                                "PATH requires >= 2 points".into(),
                            ));
                        }
                        write_empty_rec(&mut buf, REC_PATH);
                        write_i16_rec(&mut buf, REC_LAYER, &[*layer]);
                        write_i16_rec(&mut buf, REC_DATATYPE, &[*datatype]);
                        write_i16_rec(&mut buf, REC_PATHTYPE, &[*path_type as i16]);
                        write_i32_rec(&mut buf, REC_WIDTH, &[*width]);
                        write_xy_rec(&mut buf, points)?;
                        write_empty_rec(&mut buf, REC_ENDEL);
                    }
                    GdsElement::CellRef {
                        cell_name,
                        origin,
                        transform,
                    } => {
                        if cell_name.is_empty() {
                            return Err(GdsError::InvalidFormat(
                                "SREF cell_name must be non-empty".into(),
                            ));
                        }
                        validate_transform(*transform)?;
                        write_empty_rec(&mut buf, REC_SREF);
                        write_ascii_rec(&mut buf, REC_SNAME, cell_name)?;
                        write_transform(&mut buf, *transform);
                        write_xy_rec(&mut buf, &[*origin])?;
                        write_empty_rec(&mut buf, REC_ENDEL);
                    }
                    GdsElement::ArrayRef {
                        cell_name,
                        columns,
                        rows,
                        reference_points,
                        transform,
                    } => {
                        if cell_name.is_empty() {
                            return Err(GdsError::InvalidFormat(
                                "AREF cell_name must be non-empty".into(),
                            ));
                        }
                        if *columns <= 0 || *rows <= 0 {
                            return Err(GdsError::InvalidFormat(
                                "AREF columns and rows must be > 0".into(),
                            ));
                        }
                        validate_transform(*transform)?;
                        write_empty_rec(&mut buf, REC_AREF);
                        write_ascii_rec(&mut buf, REC_SNAME, cell_name)?;
                        write_transform(&mut buf, *transform);
                        write_i16_rec(&mut buf, REC_COLROW, &[*columns, *rows]);
                        write_xy_rec(&mut buf, reference_points)?;
                        write_empty_rec(&mut buf, REC_ENDEL);
                    }
                }
            }
            write_empty_rec(&mut buf, REC_ENDSTR);
        }

        write_empty_rec(&mut buf, REC_ENDLIB);
        Ok(buf)
    }

    /// Parse a GDSII Stream Format binary buffer back into a [`GdsLibrary`].
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, GdsError> {
        let mut cursor = 0usize;
        let mut lib_name = String::new();
        let mut dbu_user = 1e-3;
        let mut dbu_m = 1e-9;
        let mut cells = Vec::new();
        let mut seen_header = false;
        let mut seen_bgnlib = false;
        let mut seen_libname = false;
        let mut seen_units = false;
        let mut seen_endlib = false;
        let mut seen_strname = false;

        let mut cur_cell: Option<GdsCell> = None;

        while cursor < bytes.len() {
            let (code, payload) = read_record(bytes, &mut cursor)?;
            match code {
                REC_HEADER => {
                    if cur_cell.is_some() || seen_header {
                        return Err(GdsError::InvalidFormat(
                            "duplicate or misplaced HEADER record".into(),
                        ));
                    }
                    if payload.len() != 2 {
                        return Err(GdsError::InvalidFormat("HEADER must be 2 bytes".into()));
                    }
                    seen_header = true;
                }
                REC_BGNLIB => {
                    if cur_cell.is_some() || seen_bgnlib {
                        return Err(GdsError::InvalidFormat(
                            "duplicate or misplaced BGNLIB record".into(),
                        ));
                    }
                    if payload.len() != 24 {
                        return Err(GdsError::InvalidFormat("BGNLIB must be 24 bytes".into()));
                    }
                    seen_bgnlib = true;
                }
                REC_LIBNAME => {
                    if cur_cell.is_some() || seen_libname {
                        return Err(GdsError::InvalidFormat(
                            "duplicate or misplaced LIBNAME record".into(),
                        ));
                    }
                    lib_name = read_ascii(payload);
                    seen_libname = true;
                }
                REC_UNITS => {
                    if cur_cell.is_some() || seen_units {
                        return Err(GdsError::InvalidFormat(
                            "duplicate or misplaced UNITS record".into(),
                        ));
                    }
                    if payload.len() != 16 {
                        return Err(GdsError::InvalidFormat("UNITS must be 16 bytes".into()));
                    }
                    dbu_user = decode_ibm_real8_record(payload[0..8].try_into().unwrap());
                    dbu_m = decode_ibm_real8_record(payload[8..16].try_into().unwrap());
                    if !(is_positive_ibm_real8(dbu_user) && is_positive_ibm_real8(dbu_m)) {
                        return Err(GdsError::InvalidFormat(
                            "UNITS values must be positive, finite, and representable in IBM REAL8 (16^-65 <= v < 16^63)"
                                .into(),
                        ));
                    }
                    seen_units = true;
                }
                REC_BGNSTR => {
                    if payload.len() != 24 {
                        return Err(GdsError::InvalidFormat("BGNSTR must be 24 bytes".into()));
                    }
                    if cur_cell.is_some() {
                        return Err(GdsError::InvalidFormat("nested BGNSTR".into()));
                    }
                    cur_cell = Some(GdsCell::new(""));
                    seen_strname = false;
                }
                REC_STRNAME => {
                    let cell = cur_cell.as_mut().ok_or_else(|| {
                        GdsError::InvalidFormat("STRNAME outside structure".into())
                    })?;
                    if seen_strname {
                        return Err(GdsError::InvalidFormat("duplicate STRNAME record".into()));
                    }
                    let name = read_ascii(payload);
                    if name.is_empty() {
                        return Err(GdsError::InvalidFormat("STRNAME must be non-empty".into()));
                    }
                    cell.name = name;
                    seen_strname = true;
                }
                REC_ENDSTR => {
                    if !payload.is_empty() {
                        return Err(GdsError::InvalidFormat(
                            "ENDSTR must have empty payload".into(),
                        ));
                    }
                    let cell = cur_cell
                        .take()
                        .ok_or_else(|| GdsError::InvalidFormat("ENDSTR without BGNSTR".into()))?;
                    if !seen_strname {
                        return Err(GdsError::InvalidFormat(
                            "structure missing required STRNAME record".into(),
                        ));
                    }
                    cells.push(cell);
                }
                REC_BOUNDARY | REC_PATH | REC_SREF | REC_AREF => {
                    if !payload.is_empty() {
                        return Err(GdsError::InvalidFormat(
                            "element header record must have empty payload".into(),
                        ));
                    }
                    let cell = cur_cell.as_mut().ok_or_else(|| {
                        GdsError::InvalidFormat("element outside structure".into())
                    })?;
                    let elem = read_element(code, bytes, &mut cursor)?;
                    cell.elements.push(elem);
                }
                REC_ENDLIB => {
                    if !payload.is_empty() {
                        return Err(GdsError::InvalidFormat(
                            "ENDLIB must have empty payload".into(),
                        ));
                    }
                    if cur_cell.is_some() {
                        return Err(GdsError::InvalidFormat(
                            "unclosed BGNSTR before ENDLIB".into(),
                        ));
                    }
                    if cursor != bytes.len() {
                        return Err(GdsError::InvalidFormat(
                            "trailing bytes after ENDLIB".into(),
                        ));
                    }
                    seen_endlib = true;
                    break;
                }
                _ => {
                    // Gracefully skip unrecognized optional metadata records.
                }
            }
        }

        if !seen_header || !seen_units || !seen_endlib {
            return Err(GdsError::InvalidFormat(
                "missing HEADER, UNITS, or ENDLIB".into(),
            ));
        }
        Ok(Self {
            name: lib_name,
            dbu_in_user_units: dbu_user,
            dbu: Length::from_base(dbu_m),
            cells,
        })
    }
}

fn read_record<'a>(bytes: &'a [u8], cursor: &mut usize) -> Result<(u16, &'a [u8]), GdsError> {
    if *cursor + 4 > bytes.len() {
        return Err(GdsError::TruncatedRecord);
    }
    let len = u16::from_be_bytes([bytes[*cursor], bytes[*cursor + 1]]) as usize;
    if len < 4 || *cursor + len > bytes.len() {
        return Err(GdsError::TruncatedRecord);
    }
    let code = u16::from_be_bytes([bytes[*cursor + 2], bytes[*cursor + 3]]);
    let payload = &bytes[*cursor + 4..*cursor + len];
    *cursor += len;
    Ok((code, payload))
}

fn read_element(kind: u16, bytes: &[u8], cursor: &mut usize) -> Result<GdsElement, GdsError> {
    let mut layer: Option<i16> = None;
    let mut datatype: Option<i16> = None;
    let mut width: Option<i32> = None;
    let mut path_type: Option<GdsPathType> = None;
    let mut sname: Option<String> = None;
    let mut colrow: Option<(i16, i16)> = None;
    let mut seen_strans = false;
    let mut seen_mag = false;
    let mut seen_angle = false;
    let mut transform = GdsTransform::default();
    let mut points = Vec::new();

    loop {
        let (code, payload) = read_record(bytes, cursor)?;
        match code {
            REC_LAYER => {
                if layer.is_some() {
                    return Err(GdsError::InvalidFormat("duplicate LAYER record".into()));
                }
                if payload.len() != 2 {
                    return Err(GdsError::InvalidFormat("LAYER must be 2 bytes".into()));
                }
                layer = Some(i16::from_be_bytes([payload[0], payload[1]]));
            }
            REC_DATATYPE => {
                if datatype.is_some() {
                    return Err(GdsError::InvalidFormat("duplicate DATATYPE record".into()));
                }
                if payload.len() != 2 {
                    return Err(GdsError::InvalidFormat("DATATYPE must be 2 bytes".into()));
                }
                datatype = Some(i16::from_be_bytes([payload[0], payload[1]]));
            }
            REC_WIDTH => {
                if width.is_some() {
                    return Err(GdsError::InvalidFormat("duplicate WIDTH record".into()));
                }
                if payload.len() != 4 {
                    return Err(GdsError::InvalidFormat("WIDTH must be 4 bytes".into()));
                }
                width = Some(i32::from_be_bytes([
                    payload[0], payload[1], payload[2], payload[3],
                ]));
            }
            REC_PATHTYPE => {
                if path_type.is_some() {
                    return Err(GdsError::InvalidFormat("duplicate PATHTYPE record".into()));
                }
                if payload.len() != 2 {
                    return Err(GdsError::InvalidFormat("PATHTYPE must be 2 bytes".into()));
                }
                path_type = Some(match i16::from_be_bytes([payload[0], payload[1]]) {
                    0 => GdsPathType::Flush,
                    1 => GdsPathType::Round,
                    2 => GdsPathType::HalfWidthExtend,
                    other => {
                        return Err(GdsError::InvalidFormat(format!(
                            "unsupported PATHTYPE {other}"
                        )));
                    }
                });
            }
            REC_SNAME => {
                if sname.is_some() {
                    return Err(GdsError::InvalidFormat("duplicate SNAME record".into()));
                }
                let name = read_ascii(payload);
                if name.is_empty() {
                    return Err(GdsError::InvalidFormat("SNAME must be non-empty".into()));
                }
                sname = Some(name);
            }
            REC_COLROW => {
                if colrow.is_some() {
                    return Err(GdsError::InvalidFormat("duplicate COLROW record".into()));
                }
                if payload.len() != 4 {
                    return Err(GdsError::InvalidFormat("COLROW must be 4 bytes".into()));
                }
                colrow = Some((
                    i16::from_be_bytes([payload[0], payload[1]]),
                    i16::from_be_bytes([payload[2], payload[3]]),
                ));
            }
            REC_STRANS => {
                if seen_strans {
                    return Err(GdsError::InvalidFormat("duplicate STRANS record".into()));
                }
                if payload.len() != 2 {
                    return Err(GdsError::InvalidFormat("STRANS must be 2 bytes".into()));
                }
                let flags = u16::from_be_bytes([payload[0], payload[1]]);
                if (flags & !0x8000) != 0 {
                    return Err(GdsError::InvalidFormat(format!(
                        "unsupported STRANS flags 0x{flags:04x}"
                    )));
                }
                transform.reflect_x = (flags & 0x8000) != 0;
                seen_strans = true;
            }
            REC_MAG => {
                if seen_mag {
                    return Err(GdsError::InvalidFormat("duplicate MAG record".into()));
                }
                if payload.len() != 8 {
                    return Err(GdsError::InvalidFormat("MAG must be 8 bytes".into()));
                }
                transform.magnification =
                    Dimensionless::from_base(decode_ibm_real8_record(payload.try_into().unwrap()));
                seen_mag = true;
            }
            REC_ANGLE => {
                if seen_angle {
                    return Err(GdsError::InvalidFormat("duplicate ANGLE record".into()));
                }
                if payload.len() != 8 {
                    return Err(GdsError::InvalidFormat("ANGLE must be 8 bytes".into()));
                }
                transform.angle = Angle::from_unit::<Degree>(decode_ibm_real8_record(
                    payload.try_into().unwrap(),
                ));
                seen_angle = true;
            }
            REC_XY => {
                if payload.len() % 8 != 0 {
                    return Err(GdsError::InvalidFormat(
                        "XY byte length must be a multiple of 8".into(),
                    ));
                }
                for chunk in payload.chunks_exact(8) {
                    let x = i32::from_be_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
                    let y = i32::from_be_bytes([chunk[4], chunk[5], chunk[6], chunk[7]]);
                    points.push((x, y));
                }
            }
            REC_ENDEL => {
                if !payload.is_empty() {
                    return Err(GdsError::InvalidFormat(
                        "ENDEL must have empty payload".into(),
                    ));
                }
                break;
            }
            REC_ENDSTR | REC_ENDLIB | REC_BGNSTR | REC_BOUNDARY | REC_PATH | REC_SREF
            | REC_AREF => {
                return Err(GdsError::InvalidFormat(
                    "missing ENDEL before structural or element record".into(),
                ));
            }
            _ => {}
        }
    }

    match kind {
        REC_BOUNDARY => {
            let layer = layer
                .ok_or_else(|| GdsError::InvalidFormat("BOUNDARY missing LAYER record".into()))?;
            let datatype = datatype.ok_or_else(|| {
                GdsError::InvalidFormat("BOUNDARY missing DATATYPE record".into())
            })?;
            if points.len() < 4 {
                return Err(GdsError::InvalidFormat(
                    "BOUNDARY requires >= 4 XY points".into(),
                ));
            }
            if points.first() != points.last() {
                return Err(GdsError::InvalidFormat(
                    "BOUNDARY ring must be closed (first XY point must equal last)".into(),
                ));
            }
            Ok(GdsElement::Boundary {
                layer,
                datatype,
                points,
            })
        }
        REC_PATH => {
            let layer =
                layer.ok_or_else(|| GdsError::InvalidFormat("PATH missing LAYER record".into()))?;
            let datatype = datatype
                .ok_or_else(|| GdsError::InvalidFormat("PATH missing DATATYPE record".into()))?;
            if points.len() < 2 {
                return Err(GdsError::InvalidFormat(
                    "PATH requires >= 2 XY points".into(),
                ));
            }
            Ok(GdsElement::Path {
                layer,
                datatype,
                width: width.unwrap_or(0),
                path_type: path_type.unwrap_or(GdsPathType::Flush),
                points,
            })
        }
        REC_SREF => {
            validate_transform(transform)?;
            let cell_name =
                sname.ok_or_else(|| GdsError::InvalidFormat("SREF missing SNAME record".into()))?;
            if points.len() != 1 {
                return Err(GdsError::InvalidFormat(
                    "SREF requires exactly 1 XY origin point".into(),
                ));
            }
            Ok(GdsElement::CellRef {
                cell_name,
                origin: points[0],
                transform,
            })
        }
        REC_AREF => {
            validate_transform(transform)?;
            let cell_name =
                sname.ok_or_else(|| GdsError::InvalidFormat("AREF missing SNAME record".into()))?;
            let colrow = colrow
                .ok_or_else(|| GdsError::InvalidFormat("AREF missing COLROW record".into()))?;
            if colrow.0 <= 0 || colrow.1 <= 0 {
                return Err(GdsError::InvalidFormat(
                    "AREF columns and rows must be > 0".into(),
                ));
            }
            if points.len() != 3 {
                return Err(GdsError::InvalidFormat(
                    "AREF requires 3 XY reference points".into(),
                ));
            }
            Ok(GdsElement::ArrayRef {
                cell_name,
                columns: colrow.0,
                rows: colrow.1,
                reference_points: [points[0], points[1], points[2]],
                transform,
            })
        }
        _ => unreachable!(),
    }
}

/// Whether `v` is strictly positive, finite, and representable in IBM REAL8 without underflow
/// (`< 16^-65`) or overflow saturation (`>= 16^63`).
fn is_positive_ibm_real8(v: f64) -> bool {
    v.is_finite() && v > 0.0 && v < 16.0_f64.powi(63) && encode_ibm_real8(v) != [0u8; 8]
}

fn validate_transform(tr: GdsTransform) -> Result<(), GdsError> {
    let mag = tr.magnification.into_base();
    let angle_deg = tr.angle.in_unit::<Degree>();
    if !(is_positive_ibm_real8(mag) && angle_deg.is_finite() && angle_deg.abs() < 16.0_f64.powi(63))
    {
        return Err(GdsError::InvalidFormat(
            "GdsTransform magnification must be in IBM REAL8 range (16^-65 <= mag < 16^63), and angle must be finite and < 16^63 deg"
                .into(),
        ));
    }
    Ok(())
}

fn write_empty_rec(buf: &mut Vec<u8>, code: u16) {
    buf.extend_from_slice(&4_u16.to_be_bytes());
    buf.extend_from_slice(&code.to_be_bytes());
}

fn write_i16_rec(buf: &mut Vec<u8>, code: u16, vals: &[i16]) {
    let len = (4 + 2 * vals.len()) as u16;
    buf.extend_from_slice(&len.to_be_bytes());
    buf.extend_from_slice(&code.to_be_bytes());
    for &v in vals {
        buf.extend_from_slice(&v.to_be_bytes());
    }
}

fn write_i32_rec(buf: &mut Vec<u8>, code: u16, vals: &[i32]) {
    let len = (4 + 4 * vals.len()) as u16;
    buf.extend_from_slice(&len.to_be_bytes());
    buf.extend_from_slice(&code.to_be_bytes());
    for &v in vals {
        buf.extend_from_slice(&v.to_be_bytes());
    }
}

fn write_ascii_rec(buf: &mut Vec<u8>, code: u16, text: &str) -> Result<(), GdsError> {
    let raw = text.as_bytes();
    if raw.contains(&0) {
        return Err(GdsError::InvalidFormat(
            "ASCII string must not contain embedded NUL bytes".into(),
        ));
    }
    let padded_len = raw.len() + (raw.len() & 1);
    let rec_len = u16::try_from(4 + padded_len)
        .map_err(|_| GdsError::InvalidFormat("ASCII string too long for GDSII record".into()))?;
    buf.extend_from_slice(&rec_len.to_be_bytes());
    buf.extend_from_slice(&code.to_be_bytes());
    buf.extend_from_slice(raw);
    if raw.len() & 1 == 1 {
        buf.push(0);
    }
    Ok(())
}

fn read_ascii(payload: &[u8]) -> String {
    let end = payload
        .iter()
        .rposition(|&b| b != 0)
        .map_or(0, |idx| idx + 1);
    String::from_utf8_lossy(&payload[..end]).into_owned()
}

fn write_real8_rec(buf: &mut Vec<u8>, code: u16, vals: &[f64]) {
    let len = (4 + 8 * vals.len()) as u16;
    buf.extend_from_slice(&len.to_be_bytes());
    buf.extend_from_slice(&code.to_be_bytes());
    for &v in vals {
        buf.extend_from_slice(&encode_ibm_real8(v));
    }
}

fn write_xy_rec(buf: &mut Vec<u8>, pts: &[(i32, i32)]) -> Result<(), GdsError> {
    let rec_len = u16::try_from(4 + 8 * pts.len()).map_err(|_| {
        GdsError::InvalidFormat("XY vertex count exceeds GDSII 64 KB record limit".into())
    })?;
    buf.extend_from_slice(&rec_len.to_be_bytes());
    buf.extend_from_slice(&REC_XY.to_be_bytes());
    for &(x, y) in pts {
        buf.extend_from_slice(&x.to_be_bytes());
        buf.extend_from_slice(&y.to_be_bytes());
    }
    Ok(())
}

fn write_transform(buf: &mut Vec<u8>, tr: GdsTransform) {
    let mag = tr.magnification.into_base();
    let angle_deg = tr.angle.in_unit::<Degree>();
    let needs = tr.reflect_x || (mag - 1.0).abs() > 1e-12 || angle_deg.abs() > 1e-12;
    if !needs {
        return;
    }
    let flags: u16 = if tr.reflect_x { 0x8000 } else { 0 };
    buf.extend_from_slice(&6_u16.to_be_bytes());
    buf.extend_from_slice(&REC_STRANS.to_be_bytes());
    buf.extend_from_slice(&flags.to_be_bytes());
    if (mag - 1.0).abs() > 1e-12 {
        write_real8_rec(buf, REC_MAG, &[mag]);
    }
    if angle_deg.abs() > 1e-12 {
        write_real8_rec(buf, REC_ANGLE, &[angle_deg]);
    }
}

/// Encode an IEEE-754 `f64` into Calma GDSII IBM System/360 64-bit Excess-64 floating point:
/// `(-1)^sign * (mantissa / 2^56) * 16^(exponent - 64)`, with normalized mantissa in `[1/16, 1)`.
///
/// Subnormal / underflow magnitudes below IBM REAL8 range (`< 16^-65`) flush cleanly to zero;
/// magnitudes exceeding IBM REAL8 range (`>= 16^63`) saturate to the largest finite REAL8 value.
#[must_use]
pub fn encode_ibm_real8(value: f64) -> [u8; 8] {
    if value == 0.0 || !value.is_finite() {
        return [0u8; 8];
    }
    let sign: u8 = if value.is_sign_negative() { 0x80 } else { 0x00 };
    let mut abs_v = value.abs();
    // Base-16 exponent e such that 1/16 <= abs_v / 16^e < 1:
    let mut exp16 = (abs_v.log2() / 4.0).floor() as i32 + 1;
    // IBM Excess-64 biased exponent range is [0, 127] => exp16 in [-64, 63].
    // Allow `exp16 == 64` into normalization because `abs_v.log2()` rounds up to `252.0`
    // for the 88 largest `f64` values strictly below `16^63`, which normalize back down to
    // `exp16 == 63`. Genuine overflows (`>= 16^63`) saturate after normalization.
    if exp16 < -64 {
        return [0u8; 8];
    }
    if exp16 > 64 {
        return [sign | 0x7F, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF];
    }
    abs_v *= 16.0_f64.powi(-exp16);
    while abs_v >= 1.0 {
        abs_v /= 16.0;
        exp16 += 1;
    }
    while abs_v < 1.0 / 16.0 {
        abs_v *= 16.0;
        exp16 -= 1;
    }
    if exp16 < -64 {
        return [0u8; 8];
    }
    if exp16 > 63 {
        return [sign | 0x7F, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF];
    }
    let biased_exp = (exp16 + 64) as u8;
    let frac = (abs_v * (1u64 << 56) as f64).round() as u64;
    let (biased_exp, frac) = if frac >= (1u64 << 56) {
        if biased_exp == 127 {
            (127, (1u64 << 56) - 1)
        } else {
            (biased_exp + 1, frac >> 4)
        }
    } else {
        (biased_exp, frac)
    };
    let mut out = [0u8; 8];
    out[0] = sign | (biased_exp & 0x7F);
    out[1] = ((frac >> 48) & 0xFF) as u8;
    out[2] = ((frac >> 40) & 0xFF) as u8;
    out[3] = ((frac >> 32) & 0xFF) as u8;
    out[4] = ((frac >> 24) & 0xFF) as u8;
    out[5] = ((frac >> 16) & 0xFF) as u8;
    out[6] = ((frac >> 8) & 0xFF) as u8;
    out[7] = (frac & 0xFF) as u8;
    out
}

/// Decode an IBM REAL8 GDSII record payload, clamping the four largest 56-bit mantissas
/// (`0x7F/0xFF_FF_FF_FF_FF_FF_FF_FC..=FF`, mathematically `< 16^63` but rounding up to `±16^63`
/// in IEEE-754 `f64`) to the largest `f64` strictly below `16^63` so valid parsed records can
/// always be re-serialized by [`GdsLibrary::to_bytes`].
fn decode_ibm_real8_record(bytes: [u8; 8]) -> f64 {
    let val = decode_ibm_real8(bytes);
    let limit = 16.0_f64.powi(63);
    if val.abs() >= limit {
        val.signum() * limit.next_down()
    } else {
        val
    }
}

/// Decode a GDSII IBM System/360 64-bit Excess-64 floating point number back to IEEE-754 `f64`.
///
/// Uses standard IEEE-754 round-to-nearest-even conversion from the 56-bit base-16 mantissa; in
/// particular, the four largest finite REAL8 magnitudes (`0x7F/0xFF_FF_FF_FF_FF_FF_FF_FC..=FF`,
/// mathematically strictly `< 16^63`) round to `±16^63` in `f64`. [`GdsLibrary::from_bytes`]
/// clamps those payloads to `±(16^63).next_down()` so parsed libraries always re-serialize cleanly.
#[must_use]
pub fn decode_ibm_real8(bytes: [u8; 8]) -> f64 {
    if bytes == [0u8; 8] {
        return 0.0;
    }
    let negative = (bytes[0] & 0x80) != 0;
    let exp16 = (bytes[0] & 0x7F) as i32 - 64;
    let frac: u64 = ((bytes[1] as u64) << 48)
        | ((bytes[2] as u64) << 40)
        | ((bytes[3] as u64) << 32)
        | ((bytes[4] as u64) << 24)
        | ((bytes[5] as u64) << 16)
        | ((bytes[6] as u64) << 8)
        | (bytes[7] as u64);
    let val = (frac as f64 / (1u64 << 56) as f64) * 16.0_f64.powi(exp16);
    if negative { -val } else { val }
}
