//! Round-11 bug-hunt regression tests for `electra-board` (#407):
//! - R11-4: Gerber `%AM...*%` same-line trailing commands and `$1 = ...` spaced variable assignment.
//! - R11-5: Excellon header close at `%`, rejecting missing `%`, post-header `T..C..`/`METRIC`, and
//!   drill hits before `G90`/`METRIC`.
//! - R11-6: `decimal_scaled` trailing fractional zeros and leading-dot decimals via Excellon.
//! - R11-7: Placement parser rejects content after `## End`.
//! - R11-8: GDSII `from_board` checked via coords / non-zero via rects / `u16 -> i16` layer check,
//!   `to_bytes` `< 16^-65` `UNITS`/`MAG` rejection, and strict `from_bytes` validation.

use aequitas::systems::si::quantities::{Angle, Dimensionless, Length};
use electra_board::board::{Board, LayerId, NetClassKind, Track, Via, ViaKind, Zone, ZoneFill};
use electra_board::fabrication::gdsii::{
    GdsCell, GdsElement, GdsLibrary, GdsTransform, encode_ibm_real8,
};
use electra_board::fabrication::{inspect_excellon, inspect_gerber, inspect_placement};
use electra_board::geom::{GridSpec, Nm, Point};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

fn temp_file(name: &str, content: &str) -> PathBuf {
    static COUNTER: AtomicUsize = AtomicUsize::new(0);
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    let path = std::env::temp_dir().join(format!(
        "electra_board_r11_{}_{}_{name}",
        std::process::id(),
        id
    ));
    std::fs::write(&path, content).unwrap();
    path
}

fn push_rec(buf: &mut Vec<u8>, code: u16, payload: &[u8]) {
    let len = (4 + payload.len()) as u16;
    buf.extend_from_slice(&len.to_be_bytes());
    buf.extend_from_slice(&code.to_be_bytes());
    buf.extend_from_slice(payload);
}

fn valid_units_payload() -> [u8; 16] {
    let mut p = [0u8; 16];
    p[0..8].copy_from_slice(&encode_ibm_real8(1e-3));
    p[8..16].copy_from_slice(&encode_ibm_real8(1e-9));
    p
}

#[test]
fn r11_4_5_6_7_public_inspectors_smoke_and_rejections() {
    // R11-4 via inspect_gerber: same-line trailing commands after `%AM...*%` and `$1 = ...`.
    let gbr = temp_file(
        "r11_4.gbr",
        "%TF.FileFunction,Copper,L1,Top*%\n%FSLAX46Y46*%\n%MOMM*%\n%AMRect*$1 = 0.5*1,1,$1,0,0*%%ADD10Rect*%%TO.P,U1,1*%%TO.N,NET1*%D10*X1000000Y2000000D03*M02*\n",
    );
    let g_sum = inspect_gerber(&gbr).unwrap();
    let _ = std::fs::remove_file(&gbr);
    assert_eq!(g_sum.copper_layer, Some(1));
    assert_eq!(g_sum.pad_count, 1);

    // R11-5 & R11-6 via inspect_excellon: leading-dot coords and long trailing zeros succeed,
    // while missing `%` fails.
    let drl_ok = temp_file(
        "r11_6.drl",
        "M48\n; FORMAT={-:-/ absolute / metric / decimal}\n; #@! TF.FileFunction,Plated,1,2,PTH\nFMAT,2\nMETRIC\nT01C.60000000000\n%\nG90\nG05\nT01\nX100.00000000000Y-.25\nM30\n",
    );
    let d_sum = inspect_excellon(&drl_ok).unwrap();
    let _ = std::fs::remove_file(&drl_ok);
    assert_eq!(d_sum.hole_count, 1);

    let drl_bad = temp_file(
        "r11_5.drl",
        "M48\n; FORMAT={-:-/ absolute / metric / decimal}\n; #@! TF.FileFunction,Plated,1,2,PTH\nFMAT,2\nMETRIC\nT01C0.6\nG90\nG05\nT01\nX1.0Y2.0\nM30\n",
    );
    assert!(inspect_excellon(&drl_bad).is_err());
    let _ = std::fs::remove_file(&drl_bad);

    // R11-7 via inspect_placement: trailing row after `## End` must fail.
    let pos_bad = temp_file(
        "r11_7.pos",
        "### Printed by KiCad\n## Unit = mm, Angle = deg.\n## Side : All\n# Ref Val Package PosX PosY Rot Side\nR1 10k R_0603 1.0000 2.0000 0.0000 top\n## End\nR2 10k R_0603 3.0000 4.0000 0.0000 top\n",
    );
    assert!(inspect_placement(&pos_bad).is_err());
    let _ = std::fs::remove_file(&pos_bad);
}

#[test]
fn r11_8_gdsii_from_board_validation() {
    let spec = GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(10.0), Nm::from_mm(0.5), 2).unwrap();

    // (a) Unchecked i64 via coordinate overflow (`pos.x = i64::MIN, diameter = 100`).
    let mut b_ovf = Board::new(spec);
    let n = b_ovf.add_net("N", NetClassKind::Signal);
    b_ovf.vias.push(Via {
        pos: Point::new(Nm(i64::MIN), Nm(0)),
        drill: Nm(50),
        diameter: Nm(100),
        net: n,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Through,
        filled: false,
    });
    assert!(GdsLibrary::from_board("OVF", &b_ovf).is_err());

    // (b) Non-positive via diameter (`0` or negative) must fail rather than emit zero-area/inverted rect.
    for bad_d in [0, -100] {
        let mut b_zero = Board::new(spec);
        let n = b_zero.add_net("N", NetClassKind::Signal);
        b_zero.vias.push(Via {
            pos: Point::new(Nm(1000), Nm(1000)),
            drill: Nm(0),
            diameter: Nm(bad_d),
            net: n,
            from: LayerId(0),
            to: LayerId(1),
            kind: ViaKind::Through,
            filled: false,
        });
        assert!(GdsLibrary::from_board("BAD_D", &b_zero).is_err());
    }

    // (c) 1 nm positive via diameter produces a valid non-zero-area 1x1 nm rect.
    let mut b_1nm = Board::new(spec);
    let n = b_1nm.add_net("N", NetClassKind::Signal);
    b_1nm.vias.push(Via {
        pos: Point::new(Nm(1000), Nm(1000)),
        drill: Nm(1),
        diameter: Nm(1),
        net: n,
        from: LayerId(0),
        to: LayerId(0),
        kind: ViaKind::Through,
        filled: false,
    });
    let lib_1nm = GdsLibrary::from_board("ONE_NM", &b_1nm).unwrap();
    let GdsElement::Boundary { points, .. } = &lib_1nm.cells[0].elements[0] else {
        panic!("expected boundary for via");
    };
    assert_eq!(points[0], (1000, 1000));
    assert_eq!(points[2], (1001, 1001));

    // (d) Negative track width must fail closed in `from_board`.
    let mut b_neg_w = Board::new(spec);
    let n = b_neg_w.add_net("N", NetClassKind::Signal);
    b_neg_w.tracks.push(Track {
        start: Point::new(Nm(0), Nm(0)),
        end: Point::new(Nm(100), Nm(0)),
        width: Nm(-10),
        layer: LayerId(0),
        net: n,
    });
    assert!(GdsLibrary::from_board("NEG_W", &b_neg_w).is_err());

    // (e) `u16 as i16` layer index wrap (> i16::MAX) rejected on tracks, vias, and zones.
    let mut b_tr = Board::new(spec);
    let n = b_tr.add_net("N", NetClassKind::Signal);
    b_tr.tracks.push(Track {
        start: Point::new(Nm(0), Nm(0)),
        end: Point::new(Nm(100), Nm(0)),
        width: Nm(50),
        layer: LayerId(40_000),
        net: n,
    });
    assert!(GdsLibrary::from_board("WRAP_T", &b_tr).is_err());

    let mut b_v = Board::new(spec);
    let n = b_v.add_net("N", NetClassKind::Signal);
    b_v.vias.push(Via {
        pos: Point::new(Nm(1000), Nm(1000)),
        drill: Nm(50),
        diameter: Nm(100),
        net: n,
        from: LayerId(32_768),
        to: LayerId(32_768),
        kind: ViaKind::Through,
        filled: false,
    });
    assert!(GdsLibrary::from_board("WRAP_V", &b_v).is_err());

    let mut b_z = Board::new(spec);
    let n = b_z.add_net("N", NetClassKind::Signal);
    b_z.zones.push(Zone {
        net: n,
        layer: LayerId(32_768),
        polygon: vec![
            Point::new(Nm(0), Nm(0)),
            Point::new(Nm(100), Nm(0)),
            Point::new(Nm(100), Nm(100)),
        ],
        fill: ZoneFill::Solid,
    });
    assert!(GdsLibrary::from_board("WRAP_Z", &b_z).is_err());
}

#[test]
fn r11_8_gdsii_to_bytes_rejects_underflowing_units_and_mag() {
    // Sub-REAL8 (< 16^-65 ~ 5.4e-79) UNITS must fail closed instead of flushing to 0.0.
    let mut bad_user = GdsLibrary::new_nm("SUB_USER");
    bad_user.dbu_in_user_units = 1e-100;
    assert!(bad_user.to_bytes().is_err());

    let mut bad_dbu = GdsLibrary::new_nm("SUB_DBU");
    bad_dbu.dbu = Length::from_base(1e-100);
    assert!(bad_dbu.to_bytes().is_err());

    // Sub-REAL8 MAG in SREF/AREF must fail closed instead of flushing to 0.0.
    let mut bad_mag = GdsLibrary::new_nm("SUB_MAG");
    let mut cell = GdsCell::new("TOP");
    cell.elements.push(GdsElement::CellRef {
        cell_name: "SUB".into(),
        origin: (0, 0),
        transform: GdsTransform {
            reflect_x: false,
            magnification: Dimensionless::from_base(1e-100),
            angle: Angle::default(),
        },
    });
    bad_mag.cells.push(cell);
    assert!(bad_mag.to_bytes().is_err());

    // Overflowing IBM REAL8 (>= 16^63 ~ 7.237e75) UNITS, MAG, and ANGLE must also fail closed
    // instead of silently saturating and breaking round-trip.
    let mut ovf_user = GdsLibrary::new_nm("OVF_USER");
    ovf_user.dbu_in_user_units = 1e100;
    assert!(ovf_user.to_bytes().is_err());

    let mut ovf_dbu = GdsLibrary::new_nm("OVF_DBU");
    ovf_dbu.dbu = Length::from_base(1e100);
    assert!(ovf_dbu.to_bytes().is_err());

    let mut ovf_mag = GdsLibrary::new_nm("OVF_MAG");
    let mut cell = GdsCell::new("TOP");
    cell.elements.push(GdsElement::CellRef {
        cell_name: "SUB".into(),
        origin: (0, 0),
        transform: GdsTransform {
            reflect_x: false,
            magnification: Dimensionless::from_base(1e100),
            angle: Angle::default(),
        },
    });
    ovf_mag.cells.push(cell);
    assert!(ovf_mag.to_bytes().is_err());

    let mut ovf_ang = GdsLibrary::new_nm("OVF_ANG");
    let mut cell = GdsCell::new("TOP");
    cell.elements.push(GdsElement::CellRef {
        cell_name: "SUB".into(),
        origin: (0, 0),
        transform: GdsTransform {
            reflect_x: false,
            magnification: Dimensionless::from_base(1.0),
            angle: Angle::from_base(1e100),
        },
    });
    ovf_ang.cells.push(cell);
    assert!(ovf_ang.to_bytes().is_err());

    // Empty STRNAME/SNAME or embedded NUL must fail closed in `to_bytes`.
    let mut empty_cell = GdsLibrary::new_nm("EMPTY_CELL");
    empty_cell.cells.push(GdsCell::new(""));
    assert!(empty_cell.to_bytes().is_err());

    let mut nul_lib = GdsLibrary::new_nm("A\0B");
    nul_lib.cells.push(GdsCell::new("TOP"));
    assert!(nul_lib.to_bytes().is_err());
}

#[test]
fn r11_8_gdsii_from_bytes_strict_validation() {
    let ts24 = [0u8; 24];
    let units = valid_units_payload();

    // 1. Missing UNITS.
    let mut buf = Vec::new();
    push_rec(&mut buf, 0x0002, &600_i16.to_be_bytes());
    push_rec(&mut buf, 0x0102, &ts24);
    push_rec(&mut buf, 0x0400, &[]);
    assert!(GdsLibrary::from_bytes(&buf).is_err(), "missing UNITS");

    // 2. Trailing bytes after ENDLIB.
    let mut lib = GdsLibrary::new_nm("OK");
    lib.cells.push(GdsCell::new("C1"));
    let mut trailing = lib.to_bytes().unwrap();
    trailing.extend_from_slice(&[0x00, 0x04, 0x04, 0x00]);
    assert!(
        GdsLibrary::from_bytes(&trailing).is_err(),
        "trailing bytes after ENDLIB"
    );

    // 3. Wrong-length HEADER, BGNLIB, BGNSTR.
    let mut bad_hdr = Vec::new();
    push_rec(&mut bad_hdr, 0x0002, &[0, 1, 2, 3]); // 4 bytes instead of 2
    push_rec(&mut bad_hdr, 0x0305, &units);
    push_rec(&mut bad_hdr, 0x0400, &[]);
    assert!(GdsLibrary::from_bytes(&bad_hdr).is_err(), "bad HEADER len");

    let mut bad_bgnlib = Vec::new();
    push_rec(&mut bad_bgnlib, 0x0002, &600_i16.to_be_bytes());
    push_rec(&mut bad_bgnlib, 0x0102, &[0u8; 4]); // 4 bytes instead of 24
    push_rec(&mut bad_bgnlib, 0x0305, &units);
    push_rec(&mut bad_bgnlib, 0x0400, &[]);
    assert!(
        GdsLibrary::from_bytes(&bad_bgnlib).is_err(),
        "bad BGNLIB len"
    );

    let mut bad_bgnstr = Vec::new();
    push_rec(&mut bad_bgnstr, 0x0002, &600_i16.to_be_bytes());
    push_rec(&mut bad_bgnstr, 0x0305, &units);
    push_rec(&mut bad_bgnstr, 0x0502, &[0u8; 8]); // 8 bytes instead of 24
    push_rec(&mut bad_bgnstr, 0x0606, b"C1");
    push_rec(&mut bad_bgnstr, 0x0700, &[]);
    push_rec(&mut bad_bgnstr, 0x0400, &[]);
    assert!(
        GdsLibrary::from_bytes(&bad_bgnstr).is_err(),
        "bad BGNSTR len"
    );

    // 4. Missing STRNAME.
    let mut no_strname = Vec::new();
    push_rec(&mut no_strname, 0x0002, &600_i16.to_be_bytes());
    push_rec(&mut no_strname, 0x0305, &units);
    push_rec(&mut no_strname, 0x0502, &ts24);
    push_rec(&mut no_strname, 0x0700, &[]);
    push_rec(&mut no_strname, 0x0400, &[]);
    assert!(
        GdsLibrary::from_bytes(&no_strname).is_err(),
        "missing STRNAME"
    );

    // Helper for a valid cell header + footer around one element payload.
    let wrap_elem = |build: &dyn Fn(&mut Vec<u8>)| -> Vec<u8> {
        let mut b = Vec::new();
        push_rec(&mut b, 0x0002, &600_i16.to_be_bytes());
        push_rec(&mut b, 0x0102, &ts24);
        push_rec(&mut b, 0x0206, b"LIB\0");
        push_rec(&mut b, 0x0305, &units);
        push_rec(&mut b, 0x0502, &ts24);
        push_rec(&mut b, 0x0606, b"CELL");
        build(&mut b);
        push_rec(&mut b, 0x0700, &[]);
        push_rec(&mut b, 0x0400, &[]);
        b
    };

    let xy_closed: Vec<u8> = [(0_i32, 0_i32), (10, 0), (10, 10), (0, 0)]
        .into_iter()
        .flat_map(|(x, y)| [x.to_be_bytes(), y.to_be_bytes()].concat())
        .collect();
    let xy_unclosed: Vec<u8> = [(0_i32, 0_i32), (10, 0), (10, 10), (0, 10)]
        .into_iter()
        .flat_map(|(x, y)| [x.to_be_bytes(), y.to_be_bytes()].concat())
        .collect();

    // 5. Missing LAYER / DATATYPE on BOUNDARY, and unclosed BOUNDARY ring.
    assert!(
        GdsLibrary::from_bytes(&wrap_elem(&|b| {
            push_rec(b, 0x0800, &[]); // BOUNDARY
            push_rec(b, 0x0E02, &0_i16.to_be_bytes()); // DATATYPE only (no LAYER)
            push_rec(b, 0x1003, &xy_closed);
            push_rec(b, 0x1100, &[]);
        }))
        .is_err(),
        "BOUNDARY missing LAYER"
    );
    assert!(
        GdsLibrary::from_bytes(&wrap_elem(&|b| {
            push_rec(b, 0x0800, &[]); // BOUNDARY
            push_rec(b, 0x0D02, &1_i16.to_be_bytes()); // LAYER only (no DATATYPE)
            push_rec(b, 0x1003, &xy_closed);
            push_rec(b, 0x1100, &[]);
        }))
        .is_err(),
        "BOUNDARY missing DATATYPE"
    );
    assert!(
        GdsLibrary::from_bytes(&wrap_elem(&|b| {
            push_rec(b, 0x0800, &[]); // BOUNDARY
            push_rec(b, 0x0D02, &1_i16.to_be_bytes());
            push_rec(b, 0x0E02, &0_i16.to_be_bytes());
            push_rec(b, 0x1003, &xy_unclosed);
            push_rec(b, 0x1100, &[]);
        }))
        .is_err(),
        "unclosed BOUNDARY ring"
    );

    // 6. Unknown PATHTYPE on PATH.
    let xy_path: Vec<u8> = [(0_i32, 0_i32), (10, 0)]
        .into_iter()
        .flat_map(|(x, y)| [x.to_be_bytes(), y.to_be_bytes()].concat())
        .collect();
    assert!(
        GdsLibrary::from_bytes(&wrap_elem(&|b| {
            push_rec(b, 0x0900, &[]); // PATH
            push_rec(b, 0x0D02, &1_i16.to_be_bytes());
            push_rec(b, 0x0E02, &0_i16.to_be_bytes());
            push_rec(b, 0x2102, &99_i16.to_be_bytes()); // unknown PATHTYPE
            push_rec(b, 0x1003, &xy_path);
            push_rec(b, 0x1100, &[]);
        }))
        .is_err(),
        "unknown PATHTYPE"
    );

    // 7. Omitted SNAME on SREF, omitted SNAME or COLROW on AREF.
    let xy_1 = [0u8; 8];
    let xy_3 = [0u8; 24];
    assert!(
        GdsLibrary::from_bytes(&wrap_elem(&|b| {
            push_rec(b, 0x0A00, &[]); // SREF without SNAME
            push_rec(b, 0x1003, &xy_1);
            push_rec(b, 0x1100, &[]);
        }))
        .is_err(),
        "SREF missing SNAME"
    );
    assert!(
        GdsLibrary::from_bytes(&wrap_elem(&|b| {
            push_rec(b, 0x0B00, &[]); // AREF without SNAME
            push_rec(b, 0x1302, &[0, 2, 0, 2]);
            push_rec(b, 0x1003, &xy_3);
            push_rec(b, 0x1100, &[]);
        }))
        .is_err(),
        "AREF missing SNAME"
    );
    assert!(
        GdsLibrary::from_bytes(&wrap_elem(&|b| {
            push_rec(b, 0x0B00, &[]); // AREF without COLROW
            push_rec(b, 0x1206, b"SUB\0");
            push_rec(b, 0x1003, &xy_3);
            push_rec(b, 0x1100, &[]);
        }))
        .is_err(),
        "AREF missing COLROW"
    );

    // 8. Duplicate records, library records inside BGNSTR, non-empty zero-payload records,
    //    empty STRNAME/SNAME, and unsupported STRANS flags must all be rejected.
    let mut units_in_cell = Vec::new();
    push_rec(&mut units_in_cell, 0x0002, &600_i16.to_be_bytes());
    push_rec(&mut units_in_cell, 0x0305, &units);
    push_rec(&mut units_in_cell, 0x0502, &ts24);
    push_rec(&mut units_in_cell, 0x0606, b"C1");
    push_rec(&mut units_in_cell, 0x0305, &units); // misplaced duplicate UNITS inside BGNSTR
    push_rec(&mut units_in_cell, 0x0700, &[]);
    push_rec(&mut units_in_cell, 0x0400, &[]);
    assert!(
        GdsLibrary::from_bytes(&units_in_cell).is_err(),
        "UNITS inside BGNSTR"
    );

    let mut nonempty_endlib = Vec::new();
    push_rec(&mut nonempty_endlib, 0x0002, &600_i16.to_be_bytes());
    push_rec(&mut nonempty_endlib, 0x0305, &units);
    push_rec(&mut nonempty_endlib, 0x0400, &[0x12, 0x34]); // ENDLIB with garbage payload
    assert!(
        GdsLibrary::from_bytes(&nonempty_endlib).is_err(),
        "ENDLIB with non-empty payload"
    );

    let mut empty_strname = Vec::new();
    push_rec(&mut empty_strname, 0x0002, &600_i16.to_be_bytes());
    push_rec(&mut empty_strname, 0x0305, &units);
    push_rec(&mut empty_strname, 0x0502, &ts24);
    push_rec(&mut empty_strname, 0x0606, b"\0\0"); // empty STRNAME
    push_rec(&mut empty_strname, 0x0700, &[]);
    push_rec(&mut empty_strname, 0x0400, &[]);
    assert!(
        GdsLibrary::from_bytes(&empty_strname).is_err(),
        "empty STRNAME"
    );

    assert!(
        GdsLibrary::from_bytes(&wrap_elem(&|b| {
            push_rec(b, 0x0800, &[]); // BOUNDARY with duplicate LAYER
            push_rec(b, 0x0D02, &1_i16.to_be_bytes());
            push_rec(b, 0x0D02, &2_i16.to_be_bytes());
            push_rec(b, 0x0E02, &0_i16.to_be_bytes());
            push_rec(b, 0x1003, &xy_closed);
            push_rec(b, 0x1100, &[]);
        }))
        .is_err(),
        "duplicate LAYER on BOUNDARY"
    );

    assert!(
        GdsLibrary::from_bytes(&wrap_elem(&|b| {
            push_rec(b, 0x0A00, &[]); // SREF with unsupported STRANS flag bit (0x0004)
            push_rec(b, 0x1206, b"SUB\0");
            push_rec(b, 0x1A01, &0x0004_u16.to_be_bytes());
            push_rec(b, 0x1003, &xy_1);
            push_rec(b, 0x1100, &[]);
        }))
        .is_err(),
        "unsupported STRANS flags"
    );

    assert!(
        GdsLibrary::from_bytes(&wrap_elem(&|b| {
            push_rec(b, 0x0A00, &[]); // SREF with non-empty ENDEL payload
            push_rec(b, 0x1206, b"SUB\0");
            push_rec(b, 0x1003, &xy_1);
            push_rec(b, 0x1100, &[0xAA, 0xBB]);
        }))
        .is_err(),
        "non-empty ENDEL payload"
    );
}
