//! `.kicad_pcb` emission kernel built on shared `kicad::write` and `kicad::sexpr` helpers.

use std::fmt::Write as _;
use std::path::Path;

use super::super::duplicate_pcb_uuids;
use super::super::sexpr::quote;
use super::super::write::{SegmentMm, layer_name, layer_ordinal};
use super::{KiCadExportOptions, UuidSeq};
use crate::board::{Board, Track, Via, ViaKind, Zone, ZoneFill};
use crate::geom::{GridSpec, MechKind, Nm, mechanical_features};
use crate::place::component::Component;
use crate::place::footprint::FootprintDef;
use crate::rules::DesignRules;

fn mm(p: i64) -> f64 {
    Nm(p).to_mm()
}

fn emit_footprint_body(
    s: &mut String,
    fp: &FootprintDef,
    refdes: &str,
    ang: f64,
    nlayers: usize,
    uuid: &mut UuidSeq,
    pad_net: impl Fn(usize) -> String,
) {
    let _ = writeln!(
        s,
        "    (property \"Reference\" {} (at 0 -1 0) (layer \"F.Fab\") (effects (font (size 0.8 0.8) (thickness 0.12))))",
        quote(refdes)
    );
    let _ = writeln!(
        s,
        "    (property \"Value\" {} (at 0 1 0) (layer \"F.Fab\") (effects (font (size 1 1) (thickness 0.15))))",
        quote(&fp.name)
    );
    let (cw, ch) = fp.courtyard;
    let (hcw, hch) = (mm(cw.0) / 2.0, mm(ch.0) / 2.0);
    let _ = writeln!(
        s,
        "    (fp_rect (start {:.3} {:.3}) (end {:.3} {:.3}) (stroke (width 0.1) (type default)) (fill no) (layer \"F.Fab\") (uuid \"{}\"))",
        -hcw,
        -hch,
        hcw,
        hch,
        uuid.next()
    );
    for (k, pad) in fp.pads.iter().enumerate() {
        let off = pad.offset;
        let (sx, sy) = (mm(pad.size.0.0).max(0.1), mm(pad.size.1.0).max(0.1));
        let net_ref = pad_net(k);
        let mech = fp.pad_names.get(k).is_some_and(|name| name.is_empty());
        let pad_name = if mech {
            String::new()
        } else {
            fp.pad_names
                .get(k)
                .filter(|name| !name.is_empty() && name.as_str() != "None")
                .cloned()
                .unwrap_or_else(|| (k + 1).to_string())
        };
        if pad.layers.len() > 1 {
            let drill = sx.min(sy) * 0.5;
            let (kind, layers) = if mech {
                ("np_thru_hole", "\"*.Cu\" \"*.Mask\"")
            } else {
                ("thru_hole", "\"*.Cu\"")
            };
            let _ = writeln!(
                s,
                "    (pad {} {kind} circle (at {:.4} {:.4} {ang}) (size {sx:.4} {sy:.4}) (drill {drill:.4}) (layers {layers}){} (uuid \"{}\"))",
                quote(&pad_name),
                mm(off.x.0),
                mm(off.y.0),
                if mech { String::new() } else { net_ref },
                uuid.next()
            );
        } else {
            let ln = layer_name(pad.layers.first().map_or(0, |l| l.0), nlayers);
            let _ = writeln!(
                s,
                "    (pad {} smd rect (at {:.4} {:.4} {ang}) (size {sx:.4} {sy:.4}) (layers \"{ln}\"){net_ref} (uuid \"{}\"))",
                quote(&pad_name),
                mm(off.x.0),
                mm(off.y.0),
                uuid.next()
            );
        }
    }
    if let Some((path, (dx, dy, dz), (rx, ry, rz), _)) = &fp.model {
        let _ = writeln!(
            s,
            "    (model {} (offset (xyz {dx} {dy} {dz})) (scale (xyz 1 1 1)) (rotate (xyz {rx} {ry} {rz})))",
            quote(&path.replace('\\', "/"))
        );
    }
}

/// Emit the board as a `.kicad_pcb` string using [`KiCadExportOptions::default`].
#[must_use]
pub fn write_kicad_pcb(
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
) -> String {
    write_kicad_pcb_with_options(board, comps, lib, rules, &KiCadExportOptions::default())
}

/// Emit the board as a `.kicad_pcb` string using explicit [`KiCadExportOptions`].
#[must_use]
pub fn write_kicad_pcb_with_options(
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
    options: &KiCadExportOptions,
) -> String {
    let spec = &board.spec;
    let nlayers = spec.nlayers;
    let w_nm = Nm((spec.nx.saturating_sub(1) as i64) * spec.pitch.0);
    let h_nm = Nm((spec.ny.saturating_sub(1) as i64) * spec.pitch.0);
    let w = w_nm.to_mm();
    let h = h_nm.to_mm();
    let mut uuid = UuidSeq(0);
    let mut s = String::with_capacity(64 * 1024);

    let _ = writeln!(
        s,
        "(kicad_pcb (version {}) (generator {})",
        options.pcb_version,
        quote(&options.generator)
    );
    s.push_str("  (general (thickness 1.6))\n  (paper \"A4\")\n");

    s.push_str("  (layers\n");
    for l in 0..nlayers as u16 {
        let _ = writeln!(
            s,
            "    ({} \"{}\" signal)",
            layer_ordinal(l, nlayers),
            layer_name(l, nlayers)
        );
    }
    s.push_str(
        "    (34 \"B.Paste\" user)\n    (35 \"F.Paste\" user)\n\
         \x20   (36 \"B.SilkS\" user)\n    (37 \"F.SilkS\" user)\n\
         \x20   (38 \"B.Mask\" user)\n    (39 \"F.Mask\" user)\n\
         \x20   (44 \"Edge.Cuts\" user)\n    (45 \"Margin\" user)\n\
         \x20   (46 \"B.CrtYd\" user)\n    (47 \"F.CrtYd\" user)\n\
         \x20   (48 \"B.Fab\" user)\n    (49 \"F.Fab\" user)\n  )\n",
    );
    s.push_str("  (setup (pad_to_mask_clearance 0))\n");

    s.push_str("  (net 0 \"\")\n");
    for net in &board.nets {
        let _ = writeln!(
            s,
            "  (net {} {})",
            u64::from(net.id.0) + 1,
            quote(&net.name)
        );
    }

    let ox = spec.origin.x.to_mm();
    let oy = spec.origin.y.to_mm();
    let outline = [
        (ox, oy, ox + w, oy),
        (ox + w, oy, ox + w, oy + h),
        (ox + w, oy + h, ox, oy + h),
        (ox, oy + h, ox, oy),
    ];
    for (x1, y1, x2, y2) in outline {
        let _ = writeln!(
            s,
            "  (gr_line (start {x1:.4} {y1:.4}) (end {x2:.4} {y2:.4}) (layer \"Edge.Cuts\") (width 0.1) (uuid \"{}\"))",
            uuid.next()
        );
    }

    let lib_prefix = &options.generator;
    for c in comps {
        let Some(fp) = lib.get(c.fp) else {
            continue;
        };
        let cx = mm(c.placement.pos.x.0);
        let cy = mm(c.placement.pos.y.0);
        let ang = (360.0 - c.placement.rot.degrees()) % 360.0;
        let _ = writeln!(
            s,
            "  (footprint {} (layer \"F.Cu\") (uuid \"{}\") (at {cx:.4} {cy:.4} {ang})",
            quote(&format!("{lib_prefix}:{}", fp.name)),
            uuid.next()
        );
        emit_footprint_body(&mut s, fp, &c.refdes, ang, nlayers, &mut uuid, |k| match c
            .nets
            .get(k)
            .copied()
            .flatten()
        {
            Some(n) => match board.net_name(n) {
                Some(name) => format!(" (net {} {})", u64::from(n.0) + 1, quote(name)),
                None => String::new(),
            },
            None => String::new(),
        });
        s.push_str("  )\n");
    }

    for f in mechanical_features(w_nm, h_nm) {
        let (fx, fy) = (ox + f.pos.x.to_mm(), oy + f.pos.y.to_mm());
        match f.kind {
            MechKind::Fiducial => {
                let _ = writeln!(
                    s,
                    "  (footprint {} (layer \"F.Cu\") (uuid \"{}\") (at {fx:.3} {fy:.3})\n    (property \"Reference\" \"FID\" (at 0 -1.5 0) (layer \"F.Fab\") (effects (font (size 1 1) (thickness 0.15))))\n    (pad \"1\" smd circle (at 0 0) (size 1 1) (layers \"F.Cu\" \"F.Mask\") (uuid \"{}\"))\n  )",
                    quote(&format!("{lib_prefix}:FIDUCIAL")),
                    uuid.next(),
                    uuid.next()
                );
            }
            MechKind::MountingHole => {
                let _ = writeln!(
                    s,
                    "  (footprint {} (layer \"F.Cu\") (uuid \"{}\") (at {fx:.3} {fy:.3})\n    (property \"Reference\" \"MH\" (at 0 -2.5 0) (layer \"F.Fab\") (effects (font (size 1 1) (thickness 0.15))))\n    (pad \"\" np_thru_hole circle (at 0 0) (size 3.2 3.2) (drill 3.2) (layers \"*.Cu\" \"*.Mask\") (uuid \"{}\"))\n  )",
                    quote(&format!("{lib_prefix}:MountingHole")),
                    uuid.next(),
                    uuid.next()
                );
            }
        }
    }

    emit_segments(&mut s, &board.tracks, board, nlayers, &mut uuid);
    emit_vias(&mut s, &board.vias, board, nlayers, &mut uuid);
    emit_zones(
        &mut s,
        &board.zones,
        board,
        nlayers,
        rules.min_clearance.to_mm(),
        &mut uuid,
    );

    s.push_str(")\n");
    s
}

fn emit_segments(
    s: &mut String,
    tracks: &[Track],
    board: &Board<GridSpec>,
    nlayers: usize,
    uuid: &mut UuidSeq,
) {
    for t in tracks {
        let net_num = board.net_name(t.net).map_or(0, |_| u64::from(t.net.0) + 1);
        let _ = writeln!(
            s,
            "  (segment (start {} {}) (end {} {}) (width {}) (layer \"{}\") (net {}) (uuid \"{}\"))",
            SegmentMm(t.start.x.0),
            SegmentMm(t.start.y.0),
            SegmentMm(t.end.x.0),
            SegmentMm(t.end.y.0),
            SegmentMm(t.width.0),
            layer_name(t.layer.0, nlayers),
            net_num,
            uuid.next()
        );
    }
}

fn emit_vias(
    s: &mut String,
    vias: &[Via],
    board: &Board<GridSpec>,
    nlayers: usize,
    uuid: &mut UuidSeq,
) {
    for v in vias {
        let kind_tok = match v.kind {
            ViaKind::Micro => " micro",
            ViaKind::Blind | ViaKind::Buried => " blind",
            ViaKind::Through => "",
        };
        let net_num = board.net_name(v.net).map_or(0, |_| u64::from(v.net.0) + 1);
        let _ = writeln!(
            s,
            "  (via{} (at {:.4} {:.4}) (size {:.4}) (drill {:.4}) (layers \"{}\" \"{}\"){} (net {}) (uuid \"{}\"))",
            kind_tok,
            mm(v.pos.x.0),
            mm(v.pos.y.0),
            mm(v.diameter.0),
            mm(v.drill.0),
            layer_name(v.from.0, nlayers),
            layer_name(v.to.0, nlayers),
            if v.filled {
                " (tenting (front yes) (back yes))"
            } else {
                ""
            },
            net_num,
            uuid.next()
        );
    }
}

fn emit_zones(
    s: &mut String,
    zones: &[Zone],
    board: &Board<GridSpec>,
    nlayers: usize,
    zone_clearance: f64,
    uuid: &mut UuidSeq,
) {
    let mut teardrop_priority = 1u32;
    for z in zones {
        let (net_num, net_name) = match board.net_name(z.net) {
            Some(name) => (u64::from(z.net.0) + 1, name),
            None => (0, ""),
        };
        let (connect, hatch, priority, island) = match z.fill {
            ZoneFill::ThermalRelief => (
                format!("(connect_pads (clearance {zone_clearance:.3}))"),
                "(hatch edge 0.5)",
                0,
                "(island_removal_mode 0)",
            ),
            ZoneFill::Solid => {
                let p = teardrop_priority;
                teardrop_priority += 1;
                (
                    format!("(connect_pads yes (clearance {zone_clearance:.3}))"),
                    "(hatch edge 0.3)",
                    p,
                    "(island_removal_mode 0)",
                )
            }
        };
        let _ = writeln!(
            s,
            "  (zone (net {net_num}) (net_name {}) (layer \"{}\") (uuid \"{}\") (priority {priority}) {hatch}",
            quote(net_name),
            layer_name(z.layer.0, nlayers),
            uuid.next()
        );
        let _ = writeln!(s, "    {connect}");
        let _ = writeln!(
            s,
            "    (min_thickness 0.2)\n    (fill yes {island} (thermal_gap 0.3) (thermal_bridge_width 0.4))"
        );
        s.push_str("    (polygon (pts");
        for p in &z.polygon {
            let _ = write!(s, " (xy {:.4} {:.4})", mm(p.x.0), mm(p.y.0));
        }
        s.push_str("))\n  )\n");
    }
}

/// Emit a `.kicad_pcb` to `path` after verifying there are no duplicate UUIDs.
///
/// # Errors
///
/// Returns an I/O error when writing fails or duplicate UUIDs are detected.
pub fn save_kicad_pcb(
    path: &Path,
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
) -> std::io::Result<()> {
    save_kicad_pcb_with_options(
        path,
        board,
        comps,
        lib,
        rules,
        &KiCadExportOptions::default(),
    )
}

/// Emit a `.kicad_pcb` to `path` using explicit [`KiCadExportOptions`], verifying UUID uniqueness.
///
/// # Errors
///
/// Returns an I/O error when writing fails or duplicate UUIDs are detected.
pub fn save_kicad_pcb_with_options(
    path: &Path,
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
    options: &KiCadExportOptions,
) -> std::io::Result<()> {
    let pcb = write_kicad_pcb_with_options(board, comps, lib, rules, options);
    let duplicates = duplicate_pcb_uuids(&pcb);
    if !duplicates.is_empty() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!("duplicate KiCad PCB UUIDs: {}", duplicates.join(", ")),
        ));
    }
    std::fs::write(path, pcb)
}

/// Write a board that failed the manufacturing gate, stamped with a `DRC FAIL` banner on `F.Fab`.
///
/// # Errors
///
/// Returns an I/O error when writing fails or duplicate UUIDs are detected.
pub fn save_kicad_pcb_flagged(
    path: &Path,
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
    label: &str,
) -> std::io::Result<()> {
    save_kicad_pcb_flagged_with_options(
        path,
        board,
        comps,
        lib,
        rules,
        label,
        &KiCadExportOptions::default(),
    )
}

/// Write a failed board stamped with an `F.Fab` `DRC FAIL` banner using explicit [`KiCadExportOptions`].
///
/// # Errors
///
/// Returns an I/O error when writing fails or duplicate UUIDs are detected.
pub fn save_kicad_pcb_flagged_with_options(
    path: &Path,
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
    label: &str,
    options: &KiCadExportOptions,
) -> std::io::Result<()> {
    let mut pcb = write_kicad_pcb_with_options(board, comps, lib, rules, options);
    let _ = label;
    let banner = "  (gr_text \"DRC FAIL - INSPECTION ONLY\" (at 4 3 0) (layer \"F.Fab\") (uuid \"00000000-0000-0000-0000-ffffffffff01\") (effects (font (size 1.5 1.5) (thickness 0.25)) (justify left)))\n";
    if let Some(idx) = pcb.rfind(')') {
        pcb.insert_str(idx, banner);
    }
    let duplicates = duplicate_pcb_uuids(&pcb);
    if !duplicates.is_empty() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!("duplicate KiCad PCB UUIDs: {}", duplicates.join(", ")),
        ));
    }
    std::fs::write(path, pcb)
}
