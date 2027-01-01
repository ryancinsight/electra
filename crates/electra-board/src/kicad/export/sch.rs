//! `.kicad_sch` emission — KiCad schematic with global-label connectivity.

use std::fmt::Write as _;
use std::path::Path;

use super::super::sexpr::quote;
use super::{KiCadExportOptions, UuidSeq};
use crate::board::Board;
use crate::geom::GridSpec;
use crate::place::component::Component;
use crate::place::footprint::FootprintDef;

/// Emit a KiCad schematic (`.kicad_sch`) using [`KiCadExportOptions::default`].
#[must_use]
pub fn write_kicad_sch(
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
) -> String {
    write_kicad_sch_with_options(board, comps, lib, &KiCadExportOptions::default())
}

/// Emit a KiCad schematic (`.kicad_sch`) using explicit [`KiCadExportOptions`].
#[must_use]
pub fn write_kicad_sch_with_options(
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    options: &KiCadExportOptions,
) -> String {
    let mut uuid = UuidSeq(0);
    let mut s = String::with_capacity(64 * 1024);
    let _ = writeln!(
        s,
        "(kicad_sch (version {}) (generator {}) (generator_version \"8.0\")",
        options.sch_version,
        quote(&options.generator)
    );
    let _ = writeln!(s, "  (uuid \"{}\")", uuid.next());
    s.push_str("  (paper \"A1\")\n");

    let pitch = 2.54;
    let hw = 7.62;
    let pin_x = -(hw + 2.54);
    let top = |n: usize| (n as f64 - 1.0) * pitch / 2.0;
    let is_mech = |fp: &FootprintDef, k: usize| fp.pad_names.get(k).is_some_and(|nm| nm.is_empty());
    let pin_number = |fp: &FootprintDef, k: usize| -> String {
        fp.pad_names
            .get(k)
            .filter(|name| !name.is_empty() && name.as_str() != "None")
            .cloned()
            .unwrap_or_else(|| (k + 1).to_string())
    };
    let lib_prefix = &options.generator;

    s.push_str("  (lib_symbols\n");
    for fp in lib {
        let n = fp.pads.len().max(1);
        let hh = top(n) + pitch;
        let _ = writeln!(
            s,
            "    (symbol {} (exclude_from_sim no) (in_bom yes) (on_board yes)",
            quote(&format!("{lib_prefix}:{}", fp.name))
        );
        let _ = writeln!(
            s,
            "      (property \"Reference\" \"U\" (at 0 {:.2} 0) (effects (font (size 1.27 1.27))))",
            hh + 1.27
        );
        let _ = writeln!(
            s,
            "      (property \"Value\" {} (at 0 {:.2} 0) (effects (font (size 1.27 1.27))))",
            quote(&fp.name),
            -(hh + 1.27)
        );
        let _ = writeln!(
            s,
            "      (symbol {} (rectangle (start {:.2} {:.2}) (end {:.2} {:.2}) (stroke (width 0.254) (type default)) (fill (type background))))",
            quote(&format!("{}_0_1", fp.name)),
            -hw,
            hh,
            hw,
            -hh
        );
        let _ = writeln!(s, "      (symbol {}", quote(&format!("{}_1_1", fp.name)));
        for k in 0..n {
            if is_mech(fp, k) {
                continue;
            }
            let py = top(n) - k as f64 * pitch;
            let num = pin_number(fp, k);
            let _ = writeln!(
                s,
                "        (pin passive line (at {pin_x:.2} {py:.2} 0) (length 2.54) (name \"P{k}\" (effects (font (size 1.0 1.0)))) (number {} (effects (font (size 1.0 1.0)))))",
                quote(&num)
            );
        }
        s.push_str("      )\n    )\n");
    }
    s.push_str("  )\n");

    let cols = 6usize;
    let col_w = 38.1;
    let min_row_half_h: f64 = 63.5 / 2.0;
    let num_rows = comps.len().div_ceil(cols);
    let mut row_half_h = vec![min_row_half_h; num_rows];
    for (i, c) in comps.iter().enumerate() {
        let Some(fp) = lib.get(c.fp) else {
            continue;
        };
        let r = i / cols;
        let n = fp.pads.len().max(1);
        let needed_half_h = top(n) + 6.35;
        row_half_h[r] = row_half_h[r].max(needed_half_h);
    }
    let mut row_y = Vec::with_capacity(num_rows);
    for r in 0..num_rows {
        if r == 0 {
            let y0 = if row_half_h[0] > min_row_half_h {
                row_half_h[0] + 6.35
            } else {
                12.7
            };
            row_y.push(y0);
        } else {
            let prev = row_y[r - 1];
            row_y.push(prev + row_half_h[r - 1] + row_half_h[r]);
        }
    }

    for (i, c) in comps.iter().enumerate() {
        let Some(fp) = lib.get(c.fp) else {
            continue;
        };
        let n = fp.pads.len().max(1);
        let sx = 12.7 + (i % cols) as f64 * col_w;
        let sy = row_y[i / cols];
        let _ = writeln!(
            s,
            "  (symbol (lib_id {}) (at {sx:.2} {sy:.2} 0) (unit 1) (exclude_from_sim no) (in_bom yes) (on_board yes) (uuid \"{}\")",
            quote(&format!("{lib_prefix}:{}", fp.name)),
            uuid.next()
        );
        let _ = writeln!(
            s,
            "    (property \"Reference\" {} (at {sx:.2} {:.2} 0) (effects (font (size 1.27 1.27))))",
            quote(&c.refdes),
            sy - top(n) - 3.0
        );
        let _ = writeln!(
            s,
            "    (property \"Value\" {} (at {sx:.2} {:.2} 0) (effects (font (size 1.27 1.27))))",
            quote(&fp.name),
            sy + top(n) + 3.0
        );
        for k in 0..n {
            if is_mech(fp, k) {
                continue;
            }
            let num = pin_number(fp, k);
            let _ = writeln!(s, "    (pin {} (uuid \"{}\"))", quote(&num), uuid.next());
        }
        let _ = writeln!(
            s,
            "    (instances (project \"tile\" (path \"/\" (reference {}) (unit 1))))\n  )",
            quote(&c.refdes)
        );

        for k in 0..n {
            if is_mech(fp, k) {
                continue;
            }
            let ly = top(n) - k as f64 * pitch;
            let lx_sheet = sx + pin_x;
            let ly_sheet = sy - ly;
            let net = c
                .nets
                .get(k)
                .copied()
                .flatten()
                .and_then(|nid| board.net_name(nid));
            if let Some(name) = net {
                let _ = writeln!(
                    s,
                    "  (global_label {} (shape input) (at {lx_sheet:.2} {ly_sheet:.2} 180) (effects (font (size 1.27 1.27)) (justify right)) (uuid \"{}\"))",
                    quote(name),
                    uuid.next()
                );
            }
        }
    }

    s.push_str("  (sheet_instances (path \"/\" (page \"1\")))\n)\n");
    s
}

/// Emit the schematic to `path` using [`KiCadExportOptions::default`].
///
/// # Errors
///
/// Returns an I/O error when writing to `path` fails.
pub fn save_kicad_sch(
    path: &Path,
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
) -> std::io::Result<()> {
    save_kicad_sch_with_options(path, board, comps, lib, &KiCadExportOptions::default())
}

/// Emit the schematic to `path` using explicit [`KiCadExportOptions`].
///
/// # Errors
///
/// Returns an I/O error when writing to `path` fails.
pub fn save_kicad_sch_with_options(
    path: &Path,
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    options: &KiCadExportOptions,
) -> std::io::Result<()> {
    std::fs::write(
        path,
        write_kicad_sch_with_options(board, comps, lib, options),
    )
}
