//! Native SVG renderer for routed PCB boards.

use std::fmt::Write as _;
use std::path::Path;

use crate::board::Board;
use crate::geom::GridSpec;
use crate::place::Rot;
use crate::place::component::Component;
use crate::place::footprint::FootprintDef;

#[inline]
fn nm(v: i64) -> f64 {
    v as f64 * 1.0e-6
}

fn layer_color(l: u16, nlayers: usize) -> &'static str {
    const INNER: &[&str] = &[
        "#CC8833", // In1 orange
        "#33BB33", // In2 green
        "#5555CC", // In3 blue
        "#AA33AA", // In4 purple
        "#33AAAA", // In5 teal
        "#AAAA33", // In6 olive
    ];
    if l == 0 {
        "#CC3333" // F.Cu — red
    } else if usize::from(l) + 1 >= nlayers {
        "#3388CC" // B.Cu — cyan-blue
    } else {
        INNER[(usize::from(l) - 1).min(INNER.len() - 1)]
    }
}

fn layer_name(l: u16, nlayers: usize) -> String {
    if l == 0 {
        "F.Cu".into()
    } else if usize::from(l) + 1 >= nlayers {
        "B.Cu".into()
    } else {
        format!("In{l}.Cu")
    }
}

fn svg_escape_text(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for ch in text.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(ch),
        }
    }
    out
}

/// Render the routed board as an SVG string.
///
/// Layers are painted bottom-to-top so `F.Cu` copper is topmost. Via drill holes, component pads,
/// courtyards, reference designators, and a layer legend are included.
#[must_use]
pub fn render_board_svg(
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
) -> String {
    let spec = board.spec;
    let nlayers = spec.nlayers;

    let ox = nm(spec.origin.x.0);
    let oy = nm(spec.origin.y.0);
    let bw = nm((spec.nx.saturating_sub(1) as i64) * spec.pitch.0);
    let bh = nm((spec.ny.saturating_sub(1) as i64) * spec.pitch.0);
    let pad = 6.0_f64;
    let vx0 = ox - pad;
    let vy0 = oy - pad;
    let vw = bw + 2.0 * pad;
    let vh = bh + 2.0 * pad;
    let display_w = vw * 4.0;
    let display_h = vh * 4.0;

    let mut s = String::with_capacity(64 * 1024);

    let _ = writeln!(s, r#"<?xml version="1.0" encoding="UTF-8"?>"#);
    let _ = writeln!(
        s,
        r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="{vx0:.3} {vy0:.3} {vw:.3} {vh:.3}" width="{display_w:.0}mm" height="{display_h:.0}mm">"#,
    );
    let _ = writeln!(
        s,
        "  <title>PCB Board Render ({} tracks, {} vias, {} nets)</title>",
        board.tracks.len(),
        board.vias.len(),
        board.nets.len()
    );
    let _ = writeln!(
        s,
        "  <desc>electra render_board_svg — coordinates in mm</desc>"
    );

    let _ = writeln!(
        s,
        "  <rect x=\"{vx0:.3}\" y=\"{vy0:.3}\" width=\"{vw:.3}\" height=\"{vh:.3}\" fill=\"#111111\"/>",
    );

    let _ = writeln!(
        s,
        "  <rect x=\"{ox:.3}\" y=\"{oy:.3}\" width=\"{bw:.3}\" height=\"{bh:.3}\" fill=\"none\" stroke=\"#FFFF00\" stroke-width=\"0.12\" stroke-dasharray=\"1,0.4\"/>",
    );

    if !board.zones.is_empty() {
        let _ = writeln!(s, "  <!-- Zone fills -->");
        let _ = writeln!(s, "  <g id=\"zones\" opacity=\"0.20\">");
        for z in &board.zones {
            if z.polygon.len() < 3 {
                continue;
            }
            let color = layer_color(z.layer.0, nlayers);
            let _ = write!(s, "    <polygon fill=\"{color}\" points=\"");
            for p in &z.polygon {
                let _ = write!(s, "{:.4},{:.4} ", nm(p.x.0), nm(p.y.0));
            }
            let _ = writeln!(s, "\"/>");
        }
        let _ = writeln!(s, "  </g>");
    }

    let _ = writeln!(s, "  <!-- Copper tracks -->");
    for layer_rev in 0..nlayers {
        let l = (nlayers - 1 - layer_rev) as u16;
        if !board.tracks.iter().any(|t| t.layer.0 == l) {
            continue;
        }
        let color = layer_color(l, nlayers);
        let _ = writeln!(
            s,
            "  <g id=\"l{l}\" stroke=\"{color}\" fill=\"none\" stroke-linecap=\"round\" stroke-linejoin=\"round\">"
        );
        for t in &board.tracks {
            if t.layer.0 != l {
                continue;
            }
            let w_mm = nm(t.width.0);
            let _ = writeln!(
                s,
                "    <line x1=\"{:.4}\" y1=\"{:.4}\" x2=\"{:.4}\" y2=\"{:.4}\" stroke-width=\"{:.4}\"/>",
                nm(t.start.x.0),
                nm(t.start.y.0),
                nm(t.end.x.0),
                nm(t.end.y.0),
                w_mm
            );
        }
        let _ = writeln!(s, "  </g>");
    }

    if !board.vias.is_empty() {
        let _ = writeln!(s, "  <!-- Vias -->");
        let _ = writeln!(s, "  <g id=\"vias\">");
        for v in &board.vias {
            let cx = nm(v.pos.x.0);
            let cy = nm(v.pos.y.0);
            let r_out = nm(v.diameter.0) * 0.5;
            let r_drill = nm(v.drill.0) * 0.5;
            let _ = writeln!(
                s,
                "    <circle cx=\"{cx:.4}\" cy=\"{cy:.4}\" r=\"{r_out:.4}\" fill=\"#CC9933\" stroke=\"none\"/>",
            );
            let _ = writeln!(
                s,
                "    <circle cx=\"{cx:.4}\" cy=\"{cy:.4}\" r=\"{:.4}\" fill=\"#222222\" stroke=\"none\"/>",
                r_drill.max(r_out * 0.4)
            );
        }
        let _ = writeln!(s, "  </g>");
    }

    let _ = writeln!(s, "  <!-- Component pads -->");
    let _ = writeln!(
        s,
        "  <g id=\"pads\" stroke=\"#111111\" stroke-width=\"0.03\">"
    );
    for comp in comps {
        let Some(fp) = lib.get(comp.fp) else {
            continue;
        };
        for (k, pad) in fp.pads.iter().enumerate() {
            let pos = comp.pad_pos(lib, k);
            let (sw, sh) = comp.placement.rot.apply_size(pad.size);
            let cx = nm(pos.x.0);
            let cy = nm(pos.y.0);
            let w_mm = nm(sw.0);
            let h_mm = nm(sh.0);
            let layer = if pad.layers.len() > 1 {
                0u16
            } else {
                pad.layers.first().map_or(0, |l| l.0)
            };
            let net = comp.nets.get(k).copied().flatten();
            let fill = if net.is_some() {
                layer_color(layer, nlayers)
            } else {
                "#555555"
            };
            let title = svg_escape_text(&format!(
                "{} pad {} at {:.3},{:.3} mm",
                comp.refdes,
                fp.pad_names.get(k).map_or("?", String::as_str),
                cx,
                cy
            ));
            let rx = (w_mm.min(h_mm) * 0.12).min(0.18);
            let _ = writeln!(
                s,
                "    <rect x=\"{:.4}\" y=\"{:.4}\" width=\"{:.4}\" height=\"{:.4}\" fill=\"{fill}\" rx=\"{:.4}\"><title>{title}</title></rect>",
                cx - w_mm * 0.5,
                cy - h_mm * 0.5,
                w_mm,
                h_mm,
                rx
            );
        }
    }
    let _ = writeln!(s, "  </g>");

    let _ = writeln!(s, "  <!-- Component courtyards -->");
    let _ = writeln!(
        s,
        "  <g id=\"courtyards\" fill=\"none\" stroke=\"#888888\" stroke-width=\"0.05\" stroke-dasharray=\"0.25,0.12\">"
    );
    for comp in comps {
        let Some(fp) = lib.get(comp.fp) else {
            continue;
        };
        let pos = comp.placement.pos;
        let (cw_nm, ch_nm) = match comp.placement.rot {
            Rot::R0 | Rot::R180 => fp.courtyard,
            Rot::R90 | Rot::R270 => (fp.courtyard.1, fp.courtyard.0),
        };
        let cw = nm(cw_nm.0);
        let ch = nm(ch_nm.0);
        let x = nm(pos.x.0) - cw * 0.5;
        let y = nm(pos.y.0) - ch * 0.5;
        let _ = writeln!(
            s,
            "    <rect x=\"{x:.4}\" y=\"{y:.4}\" width=\"{cw:.4}\" height=\"{ch:.4}\"/>",
        );
    }
    let _ = writeln!(s, "  </g>");

    let _ = writeln!(s, "  <!-- Reference designators -->");
    let _ = writeln!(
        s,
        "  <g id=\"refdes\" font-family=\"monospace\" font-size=\"0.7\" fill=\"#EEEEEE\" text-anchor=\"middle\" dominant-baseline=\"middle\">"
    );
    for comp in comps {
        let Some(fp) = lib.get(comp.fp) else {
            continue;
        };
        let min_side = nm(fp.courtyard.0.0.min(fp.courtyard.1.0));
        if min_side < 1.5 {
            continue;
        }
        let pos = comp.placement.pos;
        let _ = writeln!(
            s,
            "    <text x=\"{:.3}\" y=\"{:.3}\">{}</text>",
            nm(pos.x.0),
            nm(pos.y.0),
            svg_escape_text(&comp.refdes)
        );
    }
    let _ = writeln!(s, "  </g>");

    {
        let leg_x = ox + bw + 1.5;
        let leg_y = oy;
        let row_h = 2.8_f64;
        let _ = writeln!(s, "  <!-- Layer legend -->");
        let _ = writeln!(
            s,
            "  <g id=\"legend\" font-family=\"monospace\" font-size=\"1.4\" fill=\"#DDDDDD\" dominant-baseline=\"middle\">"
        );
        let _ = writeln!(
            s,
            "    <text x=\"{:.1}\" y=\"{:.1}\" font-weight=\"bold\" font-size=\"1.6\">Layers</text>",
            leg_x,
            leg_y + 1.4
        );
        for l in 0..nlayers {
            let color = layer_color(l as u16, nlayers);
            let name = layer_name(l as u16, nlayers);
            let ly = leg_y + (l as f64 + 1.5) * row_h;
            let _ = writeln!(
                s,
                "    <rect x=\"{:.1}\" y=\"{:.1}\" width=\"1.8\" height=\"1.4\" fill=\"{color}\"/>",
                leg_x,
                ly - 0.7
            );
            let _ = writeln!(
                s,
                "    <text x=\"{:.1}\" y=\"{:.1}\">{name}</text>",
                leg_x + 2.2,
                ly
            );
        }
        let _ = writeln!(s, "  </g>");
    }

    let _ = writeln!(
        s,
        "  <text x=\"{ox:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"1.1\" fill=\"#666666\">{} tracks | {} vias | {} nets | {:.1}\u{00d7}{:.1} mm</text>",
        oy + bh + 2.0,
        board.tracks.len(),
        board.vias.len(),
        board.nets.len(),
        bw,
        bh
    );

    let _ = writeln!(s, "</svg>");
    s
}

/// Write [`render_board_svg`] output to `path`, creating parent directories if needed.
///
/// # Errors
///
/// Returns an [`std::io::Error`] if parent directories cannot be created or writing `path` fails.
pub fn save_board_svg(
    path: &Path,
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
) -> std::io::Result<()> {
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent)?;
    }
    let svg = render_board_svg(board, comps, lib);
    std::fs::write(path, svg.as_bytes())
}
