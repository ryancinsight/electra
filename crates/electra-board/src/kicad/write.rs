//! Writer of `.kicad_pcb` files.
use super::{
    pcb::{KicadConnection, KicadPadKind, KicadPadShape, KicadPcb, KicadRings, KicadViaKind},
    sexpr::{invalid, quote},
};
use crate::geom::{Nm, Point};
use std::io::{Result, Write};

/// Length in millimetres, exact to the nanometre.
fn mm(length: Nm) -> String {
    let (sign, size) = (if length.0 < 0 { "-" } else { "" }, length.0.unsigned_abs());
    let (whole, rest) = (size / 1_000_000, size % 1_000_000);
    if rest == 0 {
        return format!("{sign}{whole}");
    }
    let digits = format!("{rest:06}");
    format!("{sign}{whole}.{}", digits.trim_end_matches('0'))
}

fn xy(p: Point) -> String {
    format!("{} {}", mm(p.x), mm(p.y))
}

fn outline(points: &[Point]) -> String {
    let points: Vec<_> = points.iter().map(|p| format!("(xy {})", xy(*p))).collect();
    format!("(pts {})", points.join(" "))
}

fn rings(rings: KicadRings) -> Result<&'static str> {
    Ok(match rings {
        KicadRings::All => "",
        KicadRings::Connected => " (remove_unused_layers yes) (keep_end_layers no)",
        KicadRings::ConnectedAndEnds => " (remove_unused_layers yes) (keep_end_layers yes)",
        KicadRings::Ends => return Err(invalid("KiCad 9 has no rings at the ends of a hole only")),
    })
}

impl KicadPcb {
    /// Write the copper, holes, zones and edge of this board as a file of KiCad 9.0, which KiCad
    /// 10 reads too. The fills of the zones are as KiCad made them. A new fill takes the defaults
    /// of KiCad for what a [`KicadZone`](super::KicadZone) does not hold, such as round corners.
    ///
    /// Fails if this would lose copper that [`omitted`](Self::omitted) lists, for rings that
    /// KiCad 9 does not know ([`KicadRings::Ends`]), and for a layer that is not declared. Drawings on other layers are not part of a [`KicadPcb`].
    pub fn write(&self, out: &mut impl Write) -> Result<()> {
        if let Some(first) = self.omitted.first() {
            return Err(invalid(&format!(
                "the board has copper that is not held here: {first}"
            )));
        }
        let layer = |ordinal: u16| {
            let found = self.layers.iter().find(|layer| layer.ordinal == ordinal);
            let name = found.map(|layer| quote(&layer.name));
            name.ok_or_else(|| invalid(&format!("the layer {ordinal} is not declared")))
        };
        writeln!(out, "(kicad_pcb (version 20241229) (generator \"electra\")")?;
        writeln!(out, "  (layers")?;
        for layer in &self.layers {
            let (name, kind) = (quote(&layer.name), &layer.kind);
            writeln!(out, "    ({} {name} {kind})", layer.ordinal)?;
        }
        writeln!(out, "  )")?;
        for net in &self.nets {
            writeln!(out, "  (net {} {})", net.id, quote(&net.name))?;
        }
        for footprint in &self.footprints {
            let (name, side) = (quote(&footprint.lib_id), quote(&footprint.layer));
            writeln!(out, "  (footprint {name} (layer {side})")?;
            let degrees = footprint.rotation_deg;
            writeln!(out, "    (at {} {degrees})", xy(footprint.pos))?;
            if let Some(reference) = &footprint.reference {
                let reference = quote(reference);
                writeln!(
                    out,
                    "    (property \"Reference\" {reference} (at 0 0) (layer \"F.Fab\"))"
                )?;
            }
            let (sin, cos) = degrees.to_radians().sin_cos();
            for pad in &footprint.pads {
                let (x, y) = (pad.pos.x - footprint.pos.x, pad.pos.y - footprint.pos.y);
                let (x, y) = (x.0 as f64, y.0 as f64);
                let turned = [x * cos - y * sin, x * sin + y * cos].map(|v| Nm(v.round() as i64));
                let kind = match pad.kind {
                    KicadPadKind::Smd => "smd",
                    KicadPadKind::Through => "thru_hole",
                    KicadPadKind::Hole => "np_thru_hole",
                    KicadPadKind::Contact => "connect",
                };
                let (shape, more) = match pad.shape {
                    KicadPadShape::Circle => ("circle", String::new()),
                    KicadPadShape::Rect => ("rect", String::new()),
                    KicadPadShape::Oval => ("oval", String::new()),
                    KicadPadShape::Trapezoid(x, y) => {
                        ("trapezoid", format!(" (rect_delta {} {})", mm(x), mm(y)))
                    }
                    KicadPadShape::RoundRect(ratio) => {
                        ("roundrect", format!(" (roundrect_rratio {ratio})"))
                    }
                    KicadPadShape::Other => {
                        return Err(invalid(&format!(
                            "the shape of pad {} is not held here",
                            pad.number
                        )));
                    }
                };
                let at = xy(Point::new(turned[0], turned[1]));
                let size = pad.size.map(mm).join(" ");
                let offset = if pad.offset == Point::default() {
                    String::new()
                } else {
                    format!(" (offset {})", xy(pad.offset))
                };
                let drill = match pad.drill {
                    Some([width, height]) if width == height => format!("{}{offset}", mm(width)),
                    Some(sizes) => format!("oval {}{offset}", sizes.map(mm).join(" ")),
                    None => offset,
                };
                let drill = if drill.is_empty() {
                    drill
                } else {
                    format!(" (drill {})", drill.trim())
                };
                let layers: Vec<String> = pad.layers.iter().map(|name| quote(name)).collect();
                let net = self
                    .nets
                    .iter()
                    .find(|net| net.id == pad.net && pad.net != 0);
                let net = net.map_or(String::new(), |net| {
                    format!(" (net {} {})", net.id, quote(&net.name))
                });
                writeln!(
                    out,
                    "    (pad {} {kind} {shape} (at {at} {}) (size {size}){drill} (layers {}){}{more}{net})",
                    quote(&pad.number),
                    pad.rotation_deg,
                    layers.join(" "),
                    rings(pad.rings)?,
                )?;
            }
            writeln!(out, "  )")?;
        }
        for segment in &self.segments {
            writeln!(
                out,
                "  (segment (start {}) (end {}) (width {}) (layer {}) (net {}))",
                xy(segment.start),
                xy(segment.end),
                mm(segment.width),
                layer(segment.layer)?,
                segment.net
            )?;
        }
        for arc in &self.arcs {
            writeln!(
                out,
                "  (arc (start {}) (mid {}) (end {}) (width {}) (layer {}) (net {}))",
                xy(arc.start),
                xy(arc.mid),
                xy(arc.end),
                mm(arc.width),
                layer(arc.layer)?,
                arc.net
            )?;
        }
        for via in &self.vias {
            let kind = match via.kind {
                KicadViaKind::Through => "",
                // KiCad 9 has one word for both.
                KicadViaKind::Blind | KicadViaKind::Buried => " blind",
                KicadViaKind::Micro => " micro",
            };
            writeln!(
                out,
                "  (via{kind} (at {}) (size {}) (drill {}) (layers {} {}){} (net {}))",
                xy(via.pos),
                mm(via.size),
                mm(via.drill),
                layer(via.from)?,
                layer(via.to)?,
                rings(via.rings)?,
                via.net
            )?;
        }
        for zone in &self.zones {
            let names: Result<Vec<String>> = zone.layers.iter().map(|l| layer(*l)).collect();
            let net = self.nets.iter().find(|net| net.id == zone.net);
            let net = net.map_or("\"\"".into(), |net| quote(&net.name));
            write!(
                out,
                "  (zone (net {}) (net_name {net}) (layers {}) (hatch edge 0.5) (priority {})",
                zone.net,
                names?.join(" "),
                zone.priority
            )?;
            let connection = match zone.connection {
                KicadConnection::Thermal => "",
                KicadConnection::ThermalAtHoles => " thru_hole_only",
                KicadConnection::Solid => " yes",
                KicadConnection::None => " no",
            };
            let stated = |tag: &str, value: Option<Nm>| {
                value.map_or(String::new(), |value| format!(" ({tag} {})", mm(value)))
            };
            write!(
                out,
                " (connect_pads{connection}{}){} (filled_areas_thickness no) (fill{}{}{})",
                stated("clearance", zone.clearance),
                stated("min_thickness", zone.min_thickness),
                if zone.fills.is_empty() { "" } else { " yes" },
                stated("thermal_gap", zone.thermal.map(|[gap, _]| gap)),
                stated(
                    "thermal_bridge_width",
                    zone.thermal.map(|[_, bridge]| bridge)
                ),
            )?;
            if let Some(keepout) = zone.keepout {
                write!(out, " (keepout")?;
                for (name, barred) in [
                    ("tracks", keepout.tracks),
                    ("vias", keepout.vias),
                    ("pads", keepout.pads),
                    ("copperpour", keepout.zones),
                    ("footprints", keepout.footprints),
                ] {
                    let word = if barred { "not_allowed" } else { "allowed" };
                    write!(out, " ({name} {word})")?;
                }
                write!(out, ")")?;
            }
            for polygon in std::iter::once(&zone.vertices).chain(&zone.holes) {
                write!(out, " (polygon {})", outline(polygon))?;
            }
            for (ordinal, polygon) in &zone.fills {
                let (layer, polygon) = (layer(*ordinal)?, outline(polygon));
                write!(out, " (filled_polygon (layer {layer}) {polygon})")?;
            }
            writeln!(out, ")")?;
        }
        for (start, end) in &self.outline {
            let (start, end) = (xy(*start), xy(*end));
            writeln!(
                out,
                "  (gr_line (start {start}) (end {end}) (stroke (width 0.05) (type default)) (layer \"Edge.Cuts\"))"
            )?;
        }
        writeln!(out, ")")
    }
}
