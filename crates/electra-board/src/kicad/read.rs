//! Reader of `.kicad_pcb` files.
use super::{
    curve,
    pcb::{
        KicadArc, KicadConnection, KicadFootprint, KicadKeepout, KicadLayer, KicadNet, KicadPad,
        KicadPadKind, KicadPadShape, KicadPcb, KicadRings, KicadSegment, KicadVia, KicadViaKind,
        KicadZone,
    },
    sexpr::{invalid, length, lists, next, placement, point, real, split, text, unquote},
};
use crate::geom::{Nm, Point};
use std::collections::BTreeMap;
use std::io::Result;

/// Schema dates of KiCad 6.0 through KiCad 10.0.
const VERSIONS: [u32; 2] = [20_211_014, 20_260_206];

/// First schema date where the fill of a zone never has a border around its polygons.
const BORDERLESS: u32 = 20_250_210;

/// Names that the objects of a file refer to.
#[derive(Default)]
struct Names {
    layers: BTreeMap<String, u16>,
    nets: BTreeMap<String, u32>,
    numbers: BTreeMap<u32, String>,
    /// Whether the fills of zones have a border, unless a zone tells otherwise.
    bordered: bool,
}

impl Names {
    fn layer(&self, name: &str) -> Result<u16> {
        self.layers
            .get(name)
            .copied()
            .ok_or_else(|| invalid(&format!("the layer '{name}' is not declared")))
    }

    fn declare(&mut self, id: u32, name: String) -> Result<()> {
        // KiCad 9 declares numbers, which are the identity of its nets.
        if self.numbers.insert(id, name.clone()).is_some() {
            return Err(invalid(&format!("the net {id} is declared twice")));
        }
        self.nets.entry(name).or_insert(id);
        Ok(())
    }

    /// Net of an object: a number in KiCad 9, and a name in KiCad 10.
    fn net(&mut self, mut body: &str) -> Result<u32> {
        let token = next(&mut body)?.ok_or_else(|| invalid("expected a net"))?;
        if !token.starts_with('"') {
            let id = token.parse::<u32>().ok();
            let known = id.filter(|id| *id == 0 || self.numbers.contains_key(id));
            return known.ok_or_else(|| invalid(&format!("the net {token} is not declared")));
        }
        let name = unquote(token);
        if name.is_empty() {
            return Ok(0);
        }
        if let Some(id) = self.nets.get(&name) {
            return Ok(*id);
        }
        let id = self.numbers.last_key_value().map_or(1, |(id, _)| id + 1);
        self.declare(id, name)?;
        Ok(id)
    }
}

/// A drawing on one layer.
#[derive(Default)]
struct Drawing {
    points: Vec<Point>,
    radius: Nm,
    width: Nm,
    filled: bool,
    net: Option<u32>,
}

/// Place of a footprint, for the objects in it.
#[derive(Clone, Copy, Default)]
struct Frame {
    origin: Point,
    rotation: aequitas::systems::si::quantities::Angle,
}

impl Frame {
    fn place(&self, p: Point) -> Point {
        let (sin, cos) = super::pcb::rotation_components(self.rotation);
        let (x, y) = (p.x.0 as f64, p.y.0 as f64);
        let turned = [x * cos + y * sin, y * cos - x * sin].map(|v| Nm(v.round() as i64));
        Point::new(self.origin.x + turned[0], self.origin.y + turned[1])
    }
}

/// Points of `pts`, where an arc can stand in place of a point.
fn points(body: &str) -> Result<Vec<Point>> {
    let mut found = Vec::new();
    lists(body, |tag, mut inner| {
        match tag {
            "xy" => found.push(point(&mut inner)?),
            "arc" => {
                let ends = ends(inner)?;
                found.extend(curve::arc(ends[0], ends[1], ends[2]));
            }
            other => return Err(invalid(&format!("unknown part '{other}' of an outline"))),
        }
        Ok(())
    })?;
    Ok(found)
}

/// Start, middle and end of an arc.
fn ends(body: &str) -> Result<[Point; 3]> {
    let mut found = [None; 3];
    lists(body, |tag, mut inner| {
        if let Some(at) = ["start", "mid", "end"].iter().position(|name| *name == tag) {
            found[at] = Some(point(&mut inner)?);
        }
        Ok(())
    })?;
    match found {
        [Some(start), Some(middle), Some(end)] => Ok([start, middle, end]),
        _ => Err(invalid("an arc needs its start, middle and end")),
    }
}

fn drawing(kind: &str, body: &str, names: &mut Names) -> Result<Drawing> {
    let mut drawing = Drawing::default();
    let mut marks: BTreeMap<&str, Point> = BTreeMap::new();
    let mut listed = Vec::new();
    lists(body, |tag, mut inner| {
        match tag {
            "start" | "mid" | "end" | "center" => {
                marks.insert(tag, point(&mut inner)?);
            }
            "pts" => listed = points(inner)?,
            "radius" => drawing.radius = length(&mut inner)?,
            "stroke" => lists(inner, |tag, mut inner| {
                if tag == "width" {
                    drawing.width = length(&mut inner)?;
                }
                Ok(())
            })?,
            "width" => drawing.width = length(&mut inner)?,
            "fill" => drawing.filled = !matches!(next(&mut inner)?, Some("no" | "none")),
            "net" => drawing.net = Some(names.net(inner)?),
            _ => {}
        }
        Ok(())
    })?;
    let mark = |name: &str| {
        let found = marks.get(name).copied();
        found.ok_or_else(|| invalid(&format!("a drawn {kind} has no {name} point")))
    };
    drawing.points = match kind {
        "line" => vec![mark("start")?, mark("end")?],
        "arc" => vec![mark("start")?, mark("mid")?, mark("end")?],
        "circle" => vec![mark("center")?, mark("end")?],
        "rect" => {
            let (a, b) = (mark("start")?, mark("end")?);
            vec![a, Point::new(b.x, a.y), b, Point::new(a.x, b.y)]
        }
        _ => listed,
    };
    Ok(drawing)
}

/// Distance between two points in nanometres as `f64`, avoiding `i64` overflow.
fn reach(a: Point, b: Point) -> f64 {
    (b.x.0 as f64 - a.x.0 as f64).hypot(b.y.0 as f64 - a.y.0 as f64)
}

/// Sides of a rectangle with round corners.
fn rounded(corners: [Point; 4], radius: Nm) -> Vec<Point> {
    let short = (0..4)
        .map(|i| reach(corners[i], corners[(i + 1) % 4]))
        .fold(f64::INFINITY, f64::min);
    if !(short.is_finite() && short > 0.0) {
        let mut closed = corners.to_vec();
        closed.push(corners[0]);
        return closed;
    }
    let radius = (radius.0 as f64).min(0.5 * short);
    let mut sides = Vec::new();
    for (at, corner) in corners.iter().enumerate() {
        // Steps from the corner along its two sides.
        let steps = [corners[(at + 3) % 4], corners[(at + 1) % 4]].map(|other| {
            let share = radius / reach(*corner, other);
            [
                (other.x.0 as f64 - corner.x.0 as f64) * share,
                (other.y.0 as f64 - corner.y.0 as f64) * share,
            ]
        });
        let place = |[a, b]: [f64; 2]| {
            let [x, y] = [0, 1].map(|k| Nm((a * steps[0][k] + b * steps[1][k]).round() as i64));
            Point::new(corner.x + x, corner.y + y)
        };
        let middle = 1. - std::f64::consts::FRAC_1_SQRT_2;
        sides.extend(curve::arc(
            place([1., 0.]),
            place([middle; 2]),
            place([0., 1.]),
        ));
    }
    sides.push(sides[0]);
    sides.dedup();
    sides
}

/// Sides of a drawing as straight pieces.
fn sides(kind: &str, points: &[Point], radius: Nm) -> Result<Vec<Point>> {
    let mut closed = points.to_vec();
    Ok(match (kind, points) {
        ("arc", &[start, middle, end]) => curve::arc(start, middle, end),
        ("circle", &[centre, rim]) => curve::circle(centre, rim),
        ("curve", &[a, b, c, d]) => curve::bezier([a, b, c, d]),
        ("line", _) => closed,
        ("rect", &[a, b, c, d])
            if radius.0 > 0
                && reach(a, b) > 0.
                && reach(b, c) > 0.
                && reach(c, d) > 0.
                && reach(d, a) > 0. =>
        {
            rounded([a, b, c, d], radius)
        }
        ("rect" | "poly", &[first, _, _, ..]) => {
            closed.push(first);
            closed
        }
        _ => {
            return Err(invalid(&format!(
                "a drawn {kind} has the wrong number of points"
            )));
        }
    })
}

fn is_copper(layer: &str) -> bool {
    layer.ends_with(".Cu")
}

/// Kind of a drawing, for the name of its list.
fn drawn(tag: &str) -> Option<&str> {
    let kind = tag
        .strip_prefix("gr_")
        .or_else(|| tag.strip_prefix("fp_"))?;
    ["line", "arc", "circle", "rect", "poly", "curve"]
        .contains(&kind)
        .then_some(kind)
}

/// All distinct layers declared on an object via `(layer ...)` or `(layers ...)`.
fn layers_of(body: &str) -> Result<Vec<String>> {
    let mut found = Vec::new();
    lists(body, |tag, mut inner| {
        if tag == "layer" || tag == "layers" {
            while let Some(layer) = next(&mut inner)? {
                let layer = unquote(layer);
                if !found.contains(&layer) {
                    found.push(layer);
                }
            }
        }
        Ok(())
    })?;
    Ok(found)
}

/// All distinct layers on a KiCad 8+ `(table ...)`, including nested `(cells (table_cell ...))`
/// and `(border ...)`.
fn table_layers(body: &str) -> Result<Vec<String>> {
    let mut found = layers_of(body)?;
    lists(body, |tag, inner| {
        if tag == "cells" {
            lists(inner, |cell_tag, cell_body| {
                if cell_tag == "table_cell" {
                    for layer in layers_of(cell_body)? {
                        if !found.contains(&layer) {
                            found.push(layer);
                        }
                    }
                }
                Ok(())
            })?;
        } else if tag == "border" {
            for layer in layers_of(inner)? {
                if !found.contains(&layer) {
                    found.push(layer);
                }
            }
        }
        Ok(())
    })?;
    Ok(found)
}

/// Layer of an object that belongs on a single layer (preferring copper over mask).
fn layer_of(body: &str) -> Result<String> {
    let layers = layers_of(body)?;
    if let Some(copper) = layers.iter().find(|l| is_copper(l)) {
        return Ok(copper.clone());
    }
    Ok(layers.into_iter().next().unwrap_or_default())
}

/// Whether a text/property element is hidden (bare `hide` atom in KiCad 6/7, `(hide yes)` or
/// `(effects ... (hide yes))` in KiCad 8/9/10).
fn is_hidden(mut body: &str) -> Result<bool> {
    let mut hidden = false;
    while let Some(token) = next(&mut body)? {
        if token == "hide" {
            hidden = true;
        } else if token.starts_with('(') {
            let (tag, mut inner) = split(token)?;
            if tag == "hide" {
                hidden = next(&mut inner)? != Some("no");
            } else if tag == "effects" && is_hidden(inner)? {
                hidden = true;
            }
        }
    }
    Ok(hidden)
}

/// Whether a switch is on. One without a word is.
fn on(mut inner: &str) -> Result<bool> {
    Ok(!matches!(next(&mut inner)?, Some("no" | "false")))
}

/// Read what tells the layers with a ring.
#[derive(Default)]
struct Rings {
    remove: bool,
    keep_ends: bool,
    only_ends: bool,
}

impl Rings {
    fn read(&mut self, tag: &str, inner: &str) -> Result<()> {
        match tag {
            "remove_unused_layers" | "remove_unused_layer" => self.remove = on(inner)?,
            "keep_end_layers" => self.keep_ends = on(inner)?,
            "start_end_only" => self.only_ends = on(inner)?,
            _ => {}
        }
        Ok(())
    }

    fn kind(&self) -> KicadRings {
        match (self.only_ends, self.remove, self.keep_ends) {
            (true, ..) => KicadRings::Ends,
            (_, true, true) => KicadRings::ConnectedAndEnds,
            (_, true, false) => KicadRings::Connected,
            _ => KicadRings::All,
        }
    }
}

/// What makes the copper of a hole differ from layer to layer.
fn machined(tag: &str) -> Option<&'static str> {
    [
        ("padstack", "shapes of single layers"),
        ("backdrill", "backdrill"),
        ("tertiary_drill", "tertiary drill"),
        ("front_post_machining", "machined front"),
        ("back_post_machining", "machined back"),
    ]
    .iter()
    .find_map(|(known, what)| (*known == tag).then_some(*what))
}

fn pad(
    mut body: &str,
    frame: Frame,
    names: &mut Names,
) -> Result<(KicadPad, Option<&'static str>)> {
    let number = text(&mut body, "a pad number")?;
    let kind = match text(&mut body, "a pad type")?.as_str() {
        "smd" => KicadPadKind::Smd,
        "thru_hole" => KicadPadKind::Through,
        "np_thru_hole" => KicadPadKind::Hole,
        "connect" => KicadPadKind::Contact,
        other => return Err(invalid(&format!("unknown pad type '{other}'"))),
    };
    let shape = text(&mut body, "a pad shape")?;
    let mut pad = KicadPad {
        number,
        kind,
        shape: KicadPadShape::Other,
        pos: frame.origin,
        rotation: Default::default(),
        size: [Nm(0); 2],
        drill: None,
        offset: Point::default(),
        layers: Vec::new(),
        rings: KicadRings::All,
        net: 0,
    };
    let (mut ratio, mut delta, mut cut, mut omitted) = (0.25, [Nm(0); 2], false, None);
    let (mut place, mut rings) = (None, Rings::default());
    lists(body, |tag, mut inner| {
        rings.read(tag, inner)?;
        omitted = omitted.or(machined(tag));
        match tag {
            "at" => {
                let (at, rotation) = placement(inner)?;
                place = Some(frame.place(at));
                pad.rotation = rotation;
            }
            "size" => pad.size = [length(&mut inner)?, length(&mut inner)?],
            "rect_delta" => delta = [length(&mut inner)?, length(&mut inner)?],
            "roundrect_rratio" => ratio = real(&mut inner)?,
            "chamfer" => cut = next(&mut inner)?.is_some(),
            "drill" => {
                let mut sizes = Vec::new();
                while let Some(token) = next(&mut inner)? {
                    if let Some(offset) = token.strip_prefix("(offset") {
                        pad.offset = point(&mut offset.trim_end_matches(')'))?;
                    } else if token != "oval" {
                        sizes.push(length(&mut { token })?);
                    }
                }
                pad.drill = match sizes[..] {
                    [] => None,
                    [one] => Some([one; 2]),
                    [width, height] => Some([width, height]),
                    _ => return Err(invalid("a hole has two sizes")),
                };
            }
            "layers" => {
                while let Some(layer) = next(&mut inner)? {
                    pad.layers.push(unquote(layer));
                }
            }
            "net" => pad.net = names.net(inner)?,
            _ => {}
        }
        Ok(())
    })?;
    pad.rings = rings.kind();
    pad.pos = place.ok_or_else(|| invalid(&format!("pad '{}' has no position", pad.number)))?;
    for layer in pad.layers.iter().filter(|layer| is_copper(layer)) {
        if layer != "*.Cu" && layer != "F&B.Cu" {
            names.layer(layer)?;
        }
    }
    pad.shape = match shape.as_str() {
        "circle" => KicadPadShape::Circle,
        "rect" => KicadPadShape::Rect,
        "oval" => KicadPadShape::Oval,
        "trapezoid" => KicadPadShape::Trapezoid(delta[0], delta[1]),
        "roundrect" if !cut => KicadPadShape::RoundRect(ratio),
        "roundrect" => {
            omitted = omitted.or(Some("cut corners"));
            KicadPadShape::Other
        }
        "custom" => {
            omitted = omitted.or(Some("custom shape"));
            KicadPadShape::Other
        }
        other => return Err(invalid(&format!("unknown pad shape '{other}'"))),
    };
    Ok((pad, omitted))
}

fn track(body: &str, names: &mut Names) -> Result<(Nm, u16, u32)> {
    let (mut width, mut layer, mut net) = (None, None, 0);
    lists(body, |tag, mut inner| {
        match tag {
            "width" => width = Some(length(&mut inner)?),
            "layer" | "layers" => layer = Some(names.layer(&layer_of(body)?)?),
            "net" => net = names.net(inner)?,
            _ => {}
        }
        Ok(())
    })?;
    match (width, layer) {
        (Some(width), Some(layer)) => Ok((width, layer, net)),
        _ => Err(invalid("a track needs its width and layer")),
    }
}

impl KicadPcb {
    /// Parse a `.kicad_pcb` file from KiCad 6.0 (`20211014`) to KiCad 10.0 (`20260206`).
    ///
    /// Refuses a file with a layer or net that it does not declare. What has no place in a
    /// [`KicadPcb`] is not read. Where this is copper, [`omitted`](Self::omitted) lists it.
    pub fn parse(source: &str) -> Result<Self> {
        let mut tail = source.strip_prefix('\u{feff}').unwrap_or(source);
        let root = next(&mut tail)?.ok_or_else(|| invalid("empty .kicad_pcb"))?;
        if next(&mut tail)?.is_some() {
            return Err(invalid("trailing data in .kicad_pcb"));
        }
        let (tag, body) = split(root)?;
        if tag != "kicad_pcb" {
            return Err(invalid("expected kicad_pcb root"));
        }
        let mut pcb = Self {
            version: String::new(),
            major_version: 0,
            layers: Vec::new(),
            nets: Vec::new(),
            footprints: Vec::new(),
            segments: Vec::new(),
            arcs: Vec::new(),
            vias: Vec::new(),
            zones: Vec::new(),
            outline: Vec::new(),
            omitted: Vec::new(),
        };
        let mut names = Names::default();
        // Declarations first, wherever they stand.
        lists(body, |tag, mut inner| {
            match tag {
                "version" => pcb.version = text(&mut inner, "a version")?,
                "layers" => lists(inner, |ordinal, mut inner| {
                    let ordinal = ordinal.parse();
                    let layer = KicadLayer {
                        ordinal: ordinal.map_err(|_| invalid("invalid layer number"))?,
                        name: text(&mut inner, "a layer name")?,
                        kind: text(&mut inner, "a layer type")?,
                    };
                    let known = names.layers.insert(layer.name.clone(), layer.ordinal);
                    if known.is_some() || pcb.layers.iter().any(|l| l.ordinal == layer.ordinal) {
                        return Err(invalid(&format!(
                            "the layer '{}' is declared twice",
                            layer.name
                        )));
                    }
                    pcb.layers.push(layer);
                    Ok(())
                })?,
                "net" => {
                    let id = text(&mut inner, "a net number")?;
                    let id = id.parse().map_err(|_| invalid("invalid net number"))?;
                    names.declare(id, text(&mut inner, "a net name")?)?;
                }
                _ => {}
            }
            Ok(())
        })?;
        let date = pcb.version.parse::<u32>().unwrap_or(0);
        if pcb.version.len() != 8 || !(VERSIONS[0]..=VERSIONS[1]).contains(&date) {
            return Err(invalid(&format!(
                "board version '{}' is not supported, expected {} to {}",
                pcb.version, VERSIONS[0], VERSIONS[1]
            )));
        }
        names.bordered = date < BORDERLESS;
        pcb.major_version = if date < 20_221_018 {
            6
        } else if date < 20_240_108 {
            7
        } else if date < 20_241_229 {
            8
        } else if date <= 20_241_229 {
            9
        } else {
            10
        };
        lists(body, |tag, inner| pcb.object(tag, inner, &mut names))?;
        let nets = names.numbers.into_iter();
        pcb.nets = nets.map(|(id, name)| KicadNet { id, name }).collect();
        Ok(pcb)
    }

    fn object(&mut self, tag: &str, body: &str, names: &mut Names) -> Result<()> {
        match tag {
            "footprint" => {
                let footprint = self.footprint(body, names)?;
                self.footprints.push(footprint);
            }
            "segment" => {
                let (width, layer, net) = track(body, names)?;
                let line = drawing("line", body, names)?;
                self.segments.push(KicadSegment {
                    start: line.points[0],
                    end: line.points[1],
                    width,
                    layer,
                    net,
                });
            }
            "arc" => {
                let (width, layer, net) = track(body, names)?;
                let [start, mid, end] = ends(body)?;
                self.arcs.push(KicadArc {
                    start,
                    mid,
                    end,
                    width,
                    layer,
                    net,
                });
            }
            "via" => {
                let via = self.via(body, names)?;
                self.vias.push(via);
            }
            "zone" => {
                if let Some((zone, omitted)) = zone(body, names)? {
                    self.omitted
                        .extend(omitted.map(|what| format!("zone: {what}")));
                    self.zones.push(zone);
                }
            }
            "gr_text" | "gr_text_box" => {
                if !is_hidden(body)? {
                    for layer in layers_of(body)? {
                        if is_copper(&layer) {
                            self.omitted.push(format!("{tag} on {layer}"));
                        }
                    }
                }
            }
            "table" => {
                for layer in table_layers(body)? {
                    if is_copper(&layer) {
                        self.omitted.push(format!("{tag} on {layer}"));
                    }
                }
            }
            "barcode" | "dimension" | "image" | "target" => {
                for layer in layers_of(body)? {
                    if is_copper(&layer) {
                        self.omitted.push(format!("{tag} on {layer}"));
                    }
                }
            }
            _ => {
                if let Some(kind) = drawn(tag).filter(|_| tag.starts_with("gr_")) {
                    self.draw(kind, body, names, None)?;
                }
            }
        }
        Ok(())
    }

    /// Take a drawing on the edge or on copper. `owner` is the footprint around it.
    fn draw(
        &mut self,
        kind: &str,
        body: &str,
        names: &mut Names,
        owner: Option<(Frame, &str)>,
    ) -> Result<()> {
        let raw_layers = layers_of(body)?;
        let has_edge = raw_layers.iter().any(|l| l == "Edge.Cuts");
        let mut copper_layers = Vec::new();
        for layer in &raw_layers {
            match layer.as_str() {
                "*.Cu" => {
                    for name in names.layers.keys().filter(|n| is_copper(n)) {
                        if !copper_layers.contains(name) {
                            copper_layers.push(name.clone());
                        }
                    }
                }
                "F&B.Cu" => {
                    let mut matched = false;
                    for side in ["F.Cu", "B.Cu"] {
                        if names.layers.contains_key(side) {
                            matched = true;
                            let s = side.to_owned();
                            if !copper_layers.contains(&s) {
                                copper_layers.push(s);
                            }
                        }
                    }
                    if !matched && !copper_layers.iter().any(|l| l == "F.Cu") {
                        copper_layers.push("F.Cu".to_owned());
                    }
                }
                l if is_copper(l) && !copper_layers.contains(layer) => {
                    copper_layers.push(layer.clone());
                }
                _ => {}
            }
        }
        if !has_edge && copper_layers.is_empty() {
            return Ok(());
        }
        let mut drawing = drawing(kind, body, names)?;
        if let Some((frame, _)) = owner {
            for point in &mut drawing.points {
                *point = frame.place(*point);
            }
        }
        if has_edge {
            let sides = sides(kind, &drawing.points, drawing.radius)?;
            self.outline.extend(sides.windows(2).map(|p| (p[0], p[1])));
        }
        for layer in copper_layers {
            let ordinal = names.layer(&layer)?;
            match (kind, &drawing.points[..], owner) {
                ("line", &[start, end], None) => self.segments.push(KicadSegment {
                    start,
                    end,
                    width: drawing.width,
                    layer: ordinal,
                    net: drawing.net.unwrap_or(0),
                }),
                ("arc", &[start, mid, end], None) => self.arcs.push(KicadArc {
                    start,
                    mid,
                    end,
                    width: drawing.width,
                    layer: ordinal,
                    net: drawing.net.unwrap_or(0),
                }),
                (_, _, owner) => {
                    let place = owner.map_or(String::new(), |(_, name)| format!("{name}: "));
                    self.omitted.push(format!("{place}{kind} on {layer}"));
                }
            }
        }
        Ok(())
    }

    fn footprint(&mut self, mut body: &str, names: &mut Names) -> Result<KicadFootprint> {
        let mut footprint = KicadFootprint {
            lib_id: text(&mut body, "a footprint name")?,
            pos: Point::default(),
            rotation: Default::default(),
            layer: String::new(),
            reference: None,
            pads: Vec::new(),
        };
        let mut place = None;
        lists(body, |tag, mut inner| {
            match tag {
                "at" => place = Some(placement(inner)?),
                "layer" => footprint.layer = text(&mut inner, "a layer")?,
                "property" => {
                    let name = text(&mut inner, "a property")?;
                    if name == "Reference" {
                        footprint.reference = Some(text(&mut inner, "a reference")?);
                    }
                }
                "fp_text" => {
                    let kind = text(&mut inner, "a fp_text kind")?;
                    if kind == "reference" && footprint.reference.is_none() {
                        footprint.reference = Some(text(&mut inner, "a reference")?);
                    }
                }
                _ => {}
            }
            Ok(())
        })?;
        // KiCad leaves out the position of a footprint at the origin.
        let (origin, rotation) = place.unwrap_or_default();
        (footprint.pos, footprint.rotation) = (origin, rotation);
        let frame = Frame { origin, rotation };
        let name = footprint
            .reference
            .clone()
            .unwrap_or_else(|| footprint.lib_id.clone());
        lists(body, |tag, inner| {
            match tag {
                "pad" => {
                    let (pad, omitted) = pad(inner, frame, names)?;
                    if let Some(what) = omitted {
                        self.omitted
                            .push(format!("{name}: {what} of pad {}", pad.number));
                    }
                    footprint.pads.push(pad);
                }
                "zone" => {
                    if let Some((mut z, _)) = zone(inner, names)? {
                        if z.keepout.is_none() {
                            self.omitted.push(format!("{name}: zone"));
                        } else {
                            for p in &mut z.vertices {
                                *p = frame.place(*p);
                            }
                            for hole in &mut z.holes {
                                for p in hole {
                                    *p = frame.place(*p);
                                }
                            }
                            self.zones.push(z);
                        }
                    }
                }
                "fp_text" | "property" | "fp_text_box" => {
                    if !is_hidden(inner)? {
                        for layer in layers_of(inner)? {
                            if is_copper(&layer) {
                                self.omitted.push(format!("{name}: text on {layer}"));
                            }
                        }
                    }
                }
                "table" => {
                    for layer in table_layers(inner)? {
                        if is_copper(&layer) {
                            self.omitted.push(format!("{name}: table on {layer}"));
                        }
                    }
                }
                "barcode" | "dimension" => {
                    for layer in layers_of(inner)? {
                        if is_copper(&layer) {
                            self.omitted.push(format!("{name}: {tag} on {layer}"));
                        }
                    }
                }
                _ => {
                    if let Some(kind) = drawn(tag) {
                        self.draw(kind, inner, names, Some((frame, &name)))?;
                    }
                }
            }
            Ok(())
        })?;
        Ok(footprint)
    }

    fn via(&mut self, body: &str, names: &mut Names) -> Result<KicadVia> {
        let mut words = body;
        let mut kind = KicadViaKind::Through;
        while let Some(token) = next(&mut words)? {
            kind = match token {
                "blind" => KicadViaKind::Blind,
                "buried" => KicadViaKind::Buried,
                "micro" => KicadViaKind::Micro,
                _ => continue,
            };
        }
        let (mut pos, mut size, mut drill, mut span) = (None, None, Nm(0), Vec::new());
        let (mut net, mut rings) = (0, Rings::default());
        lists(body, |tag, mut inner| {
            rings.read(tag, inner)?;
            if let Some(what) = machined(tag) {
                self.omitted.push(format!("{what} of a via"));
            }
            match tag {
                "at" => pos = Some(point(&mut inner)?),
                "size" => size = Some(length(&mut inner)?),
                "drill" => drill = length(&mut inner)?,
                "layers" => {
                    while let Some(layer) = next(&mut inner)? {
                        span.push(names.layer(&unquote(layer))?);
                    }
                }
                "net" => net = names.net(inner)?,
                _ => {}
            }
            Ok(())
        })?;
        match (pos, size, &span[..]) {
            (Some(pos), Some(size), &[from, to]) => Ok(KicadVia {
                kind,
                pos,
                size,
                drill,
                from,
                to,
                rings: rings.kind(),
                net,
            }),
            _ => Err(invalid("a via needs its position, size and two layers")),
        }
    }
}

/// Read a zone, and tell what of its copper is not held. `None` for one on no copper layer.
fn zone(body: &str, names: &mut Names) -> Result<Option<(KicadZone, Option<&'static str>)>> {
    let mut zone = KicadZone {
        net: 0,
        layers: Vec::new(),
        vertices: Vec::new(),
        holes: Vec::new(),
        priority: 0,
        keepout: None,
        connection: KicadConnection::Thermal,
        clearance: None,
        min_thickness: None,
        thermal: None,
        fills: Vec::new(),
    };
    let mut outlines = Vec::new();
    let (mut unknown, mut omitted, mut placement) = (None, None, false);
    let mut bordered = names.bordered;
    lists(body, |tag, mut inner| {
        match tag {
            "net" => zone.net = names.net(inner)?,
            "layer" | "layers" => {
                while let Some(layer) = next(&mut inner)? {
                    match unquote(layer).as_str() {
                        "*.Cu" => {
                            let copper = names.layers.iter().filter(|(name, _)| is_copper(name));
                            zone.layers.extend(copper.map(|(_, ordinal)| *ordinal));
                        }
                        "F&B.Cu" => {
                            for side in ["F.Cu", "B.Cu"] {
                                match names.layer(side) {
                                    Ok(ordinal) => zone.layers.push(ordinal),
                                    Err(e) => unknown = Some(e),
                                }
                            }
                        }
                        layer if is_copper(layer) => match names.layer(layer) {
                            Ok(ordinal) => zone.layers.push(ordinal),
                            Err(e) => unknown = Some(e),
                        },
                        _ => {}
                    }
                }
            }
            "priority" => {
                let token = text(&mut inner, "a priority")?;
                zone.priority = token
                    .parse()
                    .map_err(|_| invalid("invalid zone priority"))?;
            }
            "keepout" => {
                let mut keepout = KicadKeepout::default();
                lists(inner, |tag, mut inner| {
                    let barred = next(&mut inner)? == Some("not_allowed");
                    match tag {
                        "tracks" => keepout.tracks = barred,
                        "vias" => keepout.vias = barred,
                        "pads" => keepout.pads = barred,
                        "copperpour" => keepout.zones = barred,
                        "footprints" => keepout.footprints = barred,
                        _ => {}
                    }
                    Ok(())
                })?;
                zone.keepout = Some(keepout);
            }
            "placement" => placement = true,
            "filled_areas_thickness" => bordered &= on(inner)?,
            "connect_pads" => {
                while let Some(token) = next(&mut inner)? {
                    zone.connection = match token {
                        "yes" => KicadConnection::Solid,
                        "no" => KicadConnection::None,
                        "thru_hole_only" => KicadConnection::ThermalAtHoles,
                        _ => {
                            let (tag, mut inner) = split(token)?;
                            if tag == "clearance" {
                                zone.clearance = Some(length(&mut inner)?);
                            }
                            continue;
                        }
                    };
                }
            }
            "min_thickness" => zone.min_thickness = Some(length(&mut inner)?),
            "fill" => {
                let (mut gap, mut bridge) = (None, None);
                lists(inner, |tag, mut inner| {
                    match tag {
                        "thermal_gap" => gap = Some(length(&mut inner)?),
                        "thermal_bridge_width" => bridge = Some(length(&mut inner)?),
                        "mode" => match next(&mut inner)? {
                            Some("hatch") => omitted = Some("hatched fill"),
                            Some("thieving") => omitted = Some("thieving fill"),
                            _ => {}
                        },
                        _ => {}
                    }
                    Ok(())
                })?;
                zone.thermal = gap.zip(bridge).map(|(gap, bridge)| [gap, bridge]);
            }
            "polygon" => lists(inner, |tag, inner| {
                if tag == "pts" {
                    outlines.push(points(inner)?);
                }
                Ok(())
            })?,
            "filled_polygon" => {
                let layer = layer_of(inner)?;
                lists(inner, |tag, inner| {
                    if tag == "pts" && is_copper(&layer) {
                        zone.fills.push((names.layer(&layer)?, points(inner)?));
                    }
                    Ok(())
                })?;
            }
            _ => {}
        }
        Ok(())
    })?;
    if bordered && !zone.fills.is_empty() {
        omitted = omitted.or(Some("border of the fill"));
    }
    if placement {
        // An area for the placement of parts is no copper.
        zone.keepout.get_or_insert_default();
    }
    if zone.keepout.is_some() {
        // An area without copper loses none.
        omitted = None;
    }
    // The keepout of a library footprint can name more layers than the board has.
    if let Some(error) = unknown.filter(|_| zone.keepout.is_none()) {
        return Err(error);
    }
    // KiCad drops a zone without an outline, too.
    let mut outlines = outlines.into_iter().filter(|outline| outline.len() >= 3);
    let Some(vertices) = outlines.next().filter(|_| !zone.layers.is_empty()) else {
        return Ok(None);
    };
    zone.vertices = vertices;
    zone.holes = outlines.collect();
    Ok(Some((zone, omitted)))
}
