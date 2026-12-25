//! Native Rust `.kicad_pcb` S-expression parser, writer, and `Board<S>` converter (KiCad 9 and 10).
use crate::board::{Board, LayerId, NetClassKind, NetId, Pad, Track, Via, Zone, ZoneFill};
use crate::geom::{Nm, Point};
use aequitas::systems::si::quantities::Length;
use std::collections::BTreeMap;
use std::io::{Error, ErrorKind, Result, Write};

fn invalid(msg: &str) -> Error {
    Error::new(ErrorKind::InvalidData, msg)
}

fn is_kicad_10_date(v: &str) -> bool {
    v.len() == 8 && v.starts_with("2026") && v.bytes().all(|b| b.is_ascii_digit()) && {
        let m: u32 = v[4..6].parse().unwrap_or(0);
        let d: u32 = v[6..8].parse().unwrap_or(0);
        (1..=12).contains(&m) && (1..=31).contains(&d)
    }
}

fn next<'a>(tail: &mut &'a str) -> Result<Option<&'a str>> {
    let source = tail.trim_start_matches(|c: char| c.is_ascii_whitespace());
    if source.is_empty() {
        *tail = source;
        return Ok(None);
    }
    let bytes = source.as_bytes();
    let mut i = 0;
    let mut depth = 0usize;
    loop {
        match bytes[i] {
            b'(' => {
                depth += 1;
                i += 1;
            }
            b')' => {
                depth = depth
                    .checked_sub(1)
                    .ok_or_else(|| invalid("unexpected closing parenthesis"))?;
                i += 1;
            }
            b'"' => {
                i += 1;
                loop {
                    match bytes.get(i) {
                        Some(b'\\') => i += 2,
                        Some(b'"') => {
                            i += 1;
                            break;
                        }
                        Some(_) => i += 1,
                        None => return Err(invalid("unterminated string")),
                    }
                }
            }
            b if b.is_ascii_whitespace() => i += 1,
            _ => {
                i += 1;
                while i < bytes.len()
                    && !bytes[i].is_ascii_whitespace()
                    && !b"()\"".contains(&bytes[i])
                {
                    i += 1;
                }
            }
        }
        if depth == 0 {
            break;
        }
        if i >= bytes.len() {
            return Err(invalid("unterminated expression"));
        }
    }
    *tail = &source[i..];
    Ok(Some(&source[..i]))
}

fn split(expr: &str) -> Result<(&str, &str)> {
    let mut inner = expr
        .strip_prefix('(')
        .and_then(|v| v.strip_suffix(')'))
        .ok_or_else(|| invalid("expected list"))?;
    let tag = next(&mut inner)?.ok_or_else(|| invalid("missing list tag"))?;
    Ok((tag, inner))
}

fn unquote(tok: &str) -> String {
    let inner = tok
        .strip_prefix('"')
        .and_then(|s| s.strip_suffix('"'))
        .unwrap_or(tok);
    inner.replace("\\\"", "\"").replace("\\\\", "\\")
}

fn parse_point(body: &str) -> Result<(Point, f64)> {
    let mut tail = body;
    let x = next(&mut tail)?
        .ok_or_else(|| invalid("missing x coordinate"))?
        .parse::<f64>()
        .map_err(|_| invalid("invalid x coordinate"))?;
    let y = next(&mut tail)?
        .ok_or_else(|| invalid("missing y coordinate"))?
        .parse::<f64>()
        .map_err(|_| invalid("invalid y coordinate"))?;
    let rot = next(&mut tail)?
        .and_then(|t| t.parse::<f64>().ok())
        .unwrap_or(0.);
    Ok((Point::new(Nm::from_mm(x), Nm::from_mm(y)), rot))
}

fn parse_nm(tok: &str) -> Result<Nm> {
    tok.parse::<f64>()
        .map(Nm::from_mm)
        .map_err(|_| invalid("invalid millimetre value"))
}

/// Layer entry in a `.kicad_pcb` stackup.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KicadLayer {
    /// KiCad numeric layer index.
    pub ordinal: u16,
    /// Layer name (e.g. `"F.Cu"`, `"B.Cu"`, `"Edge.Cuts"`).
    pub name: String,
    /// Layer type (e.g. `"signal"`, `"power"`, `"user"`).
    pub kind: String,
}

/// Net declaration in a `.kicad_pcb`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KicadNet {
    /// KiCad net number (`0` is unconnected).
    pub id: u32,
    /// Net name.
    pub name: String,
}

/// Footprint pad entry in board coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KicadPad {
    /// Pad number.
    pub number: String,
    /// Pad position in integer nanometres.
    pub pos: Point,
    /// Copper layer names touched by this pad.
    pub layers: Vec<String>,
    /// Assigned KiCad net id (`0` if unconnected).
    pub net: u32,
}

/// Placed footprint on a `.kicad_pcb`.
#[derive(Debug, Clone, PartialEq)]
pub struct KicadFootprint {
    /// Footprint library id.
    pub lib_id: String,
    /// Placement origin in integer nanometres.
    pub pos: Point,
    /// Rotation in degrees.
    pub rotation_deg: f64,
    /// Footprint layer (`"F.Cu"` or `"B.Cu"`).
    pub layer: String,
    /// Reference designator, if present.
    pub reference: Option<String>,
    /// Pads in board coordinates.
    pub pads: Vec<KicadPad>,
}

/// Routed copper track segment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KicadSegment {
    /// Start point in integer nanometres.
    pub start: Point,
    /// End point in integer nanometres.
    pub end: Point,
    /// Trace width.
    pub width: Nm,
    /// Copper layer ordinal (matches [`KicadLayer::ordinal`]).
    pub layer: u16,
    /// KiCad net id.
    pub net: u32,
}

/// Routed via.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KicadVia {
    /// Via centre.
    pub pos: Point,
    /// Outer copper diameter.
    pub size: Nm,
    /// Drill diameter.
    pub drill: Nm,
    /// Starting copper layer ordinal.
    pub from: u16,
    /// Ending copper layer ordinal.
    pub to: u16,
    /// KiCad net id.
    pub net: u32,
}

/// Copper pour zone polygon.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KicadZone {
    /// KiCad net id.
    pub net: u32,
    /// Copper layer ordinal.
    pub layer: u16,
    /// Outline vertices in integer nanometres.
    pub vertices: Vec<Point>,
}

/// Parsed native representation of a KiCad 9 or 10 `.kicad_pcb` board.
#[derive(Debug, Clone, PartialEq)]
pub struct KicadPcb {
    /// Schema version string (e.g. `"20241229"` or `"20260201"`).
    pub version: String,
    /// Major KiCad format version (`9` or `10`).
    pub major_version: u8,
    /// Declared board layers.
    pub layers: Vec<KicadLayer>,
    /// Declared nets.
    pub nets: Vec<KicadNet>,
    /// Placed footprints.
    pub footprints: Vec<KicadFootprint>,
    /// Routed copper track segments.
    pub segments: Vec<KicadSegment>,
    /// Routed vias.
    pub vias: Vec<KicadVia>,
    /// Copper zones.
    pub zones: Vec<KicadZone>,
    /// `Edge.Cuts` outline vertices `(start, end)` segments.
    pub outline: Vec<(Point, Point)>,
}

impl KicadPcb {
    /// Parse a KiCad 9 (`20241229`) or KiCad 10 (`2026YYYYMMDD`) `.kicad_pcb` S-expression.
    pub fn parse(source: &str) -> Result<Self> {
        let mut tail = source;
        let root = next(&mut tail)?.ok_or_else(|| invalid("empty .kicad_pcb"))?;
        if next(&mut tail)?.is_some() {
            return Err(invalid("trailing data in .kicad_pcb"));
        }
        let (tag, body) = split(root)?;
        if tag != "kicad_pcb" {
            return Err(invalid("expected kicad_pcb root"));
        }
        let mut version = String::new();
        let mut layers = Vec::new();
        let mut layer_by_name: BTreeMap<String, u16> = BTreeMap::new();
        let mut nets = Vec::new();
        let mut footprints = Vec::new();
        let mut segments = Vec::new();
        let mut vias = Vec::new();
        let mut zones = Vec::new();
        let mut outline = Vec::new();

        let mut cur = body;
        while let Some(node) = next(&mut cur)? {
            if !node.starts_with('(') {
                continue;
            }
            let (ntag, mut nbody) = split(node)?;
            match ntag {
                "version" => {
                    if let Some(tok) = next(&mut nbody)? {
                        version = tok.to_owned();
                    }
                }
                "layers" => {
                    let mut lt = nbody;
                    while let Some(entry) = next(&mut lt)? {
                        if !entry.starts_with('(') {
                            continue;
                        }
                        let (ord_s, mut ebody) = split(entry)?;
                        if let Ok(ordinal) = ord_s.parse::<u16>() {
                            let name = next(&mut ebody)?.map(unquote).unwrap_or_default();
                            let kind = next(&mut ebody)?.map(unquote).unwrap_or_default();
                            layer_by_name.insert(name.clone(), ordinal);
                            layers.push(KicadLayer {
                                ordinal,
                                name,
                                kind,
                            });
                        }
                    }
                }
                "net" => {
                    let id = next(&mut nbody)?
                        .ok_or_else(|| invalid("missing net id"))?
                        .parse::<u32>()
                        .map_err(|_| invalid("invalid net id"))?;
                    let name = next(&mut nbody)?.map(unquote).unwrap_or_default();
                    nets.push(KicadNet { id, name });
                }
                "footprint" => {
                    let lib_id = next(&mut nbody)?.map(unquote).unwrap_or_default();
                    let mut pos = Point::new(Nm(0), Nm(0));
                    let mut rotation_deg = 0.;
                    let mut layer = "F.Cu".to_owned();
                    let mut reference = None;
                    let mut pads = Vec::new();
                    let mut ft = nbody;
                    while let Some(child) = next(&mut ft)? {
                        if !child.starts_with('(') {
                            continue;
                        }
                        let (ctag, mut cbody) = split(child)?;
                        match ctag {
                            "at" => {
                                let (p, r) = parse_point(cbody)?;
                                pos = p;
                                rotation_deg = r;
                            }
                            "layer" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    layer = unquote(tok);
                                }
                            }
                            "property" => {
                                if let (Some(k), Some(v)) = (next(&mut cbody)?, next(&mut cbody)?)
                                    && unquote(k) == "Reference"
                                {
                                    reference = Some(unquote(v));
                                }
                            }
                            "pad" => {
                                let number = next(&mut cbody)?.map(unquote).unwrap_or_default();
                                let _shape_kind = next(&mut cbody)?;
                                let _shape = next(&mut cbody)?;
                                let mut p_local = Point::new(Nm(0), Nm(0));
                                let mut p_layers = Vec::new();
                                let mut p_net = 0u32;
                                let mut pt = cbody;
                                while let Some(pc) = next(&mut pt)? {
                                    if !pc.starts_with('(') {
                                        continue;
                                    }
                                    let (ptag, mut pbody) = split(pc)?;
                                    match ptag {
                                        "at" => {
                                            p_local = parse_point(pbody)?.0;
                                        }
                                        "layers" => {
                                            while let Some(l) = next(&mut pbody)? {
                                                p_layers.push(unquote(l));
                                            }
                                        }
                                        "net" => {
                                            if let Some(nid) = next(&mut pbody)? {
                                                p_net = nid.parse().unwrap_or(0);
                                            }
                                        }
                                        _ => {}
                                    }
                                }
                                let (s, c) = rotation_deg.to_radians().sin_cos();
                                let lx = p_local.x.to_mm();
                                let ly = p_local.y.to_mm();
                                let wx = pos.x.to_mm() + lx * c + ly * s;
                                let wy = pos.y.to_mm() - lx * s + ly * c;
                                pads.push(KicadPad {
                                    number,
                                    pos: Point::new(Nm::from_mm(wx), Nm::from_mm(wy)),
                                    layers: p_layers,
                                    net: p_net,
                                });
                            }
                            _ => {}
                        }
                    }
                    footprints.push(KicadFootprint {
                        lib_id,
                        pos,
                        rotation_deg,
                        layer,
                        reference,
                        pads,
                    });
                }
                "segment" => {
                    let (mut start, mut end) = (Point::new(Nm(0), Nm(0)), Point::new(Nm(0), Nm(0)));
                    let mut width = Nm(0);
                    let mut layer_name = String::new();
                    let mut net = 0u32;
                    let mut st = nbody;
                    while let Some(child) = next(&mut st)? {
                        if !child.starts_with('(') {
                            continue;
                        }
                        let (ctag, mut cbody) = split(child)?;
                        match ctag {
                            "start" => start = parse_point(cbody)?.0,
                            "end" => end = parse_point(cbody)?.0,
                            "width" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    width = parse_nm(tok)?;
                                }
                            }
                            "layer" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    layer_name = unquote(tok);
                                }
                            }
                            "net" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    net = tok.parse().unwrap_or(0);
                                }
                            }
                            _ => {}
                        }
                    }
                    let layer = layer_by_name.get(&layer_name).copied().unwrap_or(0);
                    segments.push(KicadSegment {
                        start,
                        end,
                        width,
                        layer,
                        net,
                    });
                }
                "via" => {
                    let mut pos = Point::new(Nm(0), Nm(0));
                    let (mut size, mut drill) = (Nm(0), Nm(0));
                    let (mut from, mut to) = (0u16, 31u16);
                    let mut net = 0u32;
                    let mut vt = nbody;
                    while let Some(child) = next(&mut vt)? {
                        if !child.starts_with('(') {
                            continue;
                        }
                        let (ctag, mut cbody) = split(child)?;
                        match ctag {
                            "at" => pos = parse_point(cbody)?.0,
                            "size" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    size = parse_nm(tok)?;
                                }
                            }
                            "drill" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    drill = parse_nm(tok)?;
                                }
                            }
                            "layers" => {
                                if let Some(l1) = next(&mut cbody)? {
                                    from = layer_by_name.get(&unquote(l1)).copied().unwrap_or(0);
                                }
                                if let Some(l2) = next(&mut cbody)? {
                                    to = layer_by_name.get(&unquote(l2)).copied().unwrap_or(31);
                                }
                            }
                            "net" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    net = tok.parse().unwrap_or(0);
                                }
                            }
                            _ => {}
                        }
                    }
                    vias.push(KicadVia {
                        pos,
                        size,
                        drill,
                        from,
                        to,
                        net,
                    });
                }
                "zone" => {
                    let mut net = 0u32;
                    let mut layer_name = String::new();
                    let mut vertices = Vec::new();
                    let mut zt = nbody;
                    while let Some(child) = next(&mut zt)? {
                        if !child.starts_with('(') {
                            continue;
                        }
                        let (ctag, mut cbody) = split(child)?;
                        match ctag {
                            "net" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    net = tok.parse().unwrap_or(0);
                                }
                            }
                            "layer" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    layer_name = unquote(tok);
                                }
                            }
                            "polygon" => {
                                let mut pt_body = cbody;
                                while let Some(pc) = next(&mut pt_body)? {
                                    if !pc.starts_with('(') {
                                        continue;
                                    }
                                    let (ptag, mut pts) = split(pc)?;
                                    if ptag == "pts" {
                                        while let Some(xy) = next(&mut pts)? {
                                            if !xy.starts_with('(') {
                                                continue;
                                            }
                                            let (xtag, xbody) = split(xy)?;
                                            if xtag == "xy" {
                                                vertices.push(parse_point(xbody)?.0);
                                            }
                                        }
                                    }
                                }
                            }
                            _ => {}
                        }
                    }
                    let layer = layer_by_name.get(&layer_name).copied().unwrap_or(0);
                    zones.push(KicadZone {
                        net,
                        layer,
                        vertices,
                    });
                }
                "gr_line" => {
                    let (mut start, mut end) = (Point::new(Nm(0), Nm(0)), Point::new(Nm(0), Nm(0)));
                    let mut layer_name = String::new();
                    let mut gt = nbody;
                    while let Some(child) = next(&mut gt)? {
                        if !child.starts_with('(') {
                            continue;
                        }
                        let (ctag, mut cbody) = split(child)?;
                        match ctag {
                            "start" => start = parse_point(cbody)?.0,
                            "end" => end = parse_point(cbody)?.0,
                            "layer" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    layer_name = unquote(tok);
                                }
                            }
                            _ => {}
                        }
                    }
                    if layer_name == "Edge.Cuts" {
                        outline.push((start, end));
                    }
                }
                _ => {}
            }
        }

        let major_version = if version == "20241229" {
            9
        } else if is_kicad_10_date(&version) {
            10
        } else {
            return Err(invalid("unsupported .kicad_pcb version"));
        };

        Ok(Self {
            version,
            major_version,
            layers,
            nets,
            footprints,
            segments,
            vias,
            zones,
            outline,
        })
    }

    /// Copper layer count (layers classified as `"signal"`, `"power"`, or `"mixed"`).
    #[must_use]
    pub fn copper_layer_count(&self) -> usize {
        self.layers
            .iter()
            .filter(|l| matches!(l.kind.as_str(), "signal" | "power" | "mixed"))
            .count()
    }

    /// Bounding width and height of the `Edge.Cuts` outline as Aequitas [`Length`] values.
    #[must_use]
    pub fn outline_size(&self) -> Option<(Length, Length)> {
        let mut iter = self.outline.iter().flat_map(|&(a, b)| [a, b]);
        let first = iter.next()?;
        let (mut min_x, mut max_x) = (first.x.0, first.x.0);
        let (mut min_y, mut max_y) = (first.y.0, first.y.0);
        for p in iter {
            min_x = min_x.min(p.x.0);
            max_x = max_x.max(p.x.0);
            min_y = min_y.min(p.y.0);
            max_y = max_y.max(p.y.0);
        }
        Some((Nm(max_x - min_x).length(), Nm(max_y - min_y).length()))
    }

    /// Convert this parsed board into an [`electra_board::board::Board`](Board) ready for native DRC.
    #[must_use]
    pub fn to_board<S>(&self, spec: S) -> Board<S> {
        let mut board = Board::new(spec);
        let mut copper_layers: Vec<&KicadLayer> = self
            .layers
            .iter()
            .filter(|l| matches!(l.kind.as_str(), "signal" | "power" | "mixed"))
            .collect();
        copper_layers.sort_by_key(|l| l.ordinal);
        let mut ord_to_idx: BTreeMap<u16, LayerId> = BTreeMap::new();
        let mut name_to_idx: BTreeMap<&str, LayerId> = BTreeMap::new();
        for (idx, l) in copper_layers.iter().enumerate() {
            let lid = LayerId(idx as u16);
            ord_to_idx.insert(l.ordinal, lid);
            name_to_idx.insert(l.name.as_str(), lid);
        }
        let nlayers = copper_layers.len().max(2) as u16;

        let mut net_map: BTreeMap<u32, NetId> = BTreeMap::new();
        for kn in &self.nets {
            if kn.id == 0 {
                continue;
            }
            let upper = kn.name.to_ascii_uppercase();
            let class = if upper.contains("GND") || upper == "0" || upper.contains("VSS") {
                NetClassKind::Ground
            } else if upper.contains("VCC") || upper.contains("VDD") || upper.contains("3V3") {
                NetClassKind::Power
            } else {
                NetClassKind::Signal
            };
            net_map.insert(kn.id, board.add_net(kn.name.clone(), class));
        }

        for fp in &self.footprints {
            for kp in &fp.pads {
                let mut layers = Vec::new();
                for ln in &kp.layers {
                    if ln == "*.Cu" {
                        for i in 0..nlayers {
                            layers.push(LayerId(i));
                        }
                    } else if let Some(&lid) = name_to_idx.get(ln.as_str()) {
                        layers.push(lid);
                    }
                }
                if layers.is_empty() {
                    layers.push(LayerId(0));
                }
                board.add_pad(Pad {
                    pos: kp.pos,
                    layers,
                    net: net_map.get(&kp.net).copied(),
                });
            }
        }

        for seg in &self.segments {
            if let Some(&net) = net_map.get(&seg.net) {
                let layer = ord_to_idx.get(&seg.layer).copied().unwrap_or(LayerId(0));
                board.tracks.push(Track {
                    start: seg.start,
                    end: seg.end,
                    width: seg.width,
                    layer,
                    net,
                });
            }
        }

        for via in &self.vias {
            if let Some(&net) = net_map.get(&via.net) {
                let from = ord_to_idx.get(&via.from).copied().unwrap_or(LayerId(0));
                let to = ord_to_idx
                    .get(&via.to)
                    .copied()
                    .unwrap_or(LayerId(nlayers - 1));
                let kind = Via::classify(from, to, nlayers as usize);
                board.vias.push(Via {
                    pos: via.pos,
                    drill: via.drill,
                    diameter: via.size,
                    net,
                    from,
                    to,
                    kind,
                    filled: false,
                });
            }
        }

        for zone in &self.zones {
            if let Some(&net) = net_map.get(&zone.net) {
                let layer = ord_to_idx.get(&zone.layer).copied().unwrap_or(LayerId(0));
                board.zones.push(Zone {
                    layer,
                    net,
                    polygon: zone.vertices.clone(),
                    fill: ZoneFill::ThermalRelief,
                });
            }
        }

        board
    }

    /// Serialize this board as a valid KiCad S-expression `.kicad_pcb` document.
    pub fn write(&self, out: &mut impl Write) -> Result<()> {
        let layer_name = |ord: u16| -> &str {
            self.layers
                .iter()
                .find(|l| l.ordinal == ord)
                .map_or("F.Cu", |l| l.name.as_str())
        };
        writeln!(
            out,
            "(kicad_pcb (version {}) (generator \"electra\")",
            self.version
        )?;
        writeln!(out, "  (layers")?;
        for l in &self.layers {
            writeln!(out, "    ({} \"{}\" {})", l.ordinal, l.name, l.kind)?;
        }
        writeln!(out, "  )")?;
        for n in &self.nets {
            writeln!(out, "  (net {} \"{}\")", n.id, n.name)?;
        }
        for fp in &self.footprints {
            writeln!(
                out,
                "  (footprint \"{}\" (layer \"{}\")",
                fp.lib_id, fp.layer
            )?;
            writeln!(
                out,
                "    (at {} {} {})",
                fp.pos.x.to_mm(),
                fp.pos.y.to_mm(),
                fp.rotation_deg
            )?;
            if let Some(ref r) = fp.reference {
                writeln!(out, "    (property \"Reference\" \"{r}\")")?;
            }
            let (s, c) = fp.rotation_deg.to_radians().sin_cos();
            for pad in &fp.pads {
                let dx = pad.pos.x.to_mm() - fp.pos.x.to_mm();
                let dy = pad.pos.y.to_mm() - fp.pos.y.to_mm();
                let lx = dx * c - dy * s;
                let ly = dx * s + dy * c;
                let ls: Vec<String> = pad.layers.iter().map(|s| format!("\"{s}\"")).collect();
                writeln!(
                    out,
                    "    (pad \"{}\" smd rect (at {lx} {ly}) (layers {}) (net {} \"\"))",
                    pad.number,
                    ls.join(" "),
                    pad.net
                )?;
            }
            writeln!(out, "  )")?;
        }
        for seg in &self.segments {
            writeln!(
                out,
                "  (segment (start {} {}) (end {} {}) (width {}) (layer \"{}\") (net {}))",
                seg.start.x.to_mm(),
                seg.start.y.to_mm(),
                seg.end.x.to_mm(),
                seg.end.y.to_mm(),
                seg.width.to_mm(),
                layer_name(seg.layer),
                seg.net
            )?;
        }
        for via in &self.vias {
            writeln!(
                out,
                "  (via (at {} {}) (size {}) (drill {}) (layers \"{}\" \"{}\") (net {}))",
                via.pos.x.to_mm(),
                via.pos.y.to_mm(),
                via.size.to_mm(),
                via.drill.to_mm(),
                layer_name(via.from),
                layer_name(via.to),
                via.net
            )?;
        }
        for zone in &self.zones {
            writeln!(
                out,
                "  (zone (net {}) (layer \"{}\") (polygon (pts",
                zone.net,
                layer_name(zone.layer)
            )?;
            for v in &zone.vertices {
                writeln!(out, "    (xy {} {})", v.x.to_mm(), v.y.to_mm())?;
            }
            writeln!(out, "  )))")?;
        }
        for &(a, b) in &self.outline {
            writeln!(
                out,
                "  (gr_line (start {} {}) (end {} {}) (layer \"Edge.Cuts\"))",
                a.x.to_mm(),
                a.y.to_mm(),
                b.x.to_mm(),
                b.y.to_mm()
            )?;
        }
        writeln!(out, ")")
    }
}
