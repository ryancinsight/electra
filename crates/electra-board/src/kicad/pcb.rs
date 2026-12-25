//! KiCad 9 and 10 boards and their conversion to a [`Board`].
use super::{curve, sexpr::invalid};
use crate::board::{Board, LayerId, NetClassKind, NetId, Pad, Track, Via, Zone, ZoneFill};
use crate::geom::{Nm, Point};
use aequitas::systems::si::quantities::Length;
use std::collections::BTreeMap;
use std::io::Result;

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

/// How a pad connects.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KicadPadKind {
    /// Copper of a surface-mounted part.
    Smd,
    /// Copper around a plated hole.
    Through,
    /// Hole without plating, which has no net.
    Hole,
    /// Contact of an edge connector.
    Contact,
}

/// Outline of the copper of a pad.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum KicadPadShape {
    /// Circle with the width of the pad as its diameter.
    Circle,
    /// Rectangle.
    Rect,
    /// Rectangle with half circles at its short ends.
    Oval,
    /// Rectangle whose sides are shorter at one end by these differences.
    Trapezoid(Nm, Nm),
    /// Rectangle with rounded corners. The radius is this share of the short side.
    RoundRect(f64),
    /// Rounded rectangle with some corners cut off, or a shape of several drawings. Only the
    /// size of its main part is known here.
    Other,
}

/// Layers on which a plated hole has a ring of copper.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum KicadRings {
    /// Every layer of the hole.
    #[default]
    All,
    /// Layers where copper connects.
    Connected,
    /// Layers where copper connects, and the two ends.
    ConnectedAndEnds,
    /// The two ends.
    Ends,
}

/// Footprint pad entry in board coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct KicadPad {
    /// Pad number.
    pub number: String,
    /// How the pad connects.
    pub kind: KicadPadKind,
    /// Outline of the copper.
    pub shape: KicadPadShape,
    /// Pad position in integer nanometres.
    pub pos: Point,
    /// Angle of the pad on the board in degrees.
    pub rotation_deg: f64,
    /// Width and height before the rotation.
    pub size: [Nm; 2],
    /// Width and height of the hole.
    pub drill: Option<[Nm; 2]>,
    /// Centre of the copper from the position of the pad, before the rotation.
    pub offset: Point,
    /// Layer names of this pad as the file states them, such as `*.Cu`.
    pub layers: Vec<String>,
    /// Which of the layers have a ring around a plated hole.
    pub rings: KicadRings,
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

/// Routed copper arc.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KicadArc {
    /// Start point in integer nanometres.
    pub start: Point,
    /// A point of the arc between its ends.
    pub mid: Point,
    /// End point in integer nanometres.
    pub end: Point,
    /// Trace width.
    pub width: Nm,
    /// Copper layer ordinal.
    pub layer: u16,
    /// KiCad net id.
    pub net: u32,
}

/// Construction of a via as its file states it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KicadViaKind {
    /// From one outer layer to the other.
    Through,
    /// Blind, or buried in a file of KiCad 9.
    Blind,
    /// Buried.
    Buried,
    /// Drilled by laser.
    Micro,
}

/// Routed via.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KicadVia {
    /// Construction.
    pub kind: KicadViaKind,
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
    /// Which layers from the one to the other have a ring.
    pub rings: KicadRings,
    /// KiCad net id.
    pub net: u32,
}

/// Objects that an area keeps out.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct KicadKeepout {
    /// Tracks.
    pub tracks: bool,
    /// Vias.
    pub vias: bool,
    /// Pads.
    pub pads: bool,
    /// Copper zones.
    pub zones: bool,
    /// Footprints.
    pub footprints: bool,
}

/// How a zone connects to the pads of its net.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum KicadConnection {
    /// Spokes over a gap.
    #[default]
    Thermal,
    /// Spokes to pads with a hole, and full contact to other pads.
    ThermalAtHoles,
    /// Full contact.
    Solid,
    /// No contact.
    None,
}

/// Copper pour zone, or an area that keeps objects out.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KicadZone {
    /// KiCad net id.
    pub net: u32,
    /// Copper layer ordinals.
    pub layers: Vec<u16>,
    /// Outline vertices in integer nanometres.
    pub vertices: Vec<Point>,
    /// Outlines of areas that the zone leaves out.
    pub holes: Vec<Vec<Point>>,
    /// A zone fills before those of lower priority.
    pub priority: u32,
    /// What an area without copper of its own keeps out. `None` for a copper zone.
    pub keepout: Option<KicadKeepout>,
    /// How the zone connects to pads.
    pub connection: KicadConnection,
    /// Distance to other nets, if the file states it.
    pub clearance: Option<Nm>,
    /// Smallest width of the fill, if the file states it.
    pub min_thickness: Option<Nm>,
    /// Gap and width of the spokes, if the file states them.
    pub thermal: Option<[Nm; 2]>,
    /// Copper that KiCad filled, with its layer.
    pub fills: Vec<(u16, Vec<Point>)>,
}

/// Parsed native representation of a KiCad 9 or 10 `.kicad_pcb` board.
#[derive(Debug, Clone, PartialEq)]
pub struct KicadPcb {
    /// Schema version string (e.g. `"20241229"` or `"20260206"`).
    pub version: String,
    /// Major KiCad format version (`9` or `10`).
    pub major_version: u8,
    /// Declared board layers.
    pub layers: Vec<KicadLayer>,
    /// Nets. KiCad 10 names them only where they are used, so they have numbers from here.
    pub nets: Vec<KicadNet>,
    /// Placed footprints.
    pub footprints: Vec<KicadFootprint>,
    /// Routed copper track segments, and lines that are drawn on copper.
    pub segments: Vec<KicadSegment>,
    /// Routed copper arcs, and arcs that are drawn on copper.
    pub arcs: Vec<KicadArc>,
    /// Routed vias.
    pub vias: Vec<KicadVia>,
    /// Copper zones and keepout areas.
    pub zones: Vec<KicadZone>,
    /// `Edge.Cuts` outline as segments `(start, end)`, of the board and of its footprints. The
    /// pieces of a curve are within 1 µm of it.
    pub outline: Vec<(Point, Point)>,
    /// Copper of the file that has no place here, such as text on a copper layer. A check of the
    /// board does not see it.
    pub omitted: Vec<String>,
}

/// Place of a copper layer in the stack, from its name.
fn depth(name: &str) -> Option<u32> {
    match name.strip_suffix(".Cu")? {
        "F" => Some(0),
        "B" => Some(u32::MAX),
        inner => inner.strip_prefix("In")?.parse().ok().filter(|n| *n > 0),
    }
}

impl KicadPcb {
    /// Copper layers from the front to the back.
    fn copper(&self) -> Vec<&KicadLayer> {
        let mut copper: Vec<_> = self
            .layers
            .iter()
            .filter(|l| depth(&l.name).is_some())
            .collect();
        // The numbers of the layers do not follow the stack: the back is 2, and inner ones are
        // 4, 6 and so on.
        copper.sort_by_key(|layer| depth(&layer.name));
        copper
    }

    /// Number of copper layers.
    #[must_use]
    pub fn copper_layer_count(&self) -> usize {
        self.copper().len()
    }

    /// Bounding width and height of the `Edge.Cuts` outline as Aequitas [`Length`] values.
    #[must_use]
    pub fn outline_size(&self) -> Option<(Length, Length)> {
        let points = || self.outline.iter().flat_map(|&(a, b)| [a, b]);
        let span = |axis: fn(Point) -> i64| {
            let low = points().map(axis).min()?;
            Some(Nm(points().map(axis).max()? - low).length())
        };
        Some((span(|p| p.x.0)?, span(|p| p.y.0)?))
    }

    /// Convert this parsed board into a [`Board`] ready for native DRC.
    ///
    /// Arcs become segments within 1 µm. Holes without copper, pads without a copper layer and
    /// keepout areas have no place in a [`Board`] and are left out, and so is what
    /// [`omitted`](Self::omitted) lists. Copper without a net gets one of its own, with an empty
    /// name, so that a check finds where it touches other nets. Pads and vias have copper on all
    /// layers of their hole, also where KiCad removes a [ring](KicadRings). Zones with
    /// [`KicadConnection::Solid`] are solid, and others have thermal relief.
    ///
    /// Fails for a zone with cutouts, and for a layer or net that is not declared.
    pub fn to_board<S>(&self, spec: S) -> Result<Board<S>> {
        let mut board = Board::new(spec);
        let copper = self.copper();
        let count = u16::try_from(copper.len()).map_err(|_| invalid("too many copper layers"))?;
        let mut by_ordinal: BTreeMap<u16, LayerId> = BTreeMap::new();
        let mut by_name: BTreeMap<&str, LayerId> = BTreeMap::new();
        for (layer, id) in copper.iter().zip((0..count).map(LayerId)) {
            by_ordinal.insert(layer.ordinal, id);
            by_name.insert(&layer.name, id);
        }
        let layer = |ordinal: u16| {
            let found = by_ordinal.get(&ordinal).copied();
            found.ok_or_else(|| invalid(&format!("copper on the undeclared layer {ordinal}")))
        };

        let mut nets: BTreeMap<u32, NetId> = BTreeMap::new();
        for net in self.nets.iter().filter(|net| net.id != 0) {
            let upper = net.name.to_ascii_uppercase();
            let class = if upper.contains("GND") || upper == "0" || upper.contains("VSS") {
                NetClassKind::Ground
            } else if upper.contains("VCC") || upper.contains("VDD") || upper.contains("3V3") {
                NetClassKind::Power
            } else {
                NetClassKind::Signal
            };
            nets.insert(net.id, board.add_net(net.name.clone(), class));
        }
        let loose = self.segments.iter().any(|s| s.net == 0)
            || self.arcs.iter().any(|a| a.net == 0)
            || self.vias.iter().any(|v| v.net == 0)
            || self.zones.iter().any(|z| z.net == 0 && z.keepout.is_none());
        if loose {
            nets.insert(0, board.add_net(String::new(), NetClassKind::Signal));
        }
        let net = |id: u32| {
            let found = nets.get(&id).copied();
            found.ok_or_else(|| invalid(&format!("copper on the undeclared net {id}")))
        };

        for pad in self.footprints.iter().flat_map(|f| &f.pads) {
            let drill = pad.drill.unwrap_or_default();
            let bare = (0..2).all(|k| pad.size[k] <= drill[k]);
            if pad.kind == KicadPadKind::Hole && bare {
                continue;
            }
            let mut layers = Vec::new();
            for name in &pad.layers {
                match name.as_str() {
                    "*.Cu" => layers.extend((0..count).map(LayerId)),
                    "F&B.Cu" => layers.extend([LayerId(0), LayerId(count.saturating_sub(1))]),
                    name => layers.extend(by_name.get(name)),
                }
            }
            layers.sort_unstable();
            layers.dedup();
            if layers.is_empty() {
                continue;
            }
            board.add_pad(Pad {
                pos: pad.pos,
                layers,
                net: (pad.net != 0).then(|| net(pad.net)).transpose()?,
            });
        }

        for segment in &self.segments {
            board.tracks.push(Track {
                start: segment.start,
                end: segment.end,
                width: segment.width,
                layer: layer(segment.layer)?,
                net: net(segment.net)?,
            });
        }
        for arc in &self.arcs {
            let (layer, net) = (layer(arc.layer)?, net(arc.net)?);
            for ends in curve::arc(arc.start, arc.mid, arc.end).windows(2) {
                board.tracks.push(Track {
                    start: ends[0],
                    end: ends[1],
                    width: arc.width,
                    layer,
                    net,
                });
            }
        }
        for via in &self.vias {
            let (from, to) = (layer(via.from)?, layer(via.to)?);
            board.vias.push(Via {
                pos: via.pos,
                drill: via.drill,
                diameter: via.size,
                net: net(via.net)?,
                from,
                to,
                kind: Via::classify(from, to, usize::from(count)),
                filled: false,
            });
        }
        for zone in self.zones.iter().filter(|zone| zone.keepout.is_none()) {
            if !zone.holes.is_empty() {
                return Err(invalid("a zone with cutouts is not supported"));
            }
            let fill = match zone.connection {
                KicadConnection::Solid => ZoneFill::Solid,
                _ => ZoneFill::ThermalRelief,
            };
            for &ordinal in &zone.layers {
                board.zones.push(Zone {
                    layer: layer(ordinal)?,
                    net: net(zone.net)?,
                    polygon: zone.vertices.clone(),
                    fill,
                });
            }
        }
        Ok(board)
    }
}
