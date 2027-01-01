//! IPC-2581 (revision C) fabrication export: stackup, copper layers, drills, netlist,
//! BOM and component placement in one XML file.
//!
//! Element and attribute names follow the IPC-2581C schema (`IPC-2581.xsd`, namespace
//! `http://webstds.ipc.org/2581`): `IPC-2581` root with `Content`, `LogisticHeader`,
//! `HistoryRecord`, optional `Bom`, and `Ecad`/`CadData` holding `Layer`, `Stackup`, and a
//! `Step` with `Package`, `Component`, `LayerFeature`, `Pad`/`Hole` and `LogicalNet`.
//! Coordinates are written in millimetres with exact nanometre resolution (6 decimals).
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use crate::board::{Board, LayerId};
use crate::geom::{GridSpec, Nm, Point};
use crate::place::{Component, FootprintDef, Rot};
use crate::stackup::{Stackup, StackupEntry};

/// Options for [`export_ipc2581`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Ipc2581Options {
    /// Step (board) name.
    pub step_name: String,
    /// ISO-8601 timestamp written to the history record (kept explicit for determinism).
    pub timestamp: String,
    /// Default pad diameter used for board pads whose footprint size is unknown.
    pub default_pad_diameter: Nm,
}

impl Default for Ipc2581Options {
    fn default() -> Self {
        Self {
            step_name: "board".to_owned(),
            timestamp: "1970-01-01T00:00:00Z".to_owned(),
            default_pad_diameter: Nm(1_000_000),
        }
    }
}

fn mm(n: i64) -> String {
    let sign = if n < 0 { "-" } else { "" };
    let a = n.unsigned_abs();
    format!("{sign}{}.{:06}", a / 1_000_000, a % 1_000_000)
}

fn mmf(m: f64) -> String {
    format!("{:.6}", m * 1e3)
}

fn esc(s: &str) -> String {
    let mut o = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => o.push_str("&amp;"),
            '<' => o.push_str("&lt;"),
            '>' => o.push_str("&gt;"),
            '"' => o.push_str("&quot;"),
            '\'' => o.push_str("&apos;"),
            _ => o.push(c),
        }
    }
    o
}

fn layer_name(stackup: &Stackup, l: LayerId) -> String {
    stackup
        .copper_layer(l)
        .map_or_else(|| format!("L{}", l.0 + 1), |c| c.name.clone())
}

/// Export `board` with its `stackup`, placed `components` and footprint library as an
/// IPC-2581C XML document.
///
/// Pads are emitted at the footprint pad sizes of the placed components (matched by position);
/// other board pads use `default_pad_diameter`. Tracks become `Polyline` features with a
/// `LineDesc`, zones become filled `Contour` polygons, and vias become plated `Hole`s plus pads
/// on every spanned copper layer. The logical netlist lists every pad pin per net.
#[must_use]
pub fn export_ipc2581(
    board: &Board<GridSpec>,
    stackup: &Stackup,
    components: &[Component],
    lib: &[FootprintDef],
    opts: &Ipc2581Options,
) -> String {
    let mut s = String::new();
    let ncu = stackup.copper_layer_count();
    s.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    s.push_str("<IPC-2581 revision=\"C\" xmlns=\"http://webstds.ipc.org/2581\">\n");

    // Content
    s.push_str("  <Content roleRef=\"owner\">\n    <FunctionMode mode=\"ASSEMBLY\"/>\n");
    let _ = writeln!(s, "    <StepRef name=\"{}\"/>", esc(&opts.step_name));
    for i in 0..ncu {
        let _ = writeln!(
            s,
            "    <LayerRef name=\"{}\"/>",
            esc(&layer_name(stackup, LayerId(i as u16)))
        );
    }
    if !components.is_empty() {
        s.push_str("    <BomRef name=\"bom\"/>\n");
    }
    // Primitive dictionary: circles for pads/vias.
    let mut circles: BTreeSet<i64> = BTreeSet::new();
    circles.insert(opts.default_pad_diameter.0);
    for v in &board.vias {
        circles.insert(v.diameter.0);
    }
    for c in components {
        if let Some(fp) = lib.get(c.fp) {
            for p in &fp.pads {
                circles.insert(p.size.0.0.min(p.size.1.0));
            }
        }
    }
    s.push_str("    <DictionaryStandard units=\"MILLIMETER\">\n");
    for d in &circles {
        let _ = writeln!(
            s,
            "      <EntryStandard id=\"C{}\"><Circle diameter=\"{}\"/></EntryStandard>",
            d,
            mm(*d)
        );
    }
    s.push_str("    </DictionaryStandard>\n  </Content>\n");

    s.push_str("  <LogisticHeader>\n    <Role id=\"owner\" roleFunction=\"OWNER\"/>\n    <Enterprise id=\"electra\" name=\"electra\" code=\"NONE\"/>\n    <Person name=\"electra\" enterpriseRef=\"electra\" roleRef=\"owner\"/>\n  </LogisticHeader>\n");
    let _ = writeln!(
        s,
        "  <HistoryRecord number=\"1\" origination=\"{}\" software=\"electra\" lastChange=\"{}\">\n    <FileRevision fileRevisionId=\"1\" comment=\"exported by electra\">\n      <SoftwarePackage name=\"electra\" vendor=\"electra\" revision=\"1\">\n        <Certification certificationStatus=\"SELFTEST\"/>\n      </SoftwarePackage>\n    </FileRevision>\n  </HistoryRecord>",
        esc(&opts.timestamp),
        esc(&opts.timestamp)
    );

    // BOM grouped by footprint name.
    if !components.is_empty() {
        let mut groups: BTreeMap<&str, Vec<&Component>> = BTreeMap::new();
        for c in components {
            let name = lib.get(c.fp).map_or("", |f| f.name.as_str());
            groups.entry(name).or_default().push(c);
        }
        let _ = writeln!(
            s,
            "  <Bom name=\"bom\">\n    <BomHeader assembly=\"{}\" revision=\"1\"/>",
            esc(&opts.step_name)
        );
        for (name, cs) in &groups {
            let pins = cs
                .first()
                .and_then(|c| lib.get(c.fp))
                .map_or(0, |f| f.pads.len());
            let refs: Vec<&str> = cs.iter().map(|c| c.refdes.as_str()).collect();
            let _ = writeln!(
                s,
                "    <BomItem OEMDesignNumberRef=\"{n}\" quantity=\"{q}\" pinCount=\"{pins}\" category=\"ELECTRICAL\" internalPartNumber=\"{n}\">",
                n = esc(name),
                q = cs.len(),
            );
            for r in refs {
                let _ = writeln!(
                    s,
                    "      <RefDes name=\"{}\" packageRef=\"{}\" populate=\"true\" layerRef=\"{}\"/>",
                    esc(r),
                    esc(name),
                    esc(&layer_name(stackup, LayerId(0)))
                );
            }
            s.push_str("      <Characteristics category=\"ELECTRICAL\"/>\n    </BomItem>\n");
        }
        s.push_str("  </Bom>\n");
    }

    // Ecad
    s.push_str("  <Ecad name=\"cad\">\n    <CadHeader units=\"MILLIMETER\"/>\n    <CadData>\n");
    for i in 0..ncu {
        let side = if i == 0 {
            "TOP"
        } else if i + 1 == ncu {
            "BOTTOM"
        } else {
            "INTERNAL"
        };
        let _ = writeln!(
            s,
            "      <Layer name=\"{}\" layerFunction=\"CONDUCTOR\" side=\"{side}\" polarity=\"POSITIVE\"/>",
            esc(&layer_name(stackup, LayerId(i as u16)))
        );
    }
    if stackup.top_mask.is_some() {
        s.push_str("      <Layer name=\"F.Mask\" layerFunction=\"SOLDERMASK\" side=\"TOP\" polarity=\"POSITIVE\"/>\n");
    }
    let mut dn = 0;
    for e in &stackup.entries {
        if let StackupEntry::Dielectric(d) = e {
            dn += 1;
            let f = match d.kind {
                crate::stackup::DielectricKind::Core => "DIELCORE",
                crate::stackup::DielectricKind::Prepreg => "DIELPREG",
            };
            let _ = writeln!(
                s,
                "      <Layer name=\"dielectric {dn}\" layerFunction=\"{f}\" side=\"INTERNAL\" polarity=\"POSITIVE\"/>"
            );
        }
    }
    if !board.vias.is_empty() {
        s.push_str("      <Layer name=\"Drill\" layerFunction=\"DRILL\" side=\"ALL\" polarity=\"POSITIVE\"/>\n");
    }
    if stackup.bottom_mask.is_some() {
        s.push_str("      <Layer name=\"B.Mask\" layerFunction=\"SOLDERMASK\" side=\"BOTTOM\" polarity=\"POSITIVE\"/>\n");
    }
    let _ = writeln!(
        s,
        "      <Stackup name=\"primary\" overallThickness=\"{}\" tolPlus=\"0\" tolMinus=\"0\" whereMeasured=\"LAMINATE\" stackupStatus=\"SPECIFIED\">\n        <StackupGroup name=\"all\" thickness=\"{}\" tolPlus=\"0\" tolMinus=\"0\">",
        mmf(stackup.total_thickness().into_base()),
        mmf(stackup.total_thickness().into_base())
    );
    let mut seq = 0;
    let mut emit_layer = |s: &mut String, name: &str, t: f64| {
        seq += 1;
        let _ = writeln!(
            s,
            "          <StackupLayer layerOrGroupRef=\"{}\" thickness=\"{}\" tolPlus=\"0\" tolMinus=\"0\" sequence=\"{seq}\"/>",
            esc(name),
            mmf(t)
        );
    };
    if let Some(m) = &stackup.top_mask {
        emit_layer(&mut s, "F.Mask", m.thickness.into_base());
    }
    let mut di = 0;
    for e in &stackup.entries {
        match e {
            StackupEntry::Copper(c) => emit_layer(&mut s, &c.name, c.thickness.into_base()),
            StackupEntry::Dielectric(d) => {
                di += 1;
                emit_layer(&mut s, &format!("dielectric {di}"), d.thickness.into_base());
            }
        }
    }
    if let Some(m) = &stackup.bottom_mask {
        emit_layer(&mut s, "B.Mask", m.thickness.into_base());
    }
    s.push_str("        </StackupGroup>\n      </Stackup>\n");

    let _ = writeln!(s, "      <Step name=\"{}\">", esc(&opts.step_name));

    s.push_str("        <Datum x=\"0\" y=\"0\"/>\n");
    // Packages
    let mut pkgs: BTreeSet<&str> = BTreeSet::new();
    for c in components {
        if let Some(fp) = lib.get(c.fp) {
            pkgs.insert(fp.name.as_str());
        }
    }
    for name in &pkgs {
        let fp = lib.iter().find(|f| f.name == *name);
        let (w, h) = fp.map_or((Nm(0), Nm(0)), |f| f.courtyard);
        let _ = writeln!(
            s,
            "        <Package name=\"{}\" type=\"OTHER\" pinOneOrientation=\"OTHER\">\n          <Outline><Polygon><PolyBegin x=\"{}\" y=\"{}\"/><PolyStepSegment x=\"{}\" y=\"{}\"/><PolyStepSegment x=\"{}\" y=\"{}\"/><PolyStepSegment x=\"{}\" y=\"{}\"/><PolyStepSegment x=\"{}\" y=\"{}\"/></Polygon><LineDesc lineEnd=\"NONE\" lineWidth=\"0\"/></Outline>\n        </Package>",
            esc(name),
            mm(-w.0 / 2),
            mm(-h.0 / 2),
            mm(w.0 / 2),
            mm(-h.0 / 2),
            mm(w.0 / 2),
            mm(h.0 / 2),
            mm(-w.0 / 2),
            mm(h.0 / 2),
            mm(-w.0 / 2),
            mm(-h.0 / 2),
        );
    }

    // Components (placement)
    for c in components {
        let name = lib.get(c.fp).map_or("", |f| f.name.as_str());
        let rot = match c.placement.rot {
            Rot::R0 => 0,
            Rot::R90 => 90,
            Rot::R180 => 180,
            Rot::R270 => 270,
        };
        let _ = writeln!(
            s,
            "        <Component refDes=\"{}\" packageRef=\"{}\" part=\"{}\" layerRef=\"{}\" mountType=\"SMT\">\n          <Xform rotation=\"{rot}\"/>\n          <Location x=\"{}\" y=\"{}\"/>\n        </Component>",
            esc(&c.refdes),
            esc(name),
            esc(name),
            esc(&layer_name(stackup, LayerId(0))),
            mm(c.placement.pos.x.0),
            mm(c.placement.pos.y.0),
        );
    }

    // Footprint pad lookup by board position.
    let mut fp_pads: BTreeMap<(i64, i64), (String, String, i64)> = BTreeMap::new();
    for c in components {
        let Some(fp) = lib.get(c.fp) else { continue };
        for (i, p) in fp.pads.iter().enumerate() {
            let o = c.placement.rot.apply(p.offset);
            let pos = Point::new(
                Nm(c.placement.pos.x.0 + o.x.0),
                Nm(c.placement.pos.y.0 + o.y.0),
            );
            let num = fp
                .pad_names
                .get(i)
                .filter(|n| !n.is_empty())
                .cloned()
                .unwrap_or_else(|| (i + 1).to_string());
            fp_pads.insert(
                (pos.x.0, pos.y.0),
                (c.refdes.clone(), num, p.size.0.0.min(p.size.1.0)),
            );
        }
    }
    let net_name = |n: crate::board::NetId| -> String {
        board
            .nets
            .iter()
            .find(|x| x.id == n)
            .map_or_else(|| format!("net{}", n.0), |x| x.name.clone())
    };

    // Logical netlist: pad pins per net.
    let mut pins_by_net: BTreeMap<String, Vec<(String, String)>> = BTreeMap::new();
    for p in &board.pads {
        let Some(n) = p.net else { continue };
        if let Some((r, num, _)) = fp_pads.get(&(p.pos.x.0, p.pos.y.0)) {
            pins_by_net
                .entry(net_name(n))
                .or_default()
                .push((r.clone(), num.clone()));
        }
    }
    for (net, pins) in &pins_by_net {
        let _ = writeln!(s, "        <LogicalNet name=\"{}\">", esc(net));
        for (r, p) in pins {
            let _ = writeln!(
                s,
                "          <PinRef componentRef=\"{}\" pin=\"{}\"/>",
                esc(r),
                esc(p)
            );
        }
        s.push_str("        </LogicalNet>\n");
    }

    // Layer features per copper layer, grouped by net.
    for li in 0..ncu {
        let layer = LayerId(li as u16);
        let lname = layer_name(stackup, layer);
        let _ = writeln!(s, "        <LayerFeature layerRef=\"{}\">", esc(&lname));
        let mut by_net: BTreeMap<String, String> = BTreeMap::new();
        for t in board.tracks.iter().filter(|t| t.layer == layer) {
            let e = by_net.entry(net_name(t.net)).or_default();
            let _ = writeln!(
                e,
                "            <Features><Location x=\"0\" y=\"0\"/><Polyline><PolyBegin x=\"{}\" y=\"{}\"/><PolyStepSegment x=\"{}\" y=\"{}\"/><LineDesc lineEnd=\"ROUND\" lineWidth=\"{}\"/></Polyline></Features>",
                mm(t.start.x.0),
                mm(t.start.y.0),
                mm(t.end.x.0),
                mm(t.end.y.0),
                mm(t.width.0)
            );
        }
        for z in board
            .zones
            .iter()
            .filter(|z| z.layer == layer && z.polygon.len() >= 3)
        {
            let e = by_net.entry(net_name(z.net)).or_default();
            e.push_str("            <Features><Location x=\"0\" y=\"0\"/><Contour><Polygon>");
            let p0 = z.polygon[0];
            let _ = write!(e, "<PolyBegin x=\"{}\" y=\"{}\"/>", mm(p0.x.0), mm(p0.y.0));
            for p in z.polygon.iter().skip(1).chain(std::iter::once(&p0)) {
                let _ = write!(
                    e,
                    "<PolyStepSegment x=\"{}\" y=\"{}\"/>",
                    mm(p.x.0),
                    mm(p.y.0)
                );
            }
            e.push_str("</Polygon></Contour></Features>\n");
        }
        for p in board.pads.iter().filter(|p| p.layers.contains(&layer)) {
            let d = fp_pads
                .get(&(p.pos.x.0, p.pos.y.0))
                .map_or(opts.default_pad_diameter.0, |x| x.2);
            let e = by_net
                .entry(p.net.map_or_else(String::new, net_name))
                .or_default();
            let _ = writeln!(
                e,
                "            <Pad><Location x=\"{}\" y=\"{}\"/><StandardPrimitiveRef id=\"C{d}\"/></Pad>",
                mm(p.pos.x.0),
                mm(p.pos.y.0),
            );
        }
        for v in board.vias.iter().filter(|v| {
            let lo = v.from.0.min(v.to.0);
            let hi = v.from.0.max(v.to.0);
            (lo..=hi).contains(&layer.0)
        }) {
            let e = by_net.entry(net_name(v.net)).or_default();
            let _ = writeln!(
                e,
                "            <Pad><Location x=\"{}\" y=\"{}\"/><StandardPrimitiveRef id=\"C{}\"/></Pad>",
                mm(v.pos.x.0),
                mm(v.pos.y.0),
                v.diameter.0
            );
        }
        if by_net.is_empty() {
            s.push_str("          <Set/>\n");
        }
        for (net, feats) in &by_net {
            if net.is_empty() {
                let _ = write!(s, "          <Set>\n{feats}          </Set>\n");
            } else {
                let _ = write!(
                    s,
                    "          <Set net=\"{}\">\n{feats}          </Set>\n",
                    esc(net)
                );
            }
        }
        s.push_str("        </LayerFeature>\n");
    }

    // Drill holes (vias) on a drill layer feature.
    if !board.vias.is_empty() {
        s.push_str("        <LayerFeature layerRef=\"Drill\">\n          <Set>\n");
    }
    for v in &board.vias {
        let _ = writeln!(
            s,
            "        <Hole name=\"via_{}_{}\" diameter=\"{}\" platingStatus=\"VIA\" plusTol=\"0\" minusTol=\"0\" x=\"{}\" y=\"{}\"/>",
            v.pos.x.0,
            v.pos.y.0,
            mm(v.drill.0),
            mm(v.pos.x.0),
            mm(v.pos.y.0),
        );
    }

    if !board.vias.is_empty() {
        s.push_str("          </Set>\n        </LayerFeature>\n");
    }

    s.push_str("      </Step>\n    </CadData>\n  </Ecad>\n</IPC-2581>\n");
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::board::{NetClassKind, Track, Via};

    #[test]
    fn ipc2581_export_contains_stackup_copper_drills_and_nets() {
        let spec = GridSpec {
            nx: 10,
            ny: 10,
            nlayers: 4,
            pitch: Nm(1_000_000),
            origin: Point::new(Nm(0), Nm(0)),
        };
        let mut b = Board::new(spec);
        let gnd = b.add_net("GND", NetClassKind::Ground);
        let sig = b.add_net("SIG&1", NetClassKind::Signal);
        b.tracks.push(Track {
            start: Point::new(Nm(0), Nm(0)),
            end: Point::new(Nm(5_000_000), Nm(0)),
            width: Nm(200_000),
            layer: LayerId(0),
            net: sig,
        });
        b.vias.push(Via {
            pos: Point::new(Nm(5_000_000), Nm(0)),
            drill: Nm(300_000),
            diameter: Nm(600_000),
            net: sig,
            from: LayerId(0),
            to: LayerId(3),
            kind: crate::board::ViaKind::Through,
            filled: false,
        });
        let _ = gnd;
        let xml = export_ipc2581(
            &b,
            &Stackup::standard_four_layer(),
            &[],
            &[],
            &Ipc2581Options::default(),
        );
        assert!(xml.starts_with("<?xml"));
        assert!(xml.contains("<IPC-2581 revision=\"C\""));
        assert!(xml.contains("layerOrGroupRef=\"In1.Cu\""));
        assert!(xml.contains("diameter=\"0.300000\" platingStatus=\"VIA\""));
        assert!(xml.contains("lineWidth=\"0.200000\""));
        assert!(xml.contains("net=\"SIG&amp;1\""));
        assert_eq!(xml.matches("<LayerFeature").count(), 5);
        std::fs::write("/tmp/electra-ipc2581.xml", &xml).ok();
    }

    #[test]
    fn ipc2581_export_with_components_pads_zones_and_bom() {
        use crate::board::{Pad, Zone, ZoneFill};
        use crate::place::{PadDef, Placement, Role};
        let spec = GridSpec {
            nx: 10,
            ny: 10,
            nlayers: 4,
            pitch: Nm(1_000_000),
            origin: Point::new(Nm(0), Nm(0)),
        };
        let mut b = Board::new(spec);
        let sig = b.add_net("SIG", NetClassKind::Signal);
        let mut fp = FootprintDef::new(
            "R_0402",
            (Nm(2_000_000), Nm(1_000_000)),
            Role::ActiveIc,
            vec![
                PadDef {
                    offset: Point::new(Nm(-500_000), Nm(0)),
                    size: (Nm(600_000), Nm(500_000)),
                    layers: vec![LayerId(0)],
                    power_pin: false,
                },
                PadDef {
                    offset: Point::new(Nm(500_000), Nm(0)),
                    size: (Nm(600_000), Nm(500_000)),
                    layers: vec![LayerId(0)],
                    power_pin: false,
                },
            ],
        );
        fp.pad_names = vec!["1".into(), "2".into()];
        let comps = vec![Component {
            fp: 0,
            nets: vec![Some(sig), Some(sig)],
            refdes: "R1".into(),
            placement: Placement {
                pos: Point::new(Nm(3_000_000), Nm(3_000_000)),
                rot: Rot::R90,
            },
            ..Default::default()
        }];
        for y in [2_500_000, 3_500_000] {
            b.pads.push(Pad {
                pos: Point::new(Nm(3_000_000), Nm(y)),
                layers: vec![LayerId(0)],
                net: Some(sig),
            });
        }
        b.zones.push(Zone {
            net: sig,
            layer: LayerId(3),
            polygon: vec![
                Point::new(Nm(0), Nm(0)),
                Point::new(Nm(9_000_000), Nm(0)),
                Point::new(Nm(9_000_000), Nm(9_000_000)),
                Point::new(Nm(0), Nm(9_000_000)),
            ],
            fill: ZoneFill::Solid,
        });
        let xml = export_ipc2581(
            &b,
            &Stackup::standard_four_layer(),
            &comps,
            &[fp],
            &Ipc2581Options::default(),
        );
        assert!(xml.contains("<Bom name=\"bom\">"));
        assert!(xml.contains("refDes=\"R1\""));
        assert!(xml.contains("<PinRef componentRef=\"R1\" pin=\"1\"/>"));
        assert!(xml.contains("<Contour>"));
        std::fs::write("/tmp/electra-ipc2581-full.xml", &xml).ok();
    }
}
