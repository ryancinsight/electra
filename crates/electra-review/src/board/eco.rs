//! Forward schematic→board ECO and board→schematic pin/channel-swap back-annotation.
//!
//! Both directions work on a small neutral netlist (`EcoNetlist`) so the operations are
//! deterministic and independent of file formats. A forward ECO updates the board's component
//! footprints and per-pad nets from the schematic; back-annotation carries pad-net swaps made on
//! the board (e.g. ultrasound array channel swaps or gate swaps) back into the schematic pin nets.
use std::collections::{BTreeMap, BTreeSet};

/// One component in the neutral netlist.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct EcoComponent {
    /// Reference designator.
    pub refdes: String,
    /// Footprint name.
    pub footprint: String,
    /// Value.
    pub value: String,
    /// Pin number → net name (`None` = unconnected).
    pub pins: BTreeMap<String, Option<String>>,
}

/// Neutral netlist keyed by reference designator.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct EcoNetlist {
    /// Components.
    pub components: BTreeMap<String, EcoComponent>,
}

/// One ECO change.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum EcoChange {
    /// Component exists in the schematic but not on the board.
    AddComponent(String),
    /// Component exists on the board but not in the schematic.
    RemoveComponent(String),
    /// Footprint differs: `(refdes, board, schematic)`.
    Footprint {
        /// Reference.
        refdes: String,
        /// Board footprint.
        from: String,
        /// Schematic footprint.
        to: String,
    },
    /// Value differs.
    Value {
        /// Reference.
        refdes: String,
        /// Board value.
        from: String,
        /// Schematic value.
        to: String,
    },
    /// Pin net differs.
    PinNet {
        /// Reference.
        refdes: String,
        /// Pin number.
        pin: String,
        /// Board net.
        from: Option<String>,
        /// Schematic net.
        to: Option<String>,
    },
}

/// Deterministic list of changes needed to make `board` match `schematic`, sorted.
#[must_use]
pub fn forward_eco_diff(schematic: &EcoNetlist, board: &EcoNetlist) -> Vec<EcoChange> {
    let mut out = Vec::new();
    for (refdes, s) in &schematic.components {
        let Some(b) = board.components.get(refdes) else {
            out.push(EcoChange::AddComponent(refdes.clone()));
            continue;
        };
        if !s.footprint.is_empty() && s.footprint != b.footprint {
            out.push(EcoChange::Footprint {
                refdes: refdes.clone(),
                from: b.footprint.clone(),
                to: s.footprint.clone(),
            });
        }
        if s.value != b.value {
            out.push(EcoChange::Value {
                refdes: refdes.clone(),
                from: b.value.clone(),
                to: s.value.clone(),
            });
        }
        let pins: BTreeSet<&String> = s.pins.keys().chain(b.pins.keys()).collect();
        for pin in pins {
            let from = b.pins.get(pin).cloned().flatten();
            let to = s.pins.get(pin).cloned().flatten();
            if from != to {
                out.push(EcoChange::PinNet {
                    refdes: refdes.clone(),
                    pin: pin.clone(),
                    from,
                    to,
                });
            }
        }
    }
    for refdes in board.components.keys() {
        if !schematic.components.contains_key(refdes) {
            out.push(EcoChange::RemoveComponent(refdes.clone()));
        }
    }
    out.sort();
    out
}

/// Apply the forward ECO: make `board` match `schematic` (components added without placement,
/// removed components dropped). Returns the applied changes.
pub fn apply_forward_eco(schematic: &EcoNetlist, board: &mut EcoNetlist) -> Vec<EcoChange> {
    let changes = forward_eco_diff(schematic, board);
    for (refdes, s) in &schematic.components {
        match board.components.get_mut(refdes) {
            Some(b) => {
                if !s.footprint.is_empty() {
                    b.footprint = s.footprint.clone();
                }
                b.value = s.value.clone();
                b.pins = s.pins.clone();
            }
            None => {
                board.components.insert(refdes.clone(), s.clone());
            }
        }
    }
    board
        .components
        .retain(|r, _| schematic.components.contains_key(r));
    changes
}

/// A pin swap performed on the board: pins `pin_a` and `pin_b` of `refdes` exchanged nets.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct PinSwap {
    /// Reference designator.
    pub refdes: String,
    /// First pin.
    pub pin_a: String,
    /// Second pin.
    pub pin_b: String,
}

/// Detect pin swaps between the schematic and the board: for each component, pairs of pins whose
/// nets are exchanged on the board relative to the schematic. Only pure two-pin exchanges where
/// the two nets differ are reported; other differences are left to the forward ECO.
#[must_use]
pub fn detect_pin_swaps(schematic: &EcoNetlist, board: &EcoNetlist) -> Vec<PinSwap> {
    let mut swaps = Vec::new();
    for (refdes, s) in &schematic.components {
        let Some(b) = board.components.get(refdes) else {
            continue;
        };
        let pins: Vec<&String> = s.pins.keys().collect();
        let mut used = BTreeSet::new();
        for (i, pa) in pins.iter().enumerate() {
            if used.contains(*pa) {
                continue;
            }
            for pb in pins.iter().skip(i + 1) {
                if used.contains(*pb) {
                    continue;
                }
                let (sa, sb) = (&s.pins[*pa], &s.pins[*pb]);
                let (ba, bb) = (
                    b.pins.get(*pa).unwrap_or(&None),
                    b.pins.get(*pb).unwrap_or(&None),
                );
                if sa != sb && ba == sb && bb == sa {
                    swaps.push(PinSwap {
                        refdes: refdes.clone(),
                        pin_a: (*pa).clone(),
                        pin_b: (*pb).clone(),
                    });
                    used.insert((*pa).clone());
                    used.insert((*pb).clone());
                    break;
                }
            }
        }
    }
    swaps.sort();
    swaps
}

/// Back-annotate pin swaps into the schematic netlist: exchange the nets of the swapped pins.
/// Returns the number of swaps applied.
pub fn back_annotate_swaps(schematic: &mut EcoNetlist, swaps: &[PinSwap]) -> usize {
    let mut n = 0;
    for s in swaps {
        if let Some(c) = schematic.components.get_mut(&s.refdes) {
            let a = c.pins.get(&s.pin_a).cloned().unwrap_or(None);
            let b = c.pins.get(&s.pin_b).cloned().unwrap_or(None);
            c.pins.insert(s.pin_a.clone(), b);
            c.pins.insert(s.pin_b.clone(), a);
            n += 1;
        }
    }
    n
}

/// Build the neutral netlist from an extracted KiCad schematic. Multi-unit symbols sharing a
/// reference are merged. Unconnected pins (empty net) map to `None`. Power symbols (`#...`)
/// are skipped.
#[must_use]
pub fn netlist_from_schematic(sch: &electra_schematic::kicad::ExtractedSchematic) -> EcoNetlist {
    let mut out = EcoNetlist::default();
    for s in &sch.symbols {
        if s.reference.starts_with('#') || !s.on_board {
            continue;
        }
        let c = out
            .components
            .entry(s.reference.clone())
            .or_insert_with(|| EcoComponent {
                refdes: s.reference.clone(),
                footprint: s.properties.get("Footprint").cloned().unwrap_or_default(),
                value: s.value.clone(),
                pins: BTreeMap::new(),
            });
        for p in &s.pins {
            let net = (!p.net.is_empty()).then(|| p.net.clone());
            c.pins.insert(p.number.clone(), net);
        }
    }
    out
}

/// Build the neutral netlist from placed board components, their footprint library and the
/// board nets. Pad names come from `FootprintDef::pad_names`; unnamed pads use their 1-based index.
#[must_use]
pub fn netlist_from_board(
    components: &[electra_board::place::Component],
    lib: &[electra_board::place::FootprintDef],
    nets: &[electra_board::board::Net],
) -> EcoNetlist {
    let mut out = EcoNetlist::default();
    for c in components {
        let fp = lib.get(c.fp);
        let mut pins = BTreeMap::new();
        for (i, net) in c.nets.iter().enumerate() {
            let name = fp
                .and_then(|f| f.pad_names.get(i))
                .filter(|n| !n.is_empty())
                .cloned()
                .unwrap_or_else(|| (i + 1).to_string());
            let net_name = net
                .and_then(|n| nets.iter().find(|x| x.id == n))
                .map(|x| x.name.clone());
            pins.insert(name, net_name);
        }
        out.components.insert(
            c.refdes.clone(),
            EcoComponent {
                refdes: c.refdes.clone(),
                footprint: fp.map(|f| f.name.clone()).unwrap_or_default(),
                value: String::new(),
                pins,
            },
        );
    }
    out
}

/// Apply a forward ECO to placed board components: per-pad nets are set from the schematic
/// (matched by pad name, or 1-based index), and the footprint is switched to the library entry
/// named by the schematic when one exists. Components absent from the schematic are removed;
/// schematic components absent from the board are reported (not placed) in the returned list.
/// Placement of surviving components is preserved.
pub fn apply_forward_eco_to_board(
    schematic: &EcoNetlist,
    components: &mut Vec<electra_board::place::Component>,
    lib: &[electra_board::place::FootprintDef],
    nets: &[electra_board::board::Net],
) -> Vec<EcoChange> {
    let before = netlist_from_board(components, lib, nets);
    let mut changes = forward_eco_diff(schematic, &before);
    // Board components carry no value; ignore value-only differences.
    changes.retain(|c| !matches!(c, EcoChange::Value { .. }));
    components.retain(|c| schematic.components.contains_key(&c.refdes));
    for c in components.iter_mut() {
        let s = &schematic.components[&c.refdes];
        if !s.footprint.is_empty()
            && let Some(i) = lib.iter().position(|f| f.name == s.footprint)
            && i != c.fp
        {
            c.fp = i;
            c.nets.resize(lib[i].pads.len(), None);
        }
        let fp = lib.get(c.fp);
        for (i, net) in c.nets.iter_mut().enumerate() {
            let name = fp
                .and_then(|f| f.pad_names.get(i))
                .filter(|n| !n.is_empty())
                .cloned()
                .unwrap_or_else(|| (i + 1).to_string());
            if let Some(target) = s.pins.get(&name) {
                *net = target
                    .as_ref()
                    .and_then(|t| nets.iter().find(|x| &x.name == t))
                    .map(|x| x.id);
            }
        }
    }
    changes
}

/// Back-annotate pin swaps into an extracted schematic by exchanging the `net` of the swapped
/// pins. Returns the number of swaps applied.
pub fn back_annotate_schematic(
    sch: &mut electra_schematic::kicad::ExtractedSchematic,
    swaps: &[PinSwap],
) -> usize {
    let mut n = 0;
    for s in swaps {
        let find = |sch: &electra_schematic::kicad::ExtractedSchematic, pin: &str| {
            sch.symbols
                .iter()
                .enumerate()
                .filter(|(_, y)| y.reference == s.refdes)
                .find_map(|(si, y)| {
                    y.pins
                        .iter()
                        .position(|p| p.number == pin)
                        .map(|pi| (si, pi))
                })
        };
        let (Some((sa, pa)), Some((sb, pb))) = (find(sch, &s.pin_a), find(sch, &s.pin_b)) else {
            continue;
        };
        let a = sch.symbols[sa].pins[pa].net.clone();
        let b = sch.symbols[sb].pins[pb].net.clone();
        sch.symbols[sa].pins[pa].net = b;
        sch.symbols[sb].pins[pb].net = a;
        n += 1;
    }
    n
}

#[cfg(test)]
mod tests {
    use super::*;

    fn comp(refdes: &str, fp: &str, value: &str, pins: &[(&str, Option<&str>)]) -> EcoComponent {
        EcoComponent {
            refdes: refdes.into(),
            footprint: fp.into(),
            value: value.into(),
            pins: pins
                .iter()
                .map(|(p, n)| ((*p).to_owned(), n.map(str::to_owned)))
                .collect(),
        }
    }

    fn netlist(cs: Vec<EcoComponent>) -> EcoNetlist {
        EcoNetlist {
            components: cs.into_iter().map(|c| (c.refdes.clone(), c)).collect(),
        }
    }

    #[test]
    fn forward_eco_updates_board_and_is_idempotent() {
        let sch = netlist(vec![
            comp("R1", "R_0402", "10k", &[("1", Some("A")), ("2", Some("B"))]),
            comp(
                "C1",
                "C_0402",
                "100n",
                &[("1", Some("B")), ("2", Some("GND"))],
            ),
        ]);
        let mut board = netlist(vec![
            comp("R1", "R_0603", "1k", &[("1", Some("A")), ("2", Some("C"))]),
            comp("U9", "X", "", &[]),
        ]);
        let changes = apply_forward_eco(&sch, &mut board);
        assert_eq!(changes.len(), 5, "{changes:?}");
        assert_eq!(board, sch);
        assert!(apply_forward_eco(&sch, &mut board).is_empty());
    }

    #[test]
    fn pin_swap_back_annotation_round_trip() {
        let sch = netlist(vec![comp(
            "J1",
            "HDR",
            "",
            &[("1", Some("CH1")), ("2", Some("CH2")), ("3", Some("CH3"))],
        )]);
        // Board swapped channels 1 and 3 (array channel swap).
        let board = netlist(vec![comp(
            "J1",
            "HDR",
            "",
            &[("1", Some("CH3")), ("2", Some("CH2")), ("3", Some("CH1"))],
        )]);
        let swaps = detect_pin_swaps(&sch, &board);
        assert_eq!(
            swaps,
            vec![PinSwap {
                refdes: "J1".into(),
                pin_a: "1".into(),
                pin_b: "3".into()
            }]
        );
        let mut sch2 = sch.clone();
        assert_eq!(back_annotate_swaps(&mut sch2, &swaps), 1);
        assert_eq!(sch2, board);
        // Applying the swap again on the board returns to the original schematic.
        let mut board2 = board.clone();
        back_annotate_swaps(&mut board2, &swaps);
        assert_eq!(board2, sch);
    }
}

#[cfg(test)]
mod adapter_tests {
    use super::*;
    use electra_board::board::{LayerId, Net, NetClassKind, NetId};
    use electra_board::geom::{Nm, Point};
    use electra_board::place::{Component, FootprintDef, PadDef, Placement, Role, Rot};

    fn fp(name: &str) -> FootprintDef {
        let pad = |x: i64| PadDef {
            offset: Point::new(Nm(x), Nm(0)),
            size: (Nm(500_000), Nm(500_000)),
            layers: vec![LayerId(0)],
            power_pin: false,
        };
        let mut f = FootprintDef::new(
            name,
            (Nm(2_000_000), Nm(1_000_000)),
            Role::Connector,
            vec![pad(-500_000), pad(500_000)],
        );
        f.pad_names = vec!["1".into(), "2".into()];
        f
    }

    #[test]
    fn forward_eco_on_board_components_and_swap_detection() {
        let lib = vec![fp("HDR_2"), fp("HDR_2_ALT")];
        let nets = vec![
            Net {
                id: NetId(0),
                name: "CH1".into(),
                class: NetClassKind::Signal,
            },
            Net {
                id: NetId(1),
                name: "CH2".into(),
                class: NetClassKind::Signal,
            },
        ];
        let mut comps = vec![
            Component {
                fp: 0,
                nets: vec![Some(NetId(1)), Some(NetId(0))],
                refdes: "J1".into(),
                placement: Placement {
                    pos: Point::new(Nm(0), Nm(0)),
                    rot: Rot::R0,
                },
                ..Default::default()
            },
            Component {
                fp: 0,
                nets: vec![None, None],
                refdes: "J9".into(),
                ..Default::default()
            },
        ];
        let mut sch = EcoNetlist::default();
        sch.components.insert(
            "J1".into(),
            EcoComponent {
                refdes: "J1".into(),
                footprint: "HDR_2_ALT".into(),
                value: String::new(),
                pins: [
                    ("1".to_string(), Some("CH1".to_string())),
                    ("2".to_string(), Some("CH2".to_string())),
                ]
                .into_iter()
                .collect(),
            },
        );
        let board_nl = netlist_from_board(&comps, &lib, &nets);
        let swaps = detect_pin_swaps(&sch, &board_nl);
        assert_eq!(swaps.len(), 1);
        let changes = apply_forward_eco_to_board(&sch, &mut comps, &lib, &nets);
        assert!(!changes.is_empty());
        assert_eq!(comps.len(), 1);
        assert_eq!(comps[0].fp, 1);
        assert_eq!(comps[0].nets, vec![Some(NetId(0)), Some(NetId(1))]);
        assert!(apply_forward_eco_to_board(&sch, &mut comps, &lib, &nets).is_empty());
    }
}
