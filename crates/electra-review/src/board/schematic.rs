//! Schematic-vs-board cross-check findings.

use crate::{Basis, Finding, Level};
use electra_board::board::{Board, NetClassKind, NetId};
use electra_board::geom::GridSpec;
use electra_board::place::Component;
use electra_schematic::kicad::{ExtractedPin, ExtractedSchematic, PinType};
use std::collections::{BTreeMap, BTreeSet};

use super::{BoardReviewSubject, ev_count, ev_text, push_finding};

struct SchPart<'a> {
    dnp: bool,
    footprint: Option<&'a str>,
    pins: Vec<&'a ExtractedPin>,
}

pub(super) fn collect_schematic_cross_check(
    subject: &BoardReviewSubject<'_>,
    schematic: &ExtractedSchematic,
    out: &mut Vec<Finding>,
) {
    let mut sch_parts: BTreeMap<&str, SchPart<'_>> = BTreeMap::new();
    for sym in &schematic.symbols {
        if sym.power || !sym.on_board || sym.reference.starts_with('#') {
            continue;
        }
        let fp = sym
            .properties
            .get("Footprint")
            .map(String::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty());
        let entry = sch_parts
            .entry(sym.reference.as_str())
            .or_insert_with(|| SchPart {
                dnp: sym.dnp,
                footprint: fp,
                pins: Vec::new(),
            });
        entry.dnp &= sym.dnp;
        if entry.footprint.is_none() {
            entry.footprint = fp;
        }
        entry.pins.extend(sym.pins.iter());
    }

    let mut board_parts: BTreeMap<&str, &Component> = BTreeMap::new();
    for comp in subject.comps {
        board_parts.entry(comp.refdes.as_str()).or_insert(comp);
    }

    let mut sch_net_pin_counts: BTreeMap<&str, usize> = BTreeMap::new();
    for net in &schematic.nets {
        sch_net_pin_counts.insert(net.name.as_str(), net.pins.len());
    }

    for (&refdes, sch) in &sch_parts {
        let Some(&comp) = board_parts.get(refdes) else {
            let level = if sch.dnp {
                Level::Warning
            } else {
                Level::Error
            };
            push_finding(
                out,
                "board-sch-missing-component",
                level,
                (vec![refdes.to_owned()], Vec::new()),
                (
                    format!("Schematic component '{refdes}' is missing from the board placement."),
                    "Update the PCB from schematic or mark the symbol as excluded from board."
                        .to_owned(),
                ),
                vec![
                    ev_text(
                        format!("present in schematic (dnp={})", sch.dnp),
                        Basis::Schematic,
                    ),
                    ev_text("absent from board component list", Basis::Calculated),
                ],
            );
            continue;
        };

        if comp.fp < subject.lib.len() {
            let fp = &subject.lib[comp.fp];
            if let Some(sch_fp) = sch.footprint {
                let sch_short = sch_fp.rsplit(':').next().unwrap_or(sch_fp);
                let brd_short = fp.name.rsplit(':').next().unwrap_or(fp.name.as_str());
                if !sch_short.eq_ignore_ascii_case(brd_short) {
                    push_finding(
                        out,
                        "board-sch-footprint-mismatch",
                        Level::Warning,
                        (vec![refdes.to_owned()], Vec::new()),
                        (
                            format!(
                                "Footprint mismatch on '{refdes}': schematic specifies '{sch_fp}', board uses '{}'.",
                                fp.name
                            ),
                            "Synchronize the schematic Footprint property and board library entry."
                                .to_owned(),
                        ),
                        vec![
                            ev_text(format!("schematic footprint: {sch_fp}"), Basis::Schematic),
                            ev_text(format!("board footprint: {}", fp.name), Basis::Calculated),
                        ],
                    );
                }
            }

            let mut checked_pins = BTreeSet::new();
            for pin in &sch.pins {
                if !checked_pins.insert((
                    pin.number.as_str(),
                    pin.net.as_str(),
                    pin.kind == PinType::NoConnect,
                )) {
                    continue;
                }
                let pad_indices: Vec<usize> = if !fp.pad_names.is_empty() {
                    fp.pad_names
                        .iter()
                        .enumerate()
                        .filter_map(|(i, n)| (n == &pin.number).then_some(i))
                        .collect()
                } else {
                    pin.number
                        .parse::<usize>()
                        .ok()
                        .and_then(|n| n.checked_sub(1))
                        .filter(|&i| i < fp.pads.len())
                        .into_iter()
                        .collect()
                };
                if pad_indices.is_empty() {
                    push_finding(
                        out,
                        "board-sch-missing-pad",
                        Level::Error,
                        (vec![refdes.to_owned()], vec![pin.net.clone()]),
                        (
                            format!(
                                "Schematic pin '{}' on '{refdes}' has no matching pad on footprint '{}'.",
                                pin.number, fp.name
                            ),
                            "Verify symbol pin numbers against the PCB footprint pad names."
                                .to_owned(),
                        ),
                        vec![
                            ev_text(format!("schematic pin: {}", pin.number), Basis::Schematic),
                            ev_text(format!("board footprint: {}", fp.name), Basis::Calculated),
                        ],
                    );
                    continue;
                }

                let sch_pin_count = sch_net_pin_counts
                    .get(pin.net.as_str())
                    .copied()
                    .unwrap_or(0);
                let sch_connected = pin.kind != PinType::NoConnect && sch_pin_count >= 2;

                for idx in pad_indices {
                    let board_net_id = comp.nets.get(idx).copied().flatten();
                    match board_net_id {
                        None => {
                            if sch_connected {
                                push_finding(
                                    out,
                                    "board-sch-net-mismatch",
                                    Level::Error,
                                    (vec![refdes.to_owned()], vec![pin.net.clone()]),
                                    (
                                        format!(
                                            "Pin '{}' of '{refdes}' is on schematic net '{}' but unconnected on board.",
                                            pin.number, pin.net
                                        ),
                                        "Assign the matching net to this component pad on the board."
                                            .to_owned(),
                                    ),
                                    vec![
                                        ev_text(
                                            format!("schematic net: {}", pin.net),
                                            Basis::Schematic,
                                        ),
                                        ev_text("board pad: unconnected", Basis::Calculated),
                                    ],
                                );
                            }
                        }
                        Some(nid) => {
                            if pin.kind == PinType::NoConnect {
                                let b_name = board_net_name(subject.board, nid);
                                push_finding(
                                    out,
                                    "board-sch-net-mismatch",
                                    Level::Error,
                                    (vec![refdes.to_owned()], vec![b_name.to_owned()]),
                                    (
                                        format!(
                                            "Pin '{}' of '{refdes}' is No-Connect in schematic but wired to '{b_name}' on board.",
                                            pin.number
                                        ),
                                        "Remove the net assignment from the No-Connect pad on the board."
                                            .to_owned(),
                                    ),
                                    vec![
                                        ev_text("schematic pin type: no_connect", Basis::Schematic),
                                        ev_text(format!("board net: {b_name}"), Basis::Calculated),
                                    ],
                                );
                            } else if !nets_equivalent(subject.board, nid, &pin.net) {
                                let b_name = board_net_name(subject.board, nid);
                                push_finding(
                                    out,
                                    "board-sch-net-mismatch",
                                    Level::Error,
                                    (
                                        vec![refdes.to_owned()],
                                        vec![pin.net.clone(), b_name.to_owned()],
                                    ),
                                    (
                                        format!(
                                            "Net mismatch on '{refdes}' pin '{}': schematic has '{}', board has '{b_name}'.",
                                            pin.number, pin.net
                                        ),
                                        "Re-import netlist connectivity from the schematic to the board."
                                            .to_owned(),
                                    ),
                                    vec![
                                        ev_text(
                                            format!("schematic net: {}", pin.net),
                                            Basis::Schematic,
                                        ),
                                        ev_text(format!("board net: {b_name}"), Basis::Calculated),
                                    ],
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    for &refdes in board_parts.keys() {
        if !sch_parts.contains_key(refdes) {
            push_finding(
                out,
                "board-sch-extra-component",
                Level::Warning,
                (vec![refdes.to_owned()], Vec::new()),
                (
                    format!("Board component '{refdes}' is not present in the schematic."),
                    "Add the component to the schematic or remove the stray part from the board."
                        .to_owned(),
                ),
                vec![
                    ev_text(format!("placed on board: {refdes}"), Basis::Calculated),
                    ev_text("absent from schematic", Basis::Schematic),
                ],
            );
        }
    }

    for net in &schematic.nets {
        if net.pins.len() < 2 {
            continue;
        }
        let present_on_board = subject
            .board
            .nets
            .iter()
            .any(|bn| nets_equivalent(subject.board, bn.id, &net.name));
        if !present_on_board {
            push_finding(
                out,
                "board-sch-missing-net",
                Level::Error,
                (Vec::new(), vec![net.name.clone()]),
                (
                    format!(
                        "Multi-pin schematic net '{}' ({} pins) is absent from the board netlist.",
                        net.name,
                        net.pins.len()
                    ),
                    "Ensure all schematic nets are imported into the board netlist.".to_owned(),
                ),
                vec![
                    ev_count("schematic pins on net", net.pins.len(), Basis::Schematic),
                    ev_text("net absent from board", Basis::Calculated),
                ],
            );
        }
    }
}

fn board_net_name(board: &Board<GridSpec>, id: NetId) -> &str {
    board
        .nets
        .get(id.0 as usize)
        .map_or("", |n| n.name.as_str())
}

fn nets_equivalent(board: &Board<GridSpec>, board_net: NetId, sch_net: &str) -> bool {
    let Some(net) = board.nets.get(board_net.0 as usize) else {
        return false;
    };
    let b_stripped = net.name.trim_start_matches('/');
    let s_stripped = sch_net.trim_start_matches('/');
    if s_stripped == "0" {
        return b_stripped == "0"
            || b_stripped.eq_ignore_ascii_case("gnd")
            || net.class == NetClassKind::Ground;
    }
    if b_stripped == "0" {
        return s_stripped == "0" || s_stripped.eq_ignore_ascii_case("gnd");
    }
    b_stripped == s_stripped
}
