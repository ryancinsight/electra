//! ERC — electrical rule check over the *netlist*.

use std::collections::HashMap;
use std::hash::BuildHasher;

use crate::board::{Board, NetClassKind};
use crate::geom::GridSpec;
use crate::place::Role;
use crate::place::component::Component;
use crate::place::footprint::FootprintDef;

/// Lightweight symbol pin-name ↔ pad-number table used by [`erc`] without depending on
/// `electra-schematic`.
///
/// Mirrors `electra_schematic::kicad::symbol::SymbolPinMap` (`(function name, pad number)` pairs).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PinList {
    /// `(function name, pad number)` pairs in symbol order.
    pub pins: Vec<(String, String)>,
}

impl PinList {
    /// Construct a pin list from `(function name, pad number)` pairs.
    #[must_use]
    pub fn new(pins: Vec<(String, String)>) -> Self {
        Self { pins }
    }

    /// Return the function name on pad `number`, if present.
    #[must_use]
    pub fn name_of(&self, number: &str) -> Option<&str> {
        self.pins
            .iter()
            .find(|(_, num)| num == number)
            .map(|(n, _)| n.as_str())
    }

    /// Return the first pad number carrying function `name`, if present.
    #[must_use]
    pub fn number_of(&self, name: &str) -> Option<&str> {
        self.pins
            .iter()
            .find(|(n, _)| n == name)
            .map(|(_, num)| num.as_str())
    }

    /// Return every pad number carrying function `name`.
    #[must_use]
    pub fn numbers_of(&self, name: &str) -> Vec<&str> {
        self.pins
            .iter()
            .filter(|(n, _)| n == name)
            .map(|(_, num)| num.as_str())
            .collect()
    }

    /// Number of pin entries.
    #[must_use]
    pub fn len(&self) -> usize {
        self.pins.len()
    }

    /// Whether the pin list is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.pins.is_empty()
    }
}

impl From<Vec<(String, String)>> for PinList {
    fn from(pins: Vec<(String, String)>) -> Self {
        Self { pins }
    }
}

/// Electrical-rule-check findings over the schematic/netlist (before/independent of routing).
#[derive(Debug, Clone, Default)]
pub struct ErcReport {
    /// Component pads carrying no net (unconnected inputs/outputs) — `(refdes, pad index)`.
    pub unconnected_pads: Vec<(String, usize)>,
    /// Net names with exactly one terminal — a floating/open net that drives or sinks nothing.
    pub floating_nets: Vec<String>,
    /// Power/ground pins landed on a non-power net (`refdes`, pad index, net) — a likely mis-wire.
    pub power_pin_on_signal: Vec<(String, usize, String)>,
    /// Whether every ERC check passed.
    pub pass: bool,
}

/// Run the netlist ERC: flag unconnected pads, floating (single-terminal) nets, and power pins on
/// a non-power net.
#[must_use]
pub fn erc(
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    symbol_pin_maps: &HashMap<String, PinList, impl BuildHasher>,
) -> ErcReport {
    let mut r = ErcReport::default();
    let mut term_count = vec![0usize; board.nets.len()];
    for c in comps {
        if c.fp >= lib.len() {
            continue;
        }
        let fp = &lib[c.fp];
        let pin_map = symbol_pin_maps.get(&c.refdes);
        for (k, pad) in fp.pads.iter().enumerate() {
            if fp.pad_names.get(k).is_some_and(String::is_empty) {
                continue;
            }
            match c.nets.get(k).copied().flatten() {
                None => {
                    let is_nc = if let Some(pm) = pin_map {
                        if let Some(pad_name) = fp.pad_names.get(k) {
                            if let Some(name) = pm.name_of(pad_name) {
                                name == "NC" || name == "no_connect" || name.starts_with("NC_")
                            } else {
                                true
                            }
                        } else {
                            true
                        }
                    } else {
                        false
                    };
                    let is_allowed_role =
                        matches!(fp.role, Role::ActiveIc | Role::Connector | Role::Power);
                    if !is_nc && !is_allowed_role {
                        r.unconnected_pads.push((c.refdes.clone(), k));
                    }
                }
                Some(n) => {
                    let idx = n.0 as usize;
                    let Some(net) = board.nets.get(idx) else {
                        continue;
                    };
                    term_count[idx] += 1;
                    if pad.power_pin
                        && !matches!(
                            net.class,
                            NetClassKind::Power | NetClassKind::Ground | NetClassKind::Hv
                        )
                    {
                        r.power_pin_on_signal
                            .push((c.refdes.clone(), k, net.name.clone()));
                    }
                }
            }
        }
    }
    for (i, &count) in term_count.iter().enumerate() {
        if count == 1 {
            r.floating_nets.push(board.nets[i].name.clone());
        }
    }
    r.pass = r.unconnected_pads.is_empty()
        && r.floating_nets.is_empty()
        && r.power_pin_on_signal.is_empty();
    r
}
