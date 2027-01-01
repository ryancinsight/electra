//! Placement-to-routing bridge: build the [`Board`] from placed components, plus the
//! placement-stage keepout, repulsion, and pad-entry helpers.

use crate::geom::MeasuredNm;
use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::board::{Board, NetClassKind, NetId, Pad, Via};
use crate::dfm::{PadEntryAnchor, ResolvedVia, pad_entry_stubs};
use crate::geom::{GridSpec, Nm, Point, mechanical_features};
use crate::place::{Component, FootprintDef, PlaceConfig, Role};
use crate::route::{Grid, NetTerminals, NodeId, PadObstacle};
use crate::rules::{DesignRules, ViaPolicy};

/// Pad pitch (centre-to-centre) at or below which a footprint cannot escape on the top layer and must
/// fan out via-in-pad to an inner layer ([`FootprintDef::needs_escape`]).
const FINE_PITCH_ESCAPE: Nm = Nm(700_000);

/// Distribute multiple instances of the same active-IC footprint into a regular grid spanning the
/// usable board area.
///
/// Only movable [`Role::ActiveIc`] components are redistributed; locked components and non-IC
/// roles keep their caller-specified positions. Groups with a single member are unchanged.
pub fn seed_symmetric_groups(
    comps: &mut [Component],
    lib: &[FootprintDef],
    movable: &[usize],
    cfg: &PlaceConfig,
) {
    let w = cfg.board.0.to_mm();
    let h = cfg.board.1.to_mm();
    let m = cfg.margin.to_mm();

    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &ci in movable {
        if ci >= comps.len() {
            continue;
        }
        if comps[ci].fp < lib.len() && matches!(lib[comps[ci].fp].role, Role::ActiveIc) {
            groups.entry(comps[ci].fp).or_default().push(ci);
        }
    }

    for indices in groups.values() {
        let n = indices.len();
        if n < 2 {
            continue;
        }
        let cols = ((n as f64).sqrt().ceil() as usize).max(1);
        let rows = n.div_ceil(cols);
        let usable_w = (w - 2.0 * m).max(0.0);
        let usable_h = (h - 2.0 * m).max(0.0);
        for (k, &ci) in indices.iter().enumerate() {
            let col = k % cols;
            let row = k / cols;
            let x = m + usable_w * (col as f64 + 0.5) / cols as f64;
            let y = m + usable_h * (row as f64 + 0.5) / rows as f64;
            comps[ci].placement.pos = Point::new(Nm::from_mm(x), Nm::from_mm(y));
        }
    }
}

/// Apply pairwise EMI repulsion between components whose HV and LV pads fall within `coupling`.
pub fn apply_emi_pair_repulsion(
    board: &Board<GridSpec>,
    comps: &mut [Component],
    lib: &[FootprintDef],
    movable: &[usize],
    cfg: &PlaceConfig,
    coupling: Nm,
) {
    let movable_set: BTreeSet<usize> = movable.iter().copied().collect();
    let coupling_nm = coupling.measured();
    let mut delta = vec![(0.0f64, 0.0f64); comps.len()];
    for i in 0..comps.len() {
        if comps[i].fp >= lib.len() {
            continue;
        }
        for j in (i + 1)..comps.len() {
            if comps[j].fp >= lib.len() {
                continue;
            }
            let mut worst = MeasuredNm::ZERO;
            for (pi, _layers_i, ni) in comps[i].placed_pads(lib) {
                let Some(ni) = ni else { continue };
                let hi = matches!(board.class_of(ni), NetClassKind::Hv);
                for (pj, _layers_j, nj) in comps[j].placed_pads(lib) {
                    let Some(nj) = nj else { continue };
                    let hj = matches!(board.class_of(nj), NetClassKind::Hv);
                    if hi == hj {
                        continue;
                    }
                    worst = worst.max(coupling_nm - pi.distance(pj));
                }
            }
            if worst <= MeasuredNm::ZERO {
                continue;
            }
            let ci = comps[i].placement.pos;
            let cj = comps[j].placement.pos;
            let vx = (ci.x.0 - cj.x.0) as f64;
            let vy = (ci.y.0 - cj.y.0) as f64;
            let mag = (vx * vx + vy * vy).sqrt();
            let (ux, uy) = if mag > 1.0 {
                (vx / mag, vy / mag)
            } else {
                (1.0, 0.0)
            };
            let step_mm = worst.to_mm() * 0.5;
            if movable_set.contains(&i) {
                delta[i].0 += ux * step_mm;
                delta[i].1 += uy * step_mm;
            }
            if movable_set.contains(&j) {
                delta[j].0 -= ux * step_mm;
                delta[j].1 -= uy * step_mm;
            }
        }
    }
    for &idx in movable {
        if idx >= comps.len() {
            continue;
        }
        let (dx, dy) = delta[idx];
        if dx == 0.0 && dy == 0.0 {
            continue;
        }
        comps[idx].placement.pos = Point::new(
            comps[idx].placement.pos.x + Nm::from_mm(dx),
            comps[idx].placement.pos.y + Nm::from_mm(dy),
        );
        clamp_component_inside(&mut comps[idx], lib, cfg);
    }
}

fn clamp_component_inside(c: &mut Component, lib: &[FootprintDef], cfg: &PlaceConfig) {
    if c.fp >= lib.len() {
        return;
    }
    let rect = c.courtyard(lib);
    let margin = cfg.margin;
    let min_x = margin + Nm(c.placement.pos.x.0 - rect.min.x.0);
    let max_x = cfg.board.0 - margin - Nm(rect.max.x.0 - c.placement.pos.x.0);
    let min_y = margin + Nm(c.placement.pos.y.0 - rect.min.y.0);
    let max_y = cfg.board.1 - margin - Nm(rect.max.y.0 - c.placement.pos.y.0);
    c.placement.pos.x = Nm(c
        .placement
        .pos
        .x
        .0
        .clamp(min_x.min(max_x).0, max_x.max(min_x).0));
    c.placement.pos.y = Nm(c
        .placement
        .pos
        .y
        .0
        .clamp(min_y.min(max_y).0, max_y.max(min_y).0));
}

/// Block the top-layer cells under each component's body — the courtyard interior, minus a one-cell
/// ring around the component's own pads (the escape region).
pub fn block_component_bodies(
    grid: &mut Grid,
    comps: &[Component],
    lib: &[FootprintDef],
    spec: GridSpec,
    rules: &DesignRules,
) {
    if spec.nx == 0 || spec.ny == 0 || spec.nlayers == 0 || spec.pitch.0 <= 0 {
        return;
    }
    for c in comps {
        if c.fp >= lib.len() {
            continue;
        }
        let fp = &lib[c.fp];
        let rect = c.courtyard(lib);
        let hw = Nm((rect.max.x - rect.min.x).0 / 2);
        let hh = Nm((rect.max.y - rect.min.y).0 / 2);
        let escape = (fp.ball_pitch.is_some()
            || (fp.needs_escape(FINE_PITCH_ESCAPE) && rules.via_policy == ViaPolicy::Hdi))
            && spec.nlayers > 1;
        let pad_cells: Vec<(usize, usize)> = if escape {
            Vec::new()
        } else {
            (0..fp.pads.len())
                .map(|k| spec.cell_of(c.pad_pos(lib, k)))
                .collect()
        };
        for (ix, iy) in spec.cells_in_rect(c.placement.pos, hw, hh) {
            let near_pad = pad_cells.iter().any(|&(px, py)| {
                (px as i64 - ix as i64).abs() <= 1 && (py as i64 - iy as i64).abs() <= 1
            });
            if !near_pad {
                grid.block(NodeId(spec.node_index(ix, iy, 0)));
            }
        }
    }
}

/// Block routing cells under every board mechanical feature (fiducials, mounting holes) on all
/// layers, by its keepout radius.
pub fn block_mechanical(grid: &mut Grid, spec: GridSpec) {
    let w = Nm((spec.nx.saturating_sub(1) as i64) * spec.pitch.0);
    let h = Nm((spec.ny.saturating_sub(1) as i64) * spec.pitch.0);
    for f in mechanical_features(w, h) {
        let r = Nm::from_length(f.keepout()).unwrap_or(Nm(0));
        let center = Point::new(spec.origin.x + f.pos.x, spec.origin.y + f.pos.y);
        for (ix, iy) in spec.cells_in_rect(center, r, r) {
            for layer in 0..spec.nlayers {
                grid.block(NodeId(spec.node_index(ix, iy, layer)));
            }
        }
    }
}

/// Router inputs derived from a placement.
#[derive(Debug, Clone)]
pub struct RoutingInputs {
    /// Per-net logical terminals and their accessible grid nodes.
    pub terminals: Vec<NetTerminals>,
    /// Per-pad foreign-clearance halos.
    pub obstacles: Vec<PadObstacle>,
}

/// Record placed pads on `board` and build the router terminals + pad-clearance halos.
///
/// The halo half-extent is
/// `pad_half + min_clearance + widest_track/2 + clearance_guard`: the guard absorbs
/// grid-to-continuous-geometry error between the router's centreline lattice and exact
/// segment-to-pad DRC.
pub fn place_to_board(
    board: &mut Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
) -> RoutingInputs {
    let spec = board.spec;
    let geometry_guard = Nm::from_mm(0.07);
    let pad_margin_signal = rules.min_clearance + Nm(rules.signal_track.0 / 2) + geometry_guard;
    let pad_margin_hv = rules.min_clearance + Nm(rules.hv_track.0 / 2) + geometry_guard;
    let pad_margin_power = rules.min_clearance + Nm(rules.power_track.0 / 2) + geometry_guard;
    let via_margin = rules.min_clearance + Nm(rules.via_diameter().0 / 2) + geometry_guard;
    let mut terminals: HashMap<NetId, Vec<Vec<NodeId>>> = HashMap::new();
    let mut obstacles: Vec<PadObstacle> = Vec::new();

    let escape_layers: Vec<usize> = if spec.nlayers > 1 {
        (1..spec.nlayers).collect()
    } else {
        vec![0]
    };

    for c in comps {
        if c.fp >= lib.len() {
            continue;
        }
        let fp = &lib[c.fp];
        let mut escape_idx = 0usize;
        for (k, pad) in fp.pads.iter().enumerate() {
            let pos = c.pad_pos(lib, k);
            let net = c.nets.get(k).copied().flatten();
            board.add_pad(Pad {
                pos,
                layers: pad.layers.clone(),
                net,
            });

            let (pw, ph) = c.placement.rot.apply_size(pad.size);
            let through = pad.layers.len() > 1;
            let build_nodes = |margin: Nm| {
                let mut nodes = Vec::new();
                for (cx, cy) in
                    spec.cells_in_rect(pos, Nm(pw.0 / 2) + margin, Nm(ph.0 / 2) + margin)
                {
                    if through {
                        for layer in 0..spec.nlayers {
                            nodes.push(NodeId(spec.node_index(cx, cy, layer)));
                        }
                    } else {
                        for &layer in &pad.layers {
                            if (layer.0 as usize) < spec.nlayers {
                                nodes.push(NodeId(spec.node_index(cx, cy, layer.0 as usize)));
                            }
                        }
                    }
                }
                nodes
            };
            let is_pad_hv = net
                .map(|n| matches!(board.class_of(n), NetClassKind::Hv))
                .unwrap_or(false);
            let pad_margin_creepage = Nm::from_mm(0.60);

            let nodes_signal = build_nodes(pad_margin_signal);
            let nodes_signal_creepage = if is_pad_hv {
                build_nodes(pad_margin_creepage)
            } else {
                nodes_signal.clone()
            };

            let nodes_hv = build_nodes(pad_margin_hv);
            let nodes_hv_creepage = if !is_pad_hv {
                build_nodes(pad_margin_creepage)
            } else {
                nodes_hv.clone()
            };

            let nodes_power = build_nodes(pad_margin_power);
            let nodes_power_creepage = if is_pad_hv {
                build_nodes(pad_margin_creepage)
            } else {
                nodes_power.clone()
            };

            let mut via_keepout = Vec::new();
            for (cx, cy) in
                spec.cells_in_rect(pos, Nm(pw.0 / 2) + via_margin, Nm(ph.0 / 2) + via_margin)
            {
                for layer in 0..spec.nlayers {
                    via_keepout.push(NodeId(spec.node_index(cx, cy, layer)));
                }
            }
            let is_large_pad = pw.to_mm() * ph.to_mm() > 16.0;
            let nodes_shrunken = build_nodes(geometry_guard);
            let same_component_nets: Vec<NetId> = c.nets.iter().filter_map(|&n| n).collect();

            obstacles.push(PadObstacle {
                net,
                same_component_nets,
                nodes_signal,
                nodes_signal_creepage,
                nodes_hv,
                nodes_hv_creepage,
                nodes_power,
                nodes_power_creepage,
                via_keepout,
                drilled: pad.layers.len() > 1,
                nodes_shrunken,
                is_large_pad,
                is_hv_pad: is_pad_hv,
            });

            let Some(n) = net else { continue };
            if spec.nx == 0 || spec.ny == 0 || spec.nlayers == 0 || spec.pitch.0 <= 0 {
                continue;
            }
            let (ix, iy) = spec.cell_of(pos);
            let terminal_group = if through {
                (0..spec.nlayers)
                    .map(|layer| NodeId(spec.node_index(ix, iy, layer)))
                    .collect()
            } else if (fp.ball_pitch.is_some()
                || (fp.needs_escape(FINE_PITCH_ESCAPE) && rules.via_policy == ViaPolicy::Hdi))
                && spec.nlayers > 1
            {
                let inner = escape_layers[escape_idx % escape_layers.len()];
                escape_idx += 1;
                let ResolvedVia {
                    from,
                    to,
                    kind,
                    drill,
                    diameter,
                } = rules.resolve_via(
                    crate::board::LayerId(0),
                    crate::board::LayerId(inner as u16),
                    spec.nlayers,
                );
                board.vias.push(Via {
                    pos: spec.point_of(ix, iy),
                    drill,
                    diameter,
                    net: n,
                    from,
                    to,
                    kind,
                    filled: true,
                });
                vec![NodeId(spec.node_index(ix, iy, inner))]
            } else {
                let layer = pad
                    .layers
                    .first()
                    .map_or(0, |layer| (layer.0 as usize).min(spec.nlayers - 1));
                vec![NodeId(spec.node_index(ix, iy, layer))]
            };
            terminals.entry(n).or_default().push(terminal_group);
        }
    }

    let mut terminals: Vec<NetTerminals> = terminals
        .into_iter()
        .map(|(net, t)| NetTerminals {
            net,
            class: board.class_of(net),
            terminal_groups: t,
        })
        .collect();
    terminals.sort_by_key(|t| t.net.0);

    RoutingInputs {
        terminals,
        obstacles,
    }
}

/// Add short same-net entry stubs from each component pad's exact centre to its snapped grid node,
/// delegating to [`pad_entry_stubs`].
pub fn pad_entry_stubs_for_components(
    board: &mut Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
) -> usize {
    let mut anchors = Vec::new();
    for c in comps {
        if c.fp >= lib.len() {
            continue;
        }
        let fp = &lib[c.fp];
        for (k, pad) in fp.pads.iter().enumerate() {
            anchors.push(PadEntryAnchor {
                pos: c.pad_pos(lib, k),
                size: c.placement.rot.apply_size(pad.size),
                layers: pad.layers.clone(),
                net: c.nets.get(k).copied().flatten(),
            });
        }
    }
    pad_entry_stubs(board, &anchors, rules)
}
