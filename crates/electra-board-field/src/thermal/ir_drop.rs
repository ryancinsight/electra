//! IR-drop solver on a routed power net.

use std::collections::{BTreeMap, HashMap, VecDeque};
use std::f64::consts::PI;

use aequitas::systems::si::quantities::{ElectricConductance, ElectricCurrent, ElectricPotential};
use electra_ac::conductor::Resistivity;
use electra_board::board::{Board, NetId};
use electra_board::geom::{GridSpec, Point};
use electra_network::{RelaxationRow, sweep};

use crate::ampacity::{CopperWeight, track_resistance};

/// Worst-case IR drop on a routed power net.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IrDrop {
    /// The power net analysed.
    pub net: NetId,
    /// Largest node-to-supply voltage drop.
    pub max_drop: ElectricPotential,
}

type NodeKey = (i64, i64, u16);

fn key(p: Point, layer: u16) -> NodeKey {
    (p.x.0, p.y.0, layer)
}

/// Plated via barrel conductance across `layer_hops` layers (IPC-6012 25 µm wall thickness,
/// nominal 0.2 mm dielectric pitch per layer hop).
fn via_conductance(
    drill_m: f64,
    layer_hops: u16,
    resistivity_ohm_m: f64,
    stackup: Option<&electra_board::stackup::Stackup>,
    span: (u16, u16),
) -> ElectricConductance {
    const PLATING_WALL_M: f64 = 25e-6;
    const LAYER_PITCH_M: f64 = 0.2e-3;
    let d = if drill_m.is_finite() && drill_m > 0.0 {
        drill_m
    } else {
        0.2e-3
    };
    let h = stackup
        .and_then(|st| {
            st.span_length(
                electra_board::board::LayerId(span.0),
                electra_board::board::LayerId(span.1),
            )
        })
        .map_or_else(
            || f64::from(layer_hops.max(1)) * LAYER_PITCH_M,
            aequitas::systems::si::quantities::Length::into_base,
        );
    let area = PI * d * PLATING_WALL_M;
    let r = (resistivity_ohm_m * h / area).max(1e-6);
    ElectricConductance::from_base(r.recip())
}

/// Estimate IR drop on `net`: `supply` is the reference node, and `load_current` is split evenly
/// across the reachable net's degree-1 leaf nodes (or across all reachable non-supply nodes on
/// closed rings/meshes with no degree-1 leaves).
///
/// Tracks are kept separate per copper layer and coupled across layers by same-net vias and
/// multi-layer pads. Disconnected copper islands unreachable from `supply` are excluded from the
/// solve so they never diverge.
///
/// Returns `None` if `net` has no routed tracks, `supply` is not on the routed graph, or
/// `load_current` is non-finite.
#[must_use]
pub fn ir_drop(
    board: &Board<GridSpec>,
    net: NetId,
    supply: Point,
    load_current: ElectricCurrent,
    copper: CopperWeight,
    resistivity: Resistivity,
    iters: usize,
) -> Option<IrDrop> {
    ir_drop_impl(
        board,
        net,
        supply,
        load_current,
        copper,
        resistivity,
        iters,
        None,
    )
}

/// [`ir_drop`] with via and plated-pad barrel lengths taken from a typed [`Stackup`]: the barrel
/// length between two copper layers is the stack distance from the top face of the upper layer to
/// the bottom face of the lower one, instead of the nominal 0.2 mm per layer hop. Track resistance
/// on each layer uses that layer's copper thickness from the stackup when it is defined.
///
/// [`Stackup`]: electra_board::stackup::Stackup
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn ir_drop_with_stackup(
    board: &Board<GridSpec>,
    net: NetId,
    supply: Point,
    load_current: ElectricCurrent,
    copper: CopperWeight,
    resistivity: Resistivity,
    iters: usize,
    stackup: &electra_board::stackup::Stackup,
) -> Option<IrDrop> {
    ir_drop_impl(
        board,
        net,
        supply,
        load_current,
        copper,
        resistivity,
        iters,
        Some(stackup),
    )
}

#[allow(clippy::too_many_arguments)]
fn ir_drop_impl(
    board: &Board<GridSpec>,
    net: NetId,
    supply: Point,
    load_current: ElectricCurrent,
    copper: CopperWeight,
    resistivity: Resistivity,
    iters: usize,
    stackup: Option<&electra_board::stackup::Stackup>,
) -> Option<IrDrop> {
    let load_a = load_current.into_base();
    let rho = resistivity.into_base();
    if !load_a.is_finite() || !(rho.is_finite() && rho > 0.0) {
        return None;
    }

    let mut nodes: HashMap<NodeKey, usize> = HashMap::new();
    let mut xy_layers: HashMap<(i64, i64), BTreeMap<u16, usize>> = HashMap::new();
    let mut idx = |k: NodeKey| -> usize {
        let len = nodes.len();
        let id = *nodes.entry(k).or_insert(len);
        xy_layers.entry((k.0, k.1)).or_default().insert(k.2, id);
        id
    };

    let mut edges: Vec<(usize, usize, ElectricConductance)> = Vec::new();
    for t in &board.tracks {
        if t.net != net {
            continue;
        }
        let len = t.start.euclid(t.end);
        if len.into_base() <= 0.0 {
            continue;
        }
        let r = match stackup
            .and_then(|st| st.copper_layer(t.layer))
            .map(|c| c.thickness.into_base())
            .filter(|t| *t > 0.0)
        {
            Some(th) => rho * len.into_base() / (t.width.length().into_base() * th),
            None => track_resistance(len, t.width.length(), copper, resistivity).into_base(),
        };
        if !(r.is_finite() && r > 0.0) {
            continue;
        }
        let g = ElectricConductance::from_base(r.recip());
        let a = idx(key(t.start, t.layer.0));
        let b = idx(key(t.end, t.layer.0));
        edges.push((a, b, g));
    }
    if nodes.is_empty() {
        return None;
    }

    // Couple layers at same-net vias spanning multiple copper layers.
    for v in &board.vias {
        if v.net != net {
            continue;
        }
        let lo = v.from.0.min(v.to.0);
        let hi = v.from.0.max(v.to.0);
        let Some(layers_here) = xy_layers.get(&(v.pos.x.0, v.pos.y.0)) else {
            continue;
        };
        let spanned: Vec<(u16, usize)> = layers_here
            .range(lo..=hi)
            .map(|(&l, &id)| (l, id))
            .collect();
        for pair in spanned.windows(2) {
            let (l0, a) = pair[0];
            let (l1, b) = pair[1];
            let g = via_conductance(
                v.drill.length().into_base(),
                l1 - l0,
                rho,
                stackup,
                (l0, l1),
            );
            edges.push((a, b, g));
        }
    }

    // Couple layers at same-net through-hole / multi-layer pads.
    for pad in &board.pads {
        if pad.net != Some(net) || pad.layers.len() <= 1 {
            continue;
        }
        let Some(layers_here) = xy_layers.get(&(pad.pos.x.0, pad.pos.y.0)) else {
            continue;
        };
        let lo = pad.layers.iter().map(|l| l.0).min().unwrap_or(0);
        let hi = pad.layers.iter().map(|l| l.0).max().unwrap_or(0);
        let spanned: Vec<(u16, usize)> = layers_here
            .range(lo..=hi)
            .map(|(&l, &id)| (l, id))
            .collect();
        for pair in spanned.windows(2) {
            let (l0, a) = pair[0];
            let (l1, b) = pair[1];
            let g = via_conductance(0.5e-3, l1 - l0, rho, stackup, (l0, l1));
            edges.push((a, b, g));
        }
    }

    let n = nodes.len();
    let supply_nodes: Vec<usize> = xy_layers
        .get(&(supply.x.0, supply.y.0))?
        .values()
        .copied()
        .collect();
    if supply_nodes.is_empty() {
        return None;
    }
    let mut is_supply = vec![false; n];
    for &s in &supply_nodes {
        is_supply[s] = true;
    }

    let mut degree = vec![0u32; n];
    let mut gsum = vec![ElectricConductance::default(); n];
    let mut adj_offsets = vec![0usize; n + 1];
    for &(a, b, g) in &edges {
        degree[a] += 1;
        degree[b] += 1;
        gsum[a] += g;
        gsum[b] += g;
        adj_offsets[a + 1] += 1;
        adj_offsets[b + 1] += 1;
    }
    for node in 0..n {
        adj_offsets[node + 1] += adj_offsets[node];
    }
    let adjacency_len = adj_offsets[n];
    let mut adj_neighbours = vec![0usize; adjacency_len];
    let mut adj_weights = vec![ElectricConductance::default(); adjacency_len];
    let mut cursor = adj_offsets[..n].to_vec();
    for &(a, b, g) in &edges {
        adj_neighbours[cursor[a]] = b;
        adj_weights[cursor[a]] = g;
        cursor[a] += 1;
        adj_neighbours[cursor[b]] = a;
        adj_weights[cursor[b]] = g;
        cursor[b] += 1;
    }

    // BFS from supply reference nodes so disconnected copper islands are excluded.
    let mut reachable = vec![false; n];
    let mut queue = VecDeque::new();
    for &s in &supply_nodes {
        reachable[s] = true;
        queue.push_back(s);
    }
    while let Some(u) = queue.pop_front() {
        for &nb in &adj_neighbours[adj_offsets[u]..adj_offsets[u + 1]] {
            if !reachable[nb] {
                reachable[nb] = true;
                queue.push_back(nb);
            }
        }
    }

    let mut sinks: Vec<usize> = (0..n)
        .filter(|&i| reachable[i] && !is_supply[i] && degree[i] <= 1)
        .collect();
    if sinks.is_empty() {
        // Closed ring / mesh with no degree-1 leaves: distribute load across all reachable
        // non-supply nodes.
        sinks = (0..n).filter(|&i| reachable[i] && !is_supply[i]).collect();
    }
    let per_sink = if sinks.is_empty() {
        ElectricCurrent::default()
    } else {
        ElectricCurrent::from_base(load_a.abs() / sinks.len() as f64)
    };
    let mut inj = vec![ElectricCurrent::default(); n];
    for &s in &sinks {
        inj[s] = -per_sink;
    }

    let mut v = vec![ElectricPotential::default(); n];
    for _ in 0..iters {
        let rows = (0..n)
            .filter(|&i| reachable[i] && !is_supply[i] && gsum[i].into_base() > 0.0)
            .map(|i| {
                let range = adj_offsets[i]..adj_offsets[i + 1];
                RelaxationRow {
                    node: i,
                    diagonal: gsum[i],
                    source: inj[i],
                    neighbours: adj_neighbours[range.clone()]
                        .iter()
                        .copied()
                        .zip(adj_weights[range].iter().copied()),
                }
            });
        sweep(&mut v, rows);
    }

    let max_drop_v = v
        .iter()
        .enumerate()
        .filter(|&(i, _)| reachable[i])
        .map(|(_, potential)| -potential.into_base())
        .fold(0.0_f64, f64::max);
    Some(IrDrop {
        net,
        max_drop: ElectricPotential::from_base(max_drop_v),
    })
}

#[cfg(test)]
mod stackup_tests {
    use super::*;
    use electra_board::board::{LayerId, NetClassKind, Track, Via, ViaKind};
    use electra_board::geom::Nm;
    use electra_board::stackup::Stackup;

    #[test]
    fn stackup_via_length_and_layer_copper_change_drop() {
        let spec = GridSpec {
            nx: 20,
            ny: 4,
            nlayers: 4,
            pitch: Nm(1_000_000),
            origin: Point::new(Nm(0), Nm(0)),
        };
        let mut b = Board::new(spec);
        let n = b.add_net("VDD", NetClassKind::Power);
        let p = |x: i64| Point::new(Nm(x * 1_000_000), Nm(1_000_000));
        for (layer, x0) in [(0u16, 0i64), (3, 5)] {
            for k in 0..5 {
                b.tracks.push(Track {
                    start: p(x0 + k),
                    end: p(x0 + k + 1),
                    width: Nm(250_000),
                    layer: LayerId(layer),
                    net: n,
                });
            }
        }
        b.vias.push(Via {
            pos: p(5),
            drill: Nm(300_000),
            diameter: Nm(600_000),
            net: n,
            from: LayerId(0),
            to: LayerId(3),
            kind: ViaKind::Through,
            filled: false,
        });
        let cu = CopperWeight::from_oz_per_ft2(1.0);
        let rho = electra_ac::conductor::ANNEALED_COPPER_RESISTIVITY;
        let i = ElectricCurrent::from_base(1.0);
        let base = ir_drop(&b, n, p(0), i, cu, rho, 20_000)
            .unwrap()
            .max_drop
            .into_base();
        let st = Stackup::standard_four_layer();
        let with = ir_drop_with_stackup(&b, n, p(0), i, cu, rho, 20_000, &st)
            .unwrap()
            .max_drop
            .into_base();
        assert!(base > 0.0 && with > 0.0);
        // Outer copper is 1 oz in both; the through via spans ~1.57 mm in the stackup versus
        // 3 × 0.2 mm nominal, so the stackup drop is larger.
        assert!(with > base, "with={with} base={base}");
    }
}
