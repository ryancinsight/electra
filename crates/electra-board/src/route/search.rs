//! Per-net shortest-path search under the negotiated-congestion cost.
//!
//! A multi-source **A\*** grows a net's routed tree: sources are the nodes already in the tree,
//! targets are the net's unconnected terminals. The first target reached is the cheapest one, and
//! its back-traced path is grafted onto the tree.

use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashSet};
use std::hash::BuildHasher;

use super::search_guards::{
    DIAGONAL_VIA_CLEARANCE_BUDGET_NM, diagonal_crosses_foreign_edge,
    diagonal_passes_foreign_track_corner, diagonal_passes_foreign_via_corner,
    via_clips_foreign_diagonal_track,
};
use crate::board::{LayerId, NetClassKind};
use crate::cost::RoutingCost;
use crate::route::grid::{Grid, NO_VIA, NodeId, Step};

/// Flat penalty added to an edge whose outgoing direction forms an **acute angle** (< 90°) with
/// the incoming direction at the expansion node.
const ACUTE_ANGLE_PENALTY: f64 = 0.5;

/// Compute the bend penalty between an incoming step `(dx_in, dy_in)` into a node and an outgoing
/// step `(dx_out, dy_out)` leaving it.
///
/// The interior angle between the two segments is acute (`< 90°`) iff `(-in) · out > 0`,
/// i.e. `dx_in * dx_out + dy_in * dy_out < 0`. Straight continuations (`180°`), gentle 135°
/// obtuse turns (`45°` deflection), and `90°` bends incur zero penalty.
#[inline]
fn bend_penalty(dx_in: i64, dy_in: i64, dx_out: i64, dy_out: i64) -> f64 {
    if dx_in * dx_out + dy_in * dy_out < 0 {
        ACUTE_ANGLE_PENALTY
    } else {
        0.0
    }
}

struct Frontier {
    f: f64,
    g: f64,
    node: NodeId,
}

impl PartialEq for Frontier {
    fn eq(&self, other: &Self) -> bool {
        self.f == other.f && self.g == other.g && self.node == other.node
    }
}
impl Eq for Frontier {}
impl Ord for Frontier {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .f
            .total_cmp(&self.f)
            .then_with(|| self.g.total_cmp(&other.g))
            .then_with(|| other.node.0.cmp(&self.node.0))
    }
}
impl PartialOrd for Frontier {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[inline]
fn heuristic(ix: usize, iy: usize, targets_xy: &[(i32, i32)], diagonal: bool) -> f64 {
    const SQRT2_MINUS_1: f64 = std::f64::consts::SQRT_2 - 1.0;
    let mut best = f64::INFINITY;
    for &(tx, ty) in targets_xy {
        let dx = (tx - ix as i32).unsigned_abs() as f64;
        let dy = (ty - iy as i32).unsigned_abs() as f64;
        let d = if diagonal {
            let (lo, hi) = if dx < dy { (dx, dy) } else { (dy, dx) };
            hi + SQRT2_MINUS_1 * lo
        } else {
            dx + dy
        };
        if d < best {
            best = d;
        }
    }
    if best.is_finite() { best } else { 0.0 }
}

/// Reusable scratch buffers, so the per-iteration search does not reallocate the grid-sized
/// distance/predecessor arrays on every net.
pub struct Scratch {
    dist: Vec<f64>,
    prev: Vec<u32>,
    stamp: Vec<u32>,
    epoch: u32,
    heap: BinaryHeap<Frontier>,
    expansions: usize,
}

const NO_PREV: u32 = u32::MAX;

impl Scratch {
    /// Allocate scratch for a grid of `n` nodes.
    #[must_use]
    pub fn new(n: usize) -> Self {
        Scratch {
            dist: vec![f64::INFINITY; n],
            prev: vec![NO_PREV; n],
            stamp: vec![0; n],
            epoch: 0,
            heap: BinaryHeap::new(),
            expansions: 0,
        }
    }

    /// Nodes settled by the most recent search — the A\* expansion count (for profiling/tests).
    #[must_use]
    pub fn expansions(&self) -> usize {
        self.expansions
    }

    #[inline]
    fn fresh(&mut self, i: usize) -> bool {
        if self.stamp[i] != self.epoch {
            self.stamp[i] = self.epoch;
            self.dist[i] = f64::INFINITY;
            self.prev[i] = NO_PREV;
            true
        } else {
            false
        }
    }
}

/// Grow a net's tree by one terminal: find the cheapest path from any `sources` node to any
/// `targets` node, avoiding `forbidden` nodes (foreign pads) and `via_forbidden` nodes. Returns
/// the path (source-first, inclusive of the reached target), or `None` if no target is reachable.
#[allow(clippy::too_many_arguments)]
pub fn grow_tree(
    grid: &Grid,
    cost: &impl RoutingCost,
    class: NetClassKind,
    net_id: i32,
    sources: &HashSet<NodeId, impl BuildHasher>,
    targets: &HashSet<NodeId, impl BuildHasher>,
    forbidden: &HashSet<NodeId, impl BuildHasher>,
    via_forbidden: &HashSet<NodeId, impl BuildHasher>,
    present_factor: f64,
    scratch: &mut Scratch,
) -> Option<Vec<NodeId>> {
    scratch.epoch = scratch.epoch.wrapping_add(1);
    if scratch.epoch == 0 {
        scratch.stamp.iter_mut().for_each(|s| *s = u32::MAX);
        scratch.epoch = 1;
    }
    scratch.heap.clear();
    scratch.expansions = 0;

    let spec = *grid.spec();
    let diagonal = grid.diagonal_routing();
    let targets_xy: Vec<(i32, i32)> = targets
        .iter()
        .map(|t| {
            let (tx, ty, _) = spec.node_coords(t.0);
            (tx as i32, ty as i32)
        })
        .collect();

    let mut srcs: Vec<NodeId> = sources.iter().copied().collect();
    srcs.sort_unstable();
    for s in srcs {
        scratch.fresh(s.0);
        scratch.dist[s.0] = 0.0;
        let (sx, sy, _) = spec.node_coords(s.0);
        let h = heuristic(sx, sy, &targets_xy, diagonal);
        scratch.heap.push(Frontier {
            f: h,
            g: 0.0,
            node: s,
        });
    }

    let mut nb: Vec<Step> = Vec::with_capacity(10);
    while let Some(Frontier { g: d, node: u, .. }) = scratch.heap.pop() {
        if d > scratch.dist[u.0] {
            continue;
        }
        scratch.expansions += 1;
        if targets.contains(&u) && !sources.contains(&u) {
            return Some(backtrace(u, scratch));
        }

        let (ux, uy, u_layer) = spec.node_coords(u.0);
        let incoming_dir: Option<(i64, i64)> = if scratch.prev[u.0] != NO_PREV {
            let p = scratch.prev[u.0] as usize;
            let (px, py, p_layer) = spec.node_coords(p);
            if p_layer == u_layer {
                Some((ux as i64 - px as i64, uy as i64 - py as i64))
            } else {
                None
            }
        } else {
            None
        };

        grid.neighbors(u, &mut nb);
        for step in &nb {
            let v = step.node;
            if forbidden.contains(&v) {
                continue;
            }
            let owner = grid.via_owner(v);
            if owner != NO_VIA && owner != net_id {
                continue;
            }
            let (ix, iy, layer) = spec.node_coords(v.0);
            if step.via
                && (grid.near_foreign_via(v, net_id)
                    || via_forbidden.contains(&v)
                    || via_clips_foreign_diagonal_track(
                        grid,
                        (ix, iy, layer),
                        net_id,
                        DIAGONAL_VIA_CLEARANCE_BUDGET_NM,
                    ))
            {
                continue;
            }
            if step.diagonal
                && diagonal_crosses_foreign_edge(grid, (ux, uy, u_layer), (ix, iy, layer), net_id)
            {
                continue;
            }
            if step.diagonal
                && diagonal_passes_foreign_via_corner(
                    grid,
                    (ux, uy, u_layer),
                    (ix, iy, layer),
                    net_id,
                )
            {
                continue;
            }
            if step.diagonal
                && diagonal_passes_foreign_track_corner(
                    grid,
                    (ux, uy, u_layer),
                    (ix, iy, layer),
                    net_id,
                )
            {
                continue;
            }
            let pt = spec.point_of(ix, iy);
            let congestion = grid.occupancy(v) as f64 + grid.foreign_halo_load(v, net_id) as f64;
            let present = 1.0 + congestion * present_factor;
            let base = cost.node_base(pt, LayerId(layer as u16), class);
            let physics = base - 1.0;
            let geom = if step.diagonal {
                std::f64::consts::SQRT_2
            } else {
                1.0
            };
            let bend = if let (Some((dx_in, dy_in)), false) = (incoming_dir, step.via) {
                let dx_out = ix as i64 - ux as i64;
                let dy_out = iy as i64 - uy as i64;
                bend_penalty(dx_in, dy_in, dx_out, dy_out)
            } else {
                0.0
            };
            let node_cost = (geom + physics + grid.history(v) as f64) * present;
            let edge = node_cost + bend + if step.via { cost.via_cost(class) } else { 0.0 };
            let nd = d + edge;
            scratch.fresh(v.0);
            if nd < scratch.dist[v.0] {
                scratch.dist[v.0] = nd;
                scratch.prev[v.0] = u.0 as u32;
                let h = heuristic(ix, iy, &targets_xy, diagonal);
                scratch.heap.push(Frontier {
                    f: nd + h,
                    g: nd,
                    node: v,
                });
            }
        }
    }
    None
}

fn backtrace(target: NodeId, scratch: &Scratch) -> Vec<NodeId> {
    let mut path = vec![target];
    let mut cur = target.0;
    while scratch.prev[cur] != NO_PREV {
        cur = scratch.prev[cur] as usize;
        path.push(NodeId(cur));
    }
    path.reverse();
    path
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{GridSpec, Nm, Point};

    struct FlatCost;
    impl RoutingCost for FlatCost {
        fn node_base(&self, _p: Point, _layer: LayerId, _class: NetClassKind) -> f64 {
            1.0
        }
    }

    fn grid_1l(nx: usize, ny: usize) -> Grid {
        let spec = GridSpec {
            nx,
            ny,
            nlayers: 1,
            pitch: Nm::from_mm(1.0),
            origin: Point::default(),
        };
        Grid::new(spec)
    }

    fn grid_pitch(pitch_mm: f64, nx: usize, ny: usize) -> Grid {
        let spec = GridSpec {
            nx,
            ny,
            nlayers: 1,
            pitch: Nm::from_mm(pitch_mm),
            origin: Point::default(),
        };
        Grid::new(spec)
    }

    fn node(grid: &Grid, ix: usize, iy: usize) -> NodeId {
        NodeId(grid.spec().node_index(ix, iy, 0))
    }

    fn route(
        grid: &mut Grid,
        src_ix: usize,
        src_iy: usize,
        tgt_ix: usize,
        tgt_iy: usize,
    ) -> Vec<NodeId> {
        let src = HashSet::from([node(grid, src_ix, src_iy)]);
        let tgt = HashSet::from([node(grid, tgt_ix, tgt_iy)]);
        let mut scratch = Scratch::new(grid.len());
        grow_tree(
            grid,
            &FlatCost,
            NetClassKind::Signal,
            1,
            &src,
            &tgt,
            &HashSet::new(),
            &HashSet::new(),
            0.0,
            &mut scratch,
        )
        .expect("target reachable")
    }

    #[test]
    fn astar_finds_optimal_detour_around_a_wall() {
        let mut grid = grid_1l(11, 11);
        for y in 0..10 {
            grid.block(node(&grid, 5, y));
        }
        let path = route(&mut grid, 0, 5, 10, 5);
        assert_eq!(path[0], node(&grid, 0, 5));
        assert_eq!(*path.last().unwrap(), node(&grid, 10, 5));
        assert_eq!(path.len(), 21);
    }

    #[test]
    fn astar_heuristic_prunes_the_frontier() {
        let grid = grid_1l(40, 40);
        let src = HashSet::from([node(&grid, 0, 0)]);
        let tgt = HashSet::from([node(&grid, 39, 39)]);
        let mut scratch = Scratch::new(grid.len());
        let path = grow_tree(
            &grid,
            &FlatCost,
            NetClassKind::Signal,
            1,
            &src,
            &tgt,
            &HashSet::new(),
            &HashSet::new(),
            0.0,
            &mut scratch,
        )
        .expect("target reachable");
        assert_eq!(path.len(), 79);
        assert!(scratch.expansions() < 40 * 40 * 2 / 5);
    }

    #[test]
    fn straight_diagonal_preferred_over_bent_path() {
        let mut grid = grid_1l(3, 3);
        grid.set_diagonal_routing(true);
        let path = route(&mut grid, 0, 0, 2, 2);
        assert!(path.contains(&node(&grid, 1, 1)));
        assert_eq!(path.len(), 3);
    }

    #[test]
    fn diagonal_versus_via_clearance_fires_on_every_quadrant_pair() {
        let v = (2_usize, 2_usize);
        let pairs = [
            ((v.0 - 1, v.1), (v.0, v.1 + 1)),
            ((v.0, v.1 + 1), (v.0 + 1, v.1)),
            ((v.0 + 1, v.1), (v.0, v.1 - 1)),
            ((v.0, v.1 - 1), (v.0 - 1, v.1)),
        ];
        for (a, b) in pairs {
            let mut grid = grid_pitch(0.5, 5, 5);
            grid.claim(node(&grid, a.0, a.1), 99);
            grid.claim(node(&grid, b.0, b.1), 99);
            assert!(via_clips_foreign_diagonal_track(
                &grid,
                (v.0, v.1, 0),
                1,
                DIAGONAL_VIA_CLEARANCE_BUDGET_NM,
            ));
        }
    }

    #[test]
    fn bend_penalty_penalizes_acute_bends_not_obtuse_135_degree_turns() {
        // Incoming East (+1, 0):
        assert_eq!(bend_penalty(1, 0, 1, 0), 0.0); // 180° straight
        assert_eq!(bend_penalty(1, 0, 1, 1), 0.0); // 135° obtuse bend (45° deflection)
        assert_eq!(bend_penalty(1, 0, 1, -1), 0.0); // 135° obtuse bend
        assert_eq!(bend_penalty(1, 0, 0, 1), 0.0); // 90° bend
        assert_eq!(bend_penalty(1, 0, -1, 1), ACUTE_ANGLE_PENALTY); // 45° acute hairpin
        assert_eq!(bend_penalty(1, 0, -1, -1), ACUTE_ANGLE_PENALTY); // 45° acute hairpin
        assert_eq!(bend_penalty(1, 0, -1, 0), ACUTE_ANGLE_PENALTY); // 0° reversal

        // Incoming NE (+1, +1):
        assert_eq!(bend_penalty(1, 1, 1, 1), 0.0); // 180° straight
        assert_eq!(bend_penalty(1, 1, 1, 0), 0.0); // 135° obtuse bend
        assert_eq!(bend_penalty(1, 1, 0, 1), 0.0); // 135° obtuse bend
        assert_eq!(bend_penalty(1, 1, -1, 1), 0.0); // 90° bend
        assert_eq!(bend_penalty(1, 1, -1, 0), ACUTE_ANGLE_PENALTY); // 45° acute hairpin
        assert_eq!(bend_penalty(1, 1, 0, -1), ACUTE_ANGLE_PENALTY); // 45° acute hairpin

        // End-to-end A* check: a 45°-chamfered path with two 135° obtuse bends (len = 3 + sqrt(2)
        // ≈ 4.414) must beat the 5-step 90° orthogonal path (len = 5.0), and incur zero bend penalty.
        let mut grid = grid_1l(5, 4);
        grid.set_diagonal_routing(true);
        grid.block(node(&grid, 0, 3));
        grid.block(node(&grid, 1, 3));
        grid.block(node(&grid, 2, 3));
        let path = route(&mut grid, 0, 2, 4, 3);
        assert!(
            path.contains(&node(&grid, 3, 3)),
            "135° obtuse chamfer should not incur ACUTE_ANGLE_PENALTY; got {path:?}"
        );
        assert_eq!(path.len(), 5);

        let mut g2 = grid_1l(4, 4);
        g2.set_diagonal_routing(true);
        g2.block(node(&g2, 0, 1));
        g2.block(node(&g2, 1, 1));
        let mut scratch = Scratch::new(g2.len());
        let tgt = node(&g2, 2, 1);
        let p_obtuse = grow_tree(
            &g2,
            &FlatCost,
            NetClassKind::Signal,
            1,
            &HashSet::from([node(&g2, 0, 0)]),
            &HashSet::from([tgt]),
            &HashSet::new(),
            &HashSet::new(),
            0.0,
            &mut scratch,
        )
        .unwrap();
        assert_eq!(p_obtuse, vec![node(&g2, 0, 0), node(&g2, 1, 0), tgt]);
        assert!(
            (scratch.dist[tgt.0] - (1.0 + std::f64::consts::SQRT_2)).abs() < 1e-9,
            "obtuse 135° bend must have 0.0 bend penalty, got dist {}",
            scratch.dist[tgt.0]
        );
    }
}
