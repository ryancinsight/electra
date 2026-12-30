//! The routing resource model: per-node occupancy, congestion history, and adjacency.
//!
//! Each grid node is a routing resource with unit capacity. Negotiated-congestion routing lets
//! nets temporarily exceed capacity (sharing), then charges progressively for it via the present
//! and history terms until the routing is legal (every node at or under capacity).

use crate::geom::{GridSpec, Nm};
use std::collections::HashMap;

/// A flat grid-node index `(ix, iy, layer)` packed by [`GridSpec::node_index`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct NodeId(pub usize);

/// Unit capacity of a routing node (one net per cell per layer).
pub(crate) const CAPACITY: u16 = 1;

/// A move from one node to an adjacent node.
#[derive(Debug, Clone, Copy)]
pub struct Step {
    /// The neighbour reached.
    pub node: NodeId,
    /// Whether the move is a layer transition (a via).
    pub via: bool,
    /// Whether this move is a diagonal (NE/NW/SE/SW) in-plane move.
    pub diagonal: bool,
}

/// The routing grid and its mutable congestion state.
#[derive(Debug, Clone)]
pub struct Grid {
    spec: GridSpec,
    occ: Vec<u16>,
    hist: Vec<f32>,
    blocked: Vec<bool>,
    owner: Vec<i32>,
    /// Multi-occupant net list for overused nodes (`occ >= 2`), kept sparse so legal
    /// single-occupant nodes pay zero overhead.
    extra_owners: HashMap<usize, Vec<i32>>,
    clearance_radius: usize,
    via_owner: Vec<i32>,
    via_clearance_limit: Option<Nm>,
    diagonal_routing: bool,
}

/// Sentinel for "no via in this column".
pub(crate) const NO_VIA: i32 = -1;
/// Sentinel for "no net owns this node".
pub(crate) const NO_OWNER: i32 = -1;

impl Grid {
    /// Build an empty grid (no occupancy, no history, nothing blocked) over a spec.
    #[must_use]
    pub fn new(spec: GridSpec) -> Self {
        let n = spec.len();
        Grid {
            spec,
            occ: vec![0; n],
            hist: vec![0.0; n],
            blocked: vec![false; n],
            owner: vec![NO_OWNER; n],
            extra_owners: HashMap::new(),
            clearance_radius: 0,
            via_owner: vec![NO_VIA; spec.nx * spec.ny],
            via_clearance_limit: None,
            diagonal_routing: false,
        }
    }

    /// Set the width-aware-clearance halo radius (cells a foreign net's copper must stay away from
    /// each routed cell, in-plane on the same layer).
    pub fn set_clearance_radius(&mut self, radius: usize) {
        self.clearance_radius = radius;
    }

    /// The clearance halo radius in cells (`0` ⇒ pitch is the clearance quantum).
    #[must_use]
    pub fn clearance_radius(&self) -> usize {
        self.clearance_radius
    }

    /// Set the Euclidean via-to-via clearance limit.
    pub fn set_via_clearance_limit(&mut self, limit: Nm) {
        self.via_clearance_limit = Some(limit);
    }

    /// Enable or disable diagonal (45°) in-plane routing moves.
    pub fn set_diagonal_routing(&mut self, enabled: bool) {
        self.diagonal_routing = enabled;
    }

    /// Whether diagonal (45°) in-plane moves are enabled.
    #[must_use]
    pub fn diagonal_routing(&self) -> bool {
        self.diagonal_routing
    }

    /// Net id owning a routed node, or `-1` when the node is empty.
    #[inline]
    #[must_use]
    pub fn owner(&self, node: NodeId) -> i32 {
        self.owner[node.0]
    }

    #[inline]
    fn has_owner(&self, idx: usize, net: i32) -> bool {
        let occ = self.occ[idx];
        if occ == 0 {
            return false;
        }
        if occ == 1 {
            return self.owner[idx] == net;
        }
        if let Some(list) = self.extra_owners.get(&idx) {
            list.contains(&net)
        } else {
            self.owner[idx] == net
        }
    }

    #[inline]
    fn has_foreign_occupant(&self, idx: usize, net: i32) -> bool {
        let occ = self.occ[idx];
        if occ == 0 {
            return false;
        }
        if occ == 1 {
            let owner = self.owner[idx];
            return owner != net && owner != NO_OWNER;
        }
        if let Some(list) = self.extra_owners.get(&idx) {
            list.iter().any(|&o| o != net && o != NO_OWNER)
        } else {
            let owner = self.owner[idx];
            owner != net && owner != NO_OWNER
        }
    }

    /// Whether `node` has at least one occupant belonging to a net other than `net`.
    #[inline]
    #[must_use]
    pub(crate) fn has_foreign_owner(&self, node: NodeId, net: i32) -> bool {
        self.has_foreign_occupant(node.0, net)
    }

    /// Whether `a` and `b` share at least one common occupant belonging to a net other than `net`.
    #[inline]
    #[must_use]
    pub(crate) fn shares_foreign_owner(&self, a: NodeId, b: NodeId, net: i32) -> bool {
        let occ_a = self.occ[a.0];
        if occ_a == 0 || self.occ[b.0] == 0 {
            return false;
        }
        if occ_a == 1 {
            let oa = self.owner[a.0];
            return oa != NO_OWNER && oa != net && self.has_owner(b.0, oa);
        }
        if let Some(list_a) = self.extra_owners.get(&a.0) {
            list_a
                .iter()
                .any(|&oa| oa != NO_OWNER && oa != net && self.has_owner(b.0, oa))
        } else {
            let oa = self.owner[a.0];
            oa != NO_OWNER && oa != net && self.has_owner(b.0, oa)
        }
    }

    /// How much **foreign** copper sits inside this node's clearance halo: the count of cells within
    /// `clearance_radius` (Chebyshev, in-plane on the node's layer, excluding the node itself) that
    /// are occupied by a net other than `net`.
    #[inline]
    #[must_use]
    pub fn foreign_halo_load(&self, node: NodeId, net: i32) -> u32 {
        let r = self.clearance_radius;
        if r == 0 {
            return 0;
        }
        let (ix, iy, layer) = self.spec.node_coords(node.0);
        let (nx, ny) = (self.spec.nx as i64, self.spec.ny as i64);
        let (r, ix, iy) = (r as i64, ix as i64, iy as i64);
        let mut load = 0;
        for dy in -r..=r {
            let cy = iy + dy;
            if cy < 0 || cy >= ny {
                continue;
            }
            for dx in -r..=r {
                if dx == 0 && dy == 0 {
                    continue;
                }
                let cx = ix + dx;
                if cx < 0 || cx >= nx {
                    continue;
                }
                let idx = self.spec.node_index(cx as usize, cy as usize, layer);
                if self.has_foreign_occupant(idx, net) {
                    load += 1;
                }
            }
        }
        load
    }

    /// In-plane column index `iy * nx + ix` of a node.
    #[inline]
    #[must_use]
    pub fn column_of(&self, node: NodeId) -> usize {
        let (ix, iy, _) = self.spec.node_coords(node.0);
        iy * self.spec.nx + ix
    }

    /// The net owning a via in a node's column, or `-1` if none.
    #[inline]
    #[must_use]
    pub fn via_owner(&self, node: NodeId) -> i32 {
        self.via_owner[self.column_of(node)]
    }

    /// Whether placing a via at `node`'s column would violate via-to-via clearance against a
    /// foreign net's via.
    #[inline]
    #[must_use]
    pub fn near_foreign_via(&self, node: NodeId, net: i32) -> bool {
        let (ix, iy, _) = self.spec.node_coords(node.0);
        let (nx, ny) = (self.spec.nx as i64, self.spec.ny as i64);
        if let Some(limit) = self.via_clearance_limit {
            let pitch = self.spec.pitch;
            let limit_nm = limit.0 as i128;
            let pitch_nm = pitch.0 as i128;
            let limit_sq = limit_nm * limit_nm;
            let r_cells = ((limit_nm as f64) / (pitch_nm as f64)).ceil() as i64;
            for dy in -r_cells..=r_cells {
                for dx in -r_cells..=r_cells {
                    let (cx, cy) = (ix as i64 + dx, iy as i64 + dy);
                    if cx >= 0 && cx < nx && cy >= 0 && cy < ny {
                        let owner = self.via_owner[cy as usize * self.spec.nx + cx as usize];
                        if owner != NO_VIA && owner != net {
                            let dist_sq = (dx as i128 * pitch_nm) * (dx as i128 * pitch_nm)
                                + (dy as i128 * pitch_nm) * (dy as i128 * pitch_nm);
                            if dist_sq < limit_sq {
                                return true;
                            }
                        }
                    }
                }
            }
            false
        } else {
            for (dx, dy) in [(0i64, 0i64), (1, 0), (-1, 0), (0, 1), (0, -1)] {
                let (cx, cy) = (ix as i64 + dx, iy as i64 + dy);
                if cx >= 0 && cx < nx && cy >= 0 && cy < ny {
                    let owner = self.via_owner[cy as usize * self.spec.nx + cx as usize];
                    if owner != NO_VIA && owner != net {
                        return true;
                    }
                }
            }
            false
        }
    }

    /// Record that `net` placed a via in this node's column.
    #[inline]
    pub fn set_via(&mut self, node: NodeId, net: i32) {
        let c = self.column_of(node);
        self.via_owner[c] = net;
    }

    /// Clear a via record from a node's column.
    #[inline]
    pub fn clear_via(&mut self, node: NodeId) {
        let c = self.column_of(node);
        self.via_owner[c] = NO_VIA;
    }

    /// The grid specification.
    #[must_use]
    pub fn spec(&self) -> &GridSpec {
        &self.spec
    }

    /// Number of nodes.
    #[must_use]
    pub fn len(&self) -> usize {
        self.occ.len()
    }

    /// Whether the grid is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.occ.is_empty()
    }

    /// Mark a node as a hard keepout (e.g. a foreign-net pad or a board cut-out).
    pub fn block(&mut self, node: NodeId) {
        self.blocked[node.0] = true;
    }

    /// Reserve a copper-free margin around the board outline: block every cell whose centre lies
    /// within `margin` of any board edge, on every layer.
    pub fn reserve_edge(&mut self, margin: Nm) {
        let pitch = self.spec.pitch.0;
        if pitch <= 0 || margin.0 <= 0 {
            return;
        }
        let mc = ((margin.0 + pitch - 1) / pitch) as usize;
        if mc == 0 {
            return;
        }
        for layer in 0..self.spec.nlayers {
            for iy in 0..self.spec.ny {
                let edge_y = iy < mc || iy + mc >= self.spec.ny;
                for ix in 0..self.spec.nx {
                    if edge_y || ix < mc || ix + mc >= self.spec.nx {
                        let n = self.spec.node_index(ix, iy, layer);
                        self.blocked[n] = true;
                    }
                }
            }
        }
    }

    /// Whether a node is a hard keepout.
    #[must_use]
    pub fn is_blocked(&self, node: NodeId) -> bool {
        self.blocked[node.0]
    }

    /// Current occupancy of a node.
    #[inline]
    #[must_use]
    pub fn occupancy(&self, node: NodeId) -> u16 {
        self.occ[node.0]
    }

    /// Over-capacity amount of a node (`0` when legal).
    #[inline]
    #[must_use]
    pub fn overuse(&self, node: NodeId) -> u16 {
        self.occ[node.0].saturating_sub(CAPACITY)
    }

    /// History cost accumulated on a node.
    #[inline]
    #[must_use]
    pub fn history(&self, node: NodeId) -> f32 {
        self.hist[node.0]
    }

    /// Claim one unit of a node for `net`, recording it as an owner of the node.
    #[inline]
    pub fn claim(&mut self, node: NodeId, net: i32) {
        let idx = node.0;
        let prev = self.occ[idx];
        if prev == 0 {
            self.occ[idx] = 1;
            self.owner[idx] = net;
        } else {
            let first = self.owner[idx];
            let entry = self.extra_owners.entry(idx).or_insert_with(|| vec![first]);
            entry.push(net);
            self.occ[idx] = prev + 1;
            self.owner[idx] = net;
        }
    }

    /// Release one unit of a node previously claimed (LIFO); restores the previous owner when
    /// occupancy drops to `1` and clears ownership once the node is empty.
    #[inline]
    pub fn release(&mut self, node: NodeId) {
        let idx = node.0;
        if self.occ[idx] == 0 {
            return;
        }
        self.occ[idx] -= 1;
        if self.occ[idx] == 0 {
            self.owner[idx] = NO_OWNER;
            self.extra_owners.remove(&idx);
        } else if let Some(list) = self.extra_owners.get_mut(&idx) {
            list.pop();
            if self.occ[idx] == 1 {
                let remaining = list.first().copied().unwrap_or(NO_OWNER);
                self.owner[idx] = remaining;
                self.extra_owners.remove(&idx);
            } else {
                self.owner[idx] = list.last().copied().unwrap_or(NO_OWNER);
            }
        }
    }

    /// Release one unit of a node claimed by a specific `net`, restoring the true remaining
    /// owner regardless of claim/release order.
    #[inline]
    pub(crate) fn release_net(&mut self, node: NodeId, net: i32) {
        let idx = node.0;
        if self.occ[idx] == 0 {
            return;
        }
        self.occ[idx] -= 1;
        if self.occ[idx] == 0 {
            self.owner[idx] = NO_OWNER;
            self.extra_owners.remove(&idx);
        } else if let Some(list) = self.extra_owners.get_mut(&idx) {
            if let Some(pos) = list.iter().rposition(|&o| o == net) {
                list.swap_remove(pos);
            } else {
                list.pop();
            }
            if self.occ[idx] == 1 {
                let remaining = list.first().copied().unwrap_or(NO_OWNER);
                self.owner[idx] = remaining;
                self.extra_owners.remove(&idx);
            } else {
                self.owner[idx] = list.last().copied().unwrap_or(NO_OWNER);
            }
        }
    }

    /// Add `delta` to a node's history cost.
    #[inline]
    pub fn bump_history(&mut self, node: NodeId, delta: f32) {
        self.hist[node.0] += delta;
    }

    /// Total number of distinct over-capacity nodes — the legality metric (`0` ⇒ legal).
    #[must_use]
    pub fn overused_nodes(&self) -> usize {
        self.occ.iter().filter(|&&o| o > CAPACITY).count()
    }

    /// Compute a per-node over-capacity or halo-clearance flag vector.
    #[must_use]
    pub fn overuse_bitset(&self) -> Vec<bool> {
        (0..self.occ.len())
            .map(|i| {
                let overuse = self.occ[i] > CAPACITY;
                let clearance_bad = self.clearance_radius > 0
                    && self.occ[i] > 0
                    && self.foreign_halo_load(NodeId(i), self.owner[i]) > 0;
                overuse || clearance_bad
            })
            .collect()
    }

    /// Per-iteration PathFinder history update with optional decay on cleared nodes.
    /// Returns the count of distinct illegal nodes (`0` ⇒ the routing is legal).
    pub fn accumulate_history(&mut self, gain: f32, decay: f32) -> usize {
        let mut count = 0;
        for i in 0..self.occ.len() {
            let overuse = self.occ[i].saturating_sub(CAPACITY);
            let clearance_bad = self.clearance_radius > 0
                && self.occ[i] > 0
                && self.foreign_halo_load(NodeId(i), self.owner[i]) > 0;
            if overuse > 0 || clearance_bad {
                let pressure = overuse.max(clearance_bad as u16);
                self.hist[i] += gain * pressure as f32;
                count += 1;
            } else if decay > 0.0 {
                self.hist[i] *= 1.0 - decay;
            }
        }
        count
    }

    /// Per in-plane column `(ix, iy)`, the total negotiated-congestion history summed over layers.
    #[must_use]
    pub fn congestion_field(&self) -> Vec<f32> {
        let mut f = vec![0.0f32; self.spec.nx * self.spec.ny];
        for node in 0..self.hist.len() {
            let (ix, iy, _) = self.spec.node_coords(node);
            f[iy * self.spec.nx + ix] += self.hist[node];
        }
        f
    }

    /// Adjacency: the in-plane 4-neighbourhood plus the two inter-layer via moves (and four 45°
    /// diagonal moves when `diagonal_routing` is enabled). Blocked nodes are omitted.
    pub fn neighbors(&self, node: NodeId, out: &mut Vec<Step>) {
        out.clear();
        let (ix, iy, layer) = self.spec.node_coords(node.0);
        if ix + 1 < self.spec.nx {
            self.push(self.spec.node_index(ix + 1, iy, layer), false, false, out);
        }
        if ix > 0 {
            self.push(self.spec.node_index(ix - 1, iy, layer), false, false, out);
        }
        if iy + 1 < self.spec.ny {
            self.push(self.spec.node_index(ix, iy + 1, layer), false, false, out);
        }
        if iy > 0 {
            self.push(self.spec.node_index(ix, iy - 1, layer), false, false, out);
        }
        if layer + 1 < self.spec.nlayers {
            self.push(self.spec.node_index(ix, iy, layer + 1), true, false, out);
        }
        if layer > 0 {
            self.push(self.spec.node_index(ix, iy, layer - 1), true, false, out);
        }
        if self.diagonal_routing {
            if ix + 1 < self.spec.nx && iy + 1 < self.spec.ny {
                self.push(
                    self.spec.node_index(ix + 1, iy + 1, layer),
                    false,
                    true,
                    out,
                );
            }
            if ix + 1 < self.spec.nx && iy > 0 {
                self.push(
                    self.spec.node_index(ix + 1, iy - 1, layer),
                    false,
                    true,
                    out,
                );
            }
            if ix > 0 && iy + 1 < self.spec.ny {
                self.push(
                    self.spec.node_index(ix - 1, iy + 1, layer),
                    false,
                    true,
                    out,
                );
            }
            if ix > 0 && iy > 0 {
                self.push(
                    self.spec.node_index(ix - 1, iy - 1, layer),
                    false,
                    true,
                    out,
                );
            }
        }
    }

    fn push(&self, idx: usize, via: bool, diagonal: bool, out: &mut Vec<Step>) {
        if !self.blocked[idx] {
            out.push(Step {
                node: NodeId(idx),
                via,
                diagonal,
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interior_node_has_four_planar_and_two_via_neighbours() {
        let spec =
            GridSpec::cover(Nm::from_mm(4.0), Nm::from_mm(4.0), Nm::from_mm(1.0), 4).unwrap();
        let g = Grid::new(spec);
        let mid = NodeId(spec.node_index(2, 2, 1));
        let mut nb = Vec::new();
        g.neighbors(mid, &mut nb);
        assert_eq!(nb.iter().filter(|s| !s.via && !s.diagonal).count(), 4);
        assert_eq!(nb.iter().filter(|s| s.via).count(), 2);
    }

    #[test]
    fn blocked_neighbour_is_not_enumerated() {
        let spec =
            GridSpec::cover(Nm::from_mm(4.0), Nm::from_mm(4.0), Nm::from_mm(1.0), 1).unwrap();
        let mut g = Grid::new(spec);
        let center = NodeId(spec.node_index(2, 2, 0));
        let right = NodeId(spec.node_index(3, 2, 0));
        g.block(right);
        let mut nb = Vec::new();
        g.neighbors(center, &mut nb);
        assert!(!nb.iter().any(|s| s.node == right));
    }

    #[test]
    fn reserve_edge_blocks_the_perimeter_ring() {
        let spec =
            GridSpec::cover(Nm::from_mm(5.0), Nm::from_mm(5.0), Nm::from_mm(0.5), 2).unwrap();
        let mut g = Grid::new(spec);
        g.reserve_edge(Nm::from_mm(1.0));
        for layer in 0..spec.nlayers {
            assert!(g.is_blocked(NodeId(spec.node_index(0, 0, layer))));
            assert!(g.is_blocked(NodeId(spec.node_index(1, 3, layer))));
            assert!(g.is_blocked(NodeId(spec.node_index(spec.nx - 1, 2, layer))));
        }
        assert!(!g.is_blocked(NodeId(spec.node_index(spec.nx / 2, spec.ny / 2, 0))));
        let mut nb = Vec::new();
        g.neighbors(NodeId(spec.node_index(2, 2, 0)), &mut nb);
        assert!(nb.iter().all(|s| !g.is_blocked(s.node)));
    }

    #[test]
    fn diagonal_routing_adds_four_diagonal_neighbours() {
        let spec =
            GridSpec::cover(Nm::from_mm(4.0), Nm::from_mm(4.0), Nm::from_mm(1.0), 1).unwrap();
        let mut g = Grid::new(spec);
        let mid = NodeId(spec.node_index(2, 2, 0));
        let mut nb = Vec::new();
        g.neighbors(mid, &mut nb);
        assert_eq!(nb.iter().filter(|s| s.diagonal).count(), 0);

        g.set_diagonal_routing(true);
        g.neighbors(mid, &mut nb);
        assert_eq!(nb.iter().filter(|s| !s.via && !s.diagonal).count(), 4);
        assert_eq!(nb.iter().filter(|s| s.diagonal).count(), 4);
    }

    #[test]
    fn accumulate_history_decays_cleared_nodes() {
        let spec =
            GridSpec::cover(Nm::from_mm(2.0), Nm::from_mm(2.0), Nm::from_mm(1.0), 1).unwrap();
        let mut g = Grid::new(spec);
        let n = NodeId(0);
        g.claim(n, 0);
        g.claim(n, 1);
        assert_eq!(g.overuse(n), 1);
        g.accumulate_history(1.0, 0.1);
        let h_after_overuse = g.history(n);
        assert!(h_after_overuse > 0.0);
        g.release(n);
        g.accumulate_history(1.0, 0.1);
        let h_after_decay = g.history(n);
        assert!(h_after_decay < h_after_overuse);
        g.accumulate_history(1.0, 0.0);
        assert_eq!(g.history(n), h_after_decay);
    }

    #[test]
    fn release_restores_remaining_owner_and_foreign_halo_load() {
        let spec =
            GridSpec::cover(Nm::from_mm(3.0), Nm::from_mm(3.0), Nm::from_mm(1.0), 1).unwrap();
        let mut g = Grid::new(spec);
        g.set_clearance_radius(1);
        let n = NodeId(spec.node_index(1, 1, 0));
        let adj = NodeId(spec.node_index(2, 1, 0));

        // LIFO release: claim A(1), claim B(2), release B -> owner must revert to A(1).
        g.claim(n, 1);
        g.claim(n, 2);
        // While both occupy `n`, net 2 still sees foreign net 1 in halo.
        assert_eq!(g.foreign_halo_load(adj, 2), 1);
        g.release(n);
        assert_eq!(g.occupancy(n), 1);
        assert_eq!(g.owner(n), 1);
        assert_eq!(g.foreign_halo_load(adj, 2), 1);
        assert_eq!(g.foreign_halo_load(adj, 1), 0);
        g.release(n);
        assert_eq!(g.owner(n), NO_OWNER);

        // Non-LIFO release_net: claim A(1), claim B(2), release A(1) -> owner must remain B(2).
        g.claim(n, 1);
        g.claim(n, 2);
        g.release_net(n, 1);
        assert_eq!(g.occupancy(n), 1);
        assert_eq!(g.owner(n), 2);
        assert_eq!(g.foreign_halo_load(adj, 1), 1);
        assert_eq!(g.foreign_halo_load(adj, 2), 0);
        g.release_net(n, 2);
        assert_eq!(g.occupancy(n), 0);
        assert_eq!(g.owner(n), NO_OWNER);
    }
}
