//! The negotiated-congestion routing loop (PathFinder).
//!
//! Nets negotiate shared grid nodes through iterative rip-up and re-route: each iteration raises
//! the cost of over-capacity nodes via accumulated history and an escalating present factor, until
//! no node exceeds capacity (legal routing).

use std::collections::HashSet;

use crate::board::{NetClassKind, NetId};
use crate::cost::RoutingCost;
use crate::route::emission::{via_nodes, via_shadow_nodes};
use crate::route::grid::{Grid, NodeId};

/// A foreign-pad clearance halo: the grid nodes that nets *other than* `net` must keep out of so
/// their copper holds clearance from this pad's physical extent.
#[derive(Debug, Clone)]
pub struct PadObstacle {
    /// The net that owns the pad (`None` for an unconnected pad — keepout for every net).
    pub net: Option<NetId>,
    /// Nets belonging to the same component as this pad, exempt from creepage rules against it.
    pub same_component_nets: Vec<NetId>,
    /// Track-clearance halo for low-voltage signal nets (normal clearance).
    pub nodes_signal: Vec<NodeId>,
    /// Creepage track-clearance halo for low-voltage signal nets.
    pub nodes_signal_creepage: Vec<NodeId>,
    /// Track-clearance halo for high-voltage nets (normal clearance).
    pub nodes_hv: Vec<NodeId>,
    /// Creepage track-clearance halo for high-voltage nets.
    pub nodes_hv_creepage: Vec<NodeId>,
    /// Track-clearance halo for power rails (normal clearance).
    pub nodes_power: Vec<NodeId>,
    /// Creepage track-clearance halo for power rails.
    pub nodes_power_creepage: Vec<NodeId>,
    /// Wider via keepout: nodes a foreign *via* must avoid (annular ring > track width).
    pub via_keepout: Vec<NodeId>,
    /// Whether this pad is *drilled* (thru-hole). Drilled pad via keepout applies to all nets.
    pub drilled: bool,
    /// Shrunken keepout halo for unconnected or large/thermal pads (geometry guard only).
    pub nodes_shrunken: Vec<NodeId>,
    /// Whether this pad belongs to an HV (`NetClassKind::Hv`) net.
    pub is_hv_pad: bool,
    /// Whether this pad has a large area (> 16 mm²).
    pub is_large_pad: bool,
}

/// A net's routing job: its electrical class and the grid nodes its pads map to.
#[derive(Debug, Clone)]
pub struct NetTerminals {
    /// The net being routed.
    pub net: NetId,
    /// Electrical class (drives cost and track width).
    pub class: NetClassKind,
    /// Logical terminals the net must connect. Each inner vector is one pad's equivalent access
    /// nodes.
    pub terminal_groups: Vec<Vec<NodeId>>,
}

/// A routed net: the set of grid nodes it occupies and the edges (consecutive node pairs) that
/// form its tree.
#[derive(Debug, Clone, Default)]
pub struct NetRoute {
    /// Distinct nodes the net occupies (claimed for congestion accounting).
    pub nodes: Vec<NodeId>,
    /// Tree edges as `(from, to)` node pairs.
    pub edges: Vec<(NodeId, NodeId)>,
    /// Whether every terminal was connected.
    pub connected: bool,
}

/// Tunable schedule for the PathFinder negotiation loop.
#[derive(Debug, Clone, Copy)]
pub struct PathFinderParams {
    /// Maximum negotiation iterations before giving up.
    pub max_iter: usize,
    /// Initial present-congestion factor.
    pub present0: f64,
    /// Per-iteration multiplier on the present-congestion factor (escalation).
    pub present_mul: f64,
    /// History accumulation gain per iteration.
    pub history_gain: f32,
    /// Per-iteration fractional decay applied to the history of nodes that are no longer
    /// over-capacity (`0.0` disables decay).
    pub history_decay: f32,
}

impl Default for PathFinderParams {
    fn default() -> Self {
        PathFinderParams {
            max_iter: 40,
            present0: 0.5,
            present_mul: 1.6,
            history_gain: 0.5,
            history_decay: 0.05,
        }
    }
}

fn route_priority(class: NetClassKind) -> u8 {
    match class {
        NetClassKind::Hv => 0,
        NetClassKind::Signal => 1,
        NetClassKind::Power => 2,
        NetClassKind::Ground => 3,
    }
}

/// Outcome of a routing run.
#[derive(Debug, Clone)]
pub struct RouteOutcome {
    /// One route per input net (same order).
    pub routes: Vec<NetRoute>,
    /// Whether the routing is legal: no grid node exceeds capacity.
    pub legal: bool,
    /// Whether every net connected all its terminals.
    pub complete: bool,
    /// Number of over-capacity nodes remaining (`0` when `legal`).
    pub overused_nodes: usize,
    /// Iterations actually run.
    pub iterations: usize,
}

/// The router: owns the grid resource model and the (physics-guided) cost.
pub struct Router<C: RoutingCost> {
    pub(super) grid: Grid,
    pub(super) cost: C,
    pub(super) params: PathFinderParams,
}

impl<C: RoutingCost> Router<C> {
    /// Build a router over a grid with a cost model and the default schedule.
    pub fn new(grid: Grid, cost: C) -> Self {
        Router {
            grid,
            cost,
            params: PathFinderParams::default(),
        }
    }

    /// Override the negotiation schedule.
    #[must_use]
    pub fn with_params(mut self, params: PathFinderParams) -> Self {
        self.params = params;
        self
    }

    /// Borrow the underlying grid mutably (for blocking foreign keepouts before routing).
    pub fn grid_mut(&mut self) -> &mut Grid {
        &mut self.grid
    }

    /// Borrow the underlying grid (e.g. to read the congestion field back for co-optimization).
    pub fn grid(&self) -> &Grid {
        &self.grid
    }

    /// Route all nets to convergence (legal) or `max_iter`. Foreign pads are hard keepouts per net.
    pub fn route(&mut self, nets: &[NetTerminals]) -> RouteOutcome {
        self.route_with_obstacles(nets, &[])
    }

    /// Like [`Router::route`], but each net additionally avoids the clearance **halo** of every
    /// foreign pad ([`PadObstacle`]).
    pub fn route_with_obstacles(
        &mut self,
        nets: &[NetTerminals],
        obstacles: &[PadObstacle],
    ) -> RouteOutcome {
        let mut scratch = crate::route::search::Scratch::new(self.grid.len());

        let own: Vec<HashSet<NodeId>> = nets
            .iter()
            .map(|n| n.terminal_groups.iter().flatten().copied().collect())
            .collect();
        let all_terminals: HashSet<NodeId> = nets
            .iter()
            .flat_map(|n| n.terminal_groups.iter().flatten().copied())
            .collect();
        let forbidden: Vec<HashSet<NodeId>> = nets
            .iter()
            .enumerate()
            .map(|(i, n)| {
                let mut f: HashSet<NodeId> = all_terminals.difference(&own[i]).copied().collect();
                for ob in obstacles {
                    if ob.net != Some(n.net) {
                        let is_same_component = ob.same_component_nets.contains(&n.net);
                        let is_same_component_hv = is_same_component
                            && n.class == NetClassKind::Hv
                            && ob.is_hv_pad
                            && !ob.drilled;
                        let nodes = if (is_same_component && ob.is_large_pad && ob.net.is_some())
                            || is_same_component_hv
                        {
                            &ob.nodes_shrunken
                        } else {
                            match n.class {
                                NetClassKind::Signal => {
                                    if is_same_component {
                                        &ob.nodes_signal
                                    } else {
                                        &ob.nodes_signal_creepage
                                    }
                                }
                                NetClassKind::Ground => {
                                    if is_same_component {
                                        &ob.nodes_power
                                    } else {
                                        &ob.nodes_power_creepage
                                    }
                                }
                                NetClassKind::Hv => {
                                    if is_same_component {
                                        &ob.nodes_hv
                                    } else {
                                        &ob.nodes_hv_creepage
                                    }
                                }
                                NetClassKind::Power => {
                                    if is_same_component {
                                        &ob.nodes_power
                                    } else {
                                        &ob.nodes_power_creepage
                                    }
                                }
                            }
                        };
                        f.extend(nodes.iter().copied());
                    }
                }
                for own_node in &own[i] {
                    f.remove(own_node);
                }
                f
            })
            .collect();
        let via_forbidden: Vec<HashSet<NodeId>> = nets
            .iter()
            .map(|n| {
                let mut f = HashSet::new();
                for ob in obstacles {
                    if ob.net != Some(n.net) || ob.drilled {
                        f.extend(ob.via_keepout.iter().copied());
                    }
                }
                f
            })
            .collect();

        let mut routes: Vec<NetRoute> = vec![NetRoute::default(); nets.len()];
        let mut legal = false;
        let mut overused = 0;
        let mut iterations = 0;
        let spec = *self.grid.spec();
        let mut route_order: Vec<usize> = (0..nets.len()).collect();
        route_order.sort_by_key(|&idx| {
            (
                route_priority(nets[idx].class),
                std::cmp::Reverse(nets[idx].terminal_groups.len()),
                idx,
            )
        });

        let mut prev_overused = usize::MAX;
        let mut prev_connected = 0usize;
        let mut stall_count = 0u32;

        for iter in 0..self.params.max_iter {
            let base_present = self.params.present0 * self.params.present_mul.powi(iter as i32);
            let stall_boost = if stall_count >= 3 {
                2.0_f64.powi((stall_count / 3) as i32).min(8.0)
            } else {
                1.0
            };
            let present = base_present * stall_boost;

            let overuse_bits: Vec<bool> = if iter == 0 {
                vec![]
            } else {
                self.grid.overuse_bitset()
            };

            for &i in &route_order {
                let needs_reroute = overuse_bits.is_empty()
                    || !routes[i].connected
                    || routes[i].nodes.is_empty()
                    || routes[i].nodes.iter().any(|n| overuse_bits[n.0])
                    || via_shadow_nodes(&routes[i], &spec)
                        .into_iter()
                        .any(|sn| overuse_bits[sn.0]);
                if !needs_reroute {
                    continue;
                }

                let net = &nets[i];
                let nid = net.net.0 as i32;
                for &n in &routes[i].nodes {
                    self.grid.release_net(n, nid);
                }
                for sn in via_shadow_nodes(&routes[i], &spec) {
                    self.grid.release_net(sn, nid);
                }
                for vn in via_nodes(&routes[i], &spec) {
                    self.grid.clear_via(vn);
                }
                let route =
                    self.route_one(net, &forbidden[i], &via_forbidden[i], present, &mut scratch);
                for &n in &route.nodes {
                    self.grid.claim(n, nid);
                }
                for sn in via_shadow_nodes(&route, &spec) {
                    self.grid.claim(sn, nid);
                }
                for vn in via_nodes(&route, &spec) {
                    self.grid.set_via(vn, net.net.0 as i32);
                }
                routes[i] = route;
            }

            overused = self
                .grid
                .accumulate_history(self.params.history_gain, self.params.history_decay);
            iterations = iter + 1;

            let was_legal = prev_overused == 0;
            if overused < prev_overused {
                stall_count = 0;
            } else {
                stall_count = stall_count.saturating_add(1);
            }
            prev_overused = overused;

            let connected_now = routes.iter().filter(|r| r.connected).count();
            let all_connected = connected_now == routes.len();
            if overused == 0 && (all_connected || (was_legal && connected_now <= prev_connected)) {
                legal = true;
                break;
            }
            prev_connected = connected_now;
        }
        if overused == 0 {
            legal = true;
        }

        let complete = routes.iter().all(|r| r.connected);
        RouteOutcome {
            routes,
            legal,
            complete,
            overused_nodes: overused,
            iterations,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::board::LayerId;
    use crate::geom::{GridSpec, Nm, Point};

    struct FlatCost;
    impl RoutingCost for FlatCost {
        fn node_base(&self, _p: Point, _layer: LayerId, _class: NetClassKind) -> f64 {
            1.0
        }
        fn via_cost(&self, _class: NetClassKind) -> f64 {
            1.0
        }
    }

    #[test]
    fn pathfinder_reroutes_net_whose_via_shadow_node_is_overused() {
        // 3-layer grid: Net 0 connects (0,2,L0) -> (4,2,L1), placing a through-via whose
        // shadow node lies on L2. Net 1 connects (2,0,L2) -> (2,4,L2) directly across L2.
        // Block L2 around the ends of Net 0's corridor so Net 0's via shadow on L2 initially
        // collides with Net 1's straight path; PathFinder must detect overuse on the via
        // shadow node and negotiate a legal, complete 3-layer routing.
        let spec = GridSpec {
            nx: 5,
            ny: 5,
            nlayers: 3,
            pitch: Nm::from_mm(1.0),
            origin: Point::default(),
        };
        let mut grid = Grid::new(spec);
        // Restrict Net 1 on L2 so it prefers column x=2, and restrict L0/L1 minimally so
        // both nets can legally negotiate around each other once via-shadow overuse triggers reroute.
        for x in 0..5 {
            if x != 2 {
                grid.block(NodeId(spec.node_index(x, 0, 2)));
                grid.block(NodeId(spec.node_index(x, 4, 2)));
            }
        }
        let nets = vec![
            NetTerminals {
                net: NetId(0),
                class: NetClassKind::Signal,
                terminal_groups: vec![
                    vec![NodeId(spec.node_index(0, 2, 0))],
                    vec![NodeId(spec.node_index(4, 2, 1))],
                ],
            },
            NetTerminals {
                net: NetId(1),
                class: NetClassKind::Signal,
                terminal_groups: vec![
                    vec![NodeId(spec.node_index(2, 0, 2))],
                    vec![NodeId(spec.node_index(2, 4, 2))],
                ],
            },
        ];
        let mut router = Router::new(grid, FlatCost);
        let outcome = router.route(&nets);
        assert!(outcome.complete, "both nets must connect");
        assert!(outcome.legal, "via-shadow overuse must resolve to legal");
        assert_eq!(outcome.overused_nodes, 0);
        // Verify no via shadow node of Net 0 coincides with any occupied node of Net 1.
        let n0_shadows: HashSet<NodeId> = via_shadow_nodes(&outcome.routes[0], &spec)
            .into_iter()
            .collect();
        for n in &outcome.routes[1].nodes {
            assert!(
                !n0_shadows.contains(n),
                "Net 1 must not share Net 0's via shadow node {n:?}"
            );
        }
    }
}
