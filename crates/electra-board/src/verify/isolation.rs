//! Isolation — graph-based BFS galvanic isolation path check.

use std::collections::{HashMap, HashSet, VecDeque};

use crate::board::{Board, NetClassKind, NetId};
use crate::geom::GridSpec;
use crate::place::Role;
use crate::place::component::Component;
use crate::place::footprint::{FootprintDef, IsolationDomain};

/// Policy defining high-voltage domain endpoints, low-voltage control endpoints, and galvanic
/// isolation barriers for [`schematic_isolation_bfs_with`].
///
/// The [`Default`] policy relies on general PCB metadata:
/// - **HV nets**: [`NetClassKind::Hv`] nets and nets on components with [`IsolationDomain::Hv`].
/// - **Control nets**: low-voltage nets on [`IsolationDomain::Lv`] connectors/active ICs (when
///   not marked as isolator barriers or HV components).
/// - **Barriers**: components whose reference designator starts with `"ISO"` or `"J"`, or whose
///   footprint name contains `"ISO"` or `"OPTO"`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IsolationPolicy {
    /// Reference-designator prefixes that classify a component as an HV-domain endpoint.
    pub hv_refdes_prefixes: &'static [&'static str],
    /// Footprint-name substrings (uppercase-matched) that classify a component as an HV-domain
    /// endpoint.
    pub hv_footprint_tokens: &'static [&'static str],
    /// Reference-designator prefixes that classify a component as an LV control endpoint.
    pub control_refdes_prefixes: &'static [&'static str],
    /// Exact reference designators (uppercase-matched) that classify a component as an LV control
    /// endpoint.
    pub control_refdes_exact: &'static [&'static str],
    /// Footprint-name substrings (uppercase-matched) that classify a component as an LV control
    /// endpoint.
    pub control_footprint_tokens: &'static [&'static str],
    /// Reference-designator prefixes for galvanic isolation barriers / connectors that do not
    /// bridge pins in the BFS adjacency graph.
    pub barrier_refdes_prefixes: &'static [&'static str],
    /// Footprint-name substrings (uppercase-matched) for galvanic isolation barriers that do not
    /// bridge pins in the BFS adjacency graph.
    pub barrier_footprint_tokens: &'static [&'static str],
    /// When `true`, components in [`IsolationDomain::Lv`] that are connectors or active ICs (and
    /// neither HV-classified nor isolators) also seed LV control nets.
    pub infer_lv_domain_control: bool,
}

impl Default for IsolationPolicy {
    fn default() -> Self {
        Self {
            hv_refdes_prefixes: &[],
            hv_footprint_tokens: &[],
            control_refdes_prefixes: &[],
            control_refdes_exact: &[],
            control_footprint_tokens: &[],
            barrier_refdes_prefixes: &["ISO", "J"],
            barrier_footprint_tokens: &["ISO", "OPTO"],
            infer_lv_domain_control: true,
        }
    }
}

/// Schematic isolation violation: a conductive path from a control net to a high-voltage net.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IsolationViolation {
    /// Net name on the control domain.
    pub control_net: String,
    /// Net name on the high-voltage domain.
    pub hv_net: String,
    /// Alternating net/component path showing the leakage.
    pub path: Vec<String>,
}

/// Results of schematic isolation BFS.
#[derive(Debug, Clone, Default)]
pub struct IsolationReport {
    /// List of violations.
    pub violations: Vec<IsolationViolation>,
    /// True if no violations are found.
    pub pass: bool,
}

/// Traverses the schematic connection graph to verify that low-voltage control nets are isolated
/// from high-voltage nets by galvanic isolation barriers using [`IsolationPolicy::default`].
#[must_use]
pub fn schematic_isolation_bfs(
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
) -> IsolationReport {
    schematic_isolation_bfs_with(board, comps, lib, &IsolationPolicy::default())
}

/// Traverses the schematic connection graph under `policy` to verify that low-voltage control
/// nets are isolated from high-voltage nets.
#[must_use]
pub fn schematic_isolation_bfs_with(
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    policy: &IsolationPolicy,
) -> IsolationReport {
    let mut hv_nets = HashSet::new();
    for net in &board.nets {
        if net.class == NetClassKind::Hv {
            hv_nets.insert(net.id);
        }
    }

    let is_hv_component = |c: &Component| -> bool {
        if c.isolation_domain == IsolationDomain::Hv {
            return true;
        }
        let name = c.refdes.to_ascii_uppercase();
        if policy
            .hv_refdes_prefixes
            .iter()
            .any(|p| name.starts_with(p))
        {
            return true;
        }
        if c.fp < lib.len() {
            let fp_name = lib[c.fp].name.to_ascii_uppercase();
            if policy
                .hv_footprint_tokens
                .iter()
                .any(|tok| fp_name.contains(tok))
            {
                return true;
            }
        }
        false
    };

    let is_isolator_component = |c: &Component| -> bool {
        let name = c.refdes.to_ascii_uppercase();
        if name.starts_with("ISO") {
            return true;
        }
        if c.fp < lib.len() {
            let fp_name = lib[c.fp].name.to_ascii_uppercase();
            if policy
                .barrier_footprint_tokens
                .iter()
                .any(|tok| fp_name.contains(tok))
            {
                return true;
            }
        }
        false
    };

    let is_barrier = |c: &Component| -> bool {
        let name_upper = c.refdes.to_ascii_uppercase();
        if policy
            .barrier_refdes_prefixes
            .iter()
            .any(|p| name_upper.starts_with(p))
        {
            return true;
        }
        if c.fp < lib.len() {
            let fp_name = lib[c.fp].name.to_ascii_uppercase();
            if policy
                .barrier_footprint_tokens
                .iter()
                .any(|tok| fp_name.contains(tok))
            {
                return true;
            }
        }
        false
    };

    // Traverse Signal, Power, and Hv nets; Ground reference returns are intentionally excluded
    // from both endpoint seeding and graph traversal so common-ground boards with pull-down /
    // bleed resistors or decoupling capacitors do not report false-positive paths through GND.
    let is_traversable = |n: NetId| {
        board.nets.get(n.0 as usize).is_some_and(|net| {
            matches!(
                net.class,
                NetClassKind::Signal | NetClassKind::Power | NetClassKind::Hv
            )
        })
    };

    for c in comps {
        if is_hv_component(c) {
            for &net in c.nets.iter().flatten() {
                if is_traversable(net) {
                    hv_nets.insert(net);
                }
            }
        }
    }

    let mut control_nets = HashSet::new();
    for c in comps {
        let name = c.refdes.to_ascii_uppercase();
        let fp_name = if c.fp < lib.len() {
            lib[c.fp].name.to_ascii_uppercase()
        } else {
            String::new()
        };
        let explicit_control = policy
            .control_refdes_prefixes
            .iter()
            .any(|p| name.starts_with(p))
            || policy.control_refdes_exact.iter().any(|e| name == *e)
            || policy
                .control_footprint_tokens
                .iter()
                .any(|tok| fp_name.contains(tok));
        let inferred_control = policy.infer_lv_domain_control
            && c.isolation_domain == IsolationDomain::Lv
            && !is_hv_component(c)
            && !is_isolator_component(c)
            && !c
                .nets
                .iter()
                .flatten()
                .any(|&n| board.class_of(n) == NetClassKind::Hv)
            && (name.starts_with('J')
                || (c.fp < lib.len()
                    && matches!(lib[c.fp].role, Role::ActiveIc | Role::Connector)));
        if explicit_control || inferred_control {
            for &net in c.nets.iter().flatten() {
                if board.class_of(net).is_low_voltage() && is_traversable(net) {
                    control_nets.insert(net);
                }
            }
        }
    }

    let mut adj: HashMap<NetId, Vec<(NetId, String)>> = HashMap::new();
    for c in comps {
        if is_barrier(c) {
            continue;
        }
        let connected_nets: Vec<NetId> = c
            .nets
            .iter()
            .filter_map(|&n| n)
            .filter(|&n| is_traversable(n))
            .collect();
        for i in 0..connected_nets.len() {
            for j in (i + 1)..connected_nets.len() {
                let n1 = connected_nets[i];
                let n2 = connected_nets[j];
                if n1 != n2 {
                    adj.entry(n1).or_default().push((n2, c.refdes.clone()));
                    adj.entry(n2).or_default().push((n1, c.refdes.clone()));
                }
            }
        }
    }

    let mut violations = Vec::new();
    let mut start_nets: Vec<NetId> = control_nets.into_iter().collect();
    start_nets.sort_by_key(|n| n.0);

    for start in start_nets {
        if !is_traversable(start) {
            continue;
        }
        let Some(start_net) = board.nets.get(start.0 as usize) else {
            continue;
        };
        let mut visited = HashSet::new();
        visited.insert(start);
        let mut queue = VecDeque::new();
        let start_name = start_net.name.clone();
        queue.push_back((start, vec![start_name.clone()]));

        while let Some((curr, path)) = queue.pop_front() {
            if hv_nets.contains(&curr) {
                let Some(end_net) = board.nets.get(curr.0 as usize) else {
                    break;
                };
                violations.push(IsolationViolation {
                    control_net: start_name.clone(),
                    hv_net: end_net.name.clone(),
                    path,
                });
                break;
            }
            if let Some(neighbors) = adj.get(&curr) {
                for &(next, ref component) in neighbors {
                    if let Some(next_net) = board.nets.get(next.0 as usize)
                        && visited.insert(next)
                    {
                        let mut new_path = path.clone();
                        new_path.push(component.clone());
                        new_path.push(next_net.name.clone());
                        queue.push_back((next, new_path));
                    }
                }
            }
        }
    }

    violations.sort_by(|a, b| a.control_net.cmp(&b.control_net));
    let pass = violations.is_empty();
    IsolationReport { violations, pass }
}
