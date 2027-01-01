//! Net query utilities — shared helpers for routing, diff-pair, and high-speed detectors.

use crate::geom::MeasuredNm;
use std::collections::{HashMap, HashSet};

use aequitas::systems::si::units::Nanometer;

use crate::audit::policy::AuditPolicy;
use crate::board::{Board, NetClassKind, NetId};
use crate::geom::Point;
use crate::place::Component;
pub(crate) use crate::route::{diff_pair_layer_segment_lengths, track_midpoint};

/// Iterator over series capacitors connected to `net`.
pub(crate) fn diff_pair_coupling_caps(
    comps: &[Component],
    net: NetId,
) -> impl Iterator<Item = &Component> {
    comps
        .iter()
        .filter(move |c| c.refdes.starts_with('C') && c.nets.contains(&Some(net)))
}

/// Distance (nm) from each pad on `net` to the nearest track endpoint on the same net.
pub(crate) fn diff_pair_pad_entry_distances<S>(
    board: &Board<S>,
    net: NetId,
) -> Vec<(MeasuredNm, Point)> {
    let endpoints: Vec<Point> = board
        .tracks
        .iter()
        .filter(|track| track.net == net)
        .flat_map(|track| [track.start, track.end])
        .collect();
    if endpoints.is_empty() {
        return Vec::new();
    }

    let mut distances: Vec<(MeasuredNm, Point)> = board
        .pads_of(net)
        .map(|pad| {
            let nearest = endpoints
                .iter()
                .map(|&endpoint| pad.pos.distance(endpoint))
                .fold(MeasuredNm::INFINITY, MeasuredNm::min);
            (nearest, pad.pos)
        })
        .collect();
    distances.sort_by(|a, b| a.0.total_cmp(&b.0));
    distances
}

/// Returns the bus-group prefix for a net name like `"DATA_BUS7"` → `Some("DATA_BUS")`,
/// or `None` if the name is not a numbered bus signal.
pub(crate) fn parallel_bus_group_name(name: &str) -> Option<String> {
    let upper = name.to_ascii_uppercase();
    let trimmed = upper.trim_end_matches(|c: char| c.is_ascii_digit());
    if trimmed.len() == upper.len() || !trimmed.contains("BUS") {
        return None;
    }
    let group = trimmed.trim_end_matches(['_', '-', '[']);
    (!group.is_empty()).then(|| group.to_string())
}

/// Set of nets classified as high-speed under `policy` (HV class, paired differential-pair
/// members, or matching `policy.high_speed_prefixes`).
pub(crate) fn high_speed_net_set<S>(board: &Board<S>, policy: &AuditPolicy) -> HashSet<NetId> {
    let mut set: HashSet<NetId> = HashSet::new();
    for (p, n) in diff_pair_members(board) {
        set.insert(p);
        set.insert(n);
    }
    for net in &board.nets {
        if board.class_of(net.id) == NetClassKind::Hv
            || policy
                .high_speed_prefixes
                .iter()
                .any(|prefix| net.name.starts_with(prefix))
        {
            set.insert(net.id);
        }
    }
    set
}

/// Safely resolves a net's name by `id` (checking index `id.0` first, then scanning by `net.id`).
pub(crate) fn net_name<S>(board: &Board<S>, id: NetId) -> Option<&str> {
    board.net_name(id)
}

/// Whether `net` is classified as high-speed under `policy`.
pub(crate) fn is_high_speed_net<S>(board: &Board<S>, net: NetId, policy: &AuditPolicy) -> bool {
    let Some(name) = net_name(board, net) else {
        return false;
    };
    if board.class_of(net) == NetClassKind::Hv
        || policy
            .high_speed_prefixes
            .iter()
            .any(|prefix| name.starts_with(prefix))
    {
        return true;
    }
    diff_pair_members(board)
        .into_iter()
        .any(|(p, n)| p == net || n == net)
}

/// Whether `name` matches any clock token in `policy.clock_tokens`.
pub(crate) fn is_clock_like_name(name: &str, policy: &AuditPolicy) -> bool {
    let upper = name.to_ascii_uppercase();
    policy.clock_tokens.iter().any(|tok| {
        let tok_upper = tok.to_ascii_uppercase();
        if tok_upper == "CLK" {
            upper.starts_with("CLK")
        } else {
            upper.contains(&tok_upper)
        }
    })
}

/// Whether `net` has a clock-like name under `policy`.
pub(crate) fn is_clock_like_net<S>(board: &Board<S>, net: NetId, policy: &AuditPolicy) -> bool {
    net_name(board, net).is_some_and(|name| is_clock_like_name(name, policy))
}

/// Strips the polarity suffix from a diff-pair net name, returning the common prefix.
pub(crate) fn diff_pair_prefix(name: &str) -> Option<&str> {
    name.strip_suffix("_P")
        .or_else(|| name.strip_suffix("_N"))
        .or_else(|| name.strip_suffix('+'))
        .or_else(|| name.strip_suffix('-'))
        .or_else(|| name.strip_suffix("_pos"))
        .or_else(|| name.strip_suffix("_neg"))
}

/// Returns `true` if `a` and `b` are the P and N members of the same diff pair.
pub(crate) fn are_diff_pair_mates<S>(board: &Board<S>, a: NetId, b: NetId) -> bool {
    let Some(an) = net_name(board, a) else {
        return false;
    };
    let Some(bn) = net_name(board, b) else {
        return false;
    };
    let Some(ap) = diff_pair_prefix(an) else {
        return false;
    };
    let Some(bp) = diff_pair_prefix(bn) else {
        return false;
    };
    ap == bp && an != bn
}

/// Collects all `(P-net, N-net)` diff-pair pairs present on the board.
pub(crate) fn diff_pair_members<S>(board: &Board<S>) -> Vec<(NetId, NetId)> {
    let mut p_nets = Vec::new();
    let mut n_nets = Vec::new();
    for net in &board.nets {
        let name = &net.name;
        if name.ends_with("_P") || name.ends_with('+') || name.ends_with("_pos") {
            p_nets.push(net);
        } else if name.ends_with("_N") || name.ends_with('-') || name.ends_with("_neg") {
            n_nets.push(net);
        }
    }

    let mut pairs = Vec::new();
    for p in &p_nets {
        let Some(prefix) = diff_pair_prefix(&p.name) else {
            continue;
        };
        for n in &n_nets {
            if diff_pair_prefix(&n.name) == Some(prefix) {
                pairs.push((p.id, n.id));
                break;
            }
        }
    }
    pairs
}

/// Returns the interface group name for a diff-pair prefix such as `"PCIE_TX0"` → `Some("PCIE_TX")`,
/// stripping trailing digits that identify the lane index.
pub(crate) fn diff_pair_interface_group(prefix: &str) -> Option<String> {
    let upper = prefix.to_ascii_uppercase();
    let trimmed = upper.trim_end_matches(|c: char| c.is_ascii_digit());
    if trimmed.len() == upper.len() {
        return None;
    }
    let group = trimmed.trim_end_matches(['_', '-', '[']);
    (!group.is_empty()).then(|| group.to_string())
}

/// Maps each member of each diff pair to its pair index for fast lookups.
pub(crate) fn diff_pair_member_to_pair(pairs: &[(NetId, NetId)]) -> HashMap<NetId, usize> {
    let mut out = HashMap::new();
    for (idx, &(p, n)) in pairs.iter().enumerate() {
        out.insert(p, idx);
        out.insert(n, idx);
    }
    out
}

/// Helper converting an `aequitas` `Length` returned by `route::diff_pair_layer_segment_lengths`
/// into nanometres.
pub(crate) fn length_to_nm(len: aequitas::systems::si::quantities::Length) -> MeasuredNm {
    MeasuredNm::from_nm(len.in_unit::<Nanometer>())
}
