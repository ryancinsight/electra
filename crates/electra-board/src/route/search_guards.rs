//! Diagonal-routing geometry guards for the A* search.
//!
//! These predicates detect physically invalid diagonal moves and via placements that the
//! occupancy bit-field cannot catch — specifically, cases where a diagonal segment's interior
//! geometry would clip a foreign net's track corner or via column, even though neither node
//! of the diagonal is occupied by the foreign net.

use crate::geom::dist_point_seg_nm;
use crate::route::grid::{Grid, NO_VIA, NodeId};

/// Centerline-distance budget (in nanometres, as `i64`) used by the converse diagonal-track /
/// via-placement guard in [`via_clips_foreign_diagonal_track`].
pub(super) const DIAGONAL_VIA_CLEARANCE_BUDGET_NM: i64 = 435_000;

/// Guard: a diagonal move from `u` to `v` would cross the interior of a foreign net's
/// axis-aligned track edge.
pub(super) fn diagonal_crosses_foreign_edge(
    grid: &Grid,
    u: (usize, usize, usize),
    v: (usize, usize, usize),
    net_id: i32,
) -> bool {
    if u.2 != v.2 || u.0 == v.0 || u.1 == v.1 {
        return false;
    }
    let spec = grid.spec();
    let a = NodeId(spec.node_index(u.0, v.1, u.2));
    let b = NodeId(spec.node_index(v.0, u.1, u.2));
    grid.shares_foreign_owner(a, b, net_id)
}

/// Guard: a diagonal move from `u` to `v` passes beside a foreign via column at one of the
/// two intermediate corner cells.
pub(super) fn diagonal_passes_foreign_via_corner(
    grid: &Grid,
    u: (usize, usize, usize),
    v: (usize, usize, usize),
    net_id: i32,
) -> bool {
    if u.2 != v.2 || u.0 == v.0 || u.1 == v.1 {
        return false;
    }
    let spec = grid.spec();
    let corners = [
        NodeId(spec.node_index(u.0, v.1, u.2)),
        NodeId(spec.node_index(v.0, u.1, u.2)),
    ];
    corners.iter().any(|&corner| {
        let owner = grid.via_owner(corner);
        owner != NO_VIA && owner != net_id
    })
}

/// Converse guard for the foreign-diagonal ↔ via-placement case the corner-cell check cannot
/// gate. Checks the four cardinal neighbour pairs `(W↔N, N↔E, E↔S, S↔W)` around column `v`
/// across all through-via layers (source, destination, and shadow layers) for a same-foreign-net
/// diagonal segment closer than `budget_nm`.
pub(super) fn via_clips_foreign_diagonal_track(
    grid: &Grid,
    v: (usize, usize, usize),
    net_id: i32,
    budget_nm: i64,
) -> bool {
    let (cx, cy, cl) = v;
    let spec = grid.spec();
    if cl >= spec.nlayers {
        return false;
    }
    let nx = spec.nx as i64;
    let ny = spec.ny as i64;
    let cx_i = cx as i64;
    let cy_i = cy as i64;
    let p_col = spec.point_of(cx, cy);
    let pairs = [
        (cx_i - 1, cy_i, cx_i, cy_i + 1), // W ↔ N
        (cx_i, cy_i + 1, cx_i + 1, cy_i), // N ↔ E
        (cx_i + 1, cy_i, cx_i, cy_i - 1), // E ↔ S
        (cx_i, cy_i - 1, cx_i - 1, cy_i), // S ↔ W
    ];
    for (ax, ay, bx, by) in pairs {
        if ax < 0 || bx < 0 || ay < 0 || by < 0 || ax >= nx || bx >= nx || ay >= ny || by >= ny {
            continue;
        }
        let p_a = spec.point_of(ax as usize, ay as usize);
        let p_b = spec.point_of(bx as usize, by as usize);
        let d_nm = dist_point_seg_nm(p_col, p_a, p_b) as i64;
        if d_nm >= budget_nm {
            continue;
        }
        for layer in 0..spec.nlayers {
            let n_a = NodeId(spec.node_index(ax as usize, ay as usize, layer));
            let n_b = NodeId(spec.node_index(bx as usize, by as usize, layer));
            if grid.shares_foreign_owner(n_a, n_b, net_id) {
                return true;
            }
        }
    }
    false
}

/// Guard: a diagonal move from `u` to `v` passes beside a foreign track at one of the two
/// intermediate corner cells.
pub(super) fn diagonal_passes_foreign_track_corner(
    grid: &Grid,
    u: (usize, usize, usize),
    v: (usize, usize, usize),
    net_id: i32,
) -> bool {
    if u.2 != v.2 || u.0 == v.0 || u.1 == v.1 {
        return false;
    }
    let spec = grid.spec();
    let corners = [
        NodeId(spec.node_index(u.0, v.1, u.2)),
        NodeId(spec.node_index(v.0, u.1, u.2)),
    ];
    corners
        .iter()
        .any(|&corner| grid.has_foreign_owner(corner, net_id))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{GridSpec, Nm, Point};

    #[test]
    fn guards_detect_multi_owner_foreign_cells_and_via_source_shadow_layers() {
        let spec = GridSpec {
            nx: 5,
            ny: 5,
            nlayers: 3,
            pitch: Nm::from_mm(0.5),
            origin: Point::default(),
        };
        let mut grid = Grid::new(spec);
        // Net 2 occupies a diagonal pair W=(1,2) and N=(2,3) on L0 (source/shadow layer),
        // and Net 1 ALSO occupies those cells second (occ == 2, grid.owner() == 1).
        let w0 = NodeId(spec.node_index(1, 2, 0));
        let n0 = NodeId(spec.node_index(2, 3, 0));
        grid.claim(w0, 2);
        grid.claim(n0, 2);
        grid.claim(w0, 1);
        grid.claim(n0, 1);

        // Single-owner `grid.owner()` now returns 1, yet Net 2 still occupies both cells!
        assert_eq!(grid.owner(w0), 1);
        assert_eq!(grid.owner(n0), 1);

        // R5-1a: via at (2, 2) targeting L2 must still detect Net 2's diagonal on L0 (shadow layer).
        assert!(
            via_clips_foreign_diagonal_track(&grid, (2, 2, 2), 1, DIAGONAL_VIA_CLEARANCE_BUDGET_NM),
            "via targeting L2 must detect foreign diagonal on source/shadow layer L0 even at occ == 2"
        );
        // Also when targeting L1.
        assert!(via_clips_foreign_diagonal_track(
            &grid,
            (2, 2, 1),
            1,
            DIAGONAL_VIA_CLEARANCE_BUDGET_NM
        ));

        // R5-1b: diagonal_crosses_foreign_edge & diagonal_passes_foreign_track_corner on L0
        // for Net 1 moving (1,3,L0) -> (2,2,L0) whose intermediate corners are (1,2,L0) and (2,3,L0).
        assert!(
            diagonal_crosses_foreign_edge(&grid, (1, 3, 0), (2, 2, 0), 1),
            "diagonal_crosses_foreign_edge must detect foreign owner masked by occ == 2"
        );
        assert!(
            diagonal_passes_foreign_track_corner(&grid, (1, 3, 0), (2, 2, 0), 1),
            "diagonal_passes_foreign_track_corner must detect foreign owner masked by occ == 2"
        );
        // Net 2 itself must NOT be blocked by its own cells if only Net 2 occupied them.
        let mut own_grid = Grid::new(spec);
        own_grid.claim(w0, 2);
        own_grid.claim(n0, 2);
        assert!(!via_clips_foreign_diagonal_track(
            &own_grid,
            (2, 2, 2),
            2,
            DIAGONAL_VIA_CLEARANCE_BUDGET_NM
        ));
        assert!(!diagonal_crosses_foreign_edge(
            &own_grid,
            (1, 3, 0),
            (2, 2, 0),
            2
        ));
        assert!(!diagonal_passes_foreign_track_corner(
            &own_grid,
            (1, 3, 0),
            (2, 2, 0),
            2
        ));
    }
}
