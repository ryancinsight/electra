//! Power plane and split-plane crossing violation detectors.

use crate::audit::net_util::high_speed_net_set;
use crate::audit::policy::AuditPolicy;
use crate::audit::reference::reference_zones;
use crate::board::{Board, NetClassKind};
use crate::geom::{GridSpec, Nm, Point, point_in_polygon};
use crate::place::{Component, FootprintDef, Role};
use crate::rules::DesignRules;

pub(crate) fn detect_active_ic_power_plane_violations(
    board: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
) -> (usize, Vec<Point>) {
    let last_layer = board.spec.nlayers.saturating_sub(1) as u16;
    let mut count = 0;
    let mut pts = Vec::new();

    for comp in comps {
        if comp.fp >= lib.len() || !matches!(lib[comp.fp].role, Role::ActiveIc) {
            continue;
        }
        let fp = &lib[comp.fp];
        for (pad_idx, pad_def) in fp.pads.iter().enumerate() {
            if !pad_def.power_pin {
                continue;
            }
            let Some(net) = comp.nets.get(pad_idx).copied().flatten() else {
                continue;
            };
            if !matches!(
                board.class_of(net),
                NetClassKind::Power | NetClassKind::Ground
            ) {
                continue;
            }
            let pad_pos = comp.pad_pos(lib, pad_idx);
            let has_internal_plane = board.zones.iter().any(|zone| {
                zone.net == net
                    && zone.layer.0 > 0
                    && zone.layer.0 < last_layer
                    && point_in_polygon(pad_pos, &zone.polygon)
            });
            if !has_internal_plane {
                count += 1;
                pts.push(pad_pos);
            }
        }
    }

    (count, pts)
}

pub(crate) fn point_projects_inside_segment(p: Point, a: Point, b: Point) -> bool {
    let ax = a.x.0 as f64;
    let ay = a.y.0 as f64;
    let bx = b.x.0 as f64;
    let by = b.y.0 as f64;
    let px = p.x.0 as f64;
    let py = p.y.0 as f64;
    let dx = bx - ax;
    let dy = by - ay;
    let len2 = dx * dx + dy * dy;
    if len2 == 0.0 {
        return false;
    }
    let t = ((px - ax) * dx + (py - ay) * dy) / len2;
    t > 0.0 && t < 1.0
}

pub(crate) fn detect_split_plane_crossings<S>(
    board: &Board<S>,
    comps: &[Component],
    rules: &DesignRules,
    policy: &AuditPolicy,
) -> (usize, Vec<Point>) {
    let hs_nets = high_speed_net_set(board, policy);
    let ref_zones = reference_zones(board);

    let mut count = 0;
    let mut pts = Vec::new();
    let max_dist = rules.split_plane_stitching_cap_distance.measured();

    let stitching_caps: Vec<&Component> = comps
        .iter()
        .filter(|c| {
            c.refdes.starts_with('C')
                && c.nets.iter().flatten().any(|&n| {
                    matches!(
                        board.class_of(n),
                        NetClassKind::Ground | NetClassKind::Power
                    )
                })
        })
        .collect();

    for t in &board.tracks {
        if hs_nets.contains(&t.net) {
            for zone in &ref_zones {
                if zone.layer.0.abs_diff(t.layer.0) <= 1 {
                    let start_in = point_in_polygon(t.start, &zone.polygon);
                    let end_in = point_in_polygon(t.end, &zone.polygon);
                    if start_in != end_in {
                        let mid = Point::new(
                            Nm((t.start.x.0 + t.end.x.0) / 2),
                            Nm((t.start.y.0 + t.end.y.0) / 2),
                        );
                        let has_stitching = stitching_caps.iter().any(|c| {
                            c.placement.pos.distance(mid) <= max_dist
                                && c.nets.contains(&Some(zone.net))
                                && c.nets.iter().flatten().any(|&n| {
                                    n != zone.net
                                        && matches!(
                                            board.class_of(n),
                                            NetClassKind::Ground | NetClassKind::Power
                                        )
                                })
                        });
                        if !has_stitching {
                            count += 1;
                            pts.push(mid);
                            break;
                        }
                    }
                }
            }
        }
    }

    (count, pts)
}
