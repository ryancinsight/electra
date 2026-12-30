//! Adversarial place↔route co-optimization loop ([`cooptimize()`], [`cooptimize_with()`], and
//! static-dispatch [`cooptimize_with_audit()`]).

use aequitas::systems::si::quantities::{Length, ThermalConductivity};
use electra_board::{
    audit::{AuditPolicy, FaultReport, emi_hotspots, rasterize_hotspots_radius, weakness_field},
    board::Board,
    cost::PhysicsCost,
    dfm::{
        PadObstacle, chamfer_diagonal_traps, dedup_vias, merge_collinear,
        miter_right_angle_corners, remove_orphan_copper,
        resolve_diagonal_via_clearance_with_obstacles, split_track_body_junctions,
    },
    geom::{GridSpec, Nm},
    pipeline::{
        apply_emi_pair_repulsion, block_component_bodies, block_mechanical,
        pad_entry_stubs_for_components, place_to_board, seed_symmetric_groups,
    },
    place::{Component, CongestionField, FootprintDef, anneal},
    route::{Grid, NodeId, PathFinderParams, Router},
    rules::DesignRules,
    verify::lvs,
};

use crate::audit::audit_with_policy;
use crate::thermal::{HeatTransferCoefficient, solve_board};

use super::config::{CoOpt, CoOptHooks, DomainAudit, NoDomainAudit};
use super::density_potential;
use super::metrics::{
    apply_density_equalization, grid_occupancy_shorts, layers_used, placement_clearance_clean,
};
use super::result::CoOptResult;

/// Run the adversarial place↔route co-optimization loop using [`CoOptHooks::default`].
///
/// # Panics
///
/// Panics if internally generated grid fields have inconsistent lengths.
#[must_use]
pub fn cooptimize(
    nets_template: &Board<GridSpec>,
    comps: Vec<Component>,
    lib: &[FootprintDef],
    rules: &DesignRules,
    cfg: &CoOpt,
) -> CoOptResult {
    cooptimize_with_audit(
        nets_template,
        comps,
        lib,
        rules,
        cfg,
        &AuditPolicy::default(),
        &NoDomainAudit,
    )
}

/// Run the adversarial place↔route co-optimization loop under custom [`CoOptHooks`], coupling
/// routing congestion, critic weakness (including any caller domain-audit overlay), thermal
/// hotspots, EMI proximity, and component area density back into placement.
///
/// # Panics
///
/// Panics if internally generated grid fields have inconsistent lengths.
#[must_use]
pub fn cooptimize_with(
    nets_template: &Board<GridSpec>,
    comps: Vec<Component>,
    lib: &[FootprintDef],
    rules: &DesignRules,
    cfg: &CoOpt,
    hooks: &CoOptHooks,
) -> CoOptResult {
    cooptimize_with_audit(
        nets_template,
        comps,
        lib,
        rules,
        cfg,
        &hooks.audit_policy,
        &hooks.domain_audit,
    )
}

/// Run the adversarial place↔route co-optimization loop under a static-dispatch [`DomainAudit`],
/// coupling routing congestion, critic weakness (including any caller domain-audit overlay),
/// thermal hotspots, EMI proximity, and component area density back into placement.
///
/// # Panics
///
/// Panics if internally generated grid fields have inconsistent lengths.
#[must_use]
pub fn cooptimize_with_audit<D: DomainAudit>(
    nets_template: &Board<GridSpec>,
    mut comps: Vec<Component>,
    lib: &[FootprintDef],
    rules: &DesignRules,
    cfg: &CoOpt,
    audit_policy: &AuditPolicy,
    domain_audit: &D,
) -> CoOptResult {
    let spec = nets_template.spec;
    let movable: Vec<usize> = (0..comps.len()).filter(|&i| !comps[i].locked).collect();
    let mut feedback: Option<CongestionField> = None;

    type Score = (
        bool,
        bool,
        bool,
        bool,
        bool,
        std::cmp::Reverse<i64>,
        std::cmp::Reverse<i64>,
        std::cmp::Reverse<i64>,
        std::cmp::Reverse<i64>,
    );
    let mut best: Option<(Board<GridSpec>, Vec<Component>, FaultReport, Score)> = None;
    let mut stale = 0usize;
    let mut rounds_run = 0usize;

    if cfg.seed_groups {
        seed_symmetric_groups(&mut comps, lib, &movable, &cfg.place);
    }

    let k_eff = ThermalConductivity::from_base(20.0);
    let thickness = Length::from_base(1.6e-3);
    let h_conv = HeatTransferCoefficient::from_base(10.0);

    for round in 0..=cfg.rounds {
        rounds_run += 1;
        if round > 0 && cfg.emi_weight > 0.0 {
            apply_emi_pair_repulsion(
                nets_template,
                &mut comps,
                lib,
                &movable,
                &cfg.place,
                Nm::from_mm(6.0),
            );
        }
        if round > 0 {
            let mut place_cfg = cfg.place;
            if place_cfg.weights.mech_keepout == 0.0 {
                place_cfg.weights.mech_keepout = place_cfg.weights.overlap;
            }
            anneal(
                &mut comps,
                lib,
                &place_cfg,
                &movable,
                &cfg.anneal,
                feedback.as_ref(),
            );
            if cfg.density_weight > 0.0 {
                apply_density_equalization(spec, &mut comps, lib, &movable, cfg);
            }
        }

        let mut rb = nets_template.clone();
        let inputs = place_to_board(&mut rb, &comps, lib, rules);
        let cost = PhysicsCost::new(
            spec,
            &rb,
            rules,
            cfg.creepage,
            cfg.creepage_weight,
            cfg.affinity_weight,
        );
        let mut grid = Grid::new(spec);
        grid.set_diagonal_routing(rules.diagonal_routing);
        let sep = rules.signal_track.0 + rules.min_clearance.0;
        let clearance_cells = (sep + spec.pitch.0 - 1) / spec.pitch.0;
        grid.set_clearance_radius((clearance_cells - 1).max(0) as usize);
        grid.set_via_clearance_limit(rules.via_diameter() + rules.min_clearance);
        let widest_track = rules
            .signal_track
            .0
            .max(rules.hv_track.0)
            .max(rules.power_track.0);
        grid.reserve_edge(Nm(rules.edge_clearance.0 + widest_track / 2));
        block_component_bodies(&mut grid, &comps, lib, spec, rules);
        block_mechanical(&mut grid, spec);
        for v in &rb.vias {
            let (ix, iy) = spec.cell_of(v.pos);
            grid.set_via(NodeId(spec.node_index(ix, iy, 0)), v.net.0 as i32);
        }

        let mut router = Router::new(grid, cost).with_params(PathFinderParams {
            max_iter: cfg.pathfinder_max_iter,
            ..Default::default()
        });
        let outcome = router.route_with_obstacles(&inputs.terminals, &inputs.obstacles);
        router.apply_to_board(&mut rb, &inputs.terminals, &outcome, rules);

        dedup_vias(&mut rb, |lo, hi| rules.resolve_via(lo, hi, spec.nlayers));
        merge_collinear(&mut rb);
        chamfer_diagonal_traps(&mut rb);
        merge_collinear(&mut rb);
        let dfm_obstacles: Vec<PadObstacle> = comps
            .iter()
            .filter(|c| c.fp < lib.len())
            .flat_map(|c| {
                let fp = &lib[c.fp];
                fp.pads.iter().enumerate().map(move |(k, pad)| {
                    let (pw, ph) = c.placement.rot.apply_size(pad.size);
                    let half_diag = ((pw.0 as f64).hypot(ph.0 as f64) * 0.5).ceil() as i64;
                    PadObstacle {
                        pos: c.pad_pos(lib, k),
                        radius: Nm(half_diag),
                        net: c.nets.get(k).copied().flatten(),
                    }
                })
            })
            .collect();
        resolve_diagonal_via_clearance_with_obstacles(&mut rb, &dfm_obstacles, rules.min_clearance);
        merge_collinear(&mut rb);

        miter_right_angle_corners(
            &mut rb,
            rules.signal_track,
            &dfm_obstacles,
            rules.min_clearance,
        );
        split_track_body_junctions(&mut rb);
        pad_entry_stubs_for_components(&mut rb, &comps, lib, rules);
        split_track_body_junctions(&mut rb);
        remove_orphan_copper(&mut rb);

        let mut report = audit_with_policy(&rb, &comps, lib, rules, audit_policy);
        domain_audit.overlay(&rb, &comps, lib, rules, &mut report);
        let cong = router.grid().congestion_field();
        let weak = weakness_field(&report, spec, 1.0);

        let tfield = solve_board(
            spec,
            &comps,
            lib,
            cfg.dissipation,
            k_eff,
            thickness,
            h_conv,
            150,
        );
        let tpeak = tfield.peak().into_base();
        let thermal_per_column: Vec<f32> = if tpeak > 0.0 {
            tfield
                .temp_rise
                .iter()
                .map(|rise| (rise.into_base() / tpeak) as f32)
                .collect()
        } else {
            vec![0.0; spec.nx * spec.ny]
        };

        let emi_points = emi_hotspots(&rb, Nm::from_mm(6.0));
        let emi = rasterize_hotspots_radius(&emi_points, spec, Nm::from_mm(3.0), 1.0);

        let dfield = density_potential(spec, &comps, lib);
        let dpeak = dfield.iter().map(|x| x.into_base()).fold(0.0_f64, f64::max);
        let density_per_column: Vec<f32> = if dpeak > 0.0 {
            dfield
                .iter()
                .map(|d| (d.into_base() / dpeak) as f32)
                .collect()
        } else {
            vec![0.0; spec.nx * spec.ny]
        };

        let fw = cfg.feedback_weight as f32;
        let tw = cfg.thermal_weight as f32;
        let ew = cfg.emi_weight as f32;
        let dw = cfg.density_weight as f32;
        let per_column: Vec<f32> = (0..cong.len())
            .map(|i| {
                cong[i] * fw
                    + weak.per_column[i] * 40.0 * fw
                    + thermal_per_column[i] * tw
                    + emi.per_column[i] * ew
                    + density_per_column[i] * dw
            })
            .collect();
        feedback = Some(CongestionField {
            spec,
            per_column,
            weight: 1.0,
        });

        let tpeak_term = if cfg.thermal_weight > 0.0 {
            std::cmp::Reverse((tpeak * 1000.0) as i64)
        } else {
            std::cmp::Reverse(0)
        };
        let emi_term = if cfg.emi_weight > 0.0 {
            std::cmp::Reverse(emi_points.len() as i64)
        } else {
            std::cmp::Reverse(0)
        };
        let density_term = if cfg.density_weight > 0.0 {
            std::cmp::Reverse((dpeak * 1000.0) as i64)
        } else {
            std::cmp::Reverse(0)
        };

        let lvs_report = lvs(&rb);
        let connected = lvs_report.opens.is_empty();
        let no_shorts = lvs_report.shorts.is_empty() && grid_occupancy_shorts(&rb) == 0;
        let score: Score = (
            connected,
            outcome.legal,
            placement_clearance_clean(&comps, lib, cfg.place.courtyard_clearance),
            no_shorts,
            report.hard_drc_clean(),
            emi_term,
            tpeak_term,
            std::cmp::Reverse((report.risk_score * 1000.0) as i64),
            density_term,
        );
        let improved = best.as_ref().map(|(_, _, _, s)| score > *s).unwrap_or(true);
        if improved {
            best = Some((rb, comps.clone(), report, score));
            stale = 0;
        } else {
            stale += 1;
            if stale >= cfg.patience {
                break;
            }
        }
    }

    let (board, comps, report, score) =
        best.expect("invariant: at least round 0 executes in cooptimize");
    let used = layers_used(&board);
    CoOptResult {
        board,
        comps,
        report,
        legal: score.1,
        complete: score.0,
        rounds_run,
        layer_count: spec.nlayers,
        layers_used: used,
    }
}
