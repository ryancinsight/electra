//! Min-layer, min-area, and multi-objective Pareto outer search wrappers over
//! [`cooptimize_with_audit`].

use aequitas::systems::si::{
    quantities::{Area, Length, TemperatureDifference, ThermalConductivity},
    units::Nanometer,
};
use electra_board::{
    audit::AuditPolicy,
    board::Board,
    geom::{GridSpec, Nm},
    place::{Component, FootprintDef},
    rules::DesignRules,
};

use crate::thermal::{HeatTransferCoefficient, solve_board};

use super::config::{CoOpt, CoOptHooks, DomainAudit, NoDomainAudit};
use super::cooptimize::cooptimize_with_audit;
use super::metrics::component_clearance_clean;
use super::result::CoOptResult;

/// Find the fewest copper layers in `layer_options` (tried in order) that route the design
/// complete, legal, hard-DRC-clean, and courtyard-clearance-clean using [`CoOptHooks::default`].
#[must_use]
pub fn cooptimize_min_layers(
    nets_template: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
    cfg: &CoOpt,
    layer_options: &[usize],
) -> Option<CoOptResult> {
    cooptimize_min_layers_with_audit(
        nets_template,
        comps,
        lib,
        rules,
        cfg,
        &AuditPolicy::default(),
        &NoDomainAudit,
        layer_options,
    )
}

/// Find the fewest copper layers in `layer_options` (tried in order) that route the design
/// complete, legal, hard-DRC-clean, and courtyard-clearance-clean under custom [`CoOptHooks`].
#[must_use]
pub fn cooptimize_min_layers_with(
    nets_template: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
    cfg: &CoOpt,
    hooks: &CoOptHooks,
    layer_options: &[usize],
) -> Option<CoOptResult> {
    cooptimize_min_layers_with_audit(
        nets_template,
        comps,
        lib,
        rules,
        cfg,
        &hooks.audit_policy,
        &hooks.domain_audit,
        layer_options,
    )
}

/// Find the fewest copper layers in `layer_options` (tried in order) that route the design
/// complete, legal, hard-DRC-clean, and courtyard-clearance-clean under a static-dispatch
/// [`DomainAudit`].
#[allow(clippy::too_many_arguments)]
#[must_use]
pub fn cooptimize_min_layers_with_audit<D: DomainAudit>(
    nets_template: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
    cfg: &CoOpt,
    audit_policy: &AuditPolicy,
    domain_audit: &D,
    layer_options: &[usize],
) -> Option<CoOptResult> {
    let mut last: Option<CoOptResult> = None;
    for &nl in layer_options {
        if nl == 0 {
            continue;
        }
        let mut tmpl = nets_template.clone();
        tmpl.spec.nlayers = nl;
        let r = cooptimize_with_audit(
            &tmpl,
            comps.to_vec(),
            lib,
            rules,
            cfg,
            audit_policy,
            domain_audit,
        );
        if r.complete
            && r.legal
            && r.report.hard_drc_clean()
            && component_clearance_clean(&r, lib, cfg)
        {
            return Some(r);
        }
        let better = last
            .as_ref()
            .map(|p| {
                (
                    r.complete,
                    r.legal,
                    component_clearance_clean(&r, lib, cfg),
                    r.report.hard_drc_clean(),
                    std::cmp::Reverse((r.report.risk_score * 1000.0) as i64),
                ) > (
                    p.complete,
                    p.legal,
                    component_clearance_clean(p, lib, cfg),
                    p.report.hard_drc_clean(),
                    std::cmp::Reverse((p.report.risk_score * 1000.0) as i64),
                )
            })
            .unwrap_or(true);
        if better {
            last = Some(r);
        }
    }
    last
}

/// Find the smallest board size in `sizes` (sorted smallest-area first) that routes complete,
/// legal, hard-DRC-clean, and courtyard-clearance-clean using [`CoOptHooks::default`].
#[must_use]
pub fn cooptimize_min_area(
    nets_template: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
    cfg: &CoOpt,
    sizes: &[(Nm, Nm)],
) -> Option<CoOptResult> {
    cooptimize_min_area_with_audit(
        nets_template,
        comps,
        lib,
        rules,
        cfg,
        &AuditPolicy::default(),
        &NoDomainAudit,
        sizes,
    )
}

/// Find the smallest board size in `sizes` (sorted smallest-area first) that routes complete,
/// legal, hard-DRC-clean, and courtyard-clearance-clean under custom [`CoOptHooks`].
#[must_use]
pub fn cooptimize_min_area_with(
    nets_template: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
    cfg: &CoOpt,
    hooks: &CoOptHooks,
    sizes: &[(Nm, Nm)],
) -> Option<CoOptResult> {
    cooptimize_min_area_with_audit(
        nets_template,
        comps,
        lib,
        rules,
        cfg,
        &hooks.audit_policy,
        &hooks.domain_audit,
        sizes,
    )
}

/// Find the smallest board size in `sizes` (sorted smallest-area first) that routes complete,
/// legal, hard-DRC-clean, and courtyard-clearance-clean under a static-dispatch [`DomainAudit`].
#[allow(clippy::too_many_arguments)]
#[must_use]
pub fn cooptimize_min_area_with_audit<D: DomainAudit>(
    nets_template: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
    cfg: &CoOpt,
    audit_policy: &AuditPolicy,
    domain_audit: &D,
    sizes: &[(Nm, Nm)],
) -> Option<CoOptResult> {
    let mut order: Vec<(Nm, Nm)> = sizes.to_vec();
    order.sort_by_key(|(w, h)| w.0.saturating_mul(h.0));
    let mut best: Option<CoOptResult> = None;
    for (w, h) in order {
        let Ok(spec) = GridSpec::cover(w, h, nets_template.spec.pitch, nets_template.spec.nlayers)
        else {
            continue;
        };
        let mut tmpl = nets_template.clone();
        tmpl.spec = spec;
        let mut c = *cfg;
        c.place.board = (w, h);
        let r = cooptimize_with_audit(
            &tmpl,
            comps.to_vec(),
            lib,
            rules,
            &c,
            audit_policy,
            domain_audit,
        );
        if r.complete
            && r.legal
            && r.report.hard_drc_clean()
            && component_clearance_clean(&r, lib, &c)
        {
            return Some(r);
        }
        let better = best
            .as_ref()
            .map(|p| {
                (
                    r.complete,
                    r.legal,
                    component_clearance_clean(&r, lib, &c),
                    r.report.hard_drc_clean(),
                    std::cmp::Reverse((r.report.risk_score * 1000.0) as i64),
                ) > (
                    p.complete,
                    p.legal,
                    component_clearance_clean(p, lib, &c),
                    p.report.hard_drc_clean(),
                    std::cmp::Reverse((p.report.risk_score * 1000.0) as i64),
                )
            })
            .unwrap_or(true);
        if better {
            best = Some(r);
        }
    }
    best
}

/// One non-dominated board configuration on the multi-objective Pareto front over
/// `(area, peak_temp_rise, risk_score, wirelength)`.
#[derive(Debug, Clone)]
pub struct ParetoBoardCandidate {
    /// Board `(width, height)` that produced this candidate.
    pub board_size: (Nm, Nm),
    /// Copper layer count configured for this candidate.
    pub layer_count: usize,
    /// Thermal feedback weight configured for this candidate.
    pub thermal_weight: f64,
    /// Physical board area `width * height`.
    pub area: Area,
    /// Steady-state peak temperature rise above ambient across the routed placement.
    pub peak_temp_rise: TemperatureDifference,
    /// Aggregate critic risk score (`result.report.risk_score`).
    pub risk_score: f64,
    /// Total routed copper trace length across all layers.
    pub wirelength: Length,
    /// Full co-optimization outcome (routed board, placement, fault report, legality).
    pub result: CoOptResult,
}

/// Sweep candidate `(board_size, layer_count, thermal_weight)` configurations and return the
/// non-dominated Pareto front over `(area, peak_temp_rise, risk_score, wirelength)` using
/// [`AuditPolicy::default`] and [`NoDomainAudit`].
#[allow(clippy::too_many_arguments)]
#[must_use]
pub fn cooptimize_pareto(
    nets_template: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
    cfg: &CoOpt,
    sizes: &[(Nm, Nm)],
    layer_options: &[usize],
    thermal_weights: &[f64],
) -> Vec<ParetoBoardCandidate> {
    cooptimize_pareto_with_audit(
        nets_template,
        comps,
        lib,
        rules,
        cfg,
        &AuditPolicy::default(),
        &NoDomainAudit,
        sizes,
        layer_options,
        thermal_weights,
    )
}

/// Sweep candidate `(board_size, layer_count, thermal_weight)` configurations under a
/// static-dispatch [`DomainAudit`] and return the non-dominated Pareto front over
/// `(area, peak_temp_rise, risk_score, wirelength)`.
///
/// When at least one evaluated configuration is clean (complete, legal, hard-DRC-clean, and
/// courtyard-clearance-clean), the Pareto front is computed over clean configurations only;
/// otherwise it falls back to the non-dominated front across all evaluated configurations.
#[allow(clippy::too_many_arguments)]
#[must_use]
pub fn cooptimize_pareto_with_audit<D: DomainAudit>(
    nets_template: &Board<GridSpec>,
    comps: &[Component],
    lib: &[FootprintDef],
    rules: &DesignRules,
    cfg: &CoOpt,
    audit_policy: &AuditPolicy,
    domain_audit: &D,
    sizes: &[(Nm, Nm)],
    layer_options: &[usize],
    thermal_weights: &[f64],
) -> Vec<ParetoBoardCandidate> {
    let k_eff = ThermalConductivity::from_base(20.0);
    let thickness = Length::from_base(1.6e-3);
    let h_conv = HeatTransferCoefficient::from_base(10.0);

    let mut clean: Vec<ParetoBoardCandidate> = Vec::new();
    let mut all: Vec<ParetoBoardCandidate> = Vec::new();

    for &(w, h) in sizes {
        for &nl in layer_options {
            let Ok(spec) = GridSpec::cover(w, h, nets_template.spec.pitch, nl) else {
                continue;
            };
            let mut tmpl = nets_template.clone();
            tmpl.spec = spec;
            for &tw in thermal_weights {
                if !(tw.is_finite() && tw >= 0.0) {
                    continue;
                }
                let mut c = *cfg;
                c.place.board = (w, h);
                c.thermal_weight = tw;
                let r = cooptimize_with_audit(
                    &tmpl,
                    comps.to_vec(),
                    lib,
                    rules,
                    &c,
                    audit_policy,
                    domain_audit,
                );
                let tfield = solve_board(
                    spec,
                    &r.comps,
                    lib,
                    c.dissipation,
                    k_eff,
                    thickness,
                    h_conv,
                    150,
                );
                let area = w.length() * h.length();
                let peak_temp_rise = tfield.peak();
                let risk_score = r.report.risk_score;
                let wirelength = Length::from_unit::<Nanometer>(
                    r.board
                        .tracks
                        .iter()
                        .map(|t| {
                            let dx = (t.end.x.0 - t.start.x.0) as f64;
                            let dy = (t.end.y.0 - t.start.y.0) as f64;
                            dx.hypot(dy)
                        })
                        .sum(),
                );
                let is_clean = r.complete
                    && r.legal
                    && r.report.hard_drc_clean()
                    && component_clearance_clean(&r, lib, &c);
                let cand = ParetoBoardCandidate {
                    board_size: (w, h),
                    layer_count: nl,
                    thermal_weight: tw,
                    area,
                    peak_temp_rise,
                    risk_score,
                    wirelength,
                    result: r,
                };
                if is_clean {
                    clean.push(cand);
                } else {
                    all.push(cand);
                }
            }
        }
    }

    let pool = if clean.is_empty() { all } else { clean };
    let obj = |c: &ParetoBoardCandidate| -> [f64; 4] {
        [
            c.area.into_base(),
            c.peak_temp_rise.into_base(),
            c.risk_score,
            c.wirelength.into_base(),
        ]
    };
    let dominates = |a: [f64; 4], b: [f64; 4]| -> bool {
        let mut strict = false;
        for (ai, bi) in a.into_iter().zip(b) {
            if !ai.is_finite() || !bi.is_finite() || ai > bi + 1e-12 {
                return false;
            }
            if ai + 1e-12 < bi {
                strict = true;
            }
        }
        strict
    };

    let objs: Vec<[f64; 4]> = pool.iter().map(obj).collect();
    let mut front: Vec<ParetoBoardCandidate> = Vec::new();
    for (i, cand) in pool.into_iter().enumerate() {
        let is_dominated = objs
            .iter()
            .enumerate()
            .any(|(j, &other)| j != i && dominates(other, objs[i]));
        if !is_dominated {
            front.push(cand);
        }
    }
    front.sort_by(|a, b| {
        obj(a)
            .into_iter()
            .zip(obj(b))
            .find_map(|(x, y)| match x.total_cmp(&y) {
                std::cmp::Ordering::Equal => None,
                ord => Some(ord),
            })
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    front
}
