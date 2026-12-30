//! Board-geometry physics checks: HV creepage spacing, ampacity headroom, shared `core_checks`,
//! HDI via census, micro-via aspect ratio check, and net length / group skew.

use crate::ampacity::CopperWeight;
use aequitas::systems::si::quantities::{
    Dimensionless, ElectricCurrent, Length, TemperatureDifference,
};
use electra_board::{
    board::{Board, LayerId, NetClassKind, NetId, ViaKind},
    geom::{GridSpec, Point, dist_point_seg_nm, dist_seg_seg_nm},
    rules::DesignRules,
};

use crate::ampacity::ipc2221_min_width;

use super::check::{Bound, Check};

fn pad_layer_span(layers: &[LayerId], nlayers: usize) -> Option<(u16, u16)> {
    if layers.is_empty() {
        return None;
    }
    if layers.len() > 1 {
        // Preserve the workspace-wide `pad.layers.len() > 1` through-hole convention (`0..nlayers`).
        let top = u16::try_from(nlayers.saturating_sub(1)).unwrap_or(u16::MAX);
        let max_listed = layers.iter().map(|l| l.0).max().unwrap_or(0);
        return Some((0, top.max(max_listed)));
    }
    Some((layers[0].0, layers[0].0))
}

fn spans_overlap(a: (u16, u16), b: (u16, u16)) -> bool {
    a.0 <= b.1 && b.0 <= a.1
}

/// Smallest same-layer spacing between copper features (pads, vias, and routed tracks) of two
/// *different* nets where at least one is high-voltage ([`NetClassKind::Hv`]).
///
/// Considers pad-to-pad, pad/via-to-via (subtracting via annular-ring radius `Via::diameter / 2`),
/// track-to-pad/via (subtracting half track width and via radius), and track-to-track
/// (edge-to-edge) pairs sharing at least one copper layer. Returns `+∞` when no overlapping
/// cross-net HV pair exists.
#[must_use]
pub fn min_hv_spacing(board: &Board<GridSpec>) -> Length {
    const NM_TO_M: f64 = 1e-9;
    let is_hv = |n: NetId| matches!(board.class_of(n), NetClassKind::Hv);

    let nlayers = board.spec.nlayers;
    let mut points: Vec<(Point, NetId, (u16, u16), f64)> = Vec::new();
    for p in &board.pads {
        if let (Some(n), Some(span)) = (p.net, pad_layer_span(&p.layers, nlayers)) {
            points.push((p.pos, n, span, 0.0));
        }
    }
    for v in &board.vias {
        let lo = v.from.0.min(v.to.0);
        let hi = v.from.0.max(v.to.0);
        let radius_nm = v.diameter.0.max(0) as f64 * 0.5;
        points.push((v.pos, v.net, (lo, hi), radius_nm));
    }

    let mut min_m = f64::INFINITY;
    for i in 0..points.len() {
        let (pi, ni, span_i, ri_nm) = points[i];
        for &(pj, nj, span_j, rj_nm) in points.iter().skip(i + 1) {
            if ni == nj || !(is_hv(ni) || is_hv(nj)) || !spans_overlap(span_i, span_j) {
                continue;
            }
            let d_m = (pi.euclid(pj).into_base() - (ri_nm + rj_nm) * NM_TO_M).max(0.0);
            if d_m < min_m {
                min_m = d_m;
            }
        }
    }

    // Check routed tracks against pads/vias and against other tracks on the same copper layer.
    for (ti, t) in board.tracks.iter().enumerate() {
        let t_span = (t.layer.0, t.layer.0);
        let half_w = t.width.0.max(0) as f64 * 0.5;
        let t_hv = is_hv(t.net);
        for &(p, pn, p_span, r_nm) in &points {
            if t.net == pn || !(t_hv || is_hv(pn)) || !spans_overlap(t_span, p_span) {
                continue;
            }
            let d_m = (dist_point_seg_nm(p, t.start, t.end) - half_w - r_nm).max(0.0) * NM_TO_M;
            if d_m < min_m {
                min_m = d_m;
            }
        }
        for o in board.tracks.iter().skip(ti + 1) {
            if t.net == o.net || t.layer != o.layer || !(t_hv || is_hv(o.net)) {
                continue;
            }
            let o_half_w = o.width.0.max(0) as f64 * 0.5;
            let d_m = (dist_seg_seg_nm(t.start, t.end, o.start, o.end) - half_w - o_half_w)
                .max(0.0)
                * NM_TO_M;
            if d_m < min_m {
                min_m = d_m;
            }
        }
    }

    Length::from_base(min_m)
}

/// Worst-case ampacity headroom across all current-carrying non-plane nets:
/// `min_track (routed_width − IPC2221_required_width(layer))`, using external IPC-2221 limits on
/// outer copper layers (`0` and `nlayers - 1`) and internal limits on inner layers.
///
/// Negative values indicate an under-sized track; `+∞` indicates no carrying non-plane net has
/// routed tracks.
#[must_use]
pub fn worst_ampacity_margin(
    board: &Board<GridSpec>,
    current_of: impl Fn(NetId) -> ElectricCurrent,
    temp_rise: TemperatureDifference,
    copper: CopperWeight,
) -> Length {
    let nlayers = board.spec.nlayers;
    let mut worst_m = f64::INFINITY;
    for net in &board.nets {
        let amps = current_of(net.id).into_base();
        if amps == 0.0 {
            continue;
        }
        if board.zones.iter().any(|z| z.net == net.id) {
            continue;
        }
        if !amps.is_finite() {
            if board.tracks.iter().any(|t| t.net == net.id) {
                return Length::from_base(if amps.is_nan() {
                    f64::NAN
                } else {
                    f64::NEG_INFINITY
                });
            }
            continue;
        }
        let mag = ElectricCurrent::from_base(amps.abs());
        let req_ext_m = ipc2221_min_width(mag, temp_rise, copper, false).into_base();
        let req_int_m = ipc2221_min_width(mag, temp_rise, copper, true).into_base();
        for t in board.tracks.iter().filter(|t| t.net == net.id) {
            let internal = t.layer.0 > 0 && (t.layer.0 as usize + 1) < nlayers;
            let required_m = if internal { req_int_m } else { req_ext_m };
            let margin = t.width.length().into_base() - required_m;
            if margin.is_nan() {
                return Length::from_base(f64::NAN);
            }
            worst_m = worst_m.min(margin);
        }
    }
    Length::from_base(worst_m)
}

/// Five core physics checks shared across board designs: thermal rise, ampacity headroom, copper
/// imbalance, via-adjacency count, and dangling track ends.
#[allow(clippy::too_many_arguments)]
#[must_use]
pub fn core_checks(
    peak_rise: TemperatureDifference,
    dt_max: TemperatureDifference,
    ampacity_margin: Length,
    copper_imbalance: Dimensionless,
    copper_imbalance_max: Dimensionless,
    via_adjacency: usize,
    dangling: usize,
) -> Vec<Check> {
    vec![
        Check::Rise(Bound::upper("thermal rise", peak_rise, dt_max)),
        Check::Length(Bound::lower(
            "ampacity headroom",
            ampacity_margin,
            Length::default(),
        )),
        Check::Fraction(Bound::upper(
            "copper imbalance",
            copper_imbalance,
            copper_imbalance_max,
        )),
        Check::Count(Bound::upper("via-adjacency", via_adjacency, 0)),
        Check::Count(Bound::upper("dangling ends", dangling, 0)),
    ]
}

/// Census of via construction classes on a board.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct ViaCensus {
    /// Full-stack mechanically-drilled vias.
    pub through: usize,
    /// Outer-to-inner mechanically-drilled vias.
    pub blind: usize,
    /// Inner-to-inner mechanically-drilled vias.
    pub buried: usize,
    /// Laser-drilled adjacent-layer build-up (HDI) micro-vias.
    pub micro: usize,
    /// Vias sitting in a pad, filled and plated over (VIPPO).
    pub vippo: usize,
}

/// Tally the board's vias by construction class and VIPPO fill status.
#[must_use]
pub fn via_census(board: &Board<GridSpec>) -> ViaCensus {
    let mut c = ViaCensus::default();
    for v in &board.vias {
        match v.kind {
            ViaKind::Through => c.through += 1,
            ViaKind::Blind => c.blind += 1,
            ViaKind::Buried => c.buried += 1,
            ViaKind::Micro => c.micro += 1,
        }
        if v.filled {
            c.vippo += 1;
        }
    }
    c
}

/// HDI manufacturability check for micro-via aspect ratio (`build_up / rules.microvia_drill`).
///
/// Passes vacuously (`0.0 <= rules.max_microvia_ar`) when the board contains no micro-vias.
#[must_use]
pub fn microvia_aspect_check(
    board: &Board<GridSpec>,
    rules: &DesignRules,
    build_up: Length,
) -> Check {
    let has_micro = board.vias.iter().any(|v| matches!(v.kind, ViaKind::Micro));
    let drill_m = rules.microvia_drill.length().into_base();
    let mut ar = if has_micro && drill_m > 0.0 {
        build_up.into_base() / drill_m
    } else if has_micro {
        f64::INFINITY
    } else {
        0.0
    };
    if ar > rules.max_microvia_ar && ar <= rules.max_microvia_ar + 1e-9 {
        ar = rules.max_microvia_ar;
    }
    Check::Ratio(Bound::upper(
        "microvia aspect ratio",
        Dimensionless::from_base(ar),
        Dimensionless::from_base(rules.max_microvia_ar),
    ))
}

/// Total routed copper length on `net` (sum of its track-segment lengths).
#[must_use]
pub fn net_length(board: &Board<GridSpec>, net: NetId) -> Length {
    let total_m: f64 = board
        .tracks
        .iter()
        .filter(|t| t.net == net)
        .map(|t| t.start.euclid(t.end).into_base())
        .sum();
    Length::from_base(total_m)
}

/// Length skew (`max - min`) across the routed nets in `nets`.
///
/// Returns zero when fewer than two nets in `nets` have non-zero routed copper.
#[must_use]
pub fn group_skew(board: &Board<GridSpec>, nets: &[NetId]) -> Length {
    let lens: Vec<f64> = nets
        .iter()
        .map(|&n| net_length(board, n).into_base())
        .filter(|&l| l > 0.0)
        .collect();
    if lens.len() < 2 {
        return Length::default();
    }
    let max = lens.iter().copied().fold(0.0_f64, f64::max);
    let min = lens.iter().copied().fold(f64::INFINITY, f64::min);
    Length::from_base(max - min)
}
