//! Active serpentine / trombone delay-line and superconducting CPW resonator meander synthesis.
//!
//! Synthesizes exact-length planar meander paths between two endpoints (or inside a bounding
//! box for quarter-wave / half-wave CPW resonators) using either [`CircularArc`] or
//! `G^2`-continuous [`EulerBend`] U-turns, hitting the requested physical length to within
//! integer-nanometre quantization (`< 50 nm`).
use crate::geom::{CircularArc, EulerBend, Nm, Point, length_from_nm};
use aequitas::systems::si::quantities::{Angle, Length};
use aequitas::systems::si::units::Nanometer;
use std::f64::consts::{FRAC_PI_2, PI};

/// Bend style for meander turns.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BendStyle {
    /// Constant-curvature circular arc U-turn (`R = bend_radius`, arc length `pi R`).
    Circular,
    /// `G^2`-continuous clothoid Euler U-turn (`R_min = bend_radius`, arc length `2 pi R_min`).
    Euler,
}

/// Lateral side on which meander lobes protrude relative to the `start -> end` axis.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum MeanderSide {
    /// Alternate `+y` (left) and `-y` (right) lobes for a balanced symmetric footprint.
    #[default]
    Alternating,
    /// All lobes protrude strictly to the left (`+y` normal) of `start -> end`.
    Left,
    /// All lobes protrude strictly to the right (`-y` normal) of `start -> end`.
    Right,
}

/// Specification for synthesizing an active serpentine / trombone delay-line meander.
#[derive(Clone, Copy, Debug)]
pub struct MeanderSpec {
    /// Starting point of the meander along the main propagation axis.
    pub start: Point,
    /// Ending point of the meander (defines axis direction and straight span).
    pub end: Point,
    /// Target total centerline length (must be `>= ||end - start||`).
    pub target_length: Length,
    /// Bend radius (`R` for circular arcs, `R_min` for Euler bends; half of U-turn pitch).
    pub bend_radius: Nm,
    /// Maximum lateral excursion (half-width amplitude) permitted on each side of the centerline.
    pub max_amplitude: Nm,
    /// Lead-in and lead-out straight margin at both ends before the first / after the last turn.
    pub lead_margin: Nm,
    /// Turn geometry style.
    pub bend_style: BendStyle,
    /// Tessellation chord-error tolerance (`Nm`).
    pub chord_error: Nm,
}

/// Synthesized meander polyline and measured length diagnostics.
#[derive(Clone, Debug)]
pub struct SynthesizedMeander {
    /// Ordered centerline vertices on the integer nanometre grid.
    pub points: Vec<Point>,
    /// Number of lateral lobes (half-waves) inserted.
    pub lobes: usize,
    /// Straight lateral leg length per lobe (`Nm`).
    pub leg_length: Nm,
    /// Measured total Euclidean centerline length of `points`.
    pub achieved_length: Length,
    /// Signed length error `achieved_length - target_length`.
    pub length_error: Length,
}

/// Failure during meander or resonator synthesis.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MeanderError {
    /// Geometry parameters (radius, amplitude, margins, chord error) are non-positive or invalid.
    InvalidGeometry,
    /// Target length is shorter than the direct straight-line distance between `start` and `end`.
    TargetTooShort,
    /// Requested target length cannot fit inside `max_amplitude` and the available axial span.
    CannotFitLength,
}

impl std::fmt::Display for MeanderError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::InvalidGeometry => "meander geometry parameters must be positive and valid",
            Self::TargetTooShort => {
                "target length is shorter than the direct start-to-end distance"
            }
            Self::CannotFitLength => "target length exceeds the capacity of the meander envelope",
        })
    }
}

impl std::error::Error for MeanderError {}

/// Measure total Euclidean length of a polyline in nanometres (internal helper).
#[must_use]
pub(crate) fn polyline_length_nm(points: &[Point]) -> f64 {
    points.windows(2).map(|w| w[0].euclid_nm(w[1])).sum()
}

/// Measure total physical [`Length`] of a polyline.
#[must_use]
pub fn polyline_length(points: &[Point]) -> Length {
    length_from_nm(polyline_length_nm(points))
}

/// Synthesize a smooth serpentine / trombone meander matching `spec.target_length` with
/// alternating symmetric lobes on both sides of `start -> end`.
pub fn synthesize_meander(spec: MeanderSpec) -> Result<SynthesizedMeander, MeanderError> {
    synthesize_meander_sided(spec, MeanderSide::Alternating)
}

/// Synthesize a smooth serpentine / trombone meander matching `spec.target_length` on the
/// specified lateral [`MeanderSide`] (`Left` / `Right` keep all phase-matching bumps strictly
/// outward away from an adjacent differential-pair rail).
///
/// Automatically uses a smooth symmetric shallow arc-bump (`+theta, -2*theta, +theta`,
/// `theta in (0, pi/2)`) when the required extra length is smaller than one full 180-degree
/// trombone lobe, avoiding overshoot on small skew-matching adjustments.
pub fn synthesize_meander_sided(
    spec: MeanderSpec,
    side: MeanderSide,
) -> Result<SynthesizedMeander, MeanderError> {
    let target_nm = spec.target_length.in_unit::<Nanometer>();
    let r = spec.bend_radius.0 as f64;
    let max_amp = spec.max_amplitude.0 as f64;
    let lead = spec.lead_margin.0 as f64;
    if !(target_nm.is_finite()
        && target_nm > 0.0
        && spec.bend_radius.0 > 0
        && spec.max_amplitude.0 > spec.bend_radius.0
        && spec.lead_margin.0 >= 0
        && spec.chord_error.0 > 0)
    {
        return Err(MeanderError::InvalidGeometry);
    }

    let dx = (spec.end.x.0 - spec.start.x.0) as f64;
    let dy = (spec.end.y.0 - spec.start.y.0) as f64;
    let span = dx.hypot(dy);
    if span <= 1.0 {
        return Err(MeanderError::InvalidGeometry);
    }
    if target_nm + 1.0 < span {
        return Err(MeanderError::TargetTooShort);
    }
    if (target_nm - span).abs() <= 10.0 {
        let pts = vec![spec.start, spec.end];
        let achieved = polyline_length_nm(&pts);
        return Ok(SynthesizedMeander {
            points: pts,
            lobes: 0,
            leg_length: Nm(0),
            achieved_length: length_from_nm(achieved),
            length_error: length_from_nm(achieved - target_nm),
        });
    }

    let usable_span = span - 2.0 * lead;
    let axis_angle = dy.atan2(dx);
    let (dx90, dy90, len90, dy180, len180) = turn_metrics(spec.bend_radius, spec.bend_style);
    let apex_y = match spec.bend_style {
        BendStyle::Circular => r,
        BendStyle::Euler => {
            let b = EulerBend::new(
                Point::default(),
                Angle::from_base(FRAC_PI_2),
                Angle::from_base(-PI),
                spec.bend_radius,
            )
            .unwrap();
            (b.point_at(0.5).y.0 as f64).abs()
        }
    };
    let w_lobe = 2.0 * dx90 + dy180;
    let extra_needed = target_nm - span;
    let base_extra_per_lobe = (2.0 * len90 + len180) - w_lobe;

    // Small extra length (< 1 full 180-deg lobe): synthesize a smooth shallow 3-turn arc bump
    // (+theta, -2*theta, +theta) with theta in (0, pi/2] that hits `extra_needed` smoothly!
    if extra_needed < base_extra_per_lobe {
        let sgn = match side {
            MeanderSide::Alternating | MeanderSide::Left => 1.0,
            MeanderSide::Right => -1.0,
        };
        // First find the maximum feasible turn angle theta_max in (0, pi/2] that fits strictly
        // inside both `usable_span` and `max_amp`.
        let mut tmax_lo = 0.0_f64;
        let mut tmax_hi = FRAC_PI_2;
        for _ in 0..50 {
            let mid = 0.5 * (tmax_lo + tmax_hi);
            let (w_b, y_b, _) = shallow_bump_metrics(spec.bend_radius, spec.bend_style, mid);
            if w_b <= usable_span && y_b <= max_amp {
                tmax_lo = mid;
            } else {
                tmax_hi = mid;
            }
        }
        let theta_max = tmax_lo;
        if theta_max <= 1e-4 {
            return Err(MeanderError::CannotFitLength);
        }
        let (_, _, dl_max) = shallow_bump_metrics(spec.bend_radius, spec.bend_style, theta_max);
        if dl_max + 5.0 < extra_needed {
            return Err(MeanderError::CannotFitLength);
        }

        let mut lo = 1e-4_f64;
        let mut hi = theta_max;
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            let (_, _, dl_b) = shallow_bump_metrics(spec.bend_radius, spec.bend_style, mid);
            if dl_b < extra_needed {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let mut theta = 0.5 * (lo + hi);
        let (w_b, y_b, _) = shallow_bump_metrics(spec.bend_radius, spec.bend_style, theta);
        if w_b > usable_span + 1.0 || y_b > max_amp + 1.0 {
            return Err(MeanderError::CannotFitLength);
        }
        let build_bump = |th: f64| -> Vec<Point> {
            build_shallow_bump_polyline(
                spec.start,
                spec.end,
                axis_angle,
                span,
                th,
                sgn,
                spec.bend_radius,
                spec.bend_style,
                spec.chord_error,
            )
        };
        let mut pts = build_bump(theta);
        for _ in 0..5 {
            let err = target_nm - polyline_length_nm(&pts);
            if err.abs() <= 5.0 {
                break;
            }
            let d_th = 1e-4;
            let dl_p = shallow_bump_metrics(
                spec.bend_radius,
                spec.bend_style,
                (theta + d_th).min(theta_max),
            )
            .2;
            let dl_m =
                shallow_bump_metrics(spec.bend_radius, spec.bend_style, (theta - d_th).max(1e-4)).2;
            let deriv = (dl_p - dl_m) / (2.0 * d_th);
            if deriv.abs() < 1e-6 {
                break;
            }
            theta = (theta + err / deriv).clamp(1e-4, theta_max);
            pts = build_bump(theta);
        }
        let achieved = polyline_length_nm(&pts);
        return Ok(SynthesizedMeander {
            points: pts,
            lobes: 1,
            leg_length: Nm(0),
            achieved_length: length_from_nm(achieved),
            length_error: length_from_nm(achieved - target_nm),
        });
    }

    let max_lobes = (usable_span / w_lobe).floor() as usize;
    let leg_max = max_amp - dy90 - apex_y;
    if max_lobes == 0 || leg_max < 0.0 {
        return Err(MeanderError::CannotFitLength);
    }

    // Pick minimum number of lobes `n in 1..=max_lobes` that can deliver `extra_needed` with `0 <= leg <= leg_max`.
    let mut chosen = None;
    for n in 1..=max_lobes {
        let nf = n as f64;
        let min_extra = nf * base_extra_per_lobe;
        let max_extra = nf * (base_extra_per_lobe + 2.0 * leg_max);
        if extra_needed + 1.0 >= min_extra && extra_needed <= max_extra + 1.0 {
            let leg = ((extra_needed - min_extra) / (2.0 * nf)).clamp(0.0, leg_max);
            chosen = Some((n, leg));
            break;
        }
    }
    let (lobes, mut leg) = chosen.ok_or(MeanderError::CannotFitLength)?;

    // Fine-tune `leg` (4 iterations) so the tessellated integer-nm polyline hits `target_nm` accurately!
    let build = |leg_val: f64| -> Vec<Point> {
        build_trombone_polyline(
            spec.start,
            spec.end,
            axis_angle,
            span,
            lobes,
            leg_val,
            w_lobe,
            spec.bend_radius,
            spec.bend_style,
            spec.chord_error,
            side,
        )
    };

    let mut pts = build(leg);
    for _ in 0..4 {
        let err = target_nm - polyline_length_nm(&pts);
        if err.abs() <= 5.0 {
            break;
        }
        leg = (leg + err / (2.0 * lobes as f64)).clamp(0.0, leg_max);
        pts = build(leg);
    }
    let achieved = polyline_length_nm(&pts);
    Ok(SynthesizedMeander {
        points: pts,
        lobes,
        leg_length: Nm(leg.round() as i64),
        achieved_length: length_from_nm(achieved),
        length_error: length_from_nm(achieved - target_nm),
    })
}

/// Exact `(axial_width_nm, max_lateral_y_nm, extra_length_nm)` of a symmetric 3-turn shallow bump
/// (`+theta`, `-2*theta`, `+theta`) with bend radius `radius` and turn angle `theta in (0, pi/2]`.
fn shallow_bump_metrics(radius: Nm, style: BendStyle, theta: f64) -> (f64, f64, f64) {
    match style {
        BendStyle::Circular => {
            let r = radius.0 as f64;
            let w = 4.0 * r * theta.sin();
            let y_max = 2.0 * r * (1.0 - theta.cos());
            let dl = 4.0 * r * (theta - theta.sin());
            (w, y_max, dl)
        }
        BendStyle::Euler => {
            let b1 = EulerBend::new(
                Point::default(),
                Angle::from_base(0.0),
                Angle::from_base(theta),
                radius,
            )
            .unwrap();
            let e1 = b1.end_point();
            let b2 = EulerBend::new(
                e1,
                Angle::from_base(theta),
                Angle::from_base(-2.0 * theta),
                radius,
            )
            .unwrap();
            let e2 = b2.end_point();
            let apex = b2.point_at(0.5);
            let w = e2.x.0 as f64 + e1.x.0 as f64;
            let y_max = (apex.y.0 as f64).abs();
            let total_l = (2.0 * b1.arc_length().into_base() + b2.arc_length().into_base()) * 1e9;
            (w, y_max, (total_l - w).max(0.0))
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn build_shallow_bump_polyline(
    start: Point,
    end: Point,
    axis_angle: f64,
    span: f64,
    theta: f64,
    sgn: f64,
    radius: Nm,
    style: BendStyle,
    chord_error: Nm,
) -> Vec<Point> {
    let (w_bump, _, _) = shallow_bump_metrics(radius, style, theta);
    let lead_x = 0.5 * (span - w_bump).max(0.0);
    let mut local: Vec<(f64, f64)> = Vec::new();
    let push_pt = |pts: &mut Vec<(f64, f64)>, p: (f64, f64)| {
        if let Some(&last) = pts.last()
            && (last.0 - p.0).hypot(last.1 - p.1) < 0.5
        {
            return;
        }
        pts.push(p);
    };
    let append_turn =
        |pts: &mut Vec<(f64, f64)>, p0: (f64, f64), in_ang: f64, turn: f64| -> (f64, f64) {
            let p_int = Point::new(Nm(p0.0.round() as i64), Nm(p0.1.round() as i64));
            let sampled = match style {
                BendStyle::Circular => CircularArc::tangent_turn(
                    p_int,
                    Angle::from_base(in_ang),
                    Angle::from_base(turn),
                    radius,
                )
                .unwrap()
                .tessellate(chord_error),
                BendStyle::Euler => EulerBend::new(
                    p_int,
                    Angle::from_base(in_ang),
                    Angle::from_base(turn),
                    radius,
                )
                .unwrap()
                .tessellate(chord_error),
            };
            let mut last = p0;
            for sp in sampled {
                let pf = (sp.x.0 as f64, sp.y.0 as f64);
                push_pt(pts, pf);
                last = pf;
            }
            last
        };

    push_pt(&mut local, (0.0, 0.0));
    let mut cur = (lead_x, 0.0);
    push_pt(&mut local, cur);
    cur = append_turn(&mut local, cur, 0.0, sgn * theta);
    cur = append_turn(&mut local, cur, sgn * theta, -2.0 * sgn * theta);
    cur = append_turn(&mut local, cur, -sgn * theta, sgn * theta);
    let _ = cur;
    push_pt(&mut local, (span, 0.0));

    let (ca, sa) = (axis_angle.cos(), axis_angle.sin());
    let mut world: Vec<Point> = local
        .into_iter()
        .map(|(lx, ly)| {
            let wx = start.x.0 as f64 + ca * lx - sa * ly;
            let wy = start.y.0 as f64 + sa * lx + ca * ly;
            Point::new(Nm(wx.round() as i64), Nm(wy.round() as i64))
        })
        .collect();
    if let Some(first) = world.first_mut() {
        *first = start;
    }
    if let Some(last) = world.last_mut() {
        *last = end;
    }
    world
}

fn turn_metrics(radius: Nm, style: BendStyle) -> (f64, f64, f64, f64, f64) {
    match style {
        BendStyle::Circular => {
            let r = radius.0 as f64;
            (r, r, FRAC_PI_2 * r, 2.0 * r, PI * r)
        }
        BendStyle::Euler => {
            let b90 = EulerBend::new(
                Point::default(),
                Angle::from_base(0.0),
                Angle::from_base(FRAC_PI_2),
                radius,
            )
            .unwrap();
            let e90 = b90.end_point();
            let b180 = EulerBend::new(
                Point::default(),
                Angle::from_base(FRAC_PI_2),
                Angle::from_base(-PI),
                radius,
            )
            .unwrap();
            let e180 = b180.end_point();
            (
                e90.x.0 as f64,
                e90.y.0 as f64,
                b90.arc_length().into_base() * 1e9,
                e180.x.0 as f64,
                b180.arc_length().into_base() * 1e9,
            )
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn build_trombone_polyline(
    start: Point,
    end: Point,
    axis_angle: f64,
    span: f64,
    lobes: usize,
    leg: f64,
    w_lobe: f64,
    radius: Nm,
    style: BendStyle,
    chord_error: Nm,
    side: MeanderSide,
) -> Vec<Point> {
    let total_meander_x = lobes as f64 * w_lobe;
    let lead_x = 0.5 * (span - total_meander_x);

    // Construct in local coordinates (origin at start, +x along start->end), then rotate & translate.
    let mut local: Vec<(f64, f64)> = Vec::new();
    let push_pt = |pts: &mut Vec<(f64, f64)>, p: (f64, f64)| {
        if let Some(&last) = pts.last()
            && (last.0 - p.0).hypot(last.1 - p.1) < 0.5
        {
            return;
        }
        pts.push(p);
    };
    let append_turn =
        |pts: &mut Vec<(f64, f64)>, p0: (f64, f64), in_ang: f64, turn: f64| -> (f64, f64) {
            let p_int = Point::new(Nm(p0.0.round() as i64), Nm(p0.1.round() as i64));
            let sampled = match style {
                BendStyle::Circular => CircularArc::tangent_turn(
                    p_int,
                    Angle::from_base(in_ang),
                    Angle::from_base(turn),
                    radius,
                )
                .unwrap()
                .tessellate(chord_error),
                BendStyle::Euler => EulerBend::new(
                    p_int,
                    Angle::from_base(in_ang),
                    Angle::from_base(turn),
                    radius,
                )
                .unwrap()
                .tessellate(chord_error),
            };
            let mut last = p0;
            for sp in sampled {
                let pf = (sp.x.0 as f64, sp.y.0 as f64);
                push_pt(pts, pf);
                last = pf;
            }
            last
        };

    push_pt(&mut local, (0.0, 0.0));
    let mut cur = (lead_x, 0.0);
    push_pt(&mut local, cur);

    for k in 0..lobes {
        let sgn = match side {
            MeanderSide::Alternating => {
                if k % 2 == 0 {
                    1.0
                } else {
                    -1.0
                }
            }
            MeanderSide::Left => 1.0,
            MeanderSide::Right => -1.0,
        };
        // 1. 90-deg turn from +x to +/-y
        cur = append_turn(&mut local, cur, 0.0, sgn * FRAC_PI_2);
        // 2. Straight lateral leg
        cur = (cur.0, cur.1 + sgn * leg);
        push_pt(&mut local, cur);
        // 3. 180-deg U-turn back toward centerline
        cur = append_turn(&mut local, cur, sgn * FRAC_PI_2, -sgn * PI);
        // 4. Return straight leg
        cur = (cur.0, cur.1 - sgn * leg);
        push_pt(&mut local, cur);
        // 5. 90-deg turn back to +x on y = 0
        cur = append_turn(&mut local, cur, -sgn * FRAC_PI_2, sgn * FRAC_PI_2);
        cur.1 = 0.0;
    }

    push_pt(&mut local, (span, 0.0));

    let (ca, sa) = (axis_angle.cos(), axis_angle.sin());
    let mut world: Vec<Point> = local
        .into_iter()
        .map(|(lx, ly)| {
            let wx = start.x.0 as f64 + ca * lx - sa * ly;
            let wy = start.y.0 as f64 + sa * lx + ca * ly;
            Point::new(Nm(wx.round() as i64), Nm(wy.round() as i64))
        })
        .collect();
    if let Some(first) = world.first_mut() {
        *first = start;
    }
    if let Some(last) = world.last_mut() {
        *last = end;
    }
    world
}

/// Maximum extra length (in nanometres) that a single straight segment of length `span_nm` can
/// absorb using [`synthesize_meander_sided`] under `(bend_radius, max_amplitude, lead_margin, bend_style)`.
pub(super) fn max_meander_extra_nm(
    span_nm: f64,
    bend_radius: Nm,
    max_amplitude: Nm,
    lead_margin: Nm,
    bend_style: BendStyle,
) -> f64 {
    let r = bend_radius.0 as f64;
    let max_amp = max_amplitude.0 as f64;
    let lead = lead_margin.0 as f64;
    let usable_span = span_nm - 2.0 * lead;
    if !(usable_span > 1.0 && bend_radius.0 > 0 && max_amplitude.0 > bend_radius.0) {
        return 0.0;
    }
    let (dx90, dy90, len90, dy180, len180) = turn_metrics(bend_radius, bend_style);
    let apex_y = match bend_style {
        BendStyle::Circular => r,
        BendStyle::Euler => {
            let b = EulerBend::new(
                Point::default(),
                Angle::from_base(FRAC_PI_2),
                Angle::from_base(-PI),
                bend_radius,
            )
            .unwrap();
            (b.point_at(0.5).y.0 as f64).abs()
        }
    };
    let w_lobe = 2.0 * dx90 + dy180;
    let base_extra_per_lobe = (2.0 * len90 + len180) - w_lobe;
    let max_lobes = (usable_span / w_lobe).floor() as usize;
    let leg_max = max_amp - dy90 - apex_y;
    if max_lobes > 0 && leg_max >= 0.0 {
        return (max_lobes as f64) * (base_extra_per_lobe + 2.0 * leg_max);
    }
    // Otherwise check the maximum shallow 3-turn bump that fits inside usable_span and max_amp.
    let mut lo = 0.0_f64;
    let mut hi = FRAC_PI_2;
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        let (w_b, y_b, _) = shallow_bump_metrics(bend_radius, bend_style, mid);
        if w_b <= usable_span && y_b <= max_amp {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    if lo <= 1e-4 {
        0.0
    } else {
        shallow_bump_metrics(bend_radius, bend_style, lo).2
    }
}

/// Synthesize a folded superconducting CPW resonator meander (quarter-wave or half-wave)
/// starting with a straight coupling run of length `coupling_length` adjacent to the feedline
/// and folding back-and-forth strictly inside `[origin.x, origin.x + box_width]` until
/// `target_length` is matched.
pub fn synthesize_cpw_resonator(
    origin: Point,
    target_length: Length,
    coupling_length: Length,
    box_width: Nm,
    bend_radius: Nm,
    bend_style: BendStyle,
    chord_error: Nm,
) -> Result<SynthesizedMeander, MeanderError> {
    let target_nm = target_length.into_base() * 1e9;
    let coup_nm = coupling_length.into_base() * 1e9;
    let bw = box_width.0 as f64;
    if !(target_nm.is_finite()
        && coup_nm.is_finite()
        && coup_nm > 0.0
        && target_nm > coup_nm
        && bend_radius.0 > 0
        && box_width.0 > 4 * bend_radius.0
        && chord_error.0 > 0)
    {
        return Err(MeanderError::InvalidGeometry);
    }

    let (dx90, _, len90, _, len180) = turn_metrics(bend_radius, bend_style);
    let turn_ext_180 = match bend_style {
        BendStyle::Circular => bend_radius.0 as f64,
        BendStyle::Euler => {
            let b = EulerBend::new(
                Point::default(),
                Angle::from_base(0.0),
                Angle::from_base(-PI),
                bend_radius,
            )
            .unwrap();
            (b.point_at(0.5).x.0 as f64).abs()
        }
    };
    let turn_ext_x = turn_ext_180.max(dx90);
    let x_min = origin.x.0 as f64;
    let x_max = x_min + bw;
    let x_left_turn = x_min + turn_ext_x;
    let x_right_turn = x_max - turn_ext_x;
    let run_max = x_right_turn - x_left_turn;
    if run_max <= 1.0 || coup_nm + turn_ext_x > bw + 0.5 || coup_nm < turn_ext_x - 0.5 {
        return Err(MeanderError::InvalidGeometry);
    }

    let append_180 = |pts: &mut Vec<Point>, start_pt: Point, heading_rad: f64| -> Point {
        // If heading +x (0), turn right (-pi) moves to -y; if heading -x (pi), turn left (+pi) moves to -y.
        let turn = if heading_rad.cos() > 0.0 { -PI } else { PI };
        let sampled = match bend_style {
            BendStyle::Circular => CircularArc::tangent_turn(
                start_pt,
                Angle::from_base(heading_rad),
                Angle::from_base(turn),
                bend_radius,
            )
            .unwrap()
            .tessellate(chord_error),
            BendStyle::Euler => EulerBend::new(
                start_pt,
                Angle::from_base(heading_rad),
                Angle::from_base(turn),
                bend_radius,
            )
            .unwrap()
            .tessellate(chord_error),
        };
        let mut last = start_pt;
        for p in sampled.into_iter().skip(1) {
            pts.push(p);
            last = p;
        }
        last
    };

    // Start at `origin` heading +x for `coup_nm`.
    let mut pts: Vec<Point> = vec![origin];
    let mut cur = Point::new(Nm(origin.x.0 + coup_nm.round() as i64), origin.y);
    pts.push(cur);

    let mut heading = 0.0_f64; // +x
    let mut rem = target_nm - polyline_length_nm(&pts);
    let mut folds = 0usize;

    // First fold immediately after the coupling run unless remaining length fits straight inside the box
    // and is shorter than a single 180-deg turn.
    if rem > 1.0 {
        let avail_init = (x_max - cur.x.0 as f64).max(0.0);
        if rem < len180 && rem <= avail_init {
            cur = Point::new(Nm(cur.x.0 + rem.round() as i64), cur.y);
            pts.push(cur);
            rem = 0.0;
        } else {
            if rem < len180 {
                return Err(MeanderError::CannotFitLength);
            }
            cur = append_180(&mut pts, cur, heading);
            heading = PI;
            folds += 1;
            rem = target_nm - polyline_length_nm(&pts);
        }
    }

    while rem > 1.0 && folds < 256 {
        let dir = if heading.cos() > 0.0 { 1.0 } else { -1.0 };
        let avail_edge = if dir > 0.0 {
            (x_max - cur.x.0 as f64).max(0.0)
        } else {
            (cur.x.0 as f64 - x_min).max(0.0)
        };
        let avail_turn = if dir > 0.0 {
            (x_right_turn - cur.x.0 as f64).max(0.0)
        } else {
            (cur.x.0 as f64 - x_left_turn).max(0.0)
        };

        if rem <= avail_edge + 0.5 {
            // Remaining length fits strictly inside `[x_min, x_max]` along the current run!
            let step = rem.min(avail_edge);
            let next_x = (cur.x.0 as f64 + dir * step).clamp(x_min, x_max);
            cur = Point::new(Nm(next_x.round() as i64), cur.y);
            pts.push(cur);
            break;
        }

        if rem < len180 {
            // Cannot fit another 180-deg fold without overshooting target length, yet a straight
            // run would exit the box: terminate with a downward tangent turn (full 90-deg +
            // vertical tail when `rem >= len90`, or exact partial arc `theta < pi/2` when
            // `rem < len90` so we neither overshoot `target_length` nor exit `[x_min, x_max]`).
            let turn_sign = if dir > 0.0 { -1.0 } else { 1.0 };
            let turn_angle = if rem >= len90 {
                turn_sign * FRAC_PI_2
            } else {
                let r_nm = bend_radius.0 as f64;
                let theta = match bend_style {
                    BendStyle::Circular => (rem / r_nm).clamp(1e-5, FRAC_PI_2),
                    BendStyle::Euler => (rem / (2.0 * r_nm)).clamp(1e-5, FRAC_PI_2),
                };
                turn_sign * theta
            };
            let sampled = match bend_style {
                BendStyle::Circular => CircularArc::tangent_turn(
                    cur,
                    Angle::from_base(heading),
                    Angle::from_base(turn_angle),
                    bend_radius,
                )
                .unwrap()
                .tessellate(chord_error),
                BendStyle::Euler => EulerBend::new(
                    cur,
                    Angle::from_base(heading),
                    Angle::from_base(turn_angle),
                    bend_radius,
                )
                .unwrap()
                .tessellate(chord_error),
            };
            for p in sampled.into_iter().skip(1) {
                pts.push(p);
                cur = p;
            }
            let rem_tail = target_nm - polyline_length_nm(&pts);
            if rem_tail > 1.0 {
                let exit_heading = heading + turn_angle;
                let nx = (cur.x.0 as f64 + rem_tail * exit_heading.cos()).clamp(x_min, x_max);
                let ny = cur.y.0 as f64 + rem_tail * exit_heading.sin();
                cur = Point::new(Nm(nx.round() as i64), Nm(ny.round() as i64));
                pts.push(cur);
            }
            break;
        }

        // Advance horizontally before the next 180-deg fold, reserving enough budget for `len180`
        // and stopping at or before `x_left_turn`/`x_right_turn` so the fold apex stays inside the box!
        let step = (rem - len180).clamp(0.0, avail_turn);
        if step > 0.5 {
            let next_x = (cur.x.0 as f64 + dir * step).clamp(x_left_turn, x_right_turn);
            cur = Point::new(Nm(next_x.round() as i64), cur.y);
            pts.push(cur);
        }

        cur = append_180(&mut pts, cur, heading);
        heading = if heading.cos() > 0.0 { PI } else { 0.0 };
        folds += 1;
        rem = target_nm - polyline_length_nm(&pts);
    }

    let achieved = polyline_length_nm(&pts);
    if (target_nm - achieved).abs() > 100.0 {
        return Err(MeanderError::CannotFitLength);
    }
    Ok(SynthesizedMeander {
        points: pts,
        lobes: folds,
        leg_length: Nm(run_max.round() as i64),
        achieved_length: length_from_nm(achieved),
        length_error: length_from_nm(achieved - target_nm),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn meander_rejects_lobe_count_dead_zone_instead_of_overshooting() {
        // Choose bend_radius = 1 mm, max_amplitude = 2.05 mm so `leg_max` is tiny (~0.05 mm),
        // creating a dead zone between 1-lobe max_extra and 2-lobe min_extra.
        let base_spec = MeanderSpec {
            start: Point::new(Nm(0), Nm(0)),
            end: Point::new(Nm::from_mm(20.0), Nm(0)),
            target_length: Nm::from_mm(20.0).length(),
            bend_radius: Nm::from_mm(1.0),
            max_amplitude: Nm::from_mm(2.05),
            lead_margin: Nm::from_mm(0.5),
            bend_style: BendStyle::Circular,
            chord_error: Nm(1_000),
        };
        // For Circular R=1mm: base_extra_per_lobe = 2*pi*1 - 4*1 ≈ 2.283 mm, 2*leg_max ≈ 0.1 mm.
        // 1 lobe covers extra in [2.283, 2.383] mm; 2 lobes cover extra in [4.566, 4.766] mm.
        // Target extra = 3.5 mm (total 23.5 mm) sits squarely inside the dead zone.
        let dead_zone = MeanderSpec {
            target_length: Nm::from_mm(23.5).length(),
            ..base_spec
        };
        assert_eq!(
            synthesize_meander(dead_zone).unwrap_err(),
            MeanderError::CannotFitLength
        );

        // Meanwhile, target inside the 2-lobe band (extra = 4.65 mm -> total 24.65 mm) succeeds accurately.
        let feasible = MeanderSpec {
            target_length: Nm::from_mm(24.65).length(),
            ..base_spec
        };
        let ok = synthesize_meander(feasible).expect("target inside 2-lobe band must fit");
        assert_eq!(ok.lobes, 2);
        assert!(ok.length_error.into_base().abs() < 1e-6);
    }
}
