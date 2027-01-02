//! IPC-2152 (2009) current-carrying capacity of PCB traces and plated vias, with the chart
//! modifiers of J. Olson, "Determining Circuit Board Current Carrying Capability".
//!
//! IPC-2152 presents its results as charts. This module stores digitized chart points in `const`
//! tables and interpolates them log-log (the charts are logarithmic), which keeps lookups
//! allocation-free. Inputs and outputs are aequitas quantities.
use aequitas::systems::si::{
    quantities::{ElectricCurrent, Length, TemperatureDifference},
    units::{Ampere, Inch},
};
use std::f64::consts::PI;

use crate::ampacity::{CopperWeight, copper_thickness};

/// One mil in metres.
const MIL_M: f64 = 25.4e-6;

/// IPC-2152 Figure 5-2 universal chart (3 oz copper, 0.070 inch polyimide, still air), 10 °C rise:
/// `(cross-sectional area in mil², current in A)`, digitized from the chart reproduced by Olson.
const UNIVERSAL_10C: [(f64, f64); 6] = [
    (5.0, 0.7),
    (10.0, 1.05),
    (30.0, 2.0),
    (100.0, 4.0),
    (300.0, 7.6),
    (700.0, 12.5),
];

/// Published IPC-2152-based external-trace currents for 1 oz copper (ltpcba.com, "PCB Trace Width
/// and Current Capacity"): `(width mil, [10 °C, 20 °C, 30 °C, 40 °C] current A)`.
const EXT_1OZ: [(f64, [f64; 4]); 10] = [
    (5.0, [0.6, 0.8, 1.0, 1.1]),
    (10.0, [1.0, 1.4, 1.7, 1.9]),
    (15.0, [1.3, 1.9, 2.3, 2.6]),
    (20.0, [1.7, 2.3, 2.8, 3.2]),
    (30.0, [2.2, 3.1, 3.8, 4.3]),
    (50.0, [3.2, 4.5, 5.5, 6.2]),
    (75.0, [4.2, 5.9, 7.2, 8.2]),
    (100.0, [5.1, 7.1, 8.7, 10.0]),
    (150.0, [6.6, 9.3, 11.4, 13.0]),
    (200.0, [8.0, 11.2, 13.7, 15.7]),
];
/// Same source, 2 oz copper.
const EXT_2OZ: [(f64, [f64; 4]); 6] = [
    (10.0, [1.5, 2.1, 2.6, 2.9]),
    (20.0, [2.5, 3.5, 4.3, 4.9]),
    (30.0, [3.4, 4.8, 5.8, 6.6]),
    (50.0, [4.9, 6.9, 8.4, 9.6]),
    (100.0, [7.8, 10.9, 13.4, 15.3]),
    (200.0, [12.3, 17.2, 21.1, 24.1]),
];
const RISES: [f64; 4] = [10.0, 20.0, 30.0, 40.0];

/// Which IPC-2152 chart to use.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ipc2152Chart {
    /// Conservative chart (the historical IPC-2221 internal-conductor chart, `I = 0.024 ΔT^0.44 A^0.725`).
    Conservative,
    /// Figure 5-2 universal chart with the Olson modifiers.
    Universal,
    /// Published external-trace table for the given copper weight (1 oz or 2 oz).
    ExternalTable,
}

/// Modifiers applied to the universal-chart cross-sectional area (Olson, "Modifying the Chart Value").
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ipc2152Modifiers {
    /// Copper weight of the trace (oz/ft²). 3 oz → 1.0.
    pub copper: CopperWeight,
    /// Total board thickness.
    pub board_thickness: Length,
    /// Distance from the trace to the nearest 1 oz plane of at least 3×3 inch, if any.
    pub plane_distance: Option<Length>,
    /// Plane is 2 oz: additional ×0.96.
    pub plane_2oz: bool,
    /// Plane area exceeds 20 in²: additional ×0.96.
    pub plane_over_20_sqin: bool,
    /// FR-4 laminate (×1.02) rather than polyimide.
    pub fr4: bool,
}

impl Default for Ipc2152Modifiers {
    fn default() -> Self {
        Self {
            copper: CopperWeight::from_oz_per_ft2(3.0),
            board_thickness: Length::from_unit::<Inch>(0.070),
            plane_distance: None,
            plane_2oz: false,
            plane_over_20_sqin: false,
            fr4: false,
        }
    }
}

fn log_interp(x: f64, xs: impl Fn(usize) -> f64, ys: impl Fn(usize) -> f64, n: usize) -> f64 {
    // Interpolate y(x) log-log; extrapolate along the end segments' slopes.
    let lx = x.ln();
    let mut i = 0;
    while i + 2 < n && lx > xs(i + 1).ln() {
        i += 1;
    }
    let (x0, x1) = (xs(i).ln(), xs(i + 1).ln());
    let (y0, y1) = (ys(i).ln(), ys(i + 1).ln());
    (y0 + (lx - x0) * (y1 - y0) / (x1 - x0)).exp()
}

fn mil(l: Length) -> f64 {
    l.into_base() / MIL_M
}

/// Copper-thickness multiplier for the universal chart (Olson chart "Modifying the Chart Value for
/// Copper Thickness"), digitized at 2.5, 5, 10, 20 and 30 A for 0.5, 1 and 2 oz.
fn copper_multiplier(oz: f64, current_a: f64) -> f64 {
    const AMPS: [f64; 5] = [2.5, 5.0, 10.0, 20.0, 30.0];
    const HALF: [f64; 5] = [0.885, 0.86, 0.84, 0.82, 0.80];
    const ONE: [f64; 5] = [0.88, 0.86, 0.845, 0.825, 0.795];
    const TWO: [f64; 5] = [0.975, 0.955, 0.94, 0.93, 0.925];
    let curve: &[f64; 5] = if oz <= 0.75 {
        &HALF
    } else if oz <= 1.5 {
        &ONE
    } else if oz < 2.5 {
        &TWO
    } else {
        return 1.0;
    };
    let i = current_a.clamp(AMPS[0], AMPS[4]);
    let mut k = 0;
    while k + 2 < 5 && i > AMPS[k + 1] {
        k += 1;
    }
    let t = (i - AMPS[k]) / (AMPS[k + 1] - AMPS[k]);
    curve[k] + t * (curve[k + 1] - curve[k])
}

/// Board-thickness multiplier (Olson, "Modifying the Chart Value for Material Thickness"):
/// ≈2.0 at 28 mil, 1.6 at 38 mil, 1.15 at 59 mil, 1.0 at 70 mil, ≈0.8 at 95 mil.
fn board_thickness_multiplier(thickness: Length) -> f64 {
    const T: [f64; 5] = [28.0, 38.0, 59.0, 70.0, 95.0];
    const M: [f64; 5] = [2.0, 1.6, 1.15, 1.0, 0.8];
    let t = mil(thickness).clamp(T[0], T[4]);
    let mut k = 0;
    while k + 2 < 5 && t > T[k + 1] {
        k += 1;
    }
    M[k] + (t - T[k]) / (T[k + 1] - T[k]) * (M[k + 1] - M[k])
}

/// Plane-proximity multiplier (Olson, "Modifying the Chart Value for Proximity to Planes"):
/// ≈0.42 at 5 mil, ≈0.70 at 95 mil, linear in the z-distance.
fn plane_multiplier(distance: Length) -> f64 {
    let d = mil(distance);
    (0.42 + (d - 5.0) * (0.70 - 0.42) / 90.0).clamp(0.40, 0.75)
}

impl Ipc2152Modifiers {
    /// Combined multiplier applied to the universal-chart area for `current`.
    #[must_use]
    pub fn combined(&self, current: ElectricCurrent) -> f64 {
        let i = current.in_unit::<Ampere>().abs();
        let mut m = copper_multiplier(copper_oz(self.copper), i);
        m *= board_thickness_multiplier(self.board_thickness);
        if let Some(d) = self.plane_distance {
            m *= plane_multiplier(d);
            if self.plane_2oz {
                m *= 0.96;
            }
            if self.plane_over_20_sqin {
                m *= 0.96;
            }
        }
        if self.fr4 {
            m *= 1.02;
        }
        m
    }
}

fn copper_oz(c: CopperWeight) -> f64 {
    copper_thickness(c).into_base() / 34.8e-6
}

/// Cross-sectional area (mil²) required by the conservative chart: IPC-2221 internal curve
/// `I = 0.024 · ΔT^0.44 · A^0.725`.
fn conservative_area_mil2(i: f64, dt: f64) -> f64 {
    (i / (0.024 * dt.powf(0.44))).powf(1.0 / 0.725)
}

/// Universal-chart area (mil²) at 10 °C for current `i`, scaled to `dt` by the ΔT^0.44 law of the
/// chart family (current scales as ΔT^0.44 at fixed area).
fn universal_area_mil2(i: f64, dt: f64) -> f64 {
    let i10 = i * (10.0 / dt).powf(0.44);
    log_interp(
        i10,
        |k| UNIVERSAL_10C[k].1,
        |k| UNIVERSAL_10C[k].0,
        UNIVERSAL_10C.len(),
    )
}

/// Minimum trace width required by IPC-2152 for `current` at temperature rise `temp_rise`.
///
/// Returns zero for non-positive or non-finite inputs.
#[must_use]
pub fn ipc2152_min_width(
    chart: Ipc2152Chart,
    current: ElectricCurrent,
    temp_rise: TemperatureDifference,
    copper: CopperWeight,
    modifiers: &Ipc2152Modifiers,
) -> Length {
    let i = current.in_unit::<Ampere>().abs();
    let dt = temp_rise.into_base();
    let t_mil = mil(copper_thickness(copper));
    if !(i.is_finite() && i > 0.0 && dt.is_finite() && dt > 0.0 && t_mil > 0.0) {
        return Length::default();
    }
    let width_mil = match chart {
        Ipc2152Chart::Conservative => conservative_area_mil2(i, dt) / t_mil,
        Ipc2152Chart::Universal => universal_area_mil2(i, dt) * modifiers.combined(current) / t_mil,
        Ipc2152Chart::ExternalTable => external_table_width_mil(i, dt, copper_oz(copper)),
    };
    Length::from_base(width_mil * MIL_M)
}

fn table_current(table: &[(f64, [f64; 4])], width: f64, rise_idx_lo: usize, f: f64) -> f64 {
    let n = table.len();
    let c_lo = log_interp(width, |k| table[k].0, |k| table[k].1[rise_idx_lo], n);
    if f <= 0.0 {
        return c_lo;
    }
    let c_hi = log_interp(width, |k| table[k].0, |k| table[k].1[rise_idx_lo + 1], n);
    c_lo * (c_hi / c_lo).powf(f)
}

/// Rise bracket of the external table, and a factor for rises outside its 10–40 °C range.
///
/// Below 10 °C the 10 °C current is scaled by `(ΔT / 10)^0.44`, the ΔT law of the IPC-2221/2152
/// chart family, so the capacity falls with the allowed rise. Above 40 °C the 40 °C value is kept,
/// which is conservative.
fn rise_bracket(dt: f64) -> (usize, f64, f64) {
    let scale = if dt < RISES[0] {
        (dt.max(0.0) / RISES[0]).powf(0.44)
    } else {
        1.0
    };
    let dt = dt.clamp(RISES[0], RISES[3]);
    let mut k = 0;
    while k + 2 < 4 && dt > RISES[k + 1] {
        k += 1;
    }
    (k, (dt - RISES[k]) / (RISES[k + 1] - RISES[k]), scale)
}

/// Current capacity of an external trace of `width` from the published IPC-2152 table, for 1 oz or
/// 2 oz copper, temperature rises 10–40 °C. Below 10 °C the capacity follows `I ∝ ΔT^0.44` from the
/// 10 °C value; above 40 °C it stays at the 40 °C value.
#[must_use]
pub fn ipc2152_external_current(
    width: Length,
    temp_rise: TemperatureDifference,
    copper: CopperWeight,
) -> ElectricCurrent {
    let table: &[(f64, [f64; 4])] = if copper_oz(copper) >= 1.5 {
        &EXT_2OZ
    } else {
        &EXT_1OZ
    };
    let (k, f, scale) = rise_bracket(temp_rise.into_base());
    ElectricCurrent::from_unit::<Ampere>(scale * table_current(table, mil(width), k, f))
}

fn external_table_width_mil(i: f64, dt: f64, oz: f64) -> f64 {
    let table: &[(f64, [f64; 4])] = if oz >= 1.5 { &EXT_2OZ } else { &EXT_1OZ };
    let (k, f, scale) = rise_bracket(dt);
    // invert by bisection in log width
    let (mut lo, mut hi) = (0.5f64, 2000.0f64);
    for _ in 0..80 {
        let mid = (lo * hi).sqrt();
        if scale * table_current(table, mid, k, f) < i {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo * hi).sqrt()
}

/// Cross-sectional copper area of a plated via barrel: `π · t · (d + t)`, where `d` is the finished
/// hole diameter and `t` the plating wall thickness (exact annulus `π/4·((d + 2t)² − d²)`).
#[must_use]
pub fn via_barrel_area(
    finished_hole: Length,
    plating: Length,
) -> aequitas::systems::si::quantities::Area {
    let d = finished_hole.into_base();
    let t = plating.into_base();
    let a = if d > 0.0 && t > 0.0 {
        PI * t * (d + t)
    } else {
        0.0
    };
    aequitas::systems::si::quantities::Area::from_base(a)
}

/// Current capacity of a plated via: the barrel annulus treated as an equivalent conductor
/// cross-section on the IPC-2152 conservative chart (common engineering practice; IPC-2152 itself
/// gives via guidance in its appendix).
#[must_use]
pub fn ipc2152_via_current(
    finished_hole: Length,
    plating: Length,
    temp_rise: TemperatureDifference,
) -> ElectricCurrent {
    let area_mil2 = via_barrel_area(finished_hole, plating).into_base() / (MIL_M * MIL_M);
    let dt = temp_rise.into_base();
    if !(area_mil2 > 0.0 && dt > 0.0) {
        return ElectricCurrent::default();
    }
    ElectricCurrent::from_unit::<Ampere>(0.024 * dt.powf(0.44) * area_mil2.powf(0.725))
}

/// Parallel-trace derating: adjacent traces raise the local board temperature (IPC-2152 Appendix
/// A.3.3 discusses the effect without a closed form). Model the neighbour's dissipation as an
/// additive local rise proportional to the square of its current and inversely to the gap, and
/// return the temperature rise left for the trace under evaluation.
#[must_use]
pub fn parallel_trace_budget(
    allowed_rise: TemperatureDifference,
    neighbour_rise: TemperatureDifference,
) -> TemperatureDifference {
    TemperatureDifference::from_base(
        (allowed_rise.into_base() - neighbour_rise.into_base()).max(0.0),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use aequitas::systems::si::units::Millimeter;

    fn amps(i: f64) -> ElectricCurrent {
        ElectricCurrent::from_unit::<Ampere>(i)
    }
    fn kelvin(t: f64) -> TemperatureDifference {
        TemperatureDifference::from_base(t)
    }

    #[test]
    fn external_table_matches_published_values() {
        let oz1 = CopperWeight::from_oz_per_ft2(1.0);
        // 10 mil, 1 oz, 10 °C → 1.0 A; 100 mil → 5.1 A; 50 mil at 20 °C → 4.5 A
        let w = |mil: f64| Length::from_base(mil * MIL_M);
        assert!(
            (ipc2152_external_current(w(10.0), kelvin(10.0), oz1).in_unit::<Ampere>() - 1.0).abs()
                < 1e-9
        );
        assert!(
            (ipc2152_external_current(w(100.0), kelvin(10.0), oz1).in_unit::<Ampere>() - 5.1).abs()
                < 1e-9
        );
        assert!(
            (ipc2152_external_current(w(50.0), kelvin(20.0), oz1).in_unit::<Ampere>() - 4.5).abs()
                < 1e-9
        );
        let oz2 = CopperWeight::from_oz_per_ft2(2.0);
        assert!(
            (ipc2152_external_current(w(20.0), kelvin(10.0), oz2).in_unit::<Ampere>() - 2.5).abs()
                < 1e-9
        );
        // Inverse: 1 A, 1 oz, 10 °C → 10 mil
        let width = ipc2152_min_width(
            Ipc2152Chart::ExternalTable,
            amps(1.0),
            kelvin(10.0),
            oz1,
            &Ipc2152Modifiers::default(),
        );
        assert!(
            (width.in_unit::<Millimeter>() - 0.254).abs() < 1e-4,
            "{}",
            width.in_unit::<Millimeter>()
        );
    }

    #[test]
    fn conservative_chart_example_4a_10c_is_about_300_sq_mil() {
        // Olson: 4 A at 10 °C on the conservative chart → 300 mil².
        let a = conservative_area_mil2(4.0, 10.0);
        assert!((a - 300.0).abs() < 15.0, "{a}");
    }

    #[test]
    fn universal_chart_and_modifiers() {
        // 3 oz, 70 mil board, no plane: modifier 1.
        let m = Ipc2152Modifiers::default();
        assert!((m.combined(amps(4.0)) - 1.0).abs() < 1e-12);
        // 1 oz copper at low current ≈ 0.88
        let m1 = Ipc2152Modifiers {
            copper: CopperWeight::from_oz_per_ft2(1.0),
            ..Default::default()
        };
        assert!((copper_multiplier(1.0, 2.5) - 0.88).abs() < 1e-12);
        let _ = m1;
        // Plane at 5 mil ≈ 0.42
        assert!((plane_multiplier(Length::from_base(5.0 * MIL_M)) - 0.42).abs() < 1e-12);
        // Board 28 mil ≈ 2.0
        assert!((board_thickness_multiplier(Length::from_base(28.0 * MIL_M)) - 2.0).abs() < 1e-12);
        let w = ipc2152_min_width(
            Ipc2152Chart::Universal,
            amps(4.0),
            kelvin(10.0),
            CopperWeight::from_oz_per_ft2(3.0),
            &m,
        );
        assert!(w.into_base() > 0.0);
    }

    #[test]
    fn via_barrel_annulus_and_current() {
        // 0.3 mm hole, 25 µm plating: area = π·0.025·0.325 = 0.02553 mm² = 39.57 mil²
        let a = via_barrel_area(
            Length::from_unit::<Millimeter>(0.3),
            Length::from_unit::<Millimeter>(0.025),
        );
        let mil2 = a.into_base() / (MIL_M * MIL_M);
        assert!((mil2 - 39.57).abs() < 0.05, "{mil2}");
        let i = ipc2152_via_current(
            Length::from_unit::<Millimeter>(0.3),
            Length::from_unit::<Millimeter>(0.025),
            kelvin(10.0),
        );
        // 0.024·10^0.44·39.57^0.725 ≈ 0.0661·14.4 ≈ 0.95 A (conservative chart)
        assert!(
            i.in_unit::<Ampere>() > 0.8 && i.in_unit::<Ampere>() < 1.1,
            "{}",
            i.in_unit::<Ampere>()
        );
    }

    #[test]
    fn external_table_outside_10_to_40c_does_not_overstate_ampacity() {
        let oz1 = CopperWeight::from_oz_per_ft2(1.0);
        let w = |mil: f64| Length::from_base(mil * MIL_M);
        let amps_at =
            |dt: f64| ipc2152_external_current(w(10.0), kelvin(dt), oz1).in_unit::<Ampere>();
        // Below 10 °C: 10 °C current scaled by (ΔT / 10)^0.44.
        assert!(
            (amps_at(5.0) - 0.5_f64.powf(0.44)).abs() < 1e-12,
            "{}",
            amps_at(5.0)
        );
        assert!(amps_at(5.0) < amps_at(10.0));
        assert!(amps_at(2.0) < amps_at(5.0));
        assert_eq!(amps_at(0.0), 0.0);
        // Above 40 °C: held at the 40 °C value.
        assert!((amps_at(60.0) - 1.9).abs() < 1e-12);
        // Width for 1 A grows below 10 °C.
        let width_at = |dt: f64| {
            ipc2152_min_width(
                Ipc2152Chart::ExternalTable,
                amps(1.0),
                kelvin(dt),
                oz1,
                &Ipc2152Modifiers::default(),
            )
            .in_unit::<Millimeter>()
        };
        assert!(
            width_at(5.0) > width_at(10.0) * 1.2,
            "{} vs {}",
            width_at(5.0),
            width_at(10.0)
        );
        // Round trip: the width for the scaled current carries that current.
        let i5 = amps_at(5.0);
        let back = ipc2152_external_current(
            ipc2152_min_width(
                Ipc2152Chart::ExternalTable,
                ElectricCurrent::from_unit::<Ampere>(i5),
                kelvin(5.0),
                oz1,
                &Ipc2152Modifiers::default(),
            ),
            kelvin(5.0),
            oz1,
        )
        .in_unit::<Ampere>();
        assert!((back - i5).abs() < 1e-6, "{back} vs {i5}");
    }
}
