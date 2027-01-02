//! Analytical signal-integrity (Hammerstad/Wadell impedance, skew, crosstalk, rise-time loss)
//! and EMI / switching-loss estimates.
//!
//! Migrated from `kwavers-driver::physics::{si, emi}` with Aequitas SI quantities at every
//! physical boundary. For quasi-static 2D BEM RLGC extraction, see [`crate::trace`].
use crate::ampacity::{CopperWeight, copper_thickness};
use aequitas::systems::si::{
    constants::{SPEED_OF_LIGHT, VACUUM_PERMEABILITY},
    levels::{AmplitudeLevel, Neper},
    quantities::{Area, ElectricCharge, ElectricFieldStrength, ReciprocalLength},
    units::{Hertz, Meter, Volt},
};
use aequitas::unit::prefixes::{Giga, Micro, Prefixed};
use electra_ac::{
    Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency,
    Inductance, Length, Power, Time, conductor::ANNEALED_COPPER_RESISTIVITY,
};
use electra_board::{
    board::NetId,
    geom::{Nm, Point},
    place::{Component, FootprintDef, Role},
};
use std::f64::consts::PI;

/// Effective relative permittivity `ε_eff` of a microstrip of width `w` over height `h`
/// in substrate `er` (Hammerstad).
#[must_use]
pub fn microstrip_effective_er(w: Length, h: Length, er: Dimensionless) -> Dimensionless {
    Dimensionless::from_base(1. + (er.into_base() - 1.) * substrate_fraction(w, h))
}

// The Hammerstad model is affine in substrate permittivity. Its slope is
// (ε_eff−1)/(ε_r−1). Evaluating the slope directly avoids 0/δ when ε_eff
// rounds to one for a representable ε_r > 1.
fn substrate_fraction(w: Length, h: Length) -> f64 {
    let wh = (w.into_base() / h.into_base()).max(1e-6);
    0.5 * (1. + (1. + 12. / wh).sqrt().recip())
}

/// Characteristic impedance of a single-ended microstrip (Hammerstad).
#[must_use]
pub fn microstrip_impedance(w: Length, h: Length, er: Dimensionless) -> ElectricalImpedance {
    let wh = (w.into_base() / h.into_base()).max(1e-6);
    let sq_eeff = microstrip_effective_er(w, h, er).into_base().sqrt();
    let z = if wh <= 1. {
        60. / sq_eeff * (8. / wh + 0.25 * wh).ln()
    } else {
        120. * PI / (sq_eeff * (wh + 1.393 + 0.667 * (wh + 1.444).ln()))
    };
    ElectricalImpedance::from_base(z)
}

/// Characteristic impedance of a centered stripline between planes separated by `b` (Wadell).
///
/// Returns zero for non-positive geometry/permittivity or traces wider than the valid log domain.
#[must_use]
pub fn stripline_impedance(
    w: Length,
    t: Length,
    b: Length,
    er: Dimensionless,
) -> ElectricalImpedance {
    let bm = b.into_base();
    let eps = er.into_base();
    if !(bm > 0. && eps > 0.) {
        return ElectricalImpedance::default();
    }
    let w_eff = 0.8 * w.into_base() + t.into_base();
    let arg = 4. * bm / (0.67 * PI * w_eff.max(1e-12));
    if arg <= 1. {
        return ElectricalImpedance::default();
    }
    ElectricalImpedance::from_base(60. / eps.sqrt() * arg.ln())
}

/// Empirical backward (near-end) crosstalk coupling `k ≈ 1 / (1 + (s / h)²)` between two
/// parallel microstrips at center spacing `spacing` over height `height`.
#[must_use]
pub fn crosstalk_coupling(spacing: Length, height: Length) -> Dimensionless {
    let hm = height.into_base();
    if !(hm.is_finite() && hm > 0.) {
        return Dimensionless::from_base(1.);
    }
    let r = spacing.into_base() / hm;
    Dimensionless::from_base(1. / (1. + r * r))
}

/// Differential impedance `Z_diff = 2 · Z_0o` of a symmetric edge-coupled microstrip pair
/// with trace width `w`, substrate height `h`, edge-to-edge spacing `s`, and relative
/// permittivity `er`.
///
/// Uses the closed-form quasi-static odd-mode equations of M. Kirschning and R. H. Jansen,
/// *"Accurate Wide-Range Design Equations for the Frequency-Dependent Characteristic of
/// Parallel Coupled Microstrip Lines,"* IEEE Trans. MTT, vol. 32, no. 1, pp. 83–90, Jan. 1984
/// (valid across `0.1 <= w/h <= 10`, `0.1 <= s/h <= 10`, `1 <= er <= 18`). Tends to `2 · Z₀`
/// for wide spacing (`s/h -> ∞`) and remains finite as `s -> 0`.
#[must_use]
pub fn differential_microstrip_impedance(
    w: Length,
    h: Length,
    s: Length,
    er: Dimensionless,
) -> ElectricalImpedance {
    let hm = h.into_base();
    let wm = w.into_base();
    let sm = s.into_base();
    let e = er.into_base();
    if !(hm.is_finite() && hm > 0. && wm.is_finite() && wm > 0. && e.is_finite() && e >= 1.) {
        return ElectricalImpedance::default();
    }
    let z0 = microstrip_impedance(w, h, er).into_base();
    let eeff = microstrip_effective_er(w, h, er).into_base();
    let u = (wm / hm).max(1e-6);
    if !sm.is_finite() {
        return ElectricalImpedance::from_base(2. * z0);
    }
    // Clamp tiny/non-positive spacing to a finite tight-coupling floor so Z_diff stays positive
    // and never diverges or collapses to zero as s -> 0.
    let g = (sm / hm).max(0.01);
    if g > 1e3 {
        return ElectricalImpedance::from_base(2. * z0);
    }

    // Odd-mode static effective permittivity (Kirschning & Jansen 1984, eqs. 4–8).
    let a_o = 0.7287 * (eeff - 0.5 * (e + 1.)) * (1. - (-0.179 * u).exp());
    let b_o = 0.747 * e / (0.15 + e);
    let c_o = b_o - (b_o - 0.207) * (-0.414 * u).exp();
    let d_o = 0.593 + 0.694 * (-0.562 * u).exp();
    let eeff_o = (0.5 * (e + 1.) + a_o - eeff) * (-c_o * g.powf(d_o)).exp() + eeff;

    // Odd-mode static characteristic impedance (Kirschning & Jansen 1984, eqs. 11–20).
    let q1 = 0.8695 * u.powf(0.194);
    let q2 = 1. + 0.7519 * g + 0.189 * g.powf(2.31);
    let g10 = g.powi(10);
    let q3 = 0.1975
        + (16.6 + (8.4 / g).powi(6)).powf(-0.387)
        + (g10 / (1. + (g / 3.4).powi(10))).ln() / 241.;
    let eg = (-g).exp();
    let q4 = 2. * q1 / (q2 * (eg * u.powf(q3) + (2. - eg) * u.powf(-q3)));
    let q5 = 1.794 + 1.14 * (1. + 0.638 / (g + 0.517 * g.powf(2.43))).ln();
    let q6 = 0.2305
        + (g10 / (1. + (g / 5.8).powi(10))).ln() / 281.3
        + (1. + 0.598 * g.powf(1.154)).ln() / 5.1;
    let q7 = (10. + 190. * g * g) / (1. + 82.3 * g * g * g);
    let q8 = (-6.5 - 0.95 * g.ln() - (g / 0.15).powi(5)).exp();
    let q9 = q7.ln() * (q8 + 1. / 16.5);
    let q10 = (q2 * q4 - q5 * (u.ln() * q6 * u.powf(-q9)).exp()) / q2;

    let z0_odd = z0 * (eeff / eeff_o).sqrt() / (1. - (z0 / 377.) * eeff.sqrt() * q10);
    ElectricalImpedance::from_base(2. * z0_odd)
}

/// Upper target line impedance `z_driver · (1 + Γ_max) / (1 - Γ_max)` for reflection coefficient
/// bound `max_reflection`.
#[must_use]
pub fn branch_match_impedance(
    z_driver: ElectricalImpedance,
    max_reflection: Dimensionless,
) -> ElectricalImpedance {
    let g = max_reflection.into_base();
    if !(g > 0. && g < 1.) {
        return z_driver;
    }
    ElectricalImpedance::from_base(z_driver.into_base() * (1. + g) / (1. - g))
}

/// Channel operating margin as an amplitude ratio. Nonpositive or nonfinite
/// measurements yield negative infinity.
#[must_use]
pub fn channel_operating_margin(
    signal: ElectricPotential,
    noise: ElectricPotential,
) -> AmplitudeLevel {
    AmplitudeLevel::from_ratio(signal, noise)
        .unwrap_or_else(|| AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY))
}

/// Propagation delay `length · √ε_eff / c` along a microstrip of given geometry and length.
#[must_use]
pub fn microstrip_propagation_delay(
    length: Length,
    w: Length,
    h: Length,
    er: Dimensionless,
) -> Time {
    let sq_eeff = microstrip_effective_er(w, h, er).into_base().sqrt();
    let c = *SPEED_OF_LIGHT.as_base();
    Time::from_base(length.into_base() * sq_eeff / c)
}

/// True if the propagation-delay skew between lengths `len_a` and `len_b` is at most `budget`.
#[must_use]
pub fn within_skew(
    len_a: Length,
    len_b: Length,
    w: Length,
    h: Length,
    er: Dimensionless,
    budget: Time,
) -> bool {
    let diff = Length::from_base((len_a.into_base() - len_b.into_base()).abs());
    microstrip_propagation_delay(diff, w, h, er).into_base() <= budget.into_base()
}

/// Rise-time increase per unit length (s/m).
pub type TimePerLength = <Time as std::ops::Div<Length>>::Output;

/// Linearized 10–90% rise-time degradation estimate (s/m) from skin-effect and dielectric loss
/// referenced to a 1 GHz bandwidth product (`0.35 / 1 GHz`).
#[must_use]
pub fn risetime_degradation(
    w: Length,
    h: Length,
    er: Dimensionless,
    tan_delta: Dimensionless,
    freq: Frequency,
    copper: CopperWeight,
) -> TimePerLength {
    let f_hz = freq.into_base();
    if !(f_hz.is_finite() && f_hz > 0.) {
        return TimePerLength::default();
    }
    let eeff = microstrip_effective_er(w, h, er).into_base();
    let c = *SPEED_OF_LIGHT.as_base();
    let rho = ANNEALED_COPPER_RESISTIVITY.into_base();
    let mu0 = *VACUUM_PERMEABILITY.as_base();
    let t_cu = copper_thickness(copper).into_base();
    let rs = (PI * f_hz * mu0 * rho).sqrt();
    let z0 = microstrip_impedance(w, h, er).into_base().max(1.);
    let r_prime = rs / (w.into_base() + t_cu).max(1e-12);
    let alpha_c = r_prime / (2. * z0);
    // Microstrip inhomogeneous dielectric filling factor (Pozar / Hammerstad–Jensen):
    // α_d = (π f / c) · (ε_r / (ε_r - 1)) · ((ε_eff - 1) / √ε_eff) · tan δ, with α_d = 0 for ε_r <= 1.
    let er_val = er.into_base();
    let alpha_d = if er_val > 1. {
        PI * f_hz * (er_val / eeff.sqrt()) * substrate_fraction(w, h) * tan_delta.into_base() / c
    } else {
        0.
    };
    let bandwidth = Frequency::from_unit::<Prefixed<Giga, Hertz>>(1.);
    let edge = Dimensionless::from_base(0.35) / bandwidth;
    ReciprocalLength::from_base(alpha_c + alpha_d) * edge
}

/// Peak capacitive drive current `I = C · dV / dt`. Returns `+∞` for non-positive rise time.
#[must_use]
pub fn capacitive_drive_current(
    capacitance: Capacitance,
    dv: ElectricPotential,
    risetime: Time,
) -> ElectricCurrent {
    let tr = risetime.into_base();
    if !(tr.is_finite() && tr > 0.) {
        return ElectricCurrent::from_base(f64::INFINITY);
    }
    ElectricCurrent::from_base(capacitance.into_base() * dv.into_base() / tr)
}

/// Inductive switching-node overshoot `V = L · dI / dt`. Returns `+∞` for non-positive rise time.
#[must_use]
pub fn inductive_overshoot(
    inductance: Inductance,
    current: ElectricCurrent,
    risetime: Time,
) -> ElectricPotential {
    let tr = risetime.into_base();
    if !(tr.is_finite() && tr > 0.) {
        return ElectricPotential::from_base(f64::INFINITY);
    }
    ElectricPotential::from_base(inductance.into_base() * current.into_base() / tr)
}

/// Dynamic capacitive switching power `P = f · C · V²`.
#[must_use]
pub fn switching_loss(
    freq: Frequency,
    capacitance: Capacitance,
    voltage: ElectricPotential,
) -> Power {
    let v = voltage.into_base();
    Power::from_base(freq.into_base() * capacitance.into_base() * v * v)
}

/// Gate-drive power `P = Q_g · V_drive · f`.
#[must_use]
pub fn gate_drive_power(qg: ElectricCharge, v_drive: ElectricPotential, freq: Frequency) -> Power {
    Power::from_base(qg.into_base() * v_drive.into_base() * freq.into_base())
}

/// Diode reverse-recovery loss `P = Q_rr · V · f`.
#[must_use]
pub fn reverse_recovery_loss(
    qrr: ElectricCharge,
    voltage: ElectricPotential,
    freq: Frequency,
) -> Power {
    Power::from_base(qrr.into_base() * voltage.into_base() * freq.into_base())
}

/// Small-loop far-field amplitude relative to 1 µV/m at the given distance.
/// Convert the result with `level.square_law_power().in_unit::<Decibel>()`.
/// Nonpositive inputs or an invalid field yield negative infinity.
#[must_use]
pub fn radiated_emi(
    freq: Frequency,
    loop_area: Area,
    peak_current: ElectricCurrent,
    distance: Length,
) -> AmplitudeLevel {
    let invalid = AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY);
    if !(freq.into_base() > 0.
        && loop_area.into_base() > 0.
        && peak_current.into_base() > 0.
        && distance.into_base() > 0.)
    {
        return invalid;
    }
    let field: ElectricFieldStrength =
        (VACUUM_PERMEABILITY * PI / SPEED_OF_LIGHT) * freq * freq * loop_area * peak_current
            / distance;
    let reference =
        ElectricPotential::from_unit::<Prefixed<Micro, Volt>>(1.) / Length::from_unit::<Meter>(1.);
    AmplitudeLevel::from_ratio(field, reference).unwrap_or(invalid)
}

/// Return loss as an amplitude level, expressed in dB at a controlled-impedance boundary (`-20 · log₁₀(|Γ|)` where
/// `Γ = (z_line - z_driver) / (z_line + z_driver)`).
///
/// Returns `+∞` for an exact match (`z_line == z_driver`) and `-∞` for negative or zero-sum
/// impedances.
#[must_use]
pub fn return_loss(z_driver: ElectricalImpedance, z_line: ElectricalImpedance) -> AmplitudeLevel {
    let zd = z_driver.into_base();
    let zl = z_line.into_base();
    if !(zd.is_finite() && zl.is_finite() && zd >= 0.0 && zl >= 0.0) {
        return AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY);
    }
    let denom = zl + zd;
    if denom <= 0.0 {
        return AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY);
    }
    let gamma_mag = ((zl - zd) / denom).abs();
    if gamma_mag == 0.0 {
        return AmplitudeLevel::from_unit::<Neper>(f64::INFINITY);
    }
    -AmplitudeLevel::from_ratio(
        Dimensionless::from_base(gamma_mag),
        Dimensionless::from_base(1.),
    )
    .unwrap_or_else(|| AmplitudeLevel::from_unit::<Neper>(f64::INFINITY))
}

/// Partial self-inductance (Grover/IPC) of a straight rectangular trace:
/// `L = (μ₀ / 2π) · l · [ln(2l / (w + t)) + 0.5 + 0.2235 · (w + t) / l]`.
///
/// Returns `0 H` for non-positive geometry.
#[must_use]
pub fn trace_partial_inductance(length: Length, width: Length, thickness: Length) -> Inductance {
    let l = length.into_base();
    let wt = width.into_base() + thickness.into_base();
    if !(l.is_finite() && l > 0.0 && wt.is_finite() && wt > 0.0) {
        return Inductance::default();
    }
    let mu0 = *VACUUM_PERMEABILITY.as_base();
    let val = (mu0 / (2.0 * PI)) * l * ((2.0 * l / wt).ln() + 0.5 + 0.2235 * wt / l);
    Inductance::from_base(val.max(0.0))
}

/// First-order partial-inductance estimate `L ≈ μ₀ · √area` for a planar commutation loop.
#[must_use]
pub fn loop_inductance(area: Area) -> Inductance {
    let a = area.into_base();
    if !(a.is_finite() && a > 0.0) {
        return Inductance::default();
    }
    let mu0 = *VACUUM_PERMEABILITY.as_base();
    Inductance::from_base(mu0 * a.sqrt())
}

/// A device's decoupling commutation loop: its enclosed area, estimated loop inductance, and
/// representative board location.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CommutationLoop {
    /// Enclosed loop area.
    pub area: Area,
    /// First-order loop inductance estimate.
    pub inductance: Inductance,
    /// Representative location (capacitor centre) for hotspot feedback.
    pub at: Point,
}

fn polygon_area(poly: &[Point]) -> Area {
    let n = poly.len();
    if n < 3 {
        return Area::default();
    }
    let mut acc: i128 = 0;
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        acc += i128::from(a.x.0) * i128::from(b.y.0) - i128::from(b.x.0) * i128::from(a.y.0);
    }
    let nm = Nm(1).length();
    (nm * nm) * (acc.unsigned_abs() as f64 / 2.0)
}

fn orient2d(a: Point, b: Point, c: Point) -> i128 {
    (i128::from(b.x.0) - i128::from(a.x.0)) * (i128::from(c.y.0) - i128::from(a.y.0))
        - (i128::from(b.y.0) - i128::from(a.y.0)) * (i128::from(c.x.0) - i128::from(a.x.0))
}

fn segments_cross(a: Point, b: Point, c: Point, d: Point) -> bool {
    let o1 = orient2d(a, b, c);
    let o2 = orient2d(a, b, d);
    let o3 = orient2d(c, d, a);
    let o4 = orient2d(c, d, b);
    ((o1 > 0 && o2 < 0) || (o1 < 0 && o2 > 0)) && ((o3 > 0 && o4 < 0) || (o3 < 0 && o4 > 0))
}

fn commutation_quad_area([p0, p1, p2, p3]: [Point; 4]) -> Area {
    if segments_cross(p0, p1, p2, p3) {
        polygon_area(&[p0, p2, p1, p3])
    } else if segments_cross(p1, p2, p3, p0) {
        polygon_area(&[p0, p1, p3, p2])
    } else {
        polygon_area(&[p0, p1, p2, p3])
    }
}

fn pad_on_net(comp: &Component, lib: &[FootprintDef], net: NetId) -> Option<Point> {
    comp.placed_pads(lib)
        .find(|(_, _, n)| *n == Some(net))
        .map(|(p, _, _)| p)
}

/// Construct commutation loops for every [`Role::Decoupling`] capacitor tied to an IC via `assoc_ic`.
#[must_use]
pub fn commutation_loops(comps: &[Component], lib: &[FootprintDef]) -> Vec<CommutationLoop> {
    let mut loops = Vec::new();
    for cap in comps {
        if cap.fp >= lib.len() || !matches!(lib[cap.fp].role, Role::Decoupling) {
            continue;
        }
        let Some(ic_idx) = cap.assoc_ic else {
            continue;
        };
        let Some(ic) = comps.get(ic_idx) else {
            continue;
        };
        if ic.fp >= lib.len() {
            continue;
        }
        let nets: Vec<NetId> = cap.nets.iter().flatten().copied().collect();
        if nets.len() != 2 {
            continue;
        }
        let (Some(cap_a), Some(cap_b)) =
            (pad_on_net(cap, lib, nets[0]), pad_on_net(cap, lib, nets[1]))
        else {
            continue;
        };
        let (Some(ic_a), Some(ic_b)) = (pad_on_net(ic, lib, nets[0]), pad_on_net(ic, lib, nets[1]))
        else {
            continue;
        };
        let area = commutation_quad_area([cap_a, ic_a, ic_b, cap_b]);
        loops.push(CommutationLoop {
            area,
            inductance: loop_inductance(area),
            at: cap.placement.pos,
        });
    }
    loops
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn shoelace_keeps_translated_half_square_nanometre() {
        let p = |x: i64, y: i64| Point::new(Nm(1_000_000_000 + x), Nm(2_000_000_000 + y));
        let mut triangle = [p(0, 0), p(1, 0), p(0, 1)];
        let area: Area = polygon_area(&triangle);
        assert_eq!(area.into_base(), 5e-19);
        triangle.reverse();
        assert_eq!(polygon_area(&triangle), area);
        assert_eq!(polygon_area(&triangle[..2]), Area::default());
    }

    #[test]
    fn commutation_loop_handles_180_degree_rotated_decoupling_cap() {
        use electra_board::board::LayerId;
        use electra_board::place::{PadDef, Placement, Rot};

        let pad = |x: i64| PadDef {
            offset: Point::new(Nm(x), Nm(0)),
            size: (Nm(500_000), Nm(500_000)),
            layers: vec![LayerId(0)],
            power_pin: true,
        };
        let lib = [
            FootprintDef::new(
                "IC",
                (Nm(4_000_000), Nm(4_000_000)),
                Role::ActiveIc,
                vec![pad(-1_000_000), pad(1_000_000)],
            ),
            FootprintDef::new(
                "CAP",
                (Nm(2_000_000), Nm(1_000_000)),
                Role::Decoupling,
                vec![pad(-1_000_000), pad(1_000_000)],
            ),
        ];
        let ic = Component {
            refdes: "U1".into(),
            fp: 0,
            placement: Placement {
                pos: Point::new(Nm(0), Nm(0)),
                rot: Rot::R0,
            },
            nets: vec![Some(NetId(1)), Some(NetId(2))],
            ..Component::default()
        };
        let cap_r0 = Component {
            refdes: "C1".into(),
            fp: 1,
            placement: Placement {
                pos: Point::new(Nm(0), Nm(5_000_000)),
                rot: Rot::R0,
            },
            nets: vec![Some(NetId(1)), Some(NetId(2))],
            assoc_ic: Some(0),
            ..Component::default()
        };
        let cap_r180 = Component {
            refdes: "C2".into(),
            fp: 1,
            placement: Placement {
                pos: Point::new(Nm(0), Nm(5_000_000)),
                rot: Rot::R180,
            },
            nets: vec![Some(NetId(1)), Some(NetId(2))],
            assoc_ic: Some(0),
            ..Component::default()
        };
        let cap_r180_offset = Component {
            refdes: "C3".into(),
            fp: 1,
            placement: Placement {
                pos: Point::new(Nm(1_500_000), Nm(5_000_000)),
                rot: Rot::R180,
            },
            nets: vec![Some(NetId(1)), Some(NetId(2))],
            assoc_ic: Some(0),
            ..Component::default()
        };

        let loops = commutation_loops(&[ic, cap_r0, cap_r180, cap_r180_offset], &lib);
        assert_eq!(loops.len(), 3);
        assert!((loops[0].area.into_base() - 1e-5).abs() < 1e-12);
        assert!((loops[1].area.into_base() - 1e-5).abs() < 1e-12);
        assert!(loops[1].inductance.into_base() > 0.0);
        assert_eq!(loops[1].inductance, loops[0].inductance);
        assert!((loops[2].area.into_base() - 1e-5).abs() < 1e-12);
        assert!(loops[2].inductance.into_base() > 0.0);
    }

    #[test]
    fn commutation_quad_area_handles_degenerate_and_overlapping_pads() {
        let p = |x: i64, y: i64| Point::new(Nm(x), Nm(y));
        // All 4 points collinear -> 0 area, no panic
        assert_eq!(
            commutation_quad_area([p(0, 0), p(1_000_000, 0), p(2_000_000, 0), p(3_000_000, 0)]),
            Area::default()
        );
        // Zero-length cap (both cap pads coincide) -> triangle area
        let tri = commutation_quad_area([
            p(0, 5_000_000),
            p(-1_000_000, 0),
            p(1_000_000, 0),
            p(0, 5_000_000),
        ]);
        assert!((tri.into_base() - 5e-6).abs() < 1e-12);
        // Coincident overlapping pads -> 0 area
        assert_eq!(
            commutation_quad_area([p(100, 200), p(100, 200), p(100, 200), p(100, 200)]),
            Area::default()
        );
    }
}
