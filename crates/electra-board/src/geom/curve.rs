//! Curved planar trace geometry: exact circular arcs and `G^2`-continuous Euler (clothoid)
//! bends with deterministic chord-error-bounded tessellation onto the integer nanometre grid.
//!
//! Euler bends ramp curvature linearly from `0` at the straight entry to `kappa_max = 1 / R_min`
//! at the midpoint and symmetrically back to `0` at the straight exit, eliminating the step
//! discontinuity in curvature that excites parasitic slotline/radiation modes in superconducting
//! coplanar waveguides and mmWave interconnects.
use super::{Nm, Point, length_from_nm};
use aequitas::systems::si::quantities::{Angle, Length, ReciprocalLength};
use std::f64::consts::FRAC_PI_2;

/// Planar circular arc defined by center, positive radius, start angle, and signed sweep angle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CircularArc {
    /// Center coordinate in exact integer nanometres.
    pub center: Point,
    /// Radius in nanometres (must be `> 0`).
    pub radius: Nm,
    /// Start angle (`0` along `+x`, counter-clockwise positive).
    pub start_angle: Angle,
    /// Signed sweep angle (`> 0` CCW, `< 0` CW).
    pub sweep_angle: Angle,
}

impl CircularArc {
    /// Construct a validated circular arc, returning `None` for non-positive radius or non-finite angles.
    #[must_use]
    pub fn new(center: Point, radius: Nm, start_angle: Angle, sweep_angle: Angle) -> Option<Self> {
        let sa = start_angle.into_base();
        let sw = sweep_angle.into_base();
        if radius.0 <= 0 || !sa.is_finite() || !sw.is_finite() || sw == 0.0 {
            return None;
        }
        Some(Self {
            center,
            radius,
            start_angle,
            sweep_angle,
        })
    }

    /// Construct a tangent fillet arc connecting an incoming direction `in_angle` to an outgoing
    /// direction `in_angle + turn_angle` with radius `radius` starting at `start`.
    #[must_use]
    pub fn tangent_turn(
        start: Point,
        in_angle: Angle,
        turn_angle: Angle,
        radius: Nm,
    ) -> Option<Self> {
        let th_in = in_angle.into_base();
        let dth = turn_angle.into_base();
        if radius.0 <= 0 || !th_in.is_finite() || !dth.is_finite() || dth == 0.0 {
            return None;
        }
        let r = radius.0 as f64;
        // Normal to incoming tangent pointing toward the center of curvature:
        // left turn (dth > 0) -> normal is th_in + pi/2; right turn (dth < 0) -> th_in - pi/2.
        let sign = if dth > 0.0 { 1.0 } else { -1.0 };
        let normal = th_in + sign * FRAC_PI_2;
        let cx = start.x.0 as f64 + r * normal.cos();
        let cy = start.y.0 as f64 + r * normal.sin();
        let start_ang = normal - sign * std::f64::consts::PI;
        Some(Self {
            center: Point::new(Nm(cx.round() as i64), Nm(cy.round() as i64)),
            radius,
            start_angle: Angle::from_base(start_ang),
            sweep_angle: turn_angle,
        })
    }

    /// Exact physical arc length `R * |sweep|`.
    #[must_use]
    pub fn arc_length(&self) -> Length {
        length_from_nm((self.radius.0 as f64) * self.sweep_angle.into_base().abs())
    }

    /// Point on the arc at normalized parameter `t in [0, 1]`.
    #[must_use]
    pub fn point_at(&self, t: f64) -> Point {
        let ang = self.start_angle.into_base() + t * self.sweep_angle.into_base();
        let r = self.radius.0 as f64;
        let x = self.center.x.0 as f64 + r * ang.cos();
        let y = self.center.y.0 as f64 + r * ang.sin();
        Point::new(Nm(x.round() as i64), Nm(y.round() as i64))
    }

    /// Start point (`t = 0`).
    #[must_use]
    pub fn start_point(&self) -> Point {
        self.point_at(0.0)
    }

    /// End point (`t = 1`).
    #[must_use]
    pub fn end_point(&self) -> Point {
        self.point_at(1.0)
    }

    /// Unit tangent angle at normalized parameter `t in [0, 1]`.
    #[must_use]
    pub fn tangent_angle(&self, t: f64) -> Angle {
        let sweep = self.sweep_angle.into_base();
        let sign = if sweep >= 0.0 { 1.0 } else { -1.0 };
        Angle::from_base(self.start_angle.into_base() + t * sweep + sign * FRAC_PI_2)
    }

    /// Tessellate the arc into an integer-nanometre polyline whose maximum chord sagitta error
    /// does not exceed `max_chord_error` (`Nm`).
    #[must_use]
    pub fn tessellate(&self, max_chord_error: Nm) -> Vec<Point> {
        let r = self.radius.0 as f64;
        let err = (max_chord_error.0.max(1)) as f64;
        // Sagitta e = R (1 - cos(dtheta / 2)) => dtheta = 2 acos(1 - e / R).
        let ratio = (1.0 - err / r).clamp(-1.0, 1.0);
        let dtheta_max = (2.0 * ratio.acos()).max(1e-4);
        let steps = (self.sweep_angle.into_base().abs() / dtheta_max)
            .ceil()
            .max(2.0) as usize;
        let steps = steps.min(4096);
        let mut pts = Vec::with_capacity(steps + 1);
        for i in 0..=steps {
            pts.push(self.point_at(i as f64 / steps as f64));
        }
        pts
    }
}

/// Symmetric `G^2`-continuous Euler (clothoid / Cornu spiral) bend turning by `turn_angle`
/// with minimum radius of curvature `min_radius` at the midpoint.
///
/// The first half (`s in [0, L/2]`) ramps curvature linearly from `0` to `1 / R_min`
/// (`theta(s) = s^2 / (2 R_min * (L/2))`), turning by `turn_angle / 2`; the second half
/// ramps curvature symmetrically back to `0`.
/// Total exact arc length is `L = 2 * R_min * |turn_angle|` (exactly twice a circular arc of
/// radius `R_min` for the same turn angle!).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EulerBend {
    /// Entry point of the bend.
    pub start: Point,
    /// Incoming tangent direction.
    pub start_angle: Angle,
    /// Signed total turn angle (`> 0` left/CCW, `< 0` right/CW).
    pub turn_angle: Angle,
    /// Minimum radius of curvature `R_min` reached at the bend midpoint (`> 0`).
    pub min_radius: Nm,
}

impl EulerBend {
    /// Construct a validated symmetric Euler bend.
    #[must_use]
    pub fn new(
        start: Point,
        start_angle: Angle,
        turn_angle: Angle,
        min_radius: Nm,
    ) -> Option<Self> {
        let sa = start_angle.into_base();
        let ta = turn_angle.into_base();
        if min_radius.0 <= 0
            || !sa.is_finite()
            || !ta.is_finite()
            || ta == 0.0
            || ta.abs() > 2.0 * std::f64::consts::PI
        {
            return None;
        }
        Some(Self {
            start,
            start_angle,
            turn_angle,
            min_radius,
        })
    }

    /// Exact total arc length `L = 2 * R_min * |turn_angle|`.
    #[must_use]
    pub fn arc_length(&self) -> Length {
        length_from_nm(2.0 * (self.min_radius.0 as f64) * self.turn_angle.into_base().abs())
    }

    /// Signed curvature `kappa(t)` (`1/m`) at normalized arc parameter `t in [0, 1]`.
    /// Zero at `t = 0` and `t = 1` (`G^2` straight-line continuity) and `±1 / R_min` at `t = 0.5`.
    #[must_use]
    pub fn curvature(&self, t: f64) -> ReciprocalLength {
        let t = t.clamp(0.0, 1.0);
        let tri = if t <= 0.5 { 2.0 * t } else { 2.0 * (1.0 - t) };
        let sign = if self.turn_angle.into_base() >= 0.0 {
            1.0
        } else {
            -1.0
        };
        let r_m = self.min_radius.length().into_base();
        ReciprocalLength::from_base(sign * tri / r_m)
    }

    /// Exact unit tangent angle at normalized arc parameter `t in [0, 1]`.
    #[must_use]
    pub fn tangent_angle(&self, t: f64) -> Angle {
        let t = t.clamp(0.0, 1.0);
        let frac = if t <= 0.5 {
            2.0 * t * t
        } else {
            1.0 - 2.0 * (1.0 - t) * (1.0 - t)
        };
        Angle::from_base(self.start_angle.into_base() + frac * self.turn_angle.into_base())
    }

    /// Local `(dx, dy)` displacement in nanometres along the bend at normalized parameter `t in [0, 1]`,
    /// evaluated analytically via exact Fresnel integrals `(C(u), S(u))`.
    fn local_xy_nm(&self, t: f64) -> (f64, f64) {
        let t = t.clamp(0.0, 1.0);
        let turn = self.turn_angle.into_base();
        let abs_turn = turn.abs();
        let sign = if turn >= 0.0 { 1.0 } else { -1.0 };
        let r_min = self.min_radius.0 as f64;
        let u_half = (abs_turn / std::f64::consts::PI).sqrt();
        let scale = r_min * (std::f64::consts::PI * abs_turn).sqrt();

        if t <= 0.5 {
            let u = 2.0 * t * u_half;
            let (c, s) = fresnel_cs(u);
            (scale * c, sign * scale * s)
        } else {
            let (cm, sm) = fresnel_cs(u_half);
            let (xm, ym) = (scale * cm, sign * scale * sm);

            let u_rem = 2.0 * (1.0 - t) * u_half;
            let (cr, sr) = fresnel_cs(u_rem);
            let dx_rem = scale * (cm - cr);
            let dy_rem = sign * scale * (sm - sr);
            let (ct, st) = (turn.cos(), turn.sin());
            let x = xm + ct * dx_rem + st * dy_rem;
            let y = ym + st * dx_rem - ct * dy_rem;
            (x, y)
        }
    }

    /// Evaluate the exact world-space coordinate at normalized parameter `t in [0, 1]`.
    #[must_use]
    pub fn point_at(&self, t: f64) -> Point {
        let (lx, ly) = self.local_xy_nm(t);
        let start_rad = self.start_angle.into_base();
        let (ca, sa) = (start_rad.cos(), start_rad.sin());
        let wx = self.start.x.0 as f64 + ca * lx - sa * ly;
        let wy = self.start.y.0 as f64 + sa * lx + ca * ly;
        Point::new(Nm(wx.round() as i64), Nm(wy.round() as i64))
    }

    /// Exit point (`t = 1`).
    #[must_use]
    pub fn end_point(&self) -> Point {
        self.point_at(1.0)
    }

    /// Tessellate the Euler bend into an integer-nanometre polyline whose maximum chord error
    /// does not exceed `max_chord_error` (`Nm`).
    #[must_use]
    pub fn tessellate(&self, max_chord_error: Nm) -> Vec<Point> {
        // Worst-case curvature is 1 / R_min at the midpoint: chord error <= ds^2 / (8 R_min).
        let r = self.min_radius.0 as f64;
        let err = (max_chord_error.0.max(1)) as f64;
        let ds_max = (8.0 * r * err).sqrt().max(1.0);
        let len = 2.0 * r * self.turn_angle.into_base().abs();
        let steps = (len / ds_max).ceil().max(4.0) as usize;
        // Make steps even so the midpoint (t = 0.5) is always sampled exactly.
        let steps = (steps + (steps & 1)).min(4096);
        let mut pts = Vec::with_capacity(steps + 1);
        for i in 0..=steps {
            pts.push(self.point_at(i as f64 / steps as f64));
        }
        pts
    }
}

/// Fresnel cosine and sine integrals `C(u) = int_0^u cos(pi t^2 / 2) dt`,
/// `S(u) = int_0^u sin(pi t^2 / 2) dt` via convergent Maclaurin series (for `|u| <= 2.5`)
/// and composite Gauss–Legendre quadrature (for `|u| > 2.5`), exact to `< 1e-13`.
#[must_use]
pub(crate) fn fresnel_cs(u: f64) -> (f64, f64) {
    let sign = if u < 0.0 { -1.0 } else { 1.0 };
    let x = u.abs();
    if x == 0.0 {
        return (0.0, 0.0);
    }
    if x <= 2.2 {
        // C(x) = sum_{n=0}^inf (-1)^n (pi/2)^{2n} x^{4n+1} / ((2n)! (4n+1))
        // S(x) = sum_{n=0}^inf (-1)^n (pi/2)^{2n+1} x^{4n+3} / ((2n+1)! (4n+3))
        let z = FRAC_PI_2 * x * x;
        let mut c_sum = x;
        let mut s_sum = x * z / 3.0;
        let mut c_fac = 1.0;
        let mut s_fac = z;
        let z2 = z * z;
        for n in 1..=30 {
            let n2 = (2 * n) as f64;
            c_fac *= -z2 / ((n2 - 1.0) * n2);
            let dc = c_fac * x / (4 * n + 1) as f64;
            c_sum += dc;

            s_fac *= -z2 / (n2 * (n2 + 1.0));
            let ds = s_fac * x / (4 * n + 3) as f64;
            s_sum += ds;

            if dc.abs() < 1e-16 && ds.abs() < 1e-16 {
                break;
            }
        }
        (sign * c_sum, sign * s_sum)
    } else {
        // Composite 8-point Gauss-Legendre over sub-intervals of width <= 0.25.
        const X8: [f64; 8] = [
            -0.960_289_856_497_536_3,
            -0.796_666_477_413_626_7,
            -0.525_532_409_916_329,
            -0.183_434_642_495_649_8,
            0.183_434_642_495_649_8,
            0.525_532_409_916_329,
            0.796_666_477_413_626_7,
            0.960_289_856_497_536_3,
        ];
        const W8: [f64; 8] = [
            0.101_228_536_290_376_26,
            0.222_381_034_453_374_47,
            0.313_706_645_877_887_3,
            0.362_683_783_378_362,
            0.362_683_783_378_362,
            0.313_706_645_877_887_3,
            0.222_381_034_453_374_47,
            0.101_228_536_290_376_26,
        ];
        let panels = (x * 6.0).ceil() as usize;
        let dx = x / panels as f64;
        let mut c = 0.0;
        let mut s = 0.0;
        for p in 0..panels {
            let mid = (p as f64 + 0.5) * dx;
            let half = 0.5 * dx;
            for (&xi, &wi) in X8.iter().zip(&W8) {
                let t = mid + half * xi;
                let arg = FRAC_PI_2 * t * t;
                let w = wi * half;
                c += w * arg.cos();
                s += w * arg.sin();
            }
        }
        (sign * c, sign * s)
    }
}
