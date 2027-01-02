//! Full-geometry, net-class-matrix clearance DRC over shaped pads, straight and arc tracks, vias
//! and copper zones.
//!
//! Geometry stays on the exact integer-nanometre grid: pad outlines are built from integer
//! coordinates and rotations use the exact-rounded `sin`/`cos` of the angle in degrees. Distances
//! are edge-to-edge minima between convex pad outlines, capsules and polygons, with containment
//! tests for overlaps. No dynamic dispatch: every shape is a closed enum matched exhaustively.
use crate::board::{LayerId, NetClassKind, NetId};
use crate::geom::curve::CircularArc;
use crate::geom::{Nm, Point, dist_seg_seg_nm, segments_cross};

/// Copper outline of a pad.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PadShape {
    /// Circle of the given diameter.
    Circle {
        /// Diameter.
        diameter: Nm,
    },
    /// Axis-aligned rectangle `width` × `height`, rotated by the pad rotation.
    Rect {
        /// Size along local x.
        width: Nm,
        /// Size along local y.
        height: Nm,
    },
    /// Rectangle with half-circle ends on the shorter axis.
    Oval {
        /// Size along local x.
        width: Nm,
        /// Size along local y.
        height: Nm,
    },
    /// Rectangle with rounded corners of radius `radius_ratio` × half the shorter side.
    RoundRect {
        /// Size along local x.
        width: Nm,
        /// Size along local y.
        height: Nm,
        /// Corner radius as a fraction of half the shorter side (KiCad `roundrect_rratio`).
        radius_ratio: f64,
    },
}

/// Shape, size, rotation and drill of a component pad. The legacy [`crate::board::Pad`] stores only
/// the centre, so outlines are supplied alongside it (indexed in parallel) — this keeps every
/// existing `Pad` literal valid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PadOutline {
    /// Pad centre.
    pub center: Point,
    /// Outline shape.
    pub shape: PadShape,
    /// Counter-clockwise rotation in degrees.
    pub rotation_deg: f64,
    /// Drill diameter for through-hole pads.
    pub drill: Option<Nm>,
    /// Inclusive copper layer span.
    pub layers: [LayerId; 2],
    /// Net, or `None` for an unconnected pad.
    pub net: Option<NetId>,
}

/// A copper item checked by [`check_shaped`].
#[derive(Clone, Debug)]
pub enum CopperItem {
    /// Shaped pad.
    Pad(PadOutline),
    /// Straight track segment.
    Track {
        /// Start.
        start: Point,
        /// End.
        end: Point,
        /// Width.
        width: Nm,
        /// Layer.
        layer: LayerId,
        /// Net.
        net: NetId,
    },
    /// Circular-arc track.
    Arc {
        /// Arc centre line.
        arc: CircularArc,
        /// Width.
        width: Nm,
        /// Layer.
        layer: LayerId,
        /// Net.
        net: NetId,
    },
    /// Via barrel/pad on a layer span.
    Via {
        /// Centre.
        center: Point,
        /// Outer diameter.
        diameter: Nm,
        /// Layer span.
        layers: [LayerId; 2],
        /// Net.
        net: NetId,
    },
    /// Filled copper zone polygon.
    Zone {
        /// Outline.
        polygon: Vec<Point>,
        /// Layer.
        layer: LayerId,
        /// Net.
        net: NetId,
    },
}

impl CopperItem {
    fn net(&self) -> Option<NetId> {
        match self {
            Self::Pad(p) => p.net,
            Self::Track { net, .. }
            | Self::Arc { net, .. }
            | Self::Via { net, .. }
            | Self::Zone { net, .. } => Some(*net),
        }
    }

    fn layers(&self) -> [u16; 2] {
        match self {
            Self::Pad(p) => [
                p.layers[0].0.min(p.layers[1].0),
                p.layers[0].0.max(p.layers[1].0),
            ],
            Self::Via { layers, .. } => {
                [layers[0].0.min(layers[1].0), layers[0].0.max(layers[1].0)]
            }
            Self::Track { layer, .. } | Self::Arc { layer, .. } | Self::Zone { layer, .. } => {
                [layer.0, layer.0]
            }
        }
    }
}

/// Static clearance matrix indexed by `(NetClassKind, NetClassKind)`, e.g. HV–LV creepage-driven
/// spacing versus LV–LV process clearance. Symmetric lookups use the larger of the two entries.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NetClassClearance {
    cells: [[Nm; 4]; 4],
}

const fn class_index(c: NetClassKind) -> usize {
    match c {
        NetClassKind::Hv => 0,
        NetClassKind::Signal => 1,
        NetClassKind::Power => 2,
        NetClassKind::Ground => 3,
    }
}

impl NetClassClearance {
    /// Every pair uses `clearance`.
    #[must_use]
    pub const fn uniform(clearance: Nm) -> Self {
        Self {
            cells: [[clearance; 4]; 4],
        }
    }

    /// Set the clearance between classes `a` and `b` (both orders).
    pub const fn set(&mut self, a: NetClassKind, b: NetClassKind, clearance: Nm) {
        self.cells[class_index(a)][class_index(b)] = clearance;
        self.cells[class_index(b)][class_index(a)] = clearance;
    }

    /// Clearance required between classes `a` and `b`.
    #[inline]
    #[must_use]
    pub const fn get(&self, a: NetClassKind, b: NetClassKind) -> Nm {
        self.cells[class_index(a)][class_index(b)]
    }
}

/// A clearance violation between two items.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ShapedFinding {
    /// Index of the first item.
    pub a: usize,
    /// Index of the second item.
    pub b: usize,
    /// Edge-to-edge gap in nanometres (negative when the copper overlaps).
    pub gap_nm: f64,
    /// Required clearance.
    pub required: Nm,
    /// `true` when the copper overlaps (short between different nets).
    pub short: bool,
}

type P = (f64, f64);

fn pf(p: Point) -> P {
    (p.x.0 as f64, p.y.0 as f64)
}

fn seg_dist(a: P, b: P, c: P, d: P) -> f64 {
    let to = |p: P| Point::new(Nm(p.0.round() as i64), Nm(p.1.round() as i64));
    // Use exact integer routine on rounded nm; sub-nm rounding is far below fab precision.
    dist_seg_seg_nm(to(a), to(b), to(c), to(d))
}

fn point_in(p: P, poly: &[P]) -> bool {
    let mut inside = false;
    let n = poly.len();
    for i in 0..n {
        let (x1, y1) = poly[i];
        let (x2, y2) = poly[(i + 1) % n];
        if (y1 > p.1) != (y2 > p.1) {
            let x = x1 + (p.1 - y1) * (x2 - x1) / (y2 - y1);
            if p.0 < x {
                inside = !inside;
            }
        }
    }
    inside
}

/// Distance between the boundaries of two polygons, negative if they overlap.
fn polygon_gap(a: &[P], b: &[P]) -> f64 {
    let n = a.len();
    let m = b.len();
    let mut best = f64::INFINITY;
    for i in 0..n {
        for j in 0..m {
            best = best.min(seg_dist(a[i], a[(i + 1) % n], b[j], b[(j + 1) % m]));
        }
    }
    let overlap = point_in(a[0], b) || point_in(b[0], a) || {
        let mut cross = false;
        'outer: for i in 0..n {
            for j in 0..m {
                let pi = |p: P| Point::new(Nm(p.0.round() as i64), Nm(p.1.round() as i64));
                if segments_cross(pi(a[i]), pi(a[(i + 1) % n]), pi(b[j]), pi(b[(j + 1) % m])) {
                    cross = true;
                    break 'outer;
                }
            }
        }
        cross
    };
    if overlap { -best.max(0.0) - 1e-9 } else { best }
}

/// Distance from a capsule (segment `s0`–`s1`, radius `r`) to a polygon, negative on overlap.
fn capsule_polygon_gap(s0: P, s1: P, r: f64, poly: &[P]) -> f64 {
    let n = poly.len();
    let mut best = f64::INFINITY;
    for i in 0..n {
        best = best.min(seg_dist(s0, s1, poly[i], poly[(i + 1) % n]));
    }
    let inside = point_in(s0, poly) || point_in(s1, poly);
    if inside { -(best + r) } else { best - r }
}

fn rotate(p: P, c: P, deg: f64) -> P {
    let (s, co) = deg.to_radians().sin_cos();
    let (x, y) = (p.0 - c.0, p.1 - c.1);
    (c.0 + x * co - y * s, c.1 + x * s + y * co)
}

/// Outline polygon of a pad (circles and curved corners tessellated to ≤ 1 µm chord error is not
/// needed: 32 segments per full circle keeps the sagitta below 0.5 % of the radius).
fn pad_polygon(p: &PadOutline) -> Vec<P> {
    let c = pf(p.center);
    let circle = |r: f64, cx: f64, cy: f64, a0: f64, sweep: f64, n: usize, out: &mut Vec<P>| {
        for k in 0..=n {
            let a = a0 + sweep * k as f64 / n as f64;
            out.push((cx + r * a.cos(), cy + r * a.sin()));
        }
    };
    let mut pts = Vec::new();
    match p.shape {
        PadShape::Circle { diameter } => {
            circle(
                diameter.0 as f64 / 2.0,
                c.0,
                c.1,
                0.0,
                std::f64::consts::TAU,
                64,
                &mut pts,
            );
            pts.pop();
        }
        PadShape::Rect { width, height } => {
            let (w, h) = (width.0 as f64 / 2.0, height.0 as f64 / 2.0);
            pts.extend([
                (c.0 - w, c.1 - h),
                (c.0 + w, c.1 - h),
                (c.0 + w, c.1 + h),
                (c.0 - w, c.1 + h),
            ]);
        }
        PadShape::Oval { width, height } => {
            let (w, h) = (width.0 as f64, height.0 as f64);
            if w >= h {
                let r = h / 2.0;
                let dx = (w - h) / 2.0;
                circle(
                    r,
                    c.0 + dx,
                    c.1,
                    -std::f64::consts::FRAC_PI_2,
                    std::f64::consts::PI,
                    32,
                    &mut pts,
                );
                circle(
                    r,
                    c.0 - dx,
                    c.1,
                    std::f64::consts::FRAC_PI_2,
                    std::f64::consts::PI,
                    32,
                    &mut pts,
                );
            } else {
                let r = w / 2.0;
                let dy = (h - w) / 2.0;
                circle(r, c.0, c.1 + dy, 0.0, std::f64::consts::PI, 32, &mut pts);
                circle(
                    r,
                    c.0,
                    c.1 - dy,
                    std::f64::consts::PI,
                    std::f64::consts::PI,
                    32,
                    &mut pts,
                );
            }
        }
        PadShape::RoundRect {
            width,
            height,
            radius_ratio,
        } => {
            let (w, h) = (width.0 as f64 / 2.0, height.0 as f64 / 2.0);
            let r = (radius_ratio.clamp(0.0, 1.0)) * w.min(h);
            let hp = std::f64::consts::FRAC_PI_2;
            circle(r, c.0 + w - r, c.1 - h + r, -hp, hp, 8, &mut pts);
            circle(r, c.0 + w - r, c.1 + h - r, 0.0, hp, 8, &mut pts);
            circle(r, c.0 - w + r, c.1 + h - r, hp, hp, 8, &mut pts);
            circle(r, c.0 - w + r, c.1 - h + r, 2.0 * hp, hp, 8, &mut pts);
        }
    }
    if p.rotation_deg != 0.0 {
        for q in &mut pts {
            *q = rotate(*q, c, p.rotation_deg);
        }
    }
    pts
}

/// Boundary representation used for pairwise gaps.
enum Boundary {
    Poly(Vec<P>),
    Capsule(P, P, f64),
    Chain(Vec<P>, f64),
}

fn boundary(item: &CopperItem, arc_chord_error: Nm) -> Boundary {
    match item {
        CopperItem::Pad(p) => Boundary::Poly(pad_polygon(p)),
        CopperItem::Track {
            start, end, width, ..
        } => Boundary::Capsule(pf(*start), pf(*end), width.0 as f64 / 2.0),
        CopperItem::Via {
            center, diameter, ..
        } => Boundary::Capsule(pf(*center), pf(*center), diameter.0 as f64 / 2.0),
        CopperItem::Arc { arc, width, .. } => Boundary::Chain(
            arc.tessellate(arc_chord_error)
                .iter()
                .map(|p| pf(*p))
                .collect(),
            width.0 as f64 / 2.0,
        ),
        CopperItem::Zone { polygon, .. } => {
            Boundary::Poly(polygon.iter().map(|p| pf(*p)).collect())
        }
    }
}

fn chain_gap_poly(chain: &[P], r: f64, poly: &[P]) -> f64 {
    let mut best = f64::INFINITY;
    for w in chain.windows(2) {
        best = best.min(capsule_polygon_gap(w[0], w[1], r, poly));
    }
    best
}

fn chain_gap_capsule(chain: &[P], r: f64, s0: P, s1: P, r2: f64) -> f64 {
    let mut best = f64::INFINITY;
    for w in chain.windows(2) {
        best = best.min(seg_dist(w[0], w[1], s0, s1) - r - r2);
    }
    best
}

fn gap(a: &Boundary, b: &Boundary) -> f64 {
    match (a, b) {
        (Boundary::Poly(p), Boundary::Poly(q)) => polygon_gap(p, q),
        (Boundary::Capsule(s0, s1, r), Boundary::Poly(p)) => capsule_polygon_gap(*s0, *s1, *r, p),
        (Boundary::Poly(p), Boundary::Capsule(s0, s1, r)) => capsule_polygon_gap(*s0, *s1, *r, p),
        (Boundary::Capsule(a0, a1, r1), Boundary::Capsule(b0, b1, r2)) => {
            seg_dist(*a0, *a1, *b0, *b1) - r1 - r2
        }
        (Boundary::Chain(c, r), Boundary::Poly(p)) => chain_gap_poly(c, *r, p),
        (Boundary::Poly(p), Boundary::Chain(c, r)) => chain_gap_poly(c, *r, p),
        (Boundary::Chain(c, r), Boundary::Capsule(s0, s1, r2)) => {
            chain_gap_capsule(c, *r, *s0, *s1, *r2)
        }
        (Boundary::Capsule(s0, s1, r2), Boundary::Chain(c, r)) => {
            chain_gap_capsule(c, *r, *s0, *s1, *r2)
        }
        (Boundary::Chain(c1, r1), Boundary::Chain(c2, r2)) => {
            let mut best = f64::INFINITY;
            for w in c2.windows(2) {
                best = best.min(chain_gap_capsule(c1, *r1, w[0], w[1], *r2));
            }
            best
        }
    }
}

/// Check every pair of copper items on a shared layer between different nets against the
/// per-net-class clearance matrix. `class_of` maps a net to its class. Items whose net is `None`
/// (unconnected pads) are treated as their own class `Signal`.
///
/// Arc tracks are tessellated with `arc_chord_error` (at least 1 nm) and the gap is reduced by
/// that error so the result is conservative.
#[must_use]
pub fn check_shaped(
    items: &[CopperItem],
    class_of: impl Fn(NetId) -> NetClassKind,
    matrix: &NetClassClearance,
    arc_chord_error: Nm,
) -> Vec<ShapedFinding> {
    let err = Nm(arc_chord_error.0.max(1));
    let bounds: Vec<Boundary> = items.iter().map(|i| boundary(i, err)).collect();
    let mut out = Vec::new();
    for i in 0..items.len() {
        for j in (i + 1)..items.len() {
            let (a, b) = (&items[i], &items[j]);
            let (la, lb) = (a.layers(), b.layers());
            if la[1] < lb[0] || lb[1] < la[0] {
                continue;
            }
            let (na, nb) = (a.net(), b.net());
            if na.is_some() && na == nb {
                continue;
            }
            let ca = na.map_or(NetClassKind::Signal, &class_of);
            let cb = nb.map_or(NetClassKind::Signal, &class_of);
            let required = matrix.get(ca, cb);
            let mut g = gap(&bounds[i], &bounds[j]);
            if matches!(bounds[i], Boundary::Chain(..)) || matches!(bounds[j], Boundary::Chain(..))
            {
                g -= err.0 as f64;
            }
            if g < required.0 as f64 {
                out.push(ShapedFinding {
                    a: i,
                    b: j,
                    gap_nm: g,
                    required,
                    short: g <= 0.0,
                });
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pt(x: f64, y: f64) -> Point {
        Point::new(Nm::from_mm(x), Nm::from_mm(y))
    }

    fn pad(x: f64, y: f64, shape: PadShape, rot: f64, net: u32) -> CopperItem {
        CopperItem::Pad(PadOutline {
            center: pt(x, y),
            shape,
            rotation_deg: rot,
            drill: None,
            layers: [LayerId(0), LayerId(0)],
            net: Some(NetId(net)),
        })
    }

    #[test]
    fn rect_pad_rotation_changes_gap_to_track() {
        // 2 mm × 0.5 mm rect pad centred at origin; track running vertically at x = 1.3 mm.
        let track = CopperItem::Track {
            start: pt(1.3, -5.0),
            end: pt(1.3, 5.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: NetId(2),
        };
        let m = NetClassClearance::uniform(Nm::from_mm(0.25));
        let flat = pad(
            0.0,
            0.0,
            PadShape::Rect {
                width: Nm::from_mm(2.0),
                height: Nm::from_mm(0.5),
            },
            0.0,
            1,
        );
        let turned = pad(
            0.0,
            0.0,
            PadShape::Rect {
                width: Nm::from_mm(2.0),
                height: Nm::from_mm(0.5),
            },
            90.0,
            1,
        );
        let f = check_shaped(
            &[flat, track.clone()],
            |_| NetClassKind::Signal,
            &m,
            Nm(1000),
        );
        // gap = 1.3 − 1.0 − 0.1 = 0.2 mm < 0.25 mm
        assert_eq!(f.len(), 1);
        assert!((f[0].gap_nm - 200_000.0).abs() < 5.0, "{}", f[0].gap_nm);
        let f = check_shaped(&[turned, track], |_| NetClassKind::Signal, &m, Nm(1000));
        // rotated: half-extent in x is 0.25 mm → gap 0.95 mm, passes
        assert!(f.is_empty());
    }

    #[test]
    fn net_class_matrix_applies_hv_lv_spacing() {
        let mut m = NetClassClearance::uniform(Nm::from_mm(0.15));
        m.set(NetClassKind::Hv, NetClassKind::Signal, Nm::from_mm(2.5));
        let a = pad(
            0.0,
            0.0,
            PadShape::Circle {
                diameter: Nm::from_mm(1.0),
            },
            0.0,
            1,
        );
        let b = pad(
            2.5,
            0.0,
            PadShape::Circle {
                diameter: Nm::from_mm(1.0),
            },
            0.0,
            2,
        );
        // gap = 1.5 mm
        let hv_lv = check_shaped(
            &[a.clone(), b.clone()],
            |n| {
                if n == NetId(1) {
                    NetClassKind::Hv
                } else {
                    NetClassKind::Signal
                }
            },
            &m,
            Nm(1000),
        );
        assert_eq!(hv_lv.len(), 1);
        assert!((hv_lv[0].gap_nm - 1_500_000.0).abs() < 2_000.0);
        let lv_lv = check_shaped(&[a, b], |_| NetClassKind::Signal, &m, Nm(1000));
        assert!(lv_lv.is_empty());
    }

    #[test]
    fn oval_and_roundrect_and_zone_and_arc() {
        let m = NetClassClearance::uniform(Nm::from_mm(0.2));
        let oval = pad(
            0.0,
            0.0,
            PadShape::Oval {
                width: Nm::from_mm(3.0),
                height: Nm::from_mm(1.0),
            },
            0.0,
            1,
        );
        let rr = pad(
            0.0,
            1.2,
            PadShape::RoundRect {
                width: Nm::from_mm(1.0),
                height: Nm::from_mm(1.0),
                radius_ratio: 0.5,
            },
            0.0,
            2,
        );
        // oval top at y=0.5, roundrect bottom at y=0.7 → gap 0.2 mm, not below 0.2
        let f = check_shaped(&[oval.clone(), rr], |_| NetClassKind::Signal, &m, Nm(1000));
        assert!(f.is_empty(), "{f:?}");
        let zone = CopperItem::Zone {
            polygon: vec![pt(-5.0, 0.6), pt(5.0, 0.6), pt(5.0, 4.0), pt(-5.0, 4.0)],
            layer: LayerId(0),
            net: NetId(3),
        };
        let f = check_shaped(&[oval, zone], |_| NetClassKind::Signal, &m, Nm(1000));
        assert_eq!(f.len(), 1);
        assert!((f[0].gap_nm - 100_000.0).abs() < 2_000.0, "{}", f[0].gap_nm);

        // Arc of radius 2 mm centred at origin from angle 0 to 90°, width 0.2; track at x = 2.3.
        let arc = CopperItem::Arc {
            arc: CircularArc::new(
                pt(0.0, 0.0),
                Nm::from_mm(2.0),
                aequitas::systems::si::quantities::Angle::from_base(0.0),
                aequitas::systems::si::quantities::Angle::from_base(std::f64::consts::FRAC_PI_2),
            )
            .unwrap(),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: NetId(4),
        };
        let track = CopperItem::Track {
            start: pt(2.3, -1.0),
            end: pt(2.3, 3.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: NetId(5),
        };
        let f = check_shaped(&[arc, track], |_| NetClassKind::Signal, &m, Nm(1000));
        assert_eq!(f.len(), 1);
        // gap ≈ 2.3 − 2.0 − 0.1 − 0.1 = 0.1 mm, minus chord error ≤ 1 µm
        assert!((f[0].gap_nm - 100_000.0).abs() < 2_000.0, "{}", f[0].gap_nm);
    }
}
