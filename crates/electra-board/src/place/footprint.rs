//! Footprint definitions and constrained orientation math.
//!
//! A footprint is a courtyard rectangle plus pads at offsets from its centre. Placement is
//! axis-aligned: components translate freely, but rotations are filtered by each footprint's
//! [`RotationPolicy`] so mechanical mating, pin-1 escape, and assembly orientation constraints
//! are preserved during annealing.

use crate::board::LayerId;
use crate::geom::{Nm, Point};
use crate::place::{Role, RotationPolicy};
use aequitas::systems::si::quantities::{Capacitance, ElectricCurrent, Length};

pub use crate::rules::DielectricGrade;

/// Physical package form factor of a component.
///
/// Through-hole/leaded packages carry higher lead inductance than SMT equivalents. The default
/// [`PackageFormFactor::Unknown`] leaves the check vacuous.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PackageFormFactor {
    /// Unknown or unspecified; through-hole check is vacuous for this component.
    #[default]
    Unknown,
    /// **SMT** (surface-mount): 0402, 0603, QFN, SOIC, BGA, etc. Preferred for high-speed.
    Smt,
    /// **Through-hole / leaded**: DIP, TO-220, axial/radial resistors, leaded caps.
    ThroughHole,
}

/// LV↔HV isolation domain of a footprint or component.
///
/// Drives the placement [`crate::place::energy::EnergyTerms::isolation_drift`] term so the
/// annealer lifts HV components across to the HV side of
/// [`crate::place::energy::PlaceConfig::isolation_axis`] and parks LV ones on the LV side.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum IsolationDomain {
    /// Low-voltage side (≤ ~50 V) — drift toward the axis-min edge.
    #[default]
    Lv,
    /// High-voltage side (> ~50 V) — drift toward the axis-max edge.
    Hv,
}

/// A pad within a footprint, offset from the footprint centre at `R0`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PadDef {
    /// Offset from the footprint centre (before rotation).
    pub offset: Point,
    /// Copper-pad `(width, height)` at `R0`.
    pub size: (Nm, Nm),
    /// Copper layers the pad is accessible on.
    pub layers: Vec<LayerId>,
    /// Whether this is a power/ground pin (used by decoupling proximity).
    pub power_pin: bool,
}

/// A 3D body model attachment:
/// `(model path, (dx,dy,dz) mm offset, (rx,ry,rz) deg rotation, optional (w,h) envelope)`.
pub type Model3D = (
    String,
    (f64, f64, f64),
    (f64, f64, f64),
    Option<(Length, Length)>,
);

/// A footprint: courtyard size and pads. Net assignment is per instance, not here.
#[derive(Debug, Clone, PartialEq)]
pub struct FootprintDef {
    /// Human-readable name (e.g. `"HV7355K6-G"`).
    pub name: String,
    /// Courtyard `(width, height)` at `R0`.
    pub courtyard: (Nm, Nm),
    /// Placement role.
    pub role: Role,
    /// Rotation freedom allowed during automated placement.
    pub rotation_policy: RotationPolicy,
    /// Pads, at offsets from the centre.
    pub pads: Vec<PadDef>,
    /// Pad names/numbers parallel to `pads` (the real footprint's pin identifiers, e.g. `"1"`,
    /// `"A1"`, `"EP"`). Empty for synthesized abstractions; populated by the `.kicad_mod` importer.
    pub pad_names: Vec<String>,
    /// Optional 3D body model for rendering.
    pub model: Option<Model3D>,
    /// Ball pitch if this is a **BGA** — pads are a ball grid that needs escape routing.
    pub ball_pitch: Option<Nm>,
    /// Datasheet steady-state supply current drawn by this active IC during its worst-case
    /// switching window. Zero leaves the charge-reservoir check vacuous.
    pub i_dd: ElectricCurrent,
    /// Capacitance of this decoupling capacitor footprint. Zero contributes zero charge reserve.
    pub capacitance: Capacitance,
    /// Ceramic dielectric material grade.
    pub dielectric_grade: DielectricGrade,
    /// Physical package form factor.
    pub package_form_factor: PackageFormFactor,
}

impl FootprintDef {
    /// Build a rectangular footprint with an explicit pad list.
    #[must_use]
    pub fn new(
        name: impl Into<String>,
        courtyard: (Nm, Nm),
        role: Role,
        pads: Vec<PadDef>,
    ) -> Self {
        FootprintDef {
            name: name.into(),
            courtyard,
            role,
            rotation_policy: RotationPolicy::for_role(role),
            pads,
            pad_names: Vec::new(),
            model: None,
            ball_pitch: None,
            i_dd: ElectricCurrent::default(),
            capacitance: Capacitance::default(),
            dielectric_grade: DielectricGrade::Unknown,
            package_form_factor: PackageFormFactor::Unknown,
        }
    }

    /// Set the active-IC datasheet steady-state supply current `I_dd`.
    #[must_use]
    pub fn with_i_dd(mut self, i_dd: ElectricCurrent) -> Self {
        self.i_dd = i_dd;
        self
    }

    /// Assign human-readable pad identifiers (schematic pin numbers / names) in pad-index order.
    #[must_use]
    pub fn with_pad_names(mut self, names: Vec<String>) -> Self {
        self.pad_names = names;
        self
    }

    /// Set the decoupling-cap capacitance.
    #[must_use]
    pub fn with_capacitance(mut self, capacitance: Capacitance) -> Self {
        self.capacitance = capacitance;
        self
    }

    /// Set the ceramic capacitor dielectric grade.
    #[must_use]
    pub fn with_dielectric_grade(mut self, grade: DielectricGrade) -> Self {
        self.dielectric_grade = grade;
        self
    }

    /// Set the physical package form factor.
    #[must_use]
    pub fn with_package_form_factor(mut self, form: PackageFormFactor) -> Self {
        self.package_form_factor = form;
        self
    }

    /// Index of the pad named `name` (the real footprint's pin identifier), or `None`.
    #[must_use]
    pub fn pad_index(&self, name: &str) -> Option<usize> {
        self.pad_names.iter().position(|n| n == name)
    }

    /// Override the role-derived rotation policy.
    #[must_use]
    pub fn with_rotation_policy(mut self, policy: RotationPolicy) -> Self {
        self.rotation_policy = policy;
        self
    }

    /// Override the courtyard size of the footprint.
    #[must_use]
    pub fn with_courtyard(mut self, width: Nm, height: Nm) -> Self {
        self.courtyard = (width, height);
        self
    }

    /// Smallest centre-to-centre distance between any two pads. `None` for fewer than two pads.
    #[must_use]
    pub fn min_pad_pitch(&self) -> Option<Nm> {
        let mut best: Option<i64> = None;
        for (i, a) in self.pads.iter().enumerate() {
            for b in self.pads.iter().skip(i + 1) {
                let d = a.offset.euclid_nm(b.offset) as i64;
                best = Some(best.map_or(d, |m| m.min(d)));
            }
        }
        best.map(Nm)
    }

    /// Whether this footprint's pads are too fine-pitch to escape on the top layer and must instead
    /// fan out via-in-pad to an inner layer.
    #[must_use]
    pub fn needs_escape(&self, direct_pitch: Nm) -> bool {
        self.ball_pitch.is_some() || self.min_pad_pitch().is_some_and(|p| p < direct_pitch)
    }

    /// Mark an already-imported footprint as a BGA with the given ball pitch.
    #[must_use]
    pub fn with_bga_pitch(mut self, pitch: Nm) -> Self {
        self.ball_pitch = Some(pitch);
        self
    }

    /// Build a **BGA** footprint: a `rows × cols` ball grid at `pitch`, centred on the origin.
    #[must_use]
    pub fn bga(
        name: impl Into<String>,
        rows: usize,
        cols: usize,
        pitch: Nm,
        power: &[usize],
    ) -> Self {
        let (x0, y0) = (
            -(pitch.0 * (cols as i64 - 1)) / 2,
            -(pitch.0 * (rows as i64 - 1)) / 2,
        );
        let mut pads = Vec::with_capacity(rows * cols);
        for r in 0..rows {
            for c in 0..cols {
                let k = r * cols + c;
                pads.push(PadDef {
                    offset: Point::new(Nm(x0 + pitch.0 * c as i64), Nm(y0 + pitch.0 * r as i64)),
                    size: (Nm::from_mm(0.4), Nm::from_mm(0.4)),
                    layers: vec![LayerId(0)],
                    power_pin: power.contains(&k),
                });
            }
        }
        let span = (Nm(pitch.0 * cols as i64), Nm(pitch.0 * rows as i64));
        let mut fp = FootprintDef::new(name, span, Role::ActiveIc, pads);
        fp.ball_pitch = Some(pitch);
        fp
    }

    /// Attach a 3D body model (path + offset mm + rotation deg) for rendering.
    #[must_use]
    pub fn with_model(
        mut self,
        path: impl Into<String>,
        offset: (f64, f64, f64),
        rotate: (f64, f64, f64),
    ) -> Self {
        self.model = Some((path.into(), offset, rotate, None));
        self
    }

    /// Attach a 3D body model plus an explicit package envelope for assembly verification.
    #[must_use]
    pub fn with_model_envelope(
        mut self,
        path: impl Into<String>,
        offset: (f64, f64, f64),
        rotate: (f64, f64, f64),
        envelope: (Length, Length),
    ) -> Self {
        self.model = Some((path.into(), offset, rotate, Some(envelope)));
        self
    }

    /// Build a two-row 0.1"-class pin header (board-to-board stacking connector).
    #[must_use]
    pub fn two_row_header(
        name: impl Into<String>,
        per_row: usize,
        pitch: Nm,
        power_pins: &[usize],
    ) -> Self {
        if per_row == 0 {
            return FootprintDef::new(name, (Nm(0), Nm(0)), Role::Connector, Vec::new());
        }
        let rows = 2;
        let pitch_nm = pitch.0.max(0);
        let w = pitch_nm * (per_row as i64 - 1) + Nm::from_mm(2.0).0;
        let h = pitch_nm * (rows as i64 - 1) + Nm::from_mm(2.0).0;
        let (x0, y0) = (-(w / 2) + Nm::from_mm(1.0).0, -(h / 2) + Nm::from_mm(1.0).0);
        let mut pads = Vec::with_capacity(rows * per_row);
        for col in 0..per_row {
            for row in 0..rows {
                pads.push(PadDef {
                    offset: Point::new(
                        Nm(x0 + pitch_nm * col as i64),
                        Nm(y0 + pitch_nm * row as i64),
                    ),
                    size: (Nm::from_mm(1.0), Nm::from_mm(1.0)),
                    layers: vec![LayerId(0), LayerId(1)],
                    power_pin: power_pins.contains(&(col * rows + row)),
                });
            }
        }
        FootprintDef::new(name, (Nm(w), Nm(h)), Role::Connector, pads)
            .with_pad_names((1..=(rows * per_row)).map(|i| i.to_string()).collect())
    }
}
