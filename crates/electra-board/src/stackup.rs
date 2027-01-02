//! Shared typed PCB stackup: copper layers, dielectric cores/prepregs, solder mask, with
//! aequitas quantities for thickness, permittivity and loss.
//!
//! One `Stackup` can feed KiCad I/O, DRC, field extraction, PDN, IR-drop and thermal solvers, in
//! place of the flat `DesignRules::dielectric_er` / `dielectric_height` pair.
use aequitas::systems::si::{
    quantities::{Dimensionless, Length, SurfaceMassDensity},
    units::OuncePerSquareFoot,
};

use crate::board::LayerId;

/// Nominal copper foil weight backed by `aequitas`'s `SurfaceMassDensity` (oz/ft²;
/// 1 oz/ft² ≈ 34.8 µm finished thickness).
#[repr(transparent)]
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd)]
pub struct CopperWeightOz(SurfaceMassDensity);

impl CopperWeightOz {
    /// Nominal finished thickness of 1 oz/ft² copper.
    pub const OZ_THICKNESS_M: f64 = 34.8e-6;

    /// Weight in oz/ft².
    #[must_use]
    pub const fn from_oz_per_ft2(oz: f64) -> Self {
        Self(SurfaceMassDensity::from_base(
            oz * OuncePerSquareFoot::SCALE,
        ))
    }

    /// Construct directly from a typed `SurfaceMassDensity`.
    #[must_use]
    pub const fn from_surface_mass_density(density: SurfaceMassDensity) -> Self {
        Self(density)
    }

    /// Underlying typed `SurfaceMassDensity`.
    #[must_use]
    pub const fn surface_mass_density(self) -> SurfaceMassDensity {
        self.0
    }

    /// Weight in oz/ft².
    #[must_use]
    pub const fn oz_per_ft2(self) -> f64 {
        *self.0.as_base() / OuncePerSquareFoot::SCALE
    }

    /// Nominal finished copper thickness.
    #[must_use]
    pub fn thickness(self) -> Length {
        Length::from_base(self.oz_per_ft2().max(0.0) * Self::OZ_THICKNESS_M)
    }
}

/// Kind of dielectric between copper layers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DielectricKind {
    /// Cured core laminate.
    Core,
    /// Prepreg (bonding sheet).
    Prepreg,
}

/// One copper layer.
#[derive(Clone, Debug, PartialEq)]
pub struct CopperLayer {
    /// Layer name (`"F.Cu"`, `"In1.Cu"`, `"B.Cu"`).
    pub name: String,
    /// Nominal foil weight.
    pub weight: CopperWeightOz,
    /// Finished copper thickness.
    pub thickness: Length,
}

/// One dielectric layer.
#[derive(Clone, Debug, PartialEq)]
pub struct DielectricLayer {
    /// Core or prepreg.
    pub kind: DielectricKind,
    /// Material name (e.g. `"FR4"`, `"Rogers RO4350B"`).
    pub material: String,
    /// Thickness.
    pub thickness: Length,
    /// Relative permittivity ε_r.
    pub epsilon_r: Dimensionless,
    /// Loss tangent tan δ.
    pub loss_tangent: Dimensionless,
}

/// Solder mask on an outer surface.
#[derive(Clone, Debug, PartialEq)]
pub struct SolderMask {
    /// Thickness.
    pub thickness: Length,
    /// Relative permittivity.
    pub epsilon_r: Dimensionless,
}

/// An entry in the stack, top to bottom.
#[derive(Clone, Debug, PartialEq)]
pub enum StackupEntry {
    /// Copper layer.
    Copper(CopperLayer),
    /// Dielectric layer.
    Dielectric(DielectricLayer),
}

/// Typed board stackup, ordered from the top surface to the bottom surface.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Stackup {
    /// Top solder mask, if any.
    pub top_mask: Option<SolderMask>,
    /// Layers from top to bottom, alternating copper and dielectric, starting and ending with copper.
    pub entries: Vec<StackupEntry>,
    /// Bottom solder mask, if any.
    pub bottom_mask: Option<SolderMask>,
}

/// Stackup validation error.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum StackupError {
    /// No copper layers.
    NoCopper,
    /// Two copper or two dielectric layers are adjacent, or the stack does not start and end with copper.
    NotAlternating,
    /// A thickness is non-positive or non-finite.
    BadThickness,
}

impl Stackup {
    /// Standard 4-layer FR-4 stack: 1 oz outer / 0.5 oz inner copper, 0.2 mm prepreg, 1.065 mm
    /// core, 0.2 mm prepreg, 20 µm solder mask.
    #[must_use]
    pub fn standard_four_layer() -> Self {
        use aequitas::systems::si::units::Millimeter;
        let cu = |name: &str, oz: f64| {
            let weight = CopperWeightOz::from_oz_per_ft2(oz);
            StackupEntry::Copper(CopperLayer {
                name: name.to_owned(),
                weight,
                thickness: weight.thickness(),
            })
        };
        let di = |kind, t_mm: f64| {
            StackupEntry::Dielectric(DielectricLayer {
                kind,
                material: "FR4".to_owned(),
                thickness: Length::from_unit::<Millimeter>(t_mm),
                epsilon_r: Dimensionless::from_base(4.5),
                loss_tangent: Dimensionless::from_base(0.02),
            })
        };
        let mask = SolderMask {
            thickness: Length::from_unit::<Millimeter>(0.02),
            epsilon_r: Dimensionless::from_base(3.8),
        };
        Self {
            top_mask: Some(mask.clone()),
            entries: vec![
                cu("F.Cu", 1.0),
                di(DielectricKind::Prepreg, 0.2),
                cu("In1.Cu", 0.5),
                di(DielectricKind::Core, 1.065),
                cu("In2.Cu", 0.5),
                di(DielectricKind::Prepreg, 0.2),
                cu("B.Cu", 1.0),
            ],
            bottom_mask: Some(mask),
        }
    }

    /// Copper layers, top to bottom.
    pub fn copper_layers(&self) -> impl Iterator<Item = &CopperLayer> {
        self.entries.iter().filter_map(|e| match e {
            StackupEntry::Copper(c) => Some(c),
            StackupEntry::Dielectric(_) => None,
        })
    }

    /// Number of copper layers.
    #[must_use]
    pub fn copper_layer_count(&self) -> usize {
        self.copper_layers().count()
    }

    /// Copper layer by board layer index (0 = top).
    #[must_use]
    pub fn copper_layer(&self, layer: LayerId) -> Option<&CopperLayer> {
        self.copper_layers().nth(layer.0 as usize)
    }

    /// Dielectric between copper layers `upper` and `upper + 1`: total thickness and the
    /// thickness-weighted mean permittivity.
    #[must_use]
    pub fn dielectric_between(&self, upper: LayerId) -> Option<(Length, Dimensionless)> {
        let mut seen = 0usize;
        let mut t = 0.0;
        let mut et = 0.0;
        let mut inside = false;
        for e in &self.entries {
            match e {
                StackupEntry::Copper(_) => {
                    if inside {
                        break;
                    }
                    if seen == upper.0 as usize {
                        inside = true;
                    }
                    seen += 1;
                }
                StackupEntry::Dielectric(d) if inside => {
                    t += d.thickness.into_base();
                    et += d.epsilon_r.into_base() * d.thickness.into_base();
                }
                StackupEntry::Dielectric(_) => {}
            }
        }
        (inside && t > 0.0).then(|| (Length::from_base(t), Dimensionless::from_base(et / t)))
    }

    /// Total board thickness including solder masks.
    #[must_use]
    pub fn total_thickness(&self) -> Length {
        let mut t = 0.0;
        for e in &self.entries {
            t += match e {
                StackupEntry::Copper(c) => c.thickness.into_base(),
                StackupEntry::Dielectric(d) => d.thickness.into_base(),
            };
        }
        for m in [&self.top_mask, &self.bottom_mask].into_iter().flatten() {
            t += m.thickness.into_base();
        }
        Length::from_base(t)
    }

    /// Check alternation and positive thicknesses.
    pub fn validate(&self) -> Result<(), StackupError> {
        if self.copper_layer_count() == 0 {
            return Err(StackupError::NoCopper);
        }
        for (i, e) in self.entries.iter().enumerate() {
            let copper = matches!(e, StackupEntry::Copper(_));
            if copper != (i % 2 == 0) {
                return Err(StackupError::NotAlternating);
            }
            let t = match e {
                StackupEntry::Copper(c) => c.thickness.into_base(),
                StackupEntry::Dielectric(d) => d.thickness.into_base(),
            };
            if !(t.is_finite() && t > 0.0) {
                return Err(StackupError::BadThickness);
            }
        }
        if self.entries.len().is_multiple_of(2) {
            return Err(StackupError::NotAlternating);
        }
        Ok(())
    }

    /// KiCad `(setup (stackup ...))` block for this stackup.
    #[must_use]
    pub fn to_kicad_stackup(&self) -> String {
        use std::fmt::Write as _;
        let mut s = String::from("(setup\n\t(stackup\n");
        let mm = |l: Length| l.into_base() * 1e3;
        if let Some(m) = &self.top_mask {
            let _ = writeln!(
                s,
                "\t\t(layer \"F.Mask\" (type \"Top Solder Mask\") (thickness {}) (material \"Solder mask\") (epsilon_r {}))",
                mm(m.thickness),
                m.epsilon_r.into_base()
            );
        }
        let mut di = 0;
        for e in &self.entries {
            match e {
                StackupEntry::Copper(c) => {
                    let _ = writeln!(
                        s,
                        "\t\t(layer \"{}\" (type \"copper\") (thickness {}))",
                        c.name,
                        mm(c.thickness)
                    );
                }
                StackupEntry::Dielectric(d) => {
                    di += 1;
                    let kind = match d.kind {
                        DielectricKind::Core => "core",
                        DielectricKind::Prepreg => "prepreg",
                    };
                    let _ = writeln!(
                        s,
                        "\t\t(layer \"dielectric {di}\" (type \"{kind}\") (thickness {}) (material \"{}\") (epsilon_r {}) (loss_tangent {}))",
                        mm(d.thickness),
                        d.material,
                        d.epsilon_r.into_base(),
                        d.loss_tangent.into_base()
                    );
                }
            }
        }
        if let Some(m) = &self.bottom_mask {
            let _ = writeln!(
                s,
                "\t\t(layer \"B.Mask\" (type \"Bottom Solder Mask\") (thickness {}) (material \"Solder mask\") (epsilon_r {}))",
                mm(m.thickness),
                m.epsilon_r.into_base()
            );
        }
        s.push_str("\t)\n)\n");
        s
    }

    /// Read a KiCad `(stackup ...)` block from `.kicad_pcb` text. Returns `None` if absent.
    #[must_use]
    pub fn from_kicad_text(text: &str) -> Option<Self> {
        use crate::kicad::sexpr::{Sexpr, parse_sexpr};
        let root = parse_sexpr(text).ok()?;
        fn find<'a>(s: &'a Sexpr, name: &str) -> Option<&'a Sexpr> {
            let items = s.as_list()?;
            for it in items {
                if it.head() == Some(name) {
                    return Some(it);
                }
                if let Some(f) = find(it, name) {
                    return Some(f);
                }
            }
            None
        }
        let stack = find(&root, "stackup")?;
        let mut out = Stackup::default();
        for layer in stack
            .as_list()?
            .iter()
            .filter(|l| l.head() == Some("layer"))
        {
            let items = layer.as_list()?;
            let name = items.get(1)?.as_atom()?.to_owned();
            let field =
                |key: &str| -> Option<&Sexpr> { items.iter().find(|i| i.head() == Some(key)) };
            let num = |key: &str| -> Option<f64> {
                let v = field(key)?.as_list()?.get(1)?;
                v.as_atom()?.parse().ok()
            };
            let kind = field("type")
                .and_then(|t| t.as_list())
                .and_then(|l| l.get(1))
                .and_then(Sexpr::as_atom)
                .unwrap_or("")
                .to_ascii_lowercase();
            let thickness_mm = num("thickness").unwrap_or(0.0);
            let thickness = Length::from_base(thickness_mm * 1e-3);
            if kind.contains("solder mask") {
                let m = SolderMask {
                    thickness,
                    epsilon_r: Dimensionless::from_base(num("epsilon_r").unwrap_or(3.8)),
                };
                if name.starts_with('B') {
                    out.bottom_mask = Some(m);
                } else {
                    out.top_mask = Some(m);
                }
            } else if kind == "core" || kind == "prepreg" {
                out.entries.push(StackupEntry::Dielectric(DielectricLayer {
                    kind: if kind == "core" {
                        DielectricKind::Core
                    } else {
                        DielectricKind::Prepreg
                    },
                    material: field("material")
                        .and_then(|m| m.as_list())
                        .and_then(|l| l.get(1))
                        .and_then(Sexpr::as_atom)
                        .unwrap_or("FR4")
                        .to_owned(),
                    thickness,
                    epsilon_r: Dimensionless::from_base(num("epsilon_r").unwrap_or(4.5)),
                    loss_tangent: Dimensionless::from_base(num("loss_tangent").unwrap_or(0.02)),
                }));
            } else if name.ends_with(".Cu") {
                let t = thickness.into_base();
                out.entries.push(StackupEntry::Copper(CopperLayer {
                    name,
                    weight: CopperWeightOz::from_oz_per_ft2(t / CopperWeightOz::OZ_THICKNESS_M),
                    thickness,
                }));
            }
        }
        Some(out)
    }
    /// Vertical distance from the top face of copper layer `from` to the bottom face of copper
    /// layer `to` (order-independent): the barrel length of a via spanning those layers.
    #[must_use]
    pub fn span_length(&self, from: LayerId, to: LayerId) -> Option<Length> {
        let (lo, hi) = (from.0.min(to.0) as usize, from.0.max(to.0) as usize);
        let mut idx = 0usize;
        let mut total = 0.0;
        let mut inside = false;
        let mut done = false;
        for e in &self.entries {
            let t = match e {
                StackupEntry::Copper(c) => c.thickness.into_base(),
                StackupEntry::Dielectric(d) => d.thickness.into_base(),
            };
            if let StackupEntry::Copper(_) = e {
                if idx == lo {
                    inside = true;
                }
                if inside {
                    total += t;
                }
                if idx == hi && inside {
                    done = true;
                    break;
                }
                idx += 1;
            } else if inside {
                total += t;
            }
        }
        done.then(|| Length::from_base(total))
    }

    /// Dielectric thickness and permittivity between copper layer `layer` and the nearest copper
    /// layer below it (or above it for the bottom layer): the reference-plane height for a
    /// microstrip on `layer` when the adjacent layer is a plane.
    #[must_use]
    pub fn reference_dielectric(&self, layer: LayerId) -> Option<(Length, Dimensionless)> {
        self.dielectric_between(layer).or_else(|| {
            layer
                .0
                .checked_sub(1)
                .and_then(|u| self.dielectric_between(LayerId(u)))
        })
    }

    /// Laminate thickness: sum of all copper and dielectric layers, excluding solder masks.
    #[must_use]
    pub fn laminate_thickness(&self) -> Length {
        let masks: f64 = [&self.top_mask, &self.bottom_mask]
            .into_iter()
            .flatten()
            .map(|m| m.thickness.into_base())
            .sum();
        Length::from_base(self.total_thickness().into_base() - masks)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn four_layer_stackup_geometry_and_kicad_round_trip() {
        let s = Stackup::standard_four_layer();
        assert_eq!(s.validate(), Ok(()));
        assert_eq!(s.copper_layer_count(), 4);
        let (t, er) = s.dielectric_between(LayerId(0)).unwrap();
        assert!((t.into_base() - 0.2e-3).abs() < 1e-12);
        assert!((er.into_base() - 4.5).abs() < 1e-12);
        let (t, _) = s.dielectric_between(LayerId(1)).unwrap();
        assert!((t.into_base() - 1.065e-3).abs() < 1e-12);
        let text = format!("(kicad_pcb (version 20240108) {})", s.to_kicad_stackup());
        let back = Stackup::from_kicad_text(&text).expect("stackup");
        assert_eq!(back.copper_layer_count(), 4);
        assert!(
            (back.total_thickness().into_base() - s.total_thickness().into_base()).abs() < 1e-9
        );
        assert_eq!(back.copper_layer(LayerId(1)).unwrap().name, "In1.Cu");
    }
}
