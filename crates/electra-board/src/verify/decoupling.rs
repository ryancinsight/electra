//! Decoupling proximity — PDN placement constraint.

use aequitas::systems::si::quantities::Length;

use crate::place::Role;
use crate::place::component::Component;
use crate::place::footprint::FootprintDef;

/// Decoupling-placement findings: bypass capacitors too far from the IC they decouple.
#[derive(Debug, Clone, Default)]
pub struct DecouplingReport {
    /// `(cap refdes, distance, budget)` for each decoupling cap beyond its proximity budget.
    pub far_caps: Vec<(String, Length, Length)>,
    /// Whether every decoupling cap is within its budget of its associated IC.
    pub pass: bool,
}

/// Check that each bypass capacitor associated with an IC sits within `max_dist` of the IC's
/// nearest power pin (falling back to the IC centroid when no power pin is marked).
///
/// Caps with `assoc_ic == None` are skipped (bulk/rail caps rather than pin-bypassing).
#[must_use]
pub fn decoupling_proximity(
    comps: &[Component],
    lib: &[FootprintDef],
    max_dist: Length,
) -> DecouplingReport {
    let mut far_caps = Vec::new();
    for c in comps {
        if c.fp >= lib.len() || !matches!(lib[c.fp].role, Role::Decoupling) {
            continue;
        }
        let Some(ic) = c.assoc_ic else { continue };
        let Some(ic_comp) = comps.get(ic) else {
            continue;
        };
        if ic_comp.fp >= lib.len() {
            continue;
        }
        let ic_fp = &lib[ic_comp.fp];
        let mut d = Length::from_base(f64::INFINITY);
        for (k, pad) in ic_fp.pads.iter().enumerate() {
            if pad.power_pin {
                d = d.min(c.placement.pos.euclid(ic_comp.pad_pos(lib, k)));
            }
        }
        if !d.into_base().is_finite() {
            d = c.placement.pos.euclid(ic_comp.placement.pos);
        }

        if d.partial_cmp(&max_dist).is_none_or(|ord| ord.is_gt()) {
            far_caps.push((c.refdes.clone(), d, max_dist));
        }
    }
    far_caps.sort_by(|a, b| a.0.cmp(&b.0));
    DecouplingReport {
        pass: max_dist.into_base() >= 0.0 && far_caps.is_empty(),
        far_caps,
    }
}
