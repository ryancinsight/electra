//! Adapters that drive field solvers (trace extraction, SI, thermal, ampacity) from the shared
//! typed [`Stackup`], instead of manually entered heights, permittivities and copper weights.
use aequitas::systems::si::quantities::{Dimensionless, Length, ThermalConductivity};
use electra_board::board::LayerId;
pub use electra_board::stackup::Stackup;

use crate::ampacity::CopperWeight;
use crate::thermal::multilayer::ThermalLayer;
use crate::trace::Bar;

/// Copper foil weight of `layer` in the stackup, as an ampacity [`CopperWeight`].
#[must_use]
pub fn copper_weight(stackup: &Stackup, layer: LayerId) -> Option<CopperWeight> {
    stackup
        .copper_layer(layer)
        .map(|c| CopperWeight::from_oz_per_ft2(c.weight.oz_per_ft2()))
}

/// Microstrip cross-section bars for a trace of `width` on copper `layer` over the adjacent
/// reference plane: `(trace, plane)`, with the trace bottom at the dielectric height.
#[must_use]
pub fn microstrip_bars(stackup: &Stackup, layer: LayerId, width: Length) -> Option<(Bar, Bar)> {
    let (h, _) = stackup.reference_dielectric(layer)?;
    let t = stackup.copper_layer(layer)?.thickness;
    let below = if stackup.dielectric_between(layer).is_some() {
        LayerId(layer.0 + 1)
    } else {
        LayerId(layer.0.checked_sub(1)?)
    };
    let tp = stackup.copper_layer(below)?.thickness;
    Some((
        Bar {
            bottom: Length::from_base(tp.into_base() + h.into_base()),
            width,
            thickness: t,
        },
        Bar {
            bottom: Length::from_base(0.0),
            width: Length::from_base(width.into_base() * 20.0),
            thickness: tp,
        },
    ))
}

/// Dielectric height and permittivity under copper `layer` (see [`Stackup::reference_dielectric`]).
#[must_use]
pub fn microstrip_substrate(stackup: &Stackup, layer: LayerId) -> Option<(Length, Dimensionless)> {
    stackup.reference_dielectric(layer)
}

/// Hammerstad microstrip impedance of a trace of `width` on `layer` of `stackup`.
#[must_use]
pub fn microstrip_impedance_on(
    stackup: &Stackup,
    layer: LayerId,
    width: Length,
) -> Option<aequitas::systems::si::quantities::ElectricalImpedance> {
    let (h, er) = stackup.reference_dielectric(layer)?;
    Some(crate::si_emi::microstrip_impedance(width, h, er))
}

/// Thermal layers, top to bottom, for the multilayer 3D thermal solver: each copper layer gets
/// `k_copper` (in-plane and through-plane) and each dielectric `k_dielectric`. Solder masks are
/// omitted.
#[must_use]
pub fn thermal_layers(
    stackup: &Stackup,
    k_copper: ThermalConductivity,
    k_dielectric: ThermalConductivity,
) -> Vec<ThermalLayer> {
    stackup
        .entries
        .iter()
        .map(|e| {
            let (thickness, k) = match e {
                electra_board::stackup::StackupEntry::Copper(c) => (c.thickness, k_copper),
                electra_board::stackup::StackupEntry::Dielectric(d) => (d.thickness, k_dielectric),
            };
            ThermalLayer {
                thickness,
                k_in_plane: k,
                k_through_plane: k,
            }
        })
        .collect()
}

/// Plated-through-hole aspect ratio `laminate thickness / drill` from the stackup
/// (IPC-6012 design guidance).
#[must_use]
pub fn pth_aspect_ratio(stackup: &Stackup, drill: Length) -> Dimensionless {
    crate::ampacity::pth_aspect_ratio(stackup.laminate_thickness(), drill)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stackup_drives_solvers() {
        let s = Stackup::standard_four_layer();
        let (h, er) = microstrip_substrate(&s, LayerId(0)).unwrap();
        assert!((h.into_base() - 0.2e-3).abs() < 1e-12);
        let z = microstrip_impedance_on(&s, LayerId(0), Length::from_base(0.36e-3))
            .unwrap()
            .into_base();
        // 0.36 mm trace on 0.2 mm FR-4 (er 4.5): Hammerstad ≈ 50 Ω.
        assert!((45.0..56.0).contains(&z), "{z}");
        let _ = er;
        let (trace, plane) = microstrip_bars(&s, LayerId(0), Length::from_base(0.36e-3)).unwrap();
        let gap =
            trace.bottom.into_base() - (plane.bottom.into_base() + plane.thickness.into_base());
        assert!((gap - 0.2e-3).abs() < 1e-12);
        assert_eq!(
            thermal_layers(
                &s,
                ThermalConductivity::from_base(400.0),
                ThermalConductivity::from_base(0.3)
            )
            .len(),
            7
        );
        assert!((copper_weight(&s, LayerId(1)).map(|_| 1.0)).is_some());
        // Through via F.Cu..B.Cu: 4 copper + 3 dielectric layers.
        let span = s.span_length(LayerId(0), LayerId(3)).unwrap().into_base();
        let expect = 2.0 * 34.8e-6 + 2.0 * 0.5 * 34.8e-6 + 0.4e-3 + 1.065e-3;
        assert!((span - expect).abs() < 1e-12, "{span}");
    }
}
