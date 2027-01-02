//! Copper ampacity, skin depth, AC foil resistance, electromigration, and via mechanics.
//!
//! Migrated from `kwavers-driver::physics::ampacity` with Aequitas SI quantities at every
//! physical boundary.
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, VACUUM_PERMEABILITY};
use aequitas::systems::si::{
    quantities::{CurrentDensity, Energy},
    units::Inch,
};
use electra_ac::{
    Dimensionless, ElectricCurrent, ElectricalImpedance, Frequency, Length, TemperatureDifference,
    ThermodynamicTemperature,
    conductor::{ANNEALED_COPPER_RESISTIVITY, Resistivity},
};
use electra_board::{
    board::{Board, LayerId, NetId},
    geom::{GridSpec, Nm},
};
use std::collections::BTreeMap;
use std::f64::consts::PI;

/// Nominal copper foil thickness per oz/ft² weight (1 oz ≈ 34.8 µm).
pub const COPPER_OZ_THICKNESS: Length = Length::from_base(34.8e-6);

/// Nominal foil weight relative to one ounce per square foot. This is a
/// manufacturing specification, distinct from the finished track thickness.
#[repr(transparent)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CopperWeight(Dimensionless);

impl CopperWeight {
    /// Specify the nominal foil in oz/ft². Invalid weights yield zero thickness.
    #[must_use]
    pub const fn from_oz_per_ft2(ounces: f64) -> Self {
        Self(Dimensionless::from_base(ounces))
    }
}

/// Copper foil thickness for a copper weight in oz/ft².
///
/// Returns zero for non-positive or non-finite copper weight.
#[inline]
#[must_use]
pub fn copper_thickness(copper: CopperWeight) -> Length {
    let copper = copper.0.into_base();
    if !(copper.is_finite() && copper > 0.) {
        return Length::default();
    }
    Length::from_base(copper * COPPER_OZ_THICKNESS.into_base())
}

/// Minimum IPC-2221 track width for `current` at temperature rise `temp_rise`.
///
/// Uses the IPC-2221 curve `I = k · ΔT^0.44 · A^0.725` with `k = 0.048` for external layers
/// and `k = 0.024` for internal layers (`A` in mil²). Returns zero for non-positive inputs.
#[must_use]
pub fn ipc2221_min_width(
    current: ElectricCurrent,
    temp_rise: TemperatureDifference,
    copper: CopperWeight,
    internal: bool,
) -> Length {
    let i_a = current.into_base();
    let dt = temp_rise.into_base();
    let thickness = copper_thickness(copper);
    if !(i_a.is_finite() && i_a > 0. && dt.is_finite() && dt > 0. && thickness.into_base() > 0.) {
        return Length::default();
    }
    let k = if internal { 0.024 } else { 0.048 };
    let area_mil2 = (i_a / (k * dt.powf(0.44))).powf(1. / 0.725);
    let mil = Length::from_unit::<Inch>(0.001);
    (mil * mil) * area_mil2 / thickness
}

/// Current per cross-sectional area, in SI A/m². Nonpositive or invalid
/// cross-sections return positive infinity.
#[must_use]
pub fn current_density(
    current: ElectricCurrent,
    width: Length,
    copper: CopperWeight,
) -> CurrentDensity {
    let area = width * copper_thickness(copper);
    if !(area.into_base().is_finite() && area.into_base() > 0.) {
        return CurrentDensity::from_base(f64::INFINITY);
    }
    current / area
}

/// A net whose narrowest routed track falls below the IPC-2221 minimum width for its current.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AmpacityDeficit {
    /// Under-sized net identifier.
    pub net: NetId,
    /// Narrowest routed track width on the net.
    pub actual: Length,
    /// Minimum required track width from IPC-2221.
    pub required: Length,
}

/// Returns `true` when `layer` is an internal copper layer of an `nlayers` stackup
/// (neither top layer `0` nor bottom layer `nlayers - 1`).
#[inline]
const fn is_internal_layer(layer: LayerId, nlayers: usize) -> bool {
    nlayers > 2 && layer.0 > 0 && (layer.0 as usize) + 1 < nlayers
}

/// Check every routed net on `board` against its IPC-2221 minimum width requirement,
/// classifying each track as external (`0` or `nlayers - 1`) or internal from
/// `board.spec.nlayers`.
///
/// For nets routed across both external and internal layers, each layer class is checked
/// against its own IPC-2221 limit and the tightest shortfall is reported. Results are
/// returned in ascending [`NetId`] order.
pub fn ampacity_check(
    board: &Board<GridSpec>,
    current: impl Fn(NetId) -> ElectricCurrent,
    temp_rise: TemperatureDifference,
    copper: CopperWeight,
) -> Vec<AmpacityDeficit> {
    ampacity_check_with_layers(board, board.spec.nlayers, current, temp_rise, copper)
}

/// Check every routed net on `board` against its IPC-2221 minimum width requirement for a
/// stackup of `nlayers` copper layers, classifying each track as external (`0` or
/// `nlayers - 1`) or internal.
///
/// Results are returned in ascending [`NetId`] order.
pub fn ampacity_check_with_layers<S>(
    board: &Board<S>,
    nlayers: usize,
    current: impl Fn(NetId) -> ElectricCurrent,
    temp_rise: TemperatureDifference,
    copper: CopperWeight,
) -> Vec<AmpacityDeficit> {
    let mut narrowest: BTreeMap<u32, (Option<i64>, Option<i64>)> = BTreeMap::new();
    for t in &board.tracks {
        let entry = narrowest.entry(t.net.0).or_insert((None, None));
        let slot = if is_internal_layer(t.layer, nlayers) {
            &mut entry.1
        } else {
            &mut entry.0
        };
        *slot = Some(slot.map_or(t.width.0, |w| w.min(t.width.0)));
    }
    let mut deficits = Vec::new();
    for (id, (ext_nm, int_nm)) in narrowest {
        let net = NetId(id);
        let i_net = current(net);
        let mut worst: Option<AmpacityDeficit> = None;
        for (width_opt, internal) in [(ext_nm, false), (int_nm, true)] {
            let Some(width_nm) = width_opt else {
                continue;
            };
            let required = ipc2221_min_width(i_net, temp_rise, copper, internal);
            let actual = Nm(width_nm).length();
            if actual < required {
                let candidate = AmpacityDeficit {
                    net,
                    actual,
                    required,
                };
                worst = Some(match worst {
                    None => candidate,
                    Some(prev) => {
                        if actual.into_base() / required.into_base()
                            < prev.actual.into_base() / prev.required.into_base()
                        {
                            candidate
                        } else {
                            prev
                        }
                    }
                });
            }
        }
        if let Some(deficit) = worst {
            deficits.push(deficit);
        }
    }
    deficits
}

/// Check every routed net on `board` against a single uniform external/internal IPC-2221
/// limit, overriding per-track layer classification.
///
/// Results are returned in ascending [`NetId`] order.
pub fn ampacity_check_uniform<S>(
    board: &Board<S>,
    current: impl Fn(NetId) -> ElectricCurrent,
    temp_rise: TemperatureDifference,
    copper: CopperWeight,
    internal: bool,
) -> Vec<AmpacityDeficit> {
    let mut narrowest: BTreeMap<u32, i64> = BTreeMap::new();
    for t in &board.tracks {
        narrowest
            .entry(t.net.0)
            .and_modify(|w| *w = (*w).min(t.width.0))
            .or_insert(t.width.0);
    }
    let mut deficits = Vec::new();
    for (id, width_nm) in narrowest {
        let net = NetId(id);
        let required = ipc2221_min_width(current(net), temp_rise, copper, internal);
        let actual = Nm(width_nm).length();
        if actual < required {
            deficits.push(AmpacityDeficit {
                net,
                actual,
                required,
            });
        }
    }
    deficits
}

/// Electromagnetic skin depth `δ = √(ρ / (π f μ₀))` for a non-magnetic conductor (`μ_r = 1`).
///
/// Returns `+∞` for non-positive or non-finite frequency.
#[inline]
#[must_use]
pub fn skin_depth(frequency: Frequency, resistivity: Resistivity) -> Length {
    let f = frequency.into_base();
    let rho = resistivity.into_base();
    if !(f.is_finite() && f > 0. && rho.is_finite() && rho >= 0.) {
        return Length::from_base(f64::INFINITY);
    }
    let mu0 = *VACUUM_PERMEABILITY.as_base();
    Length::from_base((rho / (PI * f * mu0)).sqrt())
}

/// Skin depth of IACS annealed copper (`ρ = 1.7241e-8 Ω·m` at 20 °C, [`ANNEALED_COPPER_RESISTIVITY`]).
#[inline]
#[must_use]
pub fn copper_skin_depth(frequency: Frequency) -> Length {
    skin_depth(frequency, ANNEALED_COPPER_RESISTIVITY)
}

/// AC/DC resistance ratio for a flat foil of thickness `t` carrying symmetric current on
/// both faces (Dowell 1966; Ramo, Whinnery & Van Duzer):
///
/// `R_ac / R_dc = Re[(1 + j) u · coth((1 + j) u)] = u · (sinh(2u) + sin(2u)) / (cosh(2u) - cos(2u))`
///
/// where `u = t / (2δ)`. Uses the fourth-order Maclaurin series `1 + (4/45) u⁴` for
/// `u < 1e-2` to avoid cancellation and the exact asymptotic limit `u` for `u > 20` to
/// prevent hyperbolic overflow.
#[must_use]
pub fn foil_ac_resistance_factor(
    thickness: Length,
    frequency: Frequency,
    resistivity: Resistivity,
) -> Dimensionless {
    let delta = skin_depth(frequency, resistivity).into_base();
    let t = thickness.into_base();
    if !(delta.is_finite() && delta > 0. && t.is_finite() && t > 0.) {
        return Dimensionless::from_base(1.);
    }
    let u = t / (2. * delta);
    let ratio = if u < 1e-2 {
        let u2 = u * u;
        1. + (4. / 45.) * u2 * u2
    } else if u > 20. {
        u
    } else {
        let two_u = 2. * u;
        (u * (two_u.sinh() + two_u.sin()) / (two_u.cosh() - two_u.cos())).max(1.)
    };
    Dimensionless::from_base(ratio)
}

/// Relative electromigration mean-time-to-failure from Black's equation:
/// `MTTF / MTTF_ref = (J_ref / J)^n · exp((E_a / k_B) · (1/T - 1/T_ref))`.
///
/// Supply activation energy with e.g. `Energy::from_unit::<ElectronVolt>(0.9)`.
/// Returns positive infinity for non-positive current densities or temperatures.
///
/// ```compile_fail,E0308
/// use aequitas::systems::si::quantities::{ElectricCurrent, CurrentDensity, ThermodynamicTemperature, Energy};
/// use electra_board_field::ampacity::black_mttf_relative;
/// let t = ThermodynamicTemperature::from_base(300.);
/// let _ = black_mttf_relative(ElectricCurrent::from_base(1.), t, CurrentDensity::from_base(1.), t, 2., Energy::from_base(1e-19));
/// ```
#[must_use]
pub fn black_mttf_relative(
    j_ref: CurrentDensity,
    t_ref: ThermodynamicTemperature,
    j: CurrentDensity,
    temp: ThermodynamicTemperature,
    n: f64,
    activation: Energy,
) -> Dimensionless {
    let tr = t_ref.into_base();
    let tk = temp.into_base();
    if !(j.into_base() > 0. && j_ref.into_base() > 0. && tk > 0. && tr > 0.) {
        return Dimensionless::from_base(f64::INFINITY);
    }
    let activation_kelvin = (activation / BOLTZMANN_CONSTANT).into_base();
    let ratio = (j_ref / j).into_base().powf(n) * (activation_kelvin * (1. / tk - 1. / tr)).exp();
    Dimensionless::from_base(ratio)
}

/// Radial annular ring width `(diameter - drill) / 2` of a plated via or through-hole pad.
#[inline]
#[must_use]
pub fn annular_ring(diameter: Length, drill: Length) -> Length {
    Length::from_base(0.5 * (diameter.into_base() - drill.into_base()))
}

/// Plated-through-hole aspect ratio `board_thickness / drill`.
///
/// Returns `+∞` for non-positive drill diameter.
#[inline]
#[must_use]
pub fn pth_aspect_ratio(board_thickness: Length, drill: Length) -> Dimensionless {
    let d = drill.into_base();
    if !(d.is_finite() && d > 0.) {
        return Dimensionless::from_base(f64::INFINITY);
    }
    Dimensionless::from_base(board_thickness.into_base() / d)
}

/// DC resistance `R = ρ · l / (w · t)` of a copper track of `length`, `width`, copper weight
/// `copper` (oz/ft²), and conductor `resistivity`.
///
/// Returns `0 Ω` for non-positive or non-finite geometry.
#[must_use]
pub fn track_resistance(
    length: Length,
    width: Length,
    copper: CopperWeight,
    resistivity: Resistivity,
) -> ElectricalImpedance {
    let l = length.into_base();
    let w = width.into_base();
    let t = copper_thickness(copper).into_base();
    let rho = resistivity.into_base();
    if !(l.is_finite()
        && l > 0.
        && w.is_finite()
        && w > 0.
        && t > 0.
        && rho.is_finite()
        && rho >= 0.)
    {
        return ElectricalImpedance::default();
    }
    ElectricalImpedance::from_base(rho * l / (w * t))
}
