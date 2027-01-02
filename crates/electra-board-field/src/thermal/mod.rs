//! Steady-state 2-D heat conduction, Joule track heating, IR drop, thermal via conductance,
//! and lumped transient / junction-temperature models.

pub mod boundary;
pub mod electrothermal;
pub mod ir_drop;
pub mod ir_drop_plane;
pub mod joule_source;
pub mod multilayer;
pub mod transient;
pub mod via_conductance;

use aequitas::systems::si::quantities::{Area, Power, TemperatureDifference};
use electra_board::geom::{GridSpec, Point};

/// Thermal conductance in W/K (`Power / TemperatureDifference`).
pub type ThermalConductance = <Power as std::ops::Div<TemperatureDifference>>::Output;

/// Convective heat transfer coefficient in W/(m²·K) (`Power / (Area * TemperatureDifference)`).
pub type HeatTransferCoefficient =
    <Power as std::ops::Div<<Area as std::ops::Mul<TemperatureDifference>>::Output>>::Output;

/// A solved temperature-rise field above ambient over the routing grid's in-plane columns.
#[derive(Debug, Clone, PartialEq)]
pub struct ThermalField {
    /// The grid the field is sampled on.
    pub spec: GridSpec,
    /// Temperature rise per in-plane column `(ix, iy)`.
    pub temp_rise: Vec<TemperatureDifference>,
}

impl ThermalField {
    /// Peak temperature rise anywhere on the board.
    #[must_use]
    pub fn peak(&self) -> TemperatureDifference {
        let max_k = self
            .temp_rise
            .iter()
            .map(|t| t.into_base())
            .fold(0.0_f64, f64::max);
        TemperatureDifference::from_base(max_k)
    }

    /// Columns whose temperature rise meets or exceeds `frac` of the peak — the thermal hotspots.
    #[must_use]
    pub fn hotspots(&self, frac: f64) -> Vec<Point> {
        let thresh = self.peak().into_base() * frac;
        let mut pts = Vec::new();
        if !(thresh.is_finite() && thresh > 0.0) {
            return pts;
        }
        for iy in 0..self.spec.ny {
            for ix in 0..self.spec.nx {
                let idx = iy * self.spec.nx + ix;
                if self
                    .temp_rise
                    .get(idx)
                    .is_some_and(|t| t.into_base() >= thresh)
                {
                    pts.push(self.spec.point_of(ix, iy));
                }
            }
        }
        pts
    }
}

/// Compute thermal diffusivity `α = k / (ρ c_p)` via Proteus's validated
/// [`proteus::ThermophysicalProperties`].
#[must_use]
pub fn board_thermal_diffusivity(
    props: &proteus::ThermophysicalProperties<f64>,
) -> aequitas::systems::si::quantities::ThermalDiffusivity {
    props.thermal_diffusivity()
}

pub use electrothermal::{
    power_source, solve_board, solve_board_with_material, solve_electrothermal, solve_poisson,
    solve_poisson_with_material,
};
pub use ir_drop::{IrDrop, ir_drop};
pub use joule_source::joule_source;
pub use transient::{
    junction_temperature, temperature_derated_resistance, thermal_time_constant, transient_rise,
};
pub use via_conductance::{thermal_via_conductance, thermal_via_conductance_with_material};
