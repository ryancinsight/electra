use super::{SaturationLaw, ThermodynamicTemperature};
use crate::{Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential};
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE};

/// Ideal Shockley junction at a fixed temperature. Series resistance, breakdown and dynamic charge are excluded.
pub struct JunctionDiode {
    saturation: f64,
    slope_voltage: f64,
}

/// Current from anode to cathode and local derivative dI/dV.
pub struct DiodePoint {
    /// Branch current at the supplied junction voltage.
    pub current: ElectricCurrent,
    /// Differential conductance for a small-signal or Newton stamp.
    pub conductance: ElectricConductance,
}

impl JunctionDiode {
    /// Construct from the saturation current at the reference temperature of `law`, and
    /// move it to `temperature`. Data sheets and SPICE model cards give it this way.
    pub fn at_temperature(
        saturation: ElectricCurrent,
        emission: Dimensionless,
        temperature: ThermodynamicTemperature,
        law: &SaturationLaw,
    ) -> Option<Self> {
        let growth = law.growth(temperature.into_base(), emission.into_base())?;
        let moved = ElectricCurrent::from_base(saturation.into_base() * growth.exp());
        Self::new(moved, emission, temperature)
    }
    /// Construct from positive finite saturation current, emission coefficient and kelvin.
    ///
    /// The saturation current must hold at `temperature` itself. It does not follow a
    /// change of temperature. For that, use [`JunctionDiode::at_temperature`].
    pub fn new(
        saturation: ElectricCurrent,
        emission: Dimensionless,
        temperature: ThermodynamicTemperature,
    ) -> Option<Self> {
        let saturation = saturation.into_base();
        let n = emission.into_base();
        let kelvin = temperature.into_base();
        if ![saturation, n, kelvin]
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
        {
            return None;
        }
        let thermal_per_kelvin = BOLTZMANN_CONSTANT.into_base() / ELEMENTARY_CHARGE.into_base();
        let slope_voltage = (kelvin * thermal_per_kelvin) * n;
        (slope_voltage > 0. && slope_voltage.is_finite()).then_some(Self {
            saturation,
            slope_voltage,
        })
    }
    fn transport(&self, voltage: ElectricPotential) -> Option<(f64, f64, f64)> {
        let v = voltage.into_base();
        if !v.is_finite() {
            return None;
        }
        let x = v / self.slope_voltage;
        let (exponential, delta) = if x.abs() < 0.5 {
            let delta = x.exp_m1();
            (1. + delta, delta)
        } else {
            let exponential = x.exp();
            (exponential, exponential - 1.)
        };
        let current = if exponential.is_finite() {
            self.saturation * delta
        } else {
            (self.saturation.ln() + x).exp() - self.saturation
        };
        current.is_finite().then_some((current, exponential, x))
    }

    pub(super) fn current(&self, voltage: ElectricPotential) -> Option<f64> {
        self.transport(voltage).map(|(current, _, _)| current)
    }

    /// Current of the carriers that cross the junction, and its slope.
    pub(super) fn injection(&self, voltage: f64) -> Option<(f64, f64)> {
        let x = voltage / self.slope_voltage;
        let current = self.saturation * x.exp_m1();
        let conductance = self.saturation / self.slope_voltage * x.exp();
        (current.is_finite() && conductance.is_finite()).then_some((current, conductance))
    }

    /// Voltage for a factor e of the forward current, and the saturation current.
    pub(crate) fn exponential(&self) -> [f64; 2] {
        [self.slope_voltage, self.saturation]
    }

    /// Voltage at which the ideal junction carries a positive current.
    pub(super) fn voltage_at(&self, current: f64) -> f64 {
        let ratio = current / self.saturation;
        self.slope_voltage
            * if ratio.is_finite() {
                ratio.ln_1p()
            } else {
                current.ln() - self.saturation.ln()
            }
    }

    /// Evaluate current and conductance without allocating. Returns None for
    /// nonfinite voltage or a result outside the finite f64 range.
    pub fn at(&self, voltage: ElectricPotential) -> Option<DiodePoint> {
        let (current, exponential, x) = self.transport(voltage)?;
        let scaled = self.saturation / self.slope_voltage;
        let direct = scaled * exponential;
        let conductance = if direct.is_normal() && exponential.is_normal() && scaled.is_normal() {
            direct
        } else {
            ((self.saturation.ln() - self.slope_voltage.ln()) + x).exp()
        };
        conductance.is_finite().then_some(DiodePoint {
            current: ElectricCurrent::from_base(current),
            conductance: ElectricConductance::from_base(conductance),
        })
    }
}
