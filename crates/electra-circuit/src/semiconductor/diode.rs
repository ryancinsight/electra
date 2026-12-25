use super::{SaturationLaw, ThermodynamicTemperature};
use crate::{Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential};
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE};

/// Ideal Shockley junction at a fixed temperature. Series resistance and dynamic charge are excluded.
/// [`JunctionDiode::with_breakdown`] adds the reverse breakdown.
#[derive(Clone, Debug, PartialEq)]
pub struct JunctionDiode {
    saturation: f64,
    slope_voltage: f64,
    thermal: f64,
    breakdown: Option<Breakdown>,
}

/// Reverse current `exp((-v - origin) / slope) - rest` in ampere. It is zero at zero volts.
#[derive(Clone, Debug, PartialEq)]
struct Breakdown {
    origin: f64,
    slope: f64,
    rest: f64,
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
    /// Returns `None` for invalid input, and when the moved current leaves the range of
    /// `f64`, as for silicon below about 20 K.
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
        let thermal = kelvin * thermal_per_kelvin;
        let slope_voltage = thermal * n;
        (slope_voltage > 0. && slope_voltage.is_finite()).then_some(Self {
            saturation,
            slope_voltage,
            thermal,
            breakdown: None,
        })
    }
    /// Add a reverse breakdown, as in a Zener or avalanche diode.
    ///
    /// The added reverse current is zero at zero volts, reaches `current` at the reverse
    /// `voltage`, and grows by a factor
    /// e for each `emission` times the thermal voltage. SPICE calls these BV, IBV and NBV.
    /// All three must be positive, finite and hold at the temperature of the junction.
    /// `current` should be far above the saturation current.
    #[must_use]
    pub fn with_breakdown(
        mut self,
        voltage: ElectricPotential,
        current: ElectricCurrent,
        emission: Dimensionless,
    ) -> Option<Self> {
        let (voltage, current) = (voltage.into_base(), current.into_base());
        let slope = self.thermal * emission.into_base();
        // `current = rest * (exp(voltage / slope) - 1)`.
        let origin = voltage - slope * current.ln() + slope * (-(-voltage / slope).exp()).ln_1p();
        let valid = |v: f64| v.is_finite() && v > 0.;
        if !(valid(voltage) && valid(current) && valid(slope) && origin.is_finite()) {
            return None;
        }
        let rest = (-origin / slope).exp();
        self.breakdown = Some(Breakdown {
            origin,
            slope,
            rest,
        });
        Some(self)
    }
    /// Reverse current of the breakdown and its slope.
    fn reverse(&self, voltage: f64) -> (f64, f64) {
        self.breakdown.as_ref().map_or((0., 0.), |b| {
            let exponential = ((-voltage - b.origin) / b.slope).exp();
            let x = -voltage / b.slope;
            let current = if x.abs() < 0.5 {
                b.rest * x.exp_m1()
            } else {
                exponential - b.rest
            };
            (current, exponential / b.slope)
        })
    }
    /// Saturation current.
    pub(crate) fn saturation(&self) -> ElectricCurrent {
        ElectricCurrent::from_base(self.saturation)
    }
    /// Thermal voltage at the temperature of the junction.
    pub(crate) fn thermal_voltage(&self) -> ElectricPotential {
        ElectricPotential::from_base(self.thermal)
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
        let current = current - self.reverse(v).0;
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

    /// Reverse breakdown as an exponential of the same scale as the forward current: its
    /// slope and scale, and the voltage that shifts `-v` to its argument.
    pub(crate) fn avalanche(&self) -> Option<([f64; 2], f64)> {
        self.breakdown.as_ref().map(|b| {
            let shift = b.origin + b.slope * self.saturation.ln();
            ([b.slope, self.saturation], shift)
        })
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
        let conductance = conductance + self.reverse(voltage.into_base()).1;
        conductance.is_finite().then_some(DiodePoint {
            current: ElectricCurrent::from_base(current),
            conductance: ElectricConductance::from_base(conductance),
        })
    }
}
