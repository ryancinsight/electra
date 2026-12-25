//! Charge of a depletion layer.
use super::{ThermodynamicTemperature, temperature::silicon_gap, thermal_voltage};
use crate::transient::Capacitance;
use crate::{Dimensionless, ElectricPotential};
use aequitas::systems::si::quantities::ElectricCharge;

/// Stored charge and its derivative by the voltage.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ChargePoint {
    /// Charge on the positive terminal, zero at zero voltage.
    pub charge: ElectricCharge,
    /// Differential capacitance dQ/dV.
    pub capacitance: Capacitance,
}

impl ChargePoint {
    pub(super) fn from_base((charge, capacitance): (f64, f64)) -> Option<Self> {
        (charge.is_finite() && capacitance.is_finite()).then_some(Self {
            charge: ElectricCharge::from_base(charge),
            capacitance: Capacitance::from_base(capacitance),
        })
    }
}

/// Data of a depletion layer at the temperature where they were measured.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DepletionSpec {
    /// Capacitance without bias. SPICE calls it CJO, CJE or CJC.
    pub zero_bias: Capacitance,
    /// Built-in potential. SPICE calls it VJ, VJE or VJC.
    pub built_in: ElectricPotential,
    /// Grading exponent, from 1/3 for a graded to 1/2 for an abrupt junction. SPICE: M.
    pub grading: Dimensionless,
    /// Part of the built-in potential above which the capacitance follows its tangent. SPICE: FC.
    pub forward: Dimensionless,
}

impl Default for DepletionSpec {
    /// No capacitance, 1 V, 0.5 and 0.5, as in SPICE.
    fn default() -> Self {
        Self {
            zero_bias: Capacitance::from_base(0.),
            built_in: ElectricPotential::from_base(1.),
            grading: Dimensionless::from_base(0.5),
            forward: Dimensionless::from_base(0.5),
        }
    }
}

/// Temperature in kelvin to which SPICE refers its capacitance law, 27 °C.
const ROOM: f64 = 300.15;

/// Depletion charge of a junction at one temperature:
/// `C(v) = C₀ / (1 − v/V_j)^m` below `FC · V_j`, and its tangent above, as in SPICE.
///
/// The charge is the integral of the capacitance, so a circuit that stores it conserves
/// charge at any step size.
///
/// ```
/// use electra_circuit::semiconductor::{Depletion, DepletionSpec};
/// use electra_circuit::{ElectricPotential, transient::Capacitance};
///
/// let layer = Depletion::new(&DepletionSpec {
///     zero_bias: Capacitance::from_base(100e-12),
///     built_in: ElectricPotential::from_base(0.8),
///     ..Default::default()
/// }).unwrap();
/// // An abrupt junction at 2.4 V reverse has half of its capacitance left.
/// let point = layer.at(ElectricPotential::from_base(-2.4)).unwrap();
/// assert!((point.capacitance.into_base() - 50e-12).abs() < 1e-24);
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Depletion {
    zero_bias: f64,
    built_in: f64,
    grading: f64,
    /// Bend where the tangent starts, over the built-in potential.
    forward: f64,
}

impl Depletion {
    /// Layer at the temperature of its data. The capacitance must not be negative, the
    /// built-in potential must be positive, the grading above 0 and at most 1, and the
    /// forward coefficient at least 0 and below 1.
    pub fn new(spec: &DepletionSpec) -> Option<Self> {
        let layer = Self {
            zero_bias: spec.zero_bias.into_base(),
            built_in: spec.built_in.into_base(),
            grading: spec.grading.into_base(),
            forward: spec.forward.into_base(),
        };
        (layer.zero_bias >= 0.
            && layer.zero_bias.is_finite()
            && layer.built_in > 0.
            && layer.built_in.is_finite()
            && layer.grading > 0.
            && layer.grading <= 1.
            && (0. ..1.).contains(&layer.forward))
        .then_some(layer)
    }

    /// Move the data from `reference` to `temperature` with the law of SPICE for silicon.
    ///
    /// The built-in potential V_j follows the gap `1.16 V − 0.702 mV/K · T² / (T + 1108 K)` and
    /// the intrinsic density. The capacitance goes from the reference to 27 °C and from there
    /// to T, each time with `1 + m (4·10⁻⁴/K · (T − 300.15 K) + 1 − V_j(T)/V_j(300.15 K))`.
    /// Returns `None` where the built-in potential is gone, above 500 °C for 0.8 V.
    pub fn at_temperature(
        spec: &DepletionSpec,
        temperature: ThermodynamicTemperature,
        reference: ThermodynamicTemperature,
    ) -> Option<Self> {
        let nominal = Self::new(spec)?;
        let (t, t0) = (temperature.into_base(), reference.into_base());
        if !(t > 0. && t.is_finite() && t0 > 0. && t0.is_finite()) {
            return None;
        }
        let built_in = |t: f64| {
            let rise = (t - t0) / t0;
            nominal.built_in
                + (nominal.built_in - silicon_gap(t0)) * rise
                + (silicon_gap(t) - silicon_gap(t0))
                - 3. * thermal_voltage(t) * rise.ln_1p()
        };
        let room = built_in(ROOM);
        // Capacitance over that at 27 °C.
        let growth = |t: f64, built_in: f64| {
            1. + nominal.grading * (4e-4 * (t - ROOM) - (built_in - room) / room)
        };
        let moved = built_in(t);
        let [from, to] = [growth(t0, nominal.built_in), growth(t, moved)];
        (moved > 0. && room > 0. && from > 0. && to > 0.).then_some(Self {
            zero_bias: nominal.zero_bias * (to / from),
            built_in: moved,
            ..nominal
        })
    }

    pub(super) fn stores(&self) -> bool {
        self.zero_bias != 0.
    }

    /// Charge and capacitance at a forward voltage.
    pub(super) fn evaluate(&self, voltage: f64) -> (f64, f64) {
        if self.zero_bias == 0. {
            return (0., 0.);
        }
        let m = self.grading;
        let u = voltage / self.built_in;
        // Both integrals vanish at zero, so neither may lose digits there.
        let below = |u: f64| {
            if m == 0.5 {
                // Twice the quotient is the integral, also without a difference near zero.
                let root = (1. - u).sqrt();
                return (2. * u / (1. + root), root.recip());
            }
            let log = (-u).ln_1p();
            let charge = if m == 1. {
                -log
            } else {
                -((1. - m) * log).exp_m1() / (1. - m)
            };
            (charge, (-m * log).exp())
        };
        let (charge, slope) = if u <= self.forward {
            below(u)
        } else {
            let (charge, slope) = below(self.forward);
            let past = u - self.forward;
            let bend = m * past / (1. - self.forward);
            (
                charge + slope * past * (1. + 0.5 * bend),
                slope * (1. + bend),
            )
        };
        (
            self.zero_bias * self.built_in * charge,
            self.zero_bias * slope,
        )
    }

    /// Charge and capacitance at the voltage from the p side to the n side.
    pub fn at(&self, voltage: ElectricPotential) -> Option<ChargePoint> {
        ChargePoint::from_base(self.evaluate(voltage.into_base()))
    }
}
