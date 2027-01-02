//! Diode with series resistance and stored charge.
use super::{ChargePoint, Depletion, DiodePoint, JunctionDiode, not_negative, root};
use crate::transient::Time;
use crate::{ElectricConductance, ElectricCurrent, ElectricPotential, ElectricalImpedance};

/// Junction with the series resistance and the stored charge of a real diode.
///
/// The charge is that of the depletion layer plus the transit time times the forward current
/// of the junction, which is the charge-control model of SPICE. High injection, conductivity
/// modulation of the series resistance and the tail of a recovery are excluded.
/// All parts must hold at the same temperature. A breakdown of the junction acts behind the
/// series resistance and stores no charge.
///
/// ```
/// use electra_circuit::semiconductor::{DiodeModel, JunctionDiode, ThermodynamicTemperature};
/// use electra_circuit::{Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance};
///
/// let junction = JunctionDiode::new(
///     ElectricCurrent::from_base(1e-9),
///     Dimensionless::from_base(1.8),
///     ThermodynamicTemperature::from_base(300.15),
/// ).unwrap();
/// let diode = DiodeModel::new(junction)
///     .with_series(ElectricalImpedance::from_base(0.05))
///     .unwrap();
/// // At 1.2 V the resistance takes a part of the voltage.
/// let v = ElectricPotential::from_base(1.2);
/// let point = diode.at(v).unwrap();
/// let across = diode.junction_voltage(v).unwrap();
/// let lost = (v - across).into_base();
/// assert!((lost - 0.05 * point.current.into_base()).abs() < 1e-12);
/// assert!(point.current.into_base() > 1.);
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct DiodeModel {
    junction: JunctionDiode,
    series: f64,
    depletion: Option<Depletion>,
    transit: f64,
}

impl DiodeModel {
    /// Junction without resistance and charge.
    #[must_use]
    pub fn new(junction: JunctionDiode) -> Self {
        Self {
            junction,
            series: 0.,
            depletion: None,
            transit: 0.,
        }
    }
    /// Set the resistance in series with the junction. SPICE calls it RS.
    pub fn with_series(mut self, resistance: ElectricalImpedance) -> Option<Self> {
        self.series = resistance.into_base();
        not_negative(self.series).then_some(self)
    }
    /// Set the charge of the depletion layer.
    #[must_use]
    pub fn with_depletion(mut self, layer: Depletion) -> Self {
        self.depletion = Some(layer);
        self
    }
    /// Set the transit time, the stored charge over the forward current. SPICE calls it TT.
    pub fn with_transit(mut self, time: Time) -> Option<Self> {
        self.transit = time.into_base();
        not_negative(self.transit).then_some(self)
    }
    /// Resistance in series with the junction.
    #[must_use]
    pub fn series(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(self.series)
    }

    /// Part of the terminal voltage across the junction itself.
    pub fn junction_voltage(&self, terminal: ElectricPotential) -> Option<ElectricPotential> {
        self.across(terminal.into_base())
            .map(ElectricPotential::from_base)
    }

    /// Current and conductance at the terminals.
    pub fn at(&self, voltage: ElectricPotential) -> Option<DiodePoint> {
        let [current, conductance] = self.evaluate(voltage.into_base())?;
        Some(DiodePoint {
            current: ElectricCurrent::from_base(current),
            conductance: ElectricConductance::from_base(conductance),
        })
    }

    /// Whether the junction stores charge at any voltage.
    pub(crate) fn stores(&self) -> bool {
        self.transit != 0. || self.depletion.is_some_and(|layer| layer.stores())
    }

    /// The junction and its charge without the series resistance.
    pub(crate) fn junction(&self) -> Self {
        Self {
            series: 0.,
            ..self.clone()
        }
    }

    pub(crate) fn exponential(&self) -> [f64; 2] {
        self.junction.exponential()
    }

    pub(crate) fn avalanche(&self) -> Option<([f64; 2], f64)> {
        self.junction.avalanche()
    }

    /// Current and conductance of the junction alone.
    fn inner(&self, junction: f64) -> Option<[f64; 2]> {
        let point = self.junction.at(ElectricPotential::from_base(junction))?;
        Some([point.current.into_base(), point.conductance.into_base()])
    }

    /// Terminal voltage for a junction voltage.
    pub(crate) fn terminal(&self, junction: f64) -> Option<f64> {
        let [current, _] = self.inner(junction)?;
        Some(junction + self.series * current)
    }

    /// Junction voltage for a terminal voltage.
    pub(crate) fn across(&self, v: f64) -> Option<f64> {
        self.solve_junction(v, |x| self.inner(x))
    }

    #[inline]
    fn solve_junction(
        &self,
        v: f64,
        mut point: impl FnMut(f64) -> Option<[f64; 2]>,
    ) -> Option<f64> {
        if !v.is_finite() {
            return None;
        }
        if self.series == 0. || v == 0. {
            return Some(v);
        }
        // The junction takes the sign of the terminal voltage and at most its size. A forward
        // current is at most v / R, which bounds the junction voltage much closer.
        let (bounds, start) = if v > 0. {
            let top = self.junction.voltage_at(v / self.series).min(v);
            // The current that this bound leaves gives a start close to the solution.
            let start = self.junction.voltage_at((v - top) / self.series);
            ([0., top], start.min(top))
        } else {
            ([v, 0.], v)
        };
        Some(root::rising(bounds, start, |x| match point(x) {
            Some([current, conductance]) => (
                (x - v) + self.series * current,
                1. + self.series * conductance,
            ),
            None => (f64::INFINITY.copysign(x), f64::INFINITY),
        }))
    }

    /// Current and conductance at a terminal voltage.
    pub(crate) fn evaluate(&self, v: f64) -> Option<[f64; 2]> {
        // Opening a storage diode moves its series resistor into the network.
        // The terminal voltage is then the junction voltage and dV/dVj is one.
        if self.series == 0. {
            return self.inner(v);
        }
        // The last Newton evaluation often already has both quantities at
        // the accepted voltage. A rounded or clamped step may return a
        // different voltage, even by one ULP. Re-evaluate in that case.
        let mut last = None;
        let voltage = self.solve_junction(v, |x| {
            let point = self.inner(x);
            last = point.map(|p| (x.to_bits(), p));
            point
        })?;
        let [current, conductance] = match last {
            Some((bits, pair)) if bits == voltage.to_bits() => pair,
            _ => self.inner(voltage)?,
        };
        Some([current, conductance / self.series.mul_add(conductance, 1.)])
    }

    /// Stored charge and capacitance at a voltage across the junction, without the
    /// series resistance. Use [`DiodeModel::junction_voltage`] to find that voltage.
    pub fn charge(&self, junction: ElectricPotential) -> Option<ChargePoint> {
        let v = junction.into_base();
        let (mut charge, mut capacitance) =
            self.depletion.map_or((0., 0.), |layer| layer.evaluate(v));
        if self.transit != 0. {
            let (current, conductance) = self.junction.injection(v)?;
            charge += self.transit * current;
            capacitance += self.transit * conductance;
        }
        ChargePoint::from_base((charge, capacitance))
    }
}

#[test]
fn series_diode_agrees_bitwise_with_a_fresh_evaluation_at_the_root() {
    use super::ThermodynamicTemperature;
    use crate::Dimensionless;
    let junction = JunctionDiode::new(
        ElectricCurrent::from_base(1e-9),
        Dimensionless::from_base(1.5),
        ThermodynamicTemperature::from_base(300.15),
    )
    .unwrap();
    for rs in [0., 1e-9, 0.5, 1e4] {
        let diode = DiodeModel::new(junction.clone())
            .with_series(ElectricalImpedance::from_base(rs))
            .unwrap();
        for v in (-1000..=2000).map(|i| i as f64 * 1e-3).chain([
            -0.,
            0.,
            1e-300,
            50.,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ]) {
            let expected = diode
                .across(v)
                .and_then(|x| diode.inner(x))
                .map(|[i, g]| [i, g / rs.mul_add(g, 1.)].map(f64::to_bits));
            assert_eq!(
                diode.evaluate(v).map(|p| p.map(f64::to_bits)),
                expected,
                "{rs} {v}"
            );
        }
    }
}
