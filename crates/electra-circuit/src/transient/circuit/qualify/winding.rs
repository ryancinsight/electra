//! What a current read by a winding on the coil itself is worth.
use super::super::CircuitError;
use crate::{
    ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{ModeError, Time},
};

/// A winding on a coil with an integrator that leaks.
///
/// The winding gives the change of the flux, and the integrator turns it into a voltage in
/// proportion to the current. The reading can have any reference, whatever the coil does. It
/// has no constant part: in a periodic state it is the current less its mean, and the leak makes
/// it sag between the changes. It suits coils whose mean current is known, for example zero in
/// a resonant transition between two capacitors.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WindingSense {
    /// Voltage at the output of the integrator for each ampere in the coil.
    pub gain: ElectricalImpedance,
    /// Largest relative error of the known gain: coil, turns, integrator and temperature.
    pub spread: f64,
    /// Time in which the integrator loses its charge down to 1/e.
    pub leak: Time,
    /// Largest offset of the comparator or amplifier behind it.
    pub offset: ElectricPotential,
}

impl WindingSense {
    /// Requires finite `gain > 0`, `leak > 0`, `offset >= 0` and `0 <= spread < 1`.
    pub fn validate(&self) -> Result<(), CircuitError> {
        let positive = |x: f64| x.is_finite() && x > 0.;
        let offset = self.offset.into_base();
        let ok = positive(self.gain.into_base())
            && positive(self.leak.into_base())
            && offset.is_finite()
            && offset >= 0.
            && (0. ..1.).contains(&self.spread);
        if ok { Ok(()) } else { Err(invalid()) }
    }

    /// Reading in the periodic state, without offset and with the exact gain, at the same instants.
    ///
    /// `wave` is one period of the current, straight between its points, with rising times. The last
    /// point is the first one of the next period and has the same current, within a millionth of
    /// the largest one. The answer is exact for this course.
    ///
    /// ```
    /// use electra_circuit::{ElectricCurrent, ElectricPotential, ElectricalImpedance};
    /// use electra_circuit::transient::Time;
    /// use electra_circuit::transient::circuit::qualify::WindingSense;
    /// let sense = WindingSense {
    ///     gain: ElectricalImpedance::from_base(1.), spread: 0.,
    ///     leak: Time::from_base(1.), offset: ElectricPotential::from_base(0.),
    /// };
    /// // A triangle from 1 A to 3 A: the mean of 2 A is not seen.
    /// let wave = [(0., 1.), (1e-6, 3.), (2e-6, 1.)]
    ///     .map(|(t, i)| (Time::from_base(t), ElectricCurrent::from_base(i)));
    /// let seen = sense.reading(&wave).unwrap();
    /// assert!((seen[0].into_base() + 1.).abs() < 1e-5 && (seen[1].into_base() - 1.).abs() < 1e-5);
    /// ```
    pub fn reading(
        &self,
        wave: &[(Time, ElectricCurrent)],
    ) -> Result<Vec<ElectricCurrent>, CircuitError> {
        self.validate()?;
        let points: Vec<[f64; 2]> = wave
            .iter()
            .map(|(t, i)| [t.into_base(), i.into_base()])
            .collect();
        let finite = points.iter().flatten().all(|x| x.is_finite());
        let rising = points.windows(2).all(|p| p[1][0] > p[0][0]);
        let largest = points.iter().fold(0_f64, |a, p| a.max(p[1].abs()));
        let (Some(first), Some(last)) = (points.first(), points.last()) else {
            return Err(invalid());
        };
        let closed = (last[1] - first[1]).abs() <= 1e-6 * largest;
        if points.len() < 3 || !finite || !rising || !closed {
            return Err(invalid());
        }
        let leak = self.leak.into_base();
        // Along a straight piece the integrator tends to slope times leak.
        let step = |y: f64, p: &[[f64; 2]]| {
            let h = p[1][0] - p[0][0];
            let lost = -(-h / leak).exp_m1();
            y + lost * ((p[1][1] - p[0][1]) / h).mul_add(leak, -y)
        };
        // The course from zero, and the start that comes back after a period.
        let end = points.windows(2).fold(0., step);
        let lost = -(-(last[0] - first[0]) / leak).exp_m1();
        let mut y = end / lost;
        let mut seen = Vec::with_capacity(points.len());
        seen.push(ElectricCurrent::from_base(y));
        for p in points.windows(2) {
            y = step(y, p);
            seen.push(ElectricCurrent::from_base(y));
        }
        if seen.iter().all(|x| x.into_base().is_finite()) {
            Ok(seen)
        } else {
            Err(invalid())
        }
    }

    /// Largest error of the reading over the period: the mean and the sag, the spread of the gain
    /// and the offset, all in one direction.
    pub fn largest_error(
        &self,
        wave: &[(Time, ElectricCurrent)],
    ) -> Result<ElectricCurrent, CircuitError> {
        let offset = self.offset.into_base() / self.gain.into_base();
        let seen = self.reading(wave)?;
        let worst = seen
            .iter()
            .zip(wave)
            .map(|(y, (_, i))| {
                let y = y.into_base();
                self.spread
                    .mul_add(y.abs(), (y - i.into_base()).abs() + offset)
            })
            .fold(0., f64::max);
        if worst.is_finite() {
            Ok(ElectricCurrent::from_base(worst))
        } else {
            Err(invalid())
        }
    }
}

const fn invalid() -> CircuitError {
    CircuitError::Mode(ModeError::Interval)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sense(leak: f64) -> WindingSense {
        WindingSense {
            gain: ElectricalImpedance::from_base(0.5),
            spread: 0.01,
            leak: Time::from_base(leak),
            offset: ElectricPotential::from_base(5e-3),
        }
    }
    fn wave(points: &[(f64, f64)]) -> Vec<(Time, ElectricCurrent)> {
        let quantity = |&(t, i): &(f64, f64)| (Time::from_base(t), ElectricCurrent::from_base(i));
        points.iter().map(quantity).collect()
    }

    /// A sine wave through a high pass of the first order has a known size and lead.
    #[test]
    fn a_sine_wave_is_that_of_a_high_pass() {
        let (n, period, leak) = (20_000, 1e-6, 0.4e-6);
        let turn = std::f64::consts::TAU;
        let at = |k: usize| k as f64 / f64::from(n);
        let points: Vec<_> = (0..=n as usize)
            .map(|k| (at(k) * period, (turn * at(k)).sin()))
            .collect();
        let seen = sense(leak).reading(&wave(&points)).unwrap();
        let x = turn * leak / period;
        let (size, lead) = (x / x.hypot(1.), (1. / x).atan());
        for (k, y) in seen.iter().enumerate() {
            let exact = size * (turn * at(k) + lead).sin();
            assert!((y.into_base() - exact).abs() < 1e-6, "{k}");
        }
    }

    #[test]
    fn the_mean_is_lost_and_the_error_adds_up() {
        let points = wave(&[(0., 0.5), (1e-6, 1.5), (2e-6, 0.5)]);
        let error = sense(10.).largest_error(&points).unwrap().into_base();
        // Mean of 1 A, 1 % of the reading of 0.5 A, 5 mV over 0.5 ohms.
        assert!((error - 1.015).abs() < 1e-5, "{error}");
    }

    #[test]
    fn what_is_no_period_is_refused() {
        let s = sense(1e-6);
        for points in [
            vec![],
            vec![(0., 0.), (1e-6, 0.)],
            vec![(0., 0.), (1e-6, 1.), (2e-6, 0.5)],
            vec![(0., 0.), (1e-6, 1.), (1e-6, 0.)],
            vec![(0., 0.), (1e-6, f64::NAN), (2e-6, 0.)],
        ] {
            assert!(s.reading(&wave(&points)).is_err(), "{points:?}");
        }
        let fine = wave(&[(0., 0.), (1e-6, 1.), (2e-6, 0.)]);
        for bad in [
            WindingSense {
                leak: Time::from_base(0.),
                ..s
            },
            WindingSense { spread: 1., ..s },
            WindingSense {
                gain: ElectricalImpedance::from_base(-1.),
                ..s
            },
            WindingSense {
                offset: ElectricPotential::from_base(f64::INFINITY),
                ..s
            },
        ] {
            assert!(bad.largest_error(&fine).is_err(), "{bad:?}");
        }
    }
}
