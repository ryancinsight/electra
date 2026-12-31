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
        let (points, lost) = self.lost(wave)?;
        let seen = points.iter().zip(lost);
        Ok(seen
            .map(|(p, m)| ElectricCurrent::from_base(p[1] - m))
            .collect())
    }

    /// The points of the wave, and the part of the current that the reading lacks at each of them:
    /// the current behind a low pass with the time of the leak.
    ///
    /// All weights are positive, so a slow leak does not magnify the rounding or a period that
    /// closes with a small error.
    fn lost(&self, wave: &[(Time, ElectricCurrent)]) -> Result<Lost, CircuitError> {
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
        let step = |m: f64, p: &[[f64; 2]]| {
            let x = (p[1][0] - p[0][0]) / leak;
            let gone = -(-x).exp_m1();
            let late = late_weight(x, gone);
            (-x).exp() * m + (gone - late) * p[0][1] + late * p[1][1]
        };
        // The course from zero, and the start that comes back after a period.
        let end = points.windows(2).fold(0., step);
        let mut m = end / -(-(last[0] - first[0]) / leak).exp_m1();
        let mut lost = Vec::with_capacity(points.len());
        lost.push(m);
        for p in points.windows(2) {
            m = step(m, p);
            lost.push(m);
        }
        if lost.iter().all(|x| x.is_finite()) {
            Ok((points, lost))
        } else {
            Err(invalid())
        }
    }

    /// Bound of the error of the reading at any instant of the period: the largest part that the
    /// leak takes, the spread of the gain at the largest reading, and the offset, all in one
    /// direction.
    pub fn largest_error(
        &self,
        wave: &[(Time, ElectricCurrent)],
    ) -> Result<ElectricCurrent, CircuitError> {
        let (points, lost) = self.lost(wave)?;
        let leak = self.leak.into_base();
        let ends = lost.iter().fold(0_f64, |a, m| a.max(m.abs()));
        // Within a piece the lost part is largest where it meets the current.
        let inside = points.windows(2).zip(lost.windows(2)).map(|(p, m)| {
            let (from, to) = (p[0][1] - m[0], p[1][1] - m[1]);
            let crosses = (from > 0. && to < 0.) || (from < 0. && to > 0.);
            if !crosses {
                return 0.;
            }
            let di = p[1][1] - p[0][1];
            let dt = p[1][0] - p[0][0];
            if !(di.is_finite() && dt.is_finite()) {
                return f64::NAN;
            }
            if di == 0. {
                return p[0][1].abs();
            }
            let x = dt / leak;
            let u = (-from / di) * x;
            if u.is_nan() {
                return f64::NAN;
            }
            if u <= 0. {
                return 0.;
            }
            // m(t*) = m0 + rate * (ln(1 + u) - u) = m0 + from * (1 - ln(1 + u) / u),
            // where rate = di / x and u = -from / rate.
            let delta = if u < 0.1 {
                // 1 - ln(1 + u) / u = u * (1/2 - u/3 + u^2/4 - ...)
                let series = (2..=18)
                    .rev()
                    .fold(0.0_f64, |acc, k| 1.0 / f64::from(k) - u * acc);
                u * series
            } else if u.is_infinite() {
                1.0
            } else {
                1.0 - u.ln_1p() / u
            };
            from.mul_add(delta, m[0]).abs()
        });
        let most = inside.fold(ends, |a, b| {
            if a.is_nan() || b.is_nan() {
                f64::NAN
            } else {
                a.max(b)
            }
        });
        let seen = points.iter().zip(&lost);
        let largest = seen.fold(0_f64, |a, (p, m)| a.max((p[1] - m).abs()));
        let offset = self.offset.into_base() / self.gain.into_base();
        let bound = self.spread.mul_add(largest, most + offset);
        if bound.is_finite() {
            Ok(ElectricCurrent::from_base(bound))
        } else {
            Err(invalid())
        }
    }
}

/// Points of a wave as time and current, and the lost part at each of them.
type Lost = (Vec<[f64; 2]>, Vec<f64>);

/// Weight of the end of a straight piece of the length `x`, in times of the leak:
/// `1 - (1 - exp(-x)) / x`, with `gone = 1 - exp(-x)`.
fn late_weight(x: f64, gone: f64) -> f64 {
    if x > 0.1 {
        return 1. - gone / x;
    }
    // x/2! - x^2/3! + x^3/4! - ..., from the last term.
    (2..=10)
        .rev()
        .fold(0., |rest, k| x / f64::from(k) * (1. - rest))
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

    /// A slow leak magnifies neither rounding nor a small gap between two periods.
    #[test]
    fn a_slow_leak_leaves_the_current_less_its_mean() {
        for gap in [0., 3e-6] {
            let points = [(0., 1.), (0.7e-6, 3.1), (2e-6, 1. + gap)];
            for leak in [1., 1e4, 1e10] {
                let seen = sense(leak).reading(&wave(&points)).unwrap();
                assert!((seen[0].into_base() + 1.05).abs() < 1e-5, "{gap} {leak}");
            }
        }
    }

    /// The error is largest inside a piece, where the reading crosses zero.
    #[test]
    fn the_largest_error_lies_between_the_points() {
        let points = [(0., -1.), (1e-6, 1.), (2e-6, -1.)];
        for leak in [0.05e-6, 1e-6, 2e-6] {
            let s = WindingSense {
                spread: 0.,
                offset: ElectricPotential::from_base(0.),
                ..sense(leak)
            };
            let bound = s.largest_error(&wave(&points)).unwrap().into_base();
            let fine: Vec<_> = (0..=4000)
                .map(|k| f64::from(k) / 4000.)
                .map(|x| (2e-6 * x, 1. - 4. * (x - 0.5).abs()))
                .collect();
            let seen = s.reading(&wave(&fine)).unwrap();
            let errors = seen.iter().zip(&fine);
            let worst = errors.fold(0_f64, |a, (y, (_, i))| a.max((y.into_base() - i).abs()));
            assert!((bound - worst).abs() < 1e-4, "{leak} {bound} {worst}");
        }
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

    #[test]
    fn round14_largest_error_overflow_underflow_and_slow_leak_cancellation() {
        // R14-7a: Slope overflow (`di / dt` overflows f64 when `dt = 1e-310`, `di = 2.0`),
        // with `leak = 1e-305` so `x = dt / leak = 1e-5` is completely normal.
        let s_tiny_t = WindingSense {
            spread: 0.,
            offset: ElectricPotential::from_base(0.),
            ..sense(1e-305)
        };
        let w_tiny_t = wave(&[(0., -1.), (1e-310, 1.), (2e-310, -1.)]);
        let err_tiny_t = s_tiny_t.largest_error(&w_tiny_t).unwrap().into_base();
        // Exact analytical peak at t = T/4 for small x = 1e-5 is ~x/4 = 2.5e-6 A.
        assert!(
            (err_tiny_t - 2.5e-6).abs() < 1e-8,
            "R14-7a: slope overflow corrupted largest_error: got {err_tiny_t:.6e}, expected ~2.5e-6"
        );

        // R14-7b: `from * to >= 0.` underflow to `-0.0 >= 0.0` at `|i| = 1e-165 A`.
        let s_small_i = WindingSense {
            spread: 0.,
            offset: ElectricPotential::from_base(0.),
            ..sense(1e-6)
        };
        let scale = 1e-165;
        let w_unit = wave(&[(0., -1.), (1e-6, 1.), (2e-6, -1.)]);
        let w_small = wave(&[(0., -scale), (1e-6, scale), (2e-6, -scale)]);
        let err_unit = s_small_i.largest_error(&w_unit).unwrap().into_base();
        let err_small = s_small_i.largest_error(&w_small).unwrap().into_base();
        assert!(
            (err_small / (err_unit * scale) - 1.0).abs() < 1e-12,
            "R14-7b: underflow broke scaling: err_small={err_small:.6e}, expected={:.6e}",
            err_unit * scale
        );

        // R14-7c: Slow-leak cancellation at `leak = 1e10` (x = 1e-16).
        let s_slow = WindingSense {
            spread: 0.,
            offset: ElectricPotential::from_base(0.),
            ..sense(1e10)
        };
        let w_slow = wave(&[(0., -1.), (1e-6, 1.), (2e-6, -1.)]);
        let err_slow = s_slow.largest_error(&w_slow).unwrap().into_base();
        let exact_slow = 2e-6 / (8.0 * 1e10);
        assert!(
            (err_slow - exact_slow).abs() / exact_slow < 1e-6,
            "R14-7c: slow-leak cancellation corrupted largest_error: got {err_slow:.6e}, exact {exact_slow:.6e}"
        );

        // R14-7d: Overflowing `di` (`p[1][1] - p[0][1] = +inf`) must fail closed (`Err`) rather
        // than silently dropping `NaN` via `f64::max`.
        let w_ovf = wave(&[(0., -1e308), (1e-6, 1e308), (2e-6, -1e308)]);
        assert!(s_small_i.largest_error(&w_ovf).is_err());

        // Extreme asymmetric fast/slow leak and tiny subnormal spike must remain finite & non-negative.
        let s_fast = WindingSense {
            spread: 0.,
            offset: ElectricPotential::from_base(0.),
            ..sense(1e-306)
        };
        let w_asym = wave(&[(0., -1e-320), (1e-6, 1.0), (2e-6, -1e-320)]);
        let err_fast = s_fast.largest_error(&w_asym).unwrap().into_base();
        assert!(err_fast.is_finite() && err_fast >= 0.0, "{err_fast}");
        let s_ultra_slow = WindingSense {
            spread: 0.,
            offset: ElectricPotential::from_base(0.),
            ..sense(1e294)
        };
        let err_ultra_slow = s_ultra_slow.largest_error(&w_asym).unwrap().into_base();
        assert!(
            err_ultra_slow.is_finite() && (err_ultra_slow - 0.5).abs() < 1e-12,
            "{err_ultra_slow}"
        );
    }
}
