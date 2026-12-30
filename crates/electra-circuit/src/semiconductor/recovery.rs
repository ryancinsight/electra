//! Reverse recovery of a p-i-n diode.
use super::{not_negative, positive, root};
use crate::transient::Time;
use crate::{Dimensionless, ElectricCurrent};
use aequitas::systems::si::quantities::ElectricCharge;
use std::ops::Div;

/// Change of a current with time.
pub type CurrentSlope = <ElectricCurrent as Div<Time>>::Output;

/// Lumped-charge model of the recovery of a p-i-n diode after P. O. Lauritzen and C. L. Ma,
/// "A simple diode model with reverse recovery", IEEE Trans. Power Electron. 6 (2), 1991.
///
/// The carriers in the base decay with the `lifetime` and reach the junctions with the
/// `diffusion` time. While the current falls at the rate that the outer circuit sets, the
/// diode still conducts. At the peak of the reverse current the junction is empty, and the
/// rest decays as an exponential. The transit time of the SPICE diode is the limit of no
/// diffusion time, in which the current stops at once.
///
/// The model excludes the forward recovery and the charge of the depletion layer, and
/// takes the diode voltage as zero until the peak.
///
/// ```
/// use electra_circuit::semiconductor::{CurrentSlope, Recovery};
/// use electra_circuit::{ElectricCurrent, transient::Time};
///
/// // Data sheet: 8 A forward, 100 A/µs, 4 A peak and 70 ns to a tenth of it.
/// let (ampere, ramp) = (ElectricCurrent::from_base, CurrentSlope::from_base(100e6));
/// let diode = Recovery::fitted(ampere(8.), ramp, ampere(4.), Time::from_base(70e-9)).unwrap();
/// // The same diode turned off five times as fast.
/// let fast = diode.turn_off(ampere(8.), CurrentSlope::from_base(500e6)).unwrap();
/// assert!(fast.peak.into_base() > 8. && fast.peak.into_base() < 20.);
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Recovery {
    lifetime: f64,
    diffusion: f64,
}

/// Reverse current of one turn-off. Times count from the zero crossing of the current.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TurnOff {
    /// Largest reverse current, as a positive value.
    pub peak: ElectricCurrent,
    /// Time from the zero crossing to the peak.
    pub rise: Time,
    /// Time constant of the current after the peak.
    pub decay: Time,
}

/// Peak time after the start of a ramp that takes `forward` to reach zero, for a carrier
/// `lifetime` and the time `reach = τ² / (τ + T_M)`.
fn peak_time(forward: f64, lifetime: f64, reach: f64) -> f64 {
    root::rising([forward, forward + reach], forward + reach, |t| {
        let left = (-t / lifetime).exp();
        (
            (t - forward) + reach * (-t / lifetime).exp_m1(),
            1. - reach / lifetime * left,
        )
    })
}

impl Recovery {
    /// Carrier lifetime and diffusion time of a diode. SPICE knows only the first, as TT.
    pub fn new(lifetime: Time, diffusion: Time) -> Option<Self> {
        let (lifetime, diffusion) = (lifetime.into_base(), diffusion.into_base());
        (positive(lifetime) && not_negative(diffusion)).then_some(Self {
            lifetime,
            diffusion,
        })
    }

    /// Parameters from one line of a data sheet: the `peak` reverse current and the recovery
    /// `time` for a `forward` current that falls at the rate `ramp`. All values are positive.
    ///
    /// The recovery time runs from the zero crossing of the current until its tail has
    /// fallen to a tenth of the peak. Returns `None` if the time leaves no tail behind
    /// the peak.
    pub fn fitted(
        forward: ElectricCurrent,
        ramp: CurrentSlope,
        peak: ElectricCurrent,
        time: Time,
    ) -> Option<Self> {
        let (forward, ramp) = (forward.into_base(), ramp.into_base());
        let (peak, time) = (peak.into_base(), time.into_base());
        if ![forward, ramp, peak, time].into_iter().all(positive) {
            return None;
        }
        let rise = peak / ramp;
        let decay = (time - rise) / std::f64::consts::LN_10;
        let whole = forward / ramp + rise;
        if !(decay >= 0. && whole.is_finite()) {
            return None;
        }
        // rise = (τ − decay) (1 − exp(−whole / τ)) grows with τ towards `whole`.
        let value = |tau: f64| -(tau - decay) * (-whole / tau).exp_m1() - rise;
        let mut high = 2. * (decay + rise);
        while value(high) < 0. {
            high *= 2.;
            if !high.is_finite() {
                return None;
            }
        }
        let lifetime = root::rising([decay, high], high, |tau| {
            let left = (-whole / tau).exp();
            let slope = 1. - left - (tau - decay) * whole / (tau * tau) * left;
            (value(tau), slope)
        });
        Self::new(
            Time::from_base(lifetime),
            Time::from_base(lifetime * decay / (lifetime - decay)),
        )
    }

    /// Carrier lifetime.
    #[must_use]
    pub fn lifetime(&self) -> Time {
        Time::from_base(self.lifetime)
    }
    /// Diffusion time.
    #[must_use]
    pub fn diffusion(&self) -> Time {
        Time::from_base(self.diffusion)
    }

    /// Recovery after a steady `forward` current that falls at the rate `ramp`. The outer
    /// circuit sets the rate, usually as the reverse voltage over the loop inductance.
    pub fn turn_off(&self, forward: ElectricCurrent, ramp: CurrentSlope) -> Option<TurnOff> {
        let (forward, ramp) = (forward.into_base(), ramp.into_base());
        if !(not_negative(forward) && positive(ramp) && (forward / ramp).is_finite()) {
            return None;
        }
        let sum = self.lifetime + self.diffusion;
        let decay = Time::from_base(self.diffusion * (self.lifetime / sum));
        if forward == 0. {
            return Some(TurnOff {
                peak: ElectricCurrent::default(),
                rise: Time::default(),
                decay,
            });
        }
        let fall = forward / ramp;
        let reach = self.lifetime * (self.lifetime / sum);
        let whole = peak_time(fall, self.lifetime, reach);
        // The distance to the zero crossing, without the difference of two times.
        let rise = -reach * (-whole / self.lifetime).exp_m1();
        let peak = ramp * rise;
        peak.is_finite().then(|| TurnOff {
            peak: ElectricCurrent::from_base(peak),
            rise: Time::from_base(rise),
            decay,
        })
    }
}

impl TurnOff {
    /// Current at a time after the zero crossing, negative during the recovery. Before
    /// the crossing it continues the ramp.
    #[must_use]
    pub fn current(&self, time: Time) -> ElectricCurrent {
        let (t, rise) = (time.into_base(), self.rise.into_base());
        let peak = self.peak.into_base();
        if peak == 0. {
            return ElectricCurrent::default();
        }
        let decay = self.decay.into_base();
        ElectricCurrent::from_base(if rise == 0. {
            if t < 0. {
                0.
            } else if t == 0. {
                -peak
            } else if decay == 0. {
                0.
            } else {
                -peak * (-t / decay).exp()
            }
        } else if t <= rise {
            -peak * (t / rise)
        } else if decay == 0. {
            0.
        } else {
            -peak * ((rise - t) / decay).exp()
        })
    }
    /// Charge that flows backwards after the zero crossing. Data sheets call it Qrr.
    #[must_use]
    pub fn charge(&self) -> ElectricCharge {
        self.peak * (0.5 * self.rise + self.decay)
    }
    /// Recovery time until the tail has fallen to `part` of the peak, between 0 and 1.
    pub fn time(&self, part: Dimensionless) -> Option<Time> {
        let part = part.into_base();
        (part > 0. && part <= 1.).then(|| self.rise + -part.ln() * self.decay)
    }
}
