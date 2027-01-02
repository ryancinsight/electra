//! Passive sinusoidal steady-state design. RMS limits do not replace
//! component stress, transient, thermal or receiver recovery qualification.
use super::{AdaptiveBank, MatchError, MatchingNetwork, check_freq, check_z};
use crate::{
    Complex64, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency,
    Power, Time,
};

/// One possible load and Thévenin drive.
#[derive(Clone, Copy, Debug)]
pub struct Corner {
    /// Cyclic drive frequency.
    pub frequency: Frequency,
    /// Complex source impedance.
    pub source: ElectricalImpedance<Complex64>,
    /// Complex load impedance including any cable.
    pub load: ElectricalImpedance<Complex64>,
    /// Open-circuit RMS source voltage.
    pub source_rms: ElectricPotential,
}

/// Hard limits imposed at every corner.
#[derive(Clone, Copy, Debug)]
pub struct Limits {
    /// Maximum power-wave reflection magnitude.
    pub reflection: Dimensionless,
    /// Maximum RMS input current.
    pub input_current: ElectricCurrent,
    /// Maximum RMS load voltage.
    pub load_voltage: ElectricPotential,
    /// Maximum power dissipated by the matching network.
    pub network_loss: Power,
    /// Minimum real power delivered to load.
    pub delivered_floor: Power,
}

fn validate(corners: &[Corner], l: Limits) -> Result<(), MatchError> {
    if corners.is_empty() {
        return Err(MatchError::EmptyBank);
    }
    if !(0.0..=1.0).contains(&l.reflection.into_base())
        || [
            l.input_current.into_base(),
            l.load_voltage.into_base(),
            l.network_loss.into_base(),
            l.delivered_floor.into_base(),
        ]
        .iter()
        .any(|&x| !x.is_finite() || x < 0.0)
    {
        return Err(MatchError::InvalidParameters);
    }
    for c in corners {
        check_freq(c.frequency)?;
        check_z(c.source.into_base())?;
        check_z(c.load.into_base())?;
        let v = c.source_rms.into_base();
        if !v.is_finite() || v <= 0.0 {
            return Err(MatchError::InvalidParameters);
        }
    }
    Ok(())
}

/// Feasible state. Extrema need not occur at the same corner.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Design {
    /// Original bank index.
    pub state: usize,
    /// Least real load power, before electroacoustic conversion.
    pub delivered: Power,
    /// Greatest total network dissipation.
    pub dissipation: Power,
    /// Largest reflection magnitude.
    pub reflection: Dimensionless,
}

impl Design {
    fn beats(self, other: Self) -> bool {
        self.delivered > other.delivered
            || (self.delivered == other.delivered
                && (self.dissipation < other.dissipation
                    || (self.dissipation == other.dissipation
                        && self.reflection < other.reflection)))
    }
}

impl<T, B, const N: usize> MatchingNetwork<T, B, N> {
    fn constrained(
        &self,
        state: usize,
        corners: &[Corner],
        l: Limits,
    ) -> Result<Option<Design>, MatchError> {
        let mut delivered = f64::INFINITY;
        let mut dissipation = 0.0_f64;
        let mut reflection = 0.0_f64;
        for c in corners {
            let zs = c.source.into_base();
            let zl = c.load.into_base();
            let pt = self.evaluate(c.frequency, zs, zl);
            if !pt.valid_passive() {
                return Err(MatchError::InvalidParameters);
            }
            let v = c.source_rms.into_base();
            let available = 0.25 * v * (v / zs.re);
            let gamma = pt.reflection.norm();
            let gain = pt.transducer_power_gain.into_base();
            let out = available * gain;
            let loss = available * (1.0 - gamma * gamma - gain).max(0.0);
            let i = v / (zs + pt.input_impedance).norm();
            let u = zl.norm() * (out / zl.re).sqrt();
            if ![i, u, out, loss].iter().all(|x| x.is_finite()) || available <= 0.0 {
                return Err(MatchError::InvalidParameters);
            }
            if gamma > l.reflection.into_base()
                || i > l.input_current.into_base()
                || u > l.load_voltage.into_base()
                || loss > l.network_loss.into_base()
                || out < l.delivered_floor.into_base()
            {
                return Ok(None);
            }
            delivered = delivered.min(out);
            dissipation = dissipation.max(loss);
            reflection = reflection.max(gamma);
        }
        Ok(Some(Design {
            state,
            delivered: Power::from_base(delivered),
            dissipation: Power::from_base(dissipation),
            reflection: Dimensionless::from_base(reflection),
        }))
    }
}

impl<T, B, const N: usize, const S: usize> AdaptiveBank<T, B, N, S> {
    /// Maximize minimum delivered power. Ties prefer lower dissipation,
    /// lower reflection then lower bank index. None means no feasible state.
    pub fn optimize(
        &self,
        corners: &[Corner],
        limits: Limits,
    ) -> Result<Option<Design>, MatchError> {
        validate(corners, limits)?;
        let mut best = None;
        for (idx, net) in self.states.iter().enumerate() {
            if let Some(p) = net.constrained(idx, corners, limits)?
                && best.is_none_or(|b| p.beats(b))
            {
                best = Some(p);
            }
        }
        Ok(best)
    }

    /// Stream one as-built bank per physical sample. Supply correlated part
    /// variations (including finite Q) and associated operating corners
    /// together. Each qualifying state must pass all corners of that sample.
    pub fn manufacturing_yield<'a>(
        samples: impl IntoIterator<Item = (Self, &'a [Corner])>,
        limits: Limits,
    ) -> Result<Yield<S>, MatchError> {
        let mut report = Yield {
            total: 0,
            calibrated: 0,
            fixed: [0; S],
        };
        for (bank, corners) in samples {
            validate(corners, limits)?;
            report.total += 1;
            let mut any = false;
            for (idx, net) in bank.states.iter().enumerate() {
                if net.constrained(idx, corners, limits)?.is_some() {
                    report.fixed[idx] += 1;
                    any = true;
                }
            }
            report.calibrated += usize::from(any);
        }
        if report.total == 0 {
            return Err(MatchError::EmptyBank);
        }
        Ok(report)
    }
}

/// Counts for equally weighted production samples.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Yield<const S: usize> {
    /// Physical samples evaluated.
    pub total: usize,
    /// Passing samples per state if factory uses one fixed setting.
    pub fixed: [usize; S],
    /// Passing samples if each unit receives its own single trim setting.
    pub calibrated: usize,
}

/// Causal tuning policy. Time is elapsed since the start of the simulation.
#[derive(Clone, Copy, Debug)]
pub struct Policy {
    /// Minimum time between switch events.
    pub dwell: Time,
    /// Time during which drive is inhibited after switching.
    pub blanking: Time,
    /// Maximum accepted age of a measured corner set.
    pub max_age: Time,
    /// Minimum worst-case power improvement to leave a feasible state.
    pub hysteresis: Power,
}

/// Simulation action. Switch with output disabled.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Action {
    /// Inhibit drive. Keep the switch position unchanged.
    Inhibit,
    /// Select a state and start blanking. No drive this step.
    Switch(usize),
    /// The existing state passes all measured electrical limits.
    Drive(Design),
}

/// Simulation of an ideal switch bank. Errors, dropout and stale data
/// never authorize drive. Physical devices must also confirm switch position.
pub struct Controller<'a, T, B, const N: usize, const S: usize> {
    bank: &'a AdaptiveBank<T, B, N, S>,
    limits: Limits,
    policy: Policy,
    current: Option<(usize, Time)>,
    last: Option<Time>,
}

impl<'a, T, B, const N: usize, const S: usize> Controller<'a, T, B, N, S> {
    /// Start unconfigured. First observation can only switch or inhibit.
    pub fn new(
        bank: &'a AdaptiveBank<T, B, N, S>,
        limits: Limits,
        policy: Policy,
    ) -> Result<Self, MatchError> {
        if [
            policy.dwell.into_base(),
            policy.blanking.into_base(),
            policy.max_age.into_base(),
            policy.hysteresis.into_base(),
        ]
        .iter()
        .any(|v| !v.is_finite() || *v < 0.0)
        {
            return Err(MatchError::InvalidParameters);
        }
        Ok(Self {
            bank,
            limits,
            policy,
            current: None,
            last: None,
        })
    }

    /// Supply monotonically increasing elapsed time, and measured data with
    /// its capture timestamp. Include uncertainty as extra corners. Use None
    /// for a dropout. A failed update consumes its valid timestamp.
    pub fn update(
        &mut self,
        now: Time,
        observation: Option<(Time, &[Corner])>,
    ) -> Result<Action, MatchError> {
        if !now.into_base().is_finite()
            || now.into_base() < 0.0
            || self.last.is_some_and(|t| now <= t)
        {
            return Err(MatchError::InvalidParameters);
        }
        self.last = Some(now);
        let Some((timestamp, corners)) = observation else {
            return Ok(Action::Inhibit);
        };
        if !timestamp.into_base().is_finite() || timestamp.into_base() < 0.0 || timestamp > now {
            return Err(MatchError::InvalidParameters);
        }
        if now - timestamp > self.policy.max_age {
            return Ok(Action::Inhibit);
        }
        let Some(best) = self.bank.optimize(corners, self.limits)? else {
            return Ok(Action::Inhibit);
        };
        if let Some((idx, switched)) = self.current {
            if timestamp < switched + self.policy.blanking {
                return Ok(Action::Inhibit);
            }
            let locked = now - switched < self.policy.dwell;
            if let Some(active) = self.bank.states[idx].constrained(idx, corners, self.limits)? {
                if locked || best.delivered - active.delivered <= self.policy.hysteresis {
                    return Ok(Action::Drive(active));
                }
            } else if locked {
                return Ok(Action::Inhibit);
            }
        }
        self.current = Some((best.state, now));
        Ok(Action::Switch(best.state))
    }
}
