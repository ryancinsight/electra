//! Capacitor with rate-independent hysteresis, for polar dielectrics such as PZT films.
//!
//! The charge is that of a linear capacitor and of a set of play operators (Prandtl–Ishlinskii):
//! `q(v) = C v + sum_k C_k (v - u_k)`, where `u_k` follows `v` but never leaves `[-V_k, V_k]`.
//! As a circuit, every play is a capacitor `C_k` in series with a part that carries no current
//! until its voltage reaches `V_k` and holds this voltage from then on. The model is passive, it
//! closes minor loops, and a cycle between `-A` and `A` around any bias loses
//! `sum_k 4 C_k V_k (A - V_k)` for all `V_k < A`, at every frequency.
use super::vdiff;
use crate::nonlinear::{NonlinearCircuit, NonlinearError};
use crate::{BehavioralExpr, Capacitance, ElectricPotential, ElectricalImpedance, Time};
use aequitas::systems::si::quantities::Energy;

/// Conductance of a play below its threshold over the one beyond it. It gives the free node a
/// path for direct current, so that every play starts in the middle at the bias of the circuit.
const LEAK: f64 = 1e-9;

/// One play operator: a capacitance that takes charge only beyond a threshold.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Play {
    /// Half width of the play in voltage.
    pub threshold: ElectricPotential,
    /// Capacitance beyond the threshold.
    pub capacitance: Capacitance,
}

/// Capacitor with rate-independent hysteresis.
#[derive(Clone, Debug, PartialEq)]
pub struct HystereticCapacitor {
    reversible: Capacitance,
    plays: Vec<Play>,
}

impl HystereticCapacitor {
    /// A capacitor from its reversible capacitance and its plays.
    ///
    /// Every threshold and every capacitance has to be positive and finite.
    pub fn new(reversible: Capacitance, plays: Vec<Play>) -> Result<Self, NonlinearError> {
        let good = |x: f64| x.is_finite() && x > 0.;
        if !good(reversible.into_base())
            || !plays
                .iter()
                .all(|p| good(p.threshold.into_base()) && good(p.capacitance.into_base()))
        {
            return Err(NonlinearError::Source(
                "a hysteretic capacitor needs positive thresholds and capacitances".into(),
            ));
        }
        Ok(Self { reversible, plays })
    }

    /// Rayleigh law: the capacitance for a swing of amplitude `A` is `small + rise * A / reach`.
    ///
    /// The law is met by `count` plays with equal capacitances at the middles of equal parts of
    /// `reach`, the largest amplitude for which it is to hold.
    pub fn rayleigh(
        small: Capacitance,
        rise: Capacitance,
        reach: ElectricPotential,
        count: usize,
    ) -> Result<Self, NonlinearError> {
        if count == 0 {
            return Err(NonlinearError::Source(
                "a Rayleigh capacitor needs at least one play".into(),
            ));
        }
        // For amplitude A, plays of density c dV give a chord of c A / 2 above the small signal.
        let part = 1. / count as f64;
        let plays = (0..count)
            .map(|k| Play {
                threshold: reach * ((k as f64 + 0.5) * part),
                capacitance: rise * (2. * part),
            })
            .collect();
        Self::new(small, plays)
    }

    /// Capacitance of the reversible part.
    #[must_use]
    pub fn reversible(&self) -> Capacitance {
        self.reversible
    }

    /// The plays.
    #[must_use]
    pub fn plays(&self) -> &[Play] {
        &self.plays
    }

    /// Charge between the ends of a closed swing of the given amplitude over the voltage between them.
    #[must_use]
    pub fn capacitance(&self, amplitude: ElectricPotential) -> Capacitance {
        let a = amplitude.into_base().abs();
        let beyond = |p: &Play| (1. - p.threshold.into_base() / a).max(0.);
        let more: f64 = if a > 0. {
            self.plays
                .iter()
                .map(|p| p.capacitance.into_base() * beyond(p))
                .sum()
        } else {
            0.
        };
        Capacitance::from_base(self.reversible.into_base() + more)
    }

    /// Energy lost in one closed swing of the given amplitude.
    #[must_use]
    pub fn loop_energy(&self, amplitude: ElectricPotential) -> Energy {
        let a = amplitude.into_base().abs();
        Energy::from_base(
            self.plays
                .iter()
                .map(|p| {
                    let v = p.threshold.into_base();
                    4. * p.capacitance.into_base() * v * (a - v).max(0.)
                })
                .sum(),
        )
    }

    /// Stamp the capacitor between `[pos, neg]`. The voltage across play `k` is that of node
    /// `{name}_k`.
    ///
    /// `settling` is the time in which a play beyond its threshold follows the voltage. It has to be
    /// short against the edges of the voltage. A play forgets its place within about a billion times
    /// this time, because its free node needs a path for direct current.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [pos, neg]: [&str; 2],
        settling: Time,
    ) -> Result<(), NonlinearError> {
        let tau = settling.into_base();
        if !(tau.is_finite() && tau > 0.) {
            return Err(NonlinearError::Source(
                "a hysteretic capacitor needs a positive settling time".into(),
            ));
        }
        circuit.add_capacitor(&format!("{name}_Crev"), [pos, neg], self.reversible)?;
        for (k, play) in self.plays.iter().enumerate() {
            let node = format!("{name}_{k}");
            let conductance = play.capacitance.into_base() / tau;
            circuit.add_capacitor(&format!("{name}_C{k}"), [pos, &node], play.capacitance)?;
            circuit.add_resistor(
                &format!("{name}_R{k}#load"),
                [&node, neg],
                ElectricalImpedance::from_base((LEAK * conductance).recip()),
            )?;
            let (u, limit) = (vdiff(&node, neg), play.threshold.into_base());
            let text = format!(
                "{conductance:.17e} * (max({u} - {limit:.17e}, 0) + min({u} + {limit:.17e}, 0))"
            );
            let current = BehavioralExpr::parse(&text).map_err(NonlinearError::Source)?;
            circuit.behavioral_current(&format!("{name}_B{k}"), [&node, neg], current)?;
        }
        Ok(())
    }
}
