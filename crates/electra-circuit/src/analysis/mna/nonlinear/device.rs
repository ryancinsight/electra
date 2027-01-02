//! Terminal currents of each device and the limits of one Newton step.
//!
//! Voltages are to the last terminal and in SI base units.
use crate::ElectricPotential;
use crate::semiconductor::{
    Bipolar, Channel, CompactModel, DiodeModel, EkvMosfet, Mosfet, PowerMosfet, Psp103,
};

/// Currents into the terminals and their derivatives, by terminal and then by voltage.
#[derive(Clone, Copy)]
pub(super) struct Load<const N: usize> {
    pub current: [f64; N],
    pub slope: [[f64; N]; N],
}

impl<const N: usize> Load<N> {
    pub const ZERO: Self = Self {
        current: [0.; N],
        slope: [[0.; N]; N],
    };

    /// Add a current from one terminal to another. Each control is a conductance and the
    /// pair of terminals whose voltage it multiplies.
    #[inline]
    fn branch<const C: usize>(
        &mut self,
        [from, to]: [usize; 2],
        current: f64,
        controls: [([usize; 2], f64); C],
    ) {
        self.current[from] += current;
        self.current[to] -= current;
        link(&mut self.slope, [from, to], controls);
    }

    #[inline]
    pub fn is_finite(&self) -> bool {
        finite(&self.current, &self.slope)
    }
}

// The arrays have fixed sizes. Keep the two scans contiguous so small
// devices can check every value without a nested iterator state machine.
#[inline]
fn finite<const N: usize>(values: &[f64; N], slopes: &[[f64; N]; N]) -> bool {
    values.iter().all(|x| x.is_finite()) && slopes.as_flattened().iter().all(|x| x.is_finite())
}

/// Add the slopes of a current or charge that one terminal takes and another one gives.
#[inline]
fn link<const N: usize, const C: usize>(
    slope: &mut [[f64; N]; N],
    [from, to]: [usize; 2],
    controls: [([usize; 2], f64); C],
) {
    for ([plus, minus], factor) in controls {
        slope[from][plus] += factor;
        slope[from][minus] -= factor;
        slope[to][plus] -= factor;
        slope[to][minus] += factor;
    }
}

/// Charges between pairs of terminals.
///
/// They stay apart until one amount goes to both ends. The sums of a terminal would round,
/// and in a short step the current of that rounding would push a device whose terminals all
/// have a high impedance away.
#[derive(Clone, Copy)]
pub(super) struct Stored<const N: usize> {
    /// Charge on the first terminal of each pair of [`Model::STORES`].
    pub charge: [f64; N],
    /// Size of the numbers that each charge comes from, for its rounding.
    pub grain: [f64; N],
    /// Derivatives of the charge on each terminal.
    pub slope: [[f64; N]; N],
    /// Derivatives of the charge of each pair by the voltages of the terminals.
    pub gradient: [[f64; N]; N],
}

impl<const N: usize> Stored<N> {
    pub const ZERO: Self = Self {
        charge: [0.; N],
        grain: [0.; N],
        slope: [[0.; N]; N],
        gradient: [[0.; N]; N],
    };

    /// Set the charge of one pair. Each control is a capacitance and the pair of terminals
    /// whose voltage it multiplies.
    #[inline]
    fn pair<const C: usize>(
        &mut self,
        at: usize,
        pair: [usize; 2],
        charge: f64,
        controls: [([usize; 2], f64); C],
        volts: &[f64; N],
    ) {
        self.charge[at] = charge;
        let moved = |([plus, minus], c): &([usize; 2], f64)| {
            (c * volts[*plus]).abs() + (c * volts[*minus]).abs()
        };
        self.grain[at] = charge.abs() + controls.iter().map(moved).sum::<f64>();
        for ([plus, minus], c) in controls {
            self.gradient[at][plus] += c;
            self.gradient[at][minus] -= c;
        }
        link(&mut self.slope, pair, controls);
    }

    #[inline]
    fn checked(self) -> Option<Self> {
        finite(&self.charge, &self.slope).then_some(self)
    }
}

/// Model of a device with `N` terminals.
pub(super) trait Model<const N: usize> {
    /// Pairs of terminals that direct current can connect.
    const PATHS: &'static [[usize; 2]];
    /// Pairs of terminals with a blocking junction. A small conductance beside each keeps a
    /// node between two of them defined.
    const JUNCTIONS: &'static [[usize; 2]];
    /// Pairs of terminals with a charge between them, at most `N`.
    const STORES: &'static [[usize; 2]];

    /// Currents at terminal voltages, or `None` outside the range of the model.
    fn load(&self, volts: &[f64; N]) -> Option<Load<N>>;
    /// Charges between the terminals, or `None` outside the range of the model. A charge behind
    /// a series resistance has no value at the terminals, so such a model must be opened
    /// into its inner parts first.
    fn stored(&self, volts: &[f64; N]) -> Option<Stored<N>>;
    /// Voltages for the first linearization of a circuit at rest.
    fn start(&self) -> [f64; N];
    /// Voltages closer to the last linearization at `old`, where a step to `new` leaves
    /// the region in which that linearization says something.
    fn limit(&self, new: [f64; N], old: &[f64; N]) -> [f64; N];
    /// Whether this device has an ideal zero-series-resistance junction running away at `volts`.
    fn runaway_junction(&self, _volts: &[f64; N]) -> bool {
        false
    }

    /// Currents with the conductance `shunt` beside each junction.
    #[inline]
    fn shunted(&self, volts: &[f64; N], shunt: f64) -> Option<Load<N>> {
        let mut load = self.load(volts)?;
        for &pair in Self::JUNCTIONS {
            let current = shunt * (volts[pair[0]] - volts[pair[1]]);
            load.branch(pair, current, [(pair, shunt)]);
        }
        load.is_finite().then_some(load)
    }
}

impl<M: Model<N>, const N: usize> Model<N> for &M {
    const PATHS: &'static [[usize; 2]] = M::PATHS;
    const JUNCTIONS: &'static [[usize; 2]] = M::JUNCTIONS;
    const STORES: &'static [[usize; 2]] = M::STORES;

    fn load(&self, volts: &[f64; N]) -> Option<Load<N>> {
        (**self).load(volts)
    }
    fn stored(&self, volts: &[f64; N]) -> Option<Stored<N>> {
        (**self).stored(volts)
    }
    fn start(&self) -> [f64; N] {
        (**self).start()
    }
    fn limit(&self, new: [f64; N], old: &[f64; N]) -> [f64; N] {
        (**self).limit(new, old)
    }
    fn runaway_junction(&self, volts: &[f64; N]) -> bool {
        (**self).runaway_junction(volts)
    }
}

/// Voltage of strongest curvature of an exponential, from its slope and scale.
fn critical([slope, scale]: [f64; 2]) -> f64 {
    slope * (slope / (std::f64::consts::SQRT_2 * scale)).ln()
}

/// Voltage of an exponential after a step. Above the voltage of strongest curvature the
/// current of the linearization, and not its voltage, is close to the solution, so the
/// step goes with the logarithm. This is the usual limit of circuit simulators.
fn junction(new: f64, old: f64, law: [f64; 2]) -> f64 {
    let slope = law[0];
    if (new - old).abs() <= 2. * slope {
        return new;
    }
    let critical = critical(law);
    if new <= critical {
        return new;
    }
    if old > 0. {
        let ratio = 1. + (new - old) / slope;
        if ratio > 0. {
            old + slope * ratio.ln()
        } else {
            critical
        }
    } else {
        slope * (new / slope).ln()
    }
}

/// Gate voltage after a step: close to the threshold when it crosses it, and otherwise at
/// most about twice as far from it as before.
fn gate(new: f64, old: f64, threshold: f64) -> f64 {
    let reach = 2. * (old - threshold).abs() + 2.;
    let new = new.clamp(old - reach, old + reach);
    if old < threshold {
        new.min(threshold + 0.5)
    } else {
        new.max(threshold - 0.5)
    }
}

/// Drain voltage of the conducting direction after a step.
fn drain(new: f64, old: f64) -> f64 {
    if new > old {
        new.min(3. * old + 4.)
    } else {
        new.max(-0.5)
    }
}

/// Drain and gate voltage of an N channel after a step from `old`.
fn channel(new: [f64; 2], old: [f64; 2], threshold: f64) -> [f64; 2] {
    if old[0] >= 0. {
        return [drain(new[0], old[0]), gate(new[1], old[1], threshold)];
    }
    // The end at the lower potential acts as the source.
    let near = -drain(-new[0], -old[0]);
    let above = new[1] - new[0];
    let gated = gate(above, old[1] - old[0], threshold);
    if near == new[0] && gated == above {
        // The sum of the two would round differently from the voltage itself.
        return new;
    }
    [near, gated + near]
}

/// Anode, cathode.
impl Model<2> for DiodeModel {
    const PATHS: &'static [[usize; 2]] = &[[0, 1]];
    const JUNCTIONS: &'static [[usize; 2]] = &[[0, 1]];
    const STORES: &'static [[usize; 2]] = &[[0, 1]];

    fn load(&self, volts: &[f64; 2]) -> Option<Load<2>> {
        let [current, conductance] = self.evaluate(volts[0])?;
        let mut load = Load::ZERO;
        load.branch([0, 1], current, [([0, 1], conductance)]);
        Some(load)
    }
    #[inline]
    fn stored(&self, volts: &[f64; 2]) -> Option<Stored<2>> {
        let mut stored = Stored::ZERO;
        if self.stores() {
            if self.series().into_base() != 0. {
                return None;
            }
            let q = self.charge(ElectricPotential::from_base(volts[0]))?;
            let slope = [([0, 1], q.capacitance.into_base())];
            stored.pair(0, [0, 1], q.charge.into_base(), slope, volts);
        }
        Some(stored)
    }
    fn start(&self) -> [f64; 2] {
        [critical(self.exponential()), 0.]
    }
    fn limit(&self, new: [f64; 2], old: &[f64; 2]) -> [f64; 2] {
        [self.limited(new[0], old[0]), 0.]
    }
    fn runaway_junction(&self, volts: &[f64; 2]) -> bool {
        if self.series().into_base() != 0. {
            return false;
        }
        match self.evaluate(volts[0]) {
            None => true,
            Some([current, conductance]) => {
                !current.is_finite() || !conductance.is_finite() || conductance > 1e12
            }
        }
    }
}

impl DiodeModel {
    /// Terminal voltage after a step that is limited at the junction.
    fn limited(&self, new: f64, old: f64) -> f64 {
        // A breakdown is the same exponential for the reversed and shifted voltage.
        let (law, shift) = match self.avalanche() {
            Some((law, shift)) if new < 0. => (law, Some(shift)),
            _ => (self.exponential(), None),
        };
        let argument = |v: f64| shift.map_or(v, |shift| -v - shift);
        // The junction takes less voltage than the terminals and changes by less.
        if (new - old).abs() <= 2. * law[0] || argument(new) <= critical(law) {
            return new;
        }
        let across = |v| self.across(v).unwrap_or(v);
        let inner = argument(across(new));
        let near = junction(inner, argument(across(old)), law);
        if near == inner {
            new
        } else {
            let near = argument(near);
            self.terminal(near).unwrap_or(near)
        }
    }
}

/// Collector, base terminal, inner base, emitter.
impl Model<4> for Bipolar {
    const PATHS: &'static [[usize; 2]] = &[[1, 2], [2, 3], [2, 0]];
    const JUNCTIONS: &'static [[usize; 2]] = &[[2, 3], [2, 0]];
    const STORES: &'static [[usize; 2]] = &[[2, 3], [2, 0], [1, 0]];

    fn load(&self, volts: &[f64; 4]) -> Option<Load<4>> {
        let sign = self.sign();
        let [vbe, vbc] = [volts[2], volts[2] - volts[0]].map(|v| sign * v);
        let b = self.evaluate([vbe, vbc]);
        let mut load = Load::ZERO;
        let transport = [([2, 3], b.transfer), ([0, 3], b.output)];
        load.branch([0, 3], sign * b.transport, transport);
        load.branch([2, 3], sign * b.emitter, [([2, 3], b.input)]);
        load.branch([2, 0], sign * b.collector, [([2, 0], b.feedback)]);
        let [resistance, by_be, by_bc] = b.resistance;
        if resistance > 0. {
            let current = (volts[1] - volts[2]) / resistance;
            // The current is that of the inner voltage lost, so it follows the change of the
            // resistance with both junctions too.
            let bend = -sign * current / resistance;
            load.branch(
                [1, 2],
                current,
                [
                    ([1, 2], resistance.recip()),
                    ([2, 3], bend * by_be),
                    ([2, 0], bend * by_bc),
                ],
            );
        }
        Some(load)
    }
    fn stored(&self, volts: &[f64; 4]) -> Option<Stored<4>> {
        let volt = ElectricPotential::from_base;
        let [vbe, vbc] = [volts[2], volts[2] - volts[0]].map(volt);
        let (inner, outer) = (
            self.charge(vbe, vbc)?,
            self.outer_charge(volt(volts[1] - volts[0]))?,
        );
        let mut stored = Stored::ZERO;
        let slopes = [
            ([2, 3], inner.emitter.capacitance.into_base()),
            ([2, 0], inner.emitter_transfer.into_base()),
        ];
        stored.pair(0, [2, 3], inner.emitter.charge.into_base(), slopes, volts);
        for (at, pair, q) in [(1, [2, 0], inner.collector), (2, [1, 0], outer)] {
            let slope = [(pair, q.capacitance.into_base())];
            stored.pair(at, pair, q.charge.into_base(), slope, volts);
        }
        Some(stored)
    }
    fn start(&self) -> [f64; 4] {
        let on = self.sign() * critical(self.junctions()[0]);
        [on, on, on, 0.]
    }
    fn limit(&self, new: [f64; 4], old: &[f64; 4]) -> [f64; 4] {
        let sign = self.sign();
        let inner = |v: &[f64; 4]| [v[2], v[2] - v[0]].map(|v| sign * v);
        let ([vbe, vbc], [last_be, last_bc]) = (inner(&new), inner(old));
        let [forward, reverse] = self.junctions();
        let near = [
            junction(vbe, last_be, forward),
            junction(vbc, last_bc, reverse),
        ];
        if near == [vbe, vbc] {
            return new;
        }
        let base = sign * near[0];
        [
            sign * (near[0] - near[1]),
            new[1] + (base - new[2]),
            base,
            0.,
        ]
    }
}

/// Drain, gate, bulk, source.
impl Model<4> for Mosfet {
    const PATHS: &'static [[usize; 2]] = &[[0, 3], [2, 3], [2, 0]];
    const JUNCTIONS: &'static [[usize; 2]] = &[[2, 3], [2, 0]];
    const STORES: &'static [[usize; 2]] = &[];

    fn load(&self, volts: &[f64; 4]) -> Option<Load<4>> {
        let [channel, junctions] = self.evaluate([volts[1], volts[0], volts[2]])?;
        let [current, gm, gds, gmb] = channel;
        let [source, source_slope, drain, drain_slope] = junctions;
        let mut load = Load::ZERO;
        load.branch(
            [0, 3],
            current,
            [([1, 3], gm), ([0, 3], gds), ([2, 3], gmb)],
        );
        load.branch([2, 3], source, [([2, 3], source_slope)]);
        load.branch([2, 0], drain, [([2, 0], drain_slope)]);
        Some(load)
    }
    /// The model has no charges.
    fn stored(&self, _: &[f64; 4]) -> Option<Stored<4>> {
        Some(Stored::ZERO)
    }
    fn start(&self) -> [f64; 4] {
        [0.; 4]
    }
    fn limit(&self, new: [f64; 4], old: &[f64; 4]) -> [f64; 4] {
        let sign = self.sign();
        let mut v = new.map(|v| sign * v);
        let last = old.map(|v| sign * v);
        [v[0], v[1]] = channel([v[0], v[1]], [last[0], last[1]], self.threshold());
        let end = if v[0] >= 0. { 0. } else { v[0] };
        let before = if v[0] >= 0. { 0. } else { last[0] };
        if let Some(law) = self.exponential(usize::from(v[0] < 0.)) {
            let across = v[2] - end;
            let near = junction(across, last[2] - before, law);
            if near != across {
                v[2] = near + end;
            }
        }
        v.map(|v| sign * v)
    }
}

/// Drain, gate, bulk, source (EKV 2.6 + Cryo-CMOS).
impl Model<4> for EkvMosfet {
    const PATHS: &'static [[usize; 2]] = &[[0, 3], [2, 3], [2, 0]];
    const JUNCTIONS: &'static [[usize; 2]] = &[[2, 3], [2, 0]];
    const STORES: &'static [[usize; 2]] = &[[1, 2], [0, 2], [3, 2]];

    fn load(&self, volts: &[f64; 4]) -> Option<Load<4>> {
        let r = self.evaluate_raw([volts[1], volts[0], volts[2]]);
        let mut load = Load::ZERO;
        load.branch(
            [0, 3],
            r.id,
            [([1, 3], r.gm), ([0, 3], r.gds), ([2, 3], r.gmb)],
        );
        load.is_finite().then_some(load)
    }
    fn stored(&self, volts: &[f64; 4]) -> Option<Stored<4>> {
        let mut stored = Stored::ZERO;
        if self.stores() {
            let q = self.charges([volts[1], volts[0], volts[2]]);
            stored.pair(
                0,
                [1, 2],
                q.q_g,
                [
                    ([1, 2], q.dq_g_bulk[0]),
                    ([0, 2], q.dq_g_bulk[1]),
                    ([3, 2], q.dq_g_bulk[2]),
                    ([1, 3], q.c_gso),
                    ([1, 0], q.c_gdo),
                ],
                volts,
            );
            stored.pair(
                1,
                [0, 2],
                q.q_d,
                [
                    ([1, 2], q.dq_d_bulk[0]),
                    ([0, 2], q.dq_d_bulk[1]),
                    ([3, 2], q.dq_d_bulk[2]),
                    ([0, 1], q.c_gdo),
                ],
                volts,
            );
            stored.pair(
                2,
                [3, 2],
                q.q_s,
                [
                    ([1, 2], q.dq_s_bulk[0]),
                    ([0, 2], q.dq_s_bulk[1]),
                    ([3, 2], q.dq_s_bulk[2]),
                    ([3, 1], q.c_gso),
                ],
                volts,
            );
        }
        stored.checked()
    }
    fn start(&self) -> [f64; 4] {
        [0.; 4]
    }
    fn limit(&self, new: [f64; 4], old: &[f64; 4]) -> [f64; 4] {
        let sign = self.sign();
        let mut v = new.map(|v| sign * v);
        let last = old.map(|v| sign * v);
        [v[0], v[1]] = channel(
            [v[0], v[1]],
            [last[0], last[1]],
            self.threshold().into_base(),
        );
        v.map(|v| sign * v)
    }
}

/// Drain, gate, bulk, source (CMC PSP 103 via pure-Rust [`CompactModel<4>`]).
impl Model<4> for Psp103 {
    const PATHS: &'static [[usize; 2]] = <Self as CompactModel<4>>::PATHS;
    const JUNCTIONS: &'static [[usize; 2]] = <Self as CompactModel<4>>::JUNCTIONS;
    const STORES: &'static [[usize; 2]] = <Self as CompactModel<4>>::STORES;

    fn load(&self, volts: &[f64; 4]) -> Option<Load<4>> {
        let c = <Self as CompactModel<4>>::load(self, volts)?;
        Some(Load {
            current: c.currents,
            slope: c.jacobian,
        })
    }
    fn stored(&self, volts: &[f64; 4]) -> Option<Stored<4>> {
        let c = <Self as CompactModel<4>>::stored(self, volts)?;
        Some(Stored {
            charge: c.charges,
            grain: c.grain,
            slope: c.capacitance,
            gradient: c.gradient,
        })
    }
    fn start(&self) -> [f64; 4] {
        <Self as CompactModel<4>>::start(self)
    }
    fn limit(&self, new: [f64; 4], old: &[f64; 4]) -> [f64; 4] {
        <Self as CompactModel<4>>::limit(self, new, old)
    }
    fn runaway_junction(&self, volts: &[f64; 4]) -> bool {
        <Self as CompactModel<4>>::runaway_junction(self, volts)
    }
}

/// Drain, gate, source.
impl Model<3> for PowerMosfet {
    const PATHS: &'static [[usize; 2]] = &[[0, 2]];
    const JUNCTIONS: &'static [[usize; 2]] = &[[2, 0]];
    const STORES: &'static [[usize; 2]] = &[];

    fn load(&self, volts: &[f64; 3]) -> Option<Load<3>> {
        let [current, gm, gds] = self.evaluate(volts[1], volts[0])?;
        let mut load = Load::ZERO;
        load.branch([0, 2], current, [([1, 2], gm), ([0, 2], gds)]);
        Some(load)
    }
    /// The charges lie between the inner nodes and those of the body diode.
    fn stored(&self, _: &[f64; 3]) -> Option<Stored<3>> {
        None
    }
    fn start(&self) -> [f64; 3] {
        [0.; 3]
    }
    fn limit(&self, new: [f64; 3], old: &[f64; 3]) -> [f64; 3] {
        let mut volts = Model::limit(self.channel(), new, old);
        let sign = self.channel().sign();
        if sign * volts[0] < 0. {
            volts[0] = -sign * self.body().limited(-sign * volts[0], -sign * old[0]);
        }
        volts
    }
}

/// Inner drain, gate, inner source.
impl Model<3> for Channel {
    const PATHS: &'static [[usize; 2]] = &[[0, 2]];
    const JUNCTIONS: &'static [[usize; 2]] = &[];
    const STORES: &'static [[usize; 2]] = &[[1, 2], [1, 0]];

    fn load(&self, volts: &[f64; 3]) -> Option<Load<3>> {
        let [current, gm, gds] = self.evaluate(volts[1], volts[0]);
        let mut load = Load::ZERO;
        load.branch([0, 2], current, [([1, 2], gm), ([0, 2], gds)]);
        Some(load)
    }
    fn stored(&self, volts: &[f64; 3]) -> Option<Stored<3>> {
        let mut stored = Stored::ZERO;
        for (at, pair, (charge, slope)) in [
            (0, [1, 2], self.gate_source(volts[1])),
            (1, [1, 0], self.gate_drain(volts[1] - volts[0])),
        ] {
            stored.pair(at, pair, charge, [(pair, slope)], volts);
        }
        stored.checked()
    }
    fn start(&self) -> [f64; 3] {
        [0.; 3]
    }
    fn limit(&self, new: [f64; 3], old: &[f64; 3]) -> [f64; 3] {
        let sign = self.sign();
        let mut v = new.map(|v| sign * v);
        let last = old.map(|v| sign * v);
        [v[0], v[1]] = channel([v[0], v[1]], [last[0], last[1]], self.threshold());
        v.map(|v| sign * v)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The slopes of every device are the derivatives of its currents, and no current or
    /// voltage common to all terminals is left over.
    fn check<const N: usize>(model: &impl Model<N>, points: &[[f64; N]]) {
        for point in points {
            let load = model.shunted(point, 1e-9).unwrap();
            let size: f64 = load.current.iter().map(|i| i.abs()).sum();
            assert!(load.current.iter().sum::<f64>().abs() <= 1e-15 * size);
            let scale: f64 = load.slope.iter().flatten().fold(0., |m, g| g.abs().max(m));
            for j in 0..N - 1 {
                let h = 1e-6;
                let at = |d: f64| {
                    let mut volts = *point;
                    volts[j] += d;
                    model.shunted(&volts, 1e-9).unwrap().current
                };
                let (up, down) = (at(h), at(-h));
                for k in 0..N {
                    let slope = (up[k] - down[k]) / (2. * h);
                    let error = (slope - load.slope[k][j]).abs();
                    assert!(
                        error <= 2e-6 * scale + 1e-15 * size / h,
                        "{point:?} {k} {j}: {slope} {}",
                        load.slope[k][j]
                    );
                }
            }
            for row in load.slope {
                assert!(row.iter().sum::<f64>().abs() <= 1e-14 * scale);
            }
        }
    }

    use crate::semiconductor::*;
    use crate::{
        Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, Time,
    };

    fn room() -> ThermodynamicTemperature {
        ThermodynamicTemperature::from_base(300.)
    }
    fn diode(series: f64) -> DiodeModel {
        let one = Dimensionless::from_base(1.2);
        let junction = JunctionDiode::new(ElectricCurrent::from_base(1e-11), one, room());
        DiodeModel::new(junction.unwrap())
            .with_series(ElectricalImpedance::from_base(series))
            .unwrap()
    }

    #[test]
    fn slopes_are_derivatives() {
        for series in [0., 0.5] {
            check(&diode(series), &[[-3., 0.], [0., 0.], [0.6, 0.], [0.9, 0.]]);
        }
        let (volt, ohm) = (ElectricPotential::from_base, ElectricalImpedance::from_base);
        for crowding in [f64::INFINITY, 1e-4] {
            for polarity in [Polarity::N, Polarity::P] {
                let spec = BipolarSpec {
                    polarity,
                    saturation: ElectricCurrent::from_base(1e-14),
                    early: [volt(60.), volt(9.)],
                    knee: [ElectricCurrent::from_base(0.02); 2],
                    base_resistance: [ohm(90.), ohm(12.)],
                    crowding: ElectricCurrent::from_base(crowding),
                    ..Default::default()
                };
                let sign = if polarity == Polarity::N { 1. } else { -1. };
                let points = [
                    [5., 0.7, 0.68, 0.],
                    [0.1, 0.8, 0.72, 0.],
                    [-4., 0.1, 0.05, 0.],
                    [-0.7, 0.05, 0.02, 0.],
                    [3., 0.901, 0.82, 0.],
                ];
                let points = points.map(|p| p.map(|v| sign * v));
                check(&Bipolar::new(&spec, room()).unwrap(), &points);
            }
        }
        for polarity in [Polarity::N, Polarity::P] {
            let sign = if polarity == Polarity::N { 1. } else { -1. };
            let spec = MosfetSpec {
                polarity,
                threshold: volt(0.7),
                gain: ChannelGain::from_base(3e-3),
                modulation: PerVolt::from_base(0.04),
                body: volt(0.2),
                ..Default::default()
            };
            let points = [
                [2., 1.5, -1., 0.],
                [0.2, 3., 0.3, 0.],
                [-0.4, 1.2, -0.8, 0.],
                [1., 0.1, 0., 0.],
            ];
            let points = points.map(|p| p.map(|v| sign * v));
            check(&Mosfet::new(&spec, room()).unwrap(), &points);
            let spec = PowerMosfetSpec {
                polarity,
                threshold: volt(3.),
                gain: ChannelGain::from_base(30.),
                mobility: PerVolt::from_base(0.02),
                transition: volt(0.1),
                drain_resistance: ohm(5e-3),
                source_resistance: ohm(2e-3),
                ..Default::default()
            };
            let points = [
                [10., 4., 0.],
                [0.1, 10., 0.],
                [-0.6, 0., 0.],
                [-0.3, 8., 0.],
            ];
            let points = points.map(|p| p.map(|v| sign * v));
            check(
                &PowerMosfet::new(&spec, diode(3e-3), room()).unwrap(),
                &points,
            );
        }
    }

    /// The slopes of the charges on the terminals are the derivatives of those of the pairs.
    fn check_charges<M: Model<N>, const N: usize>(model: &M, points: &[[f64; N]]) {
        assert!(M::STORES.len() <= N);
        for point in points {
            let stored = model.stored(point).unwrap();
            let slopes = stored.slope.iter().flatten();
            let scale = slopes.fold(0_f64, |m, c| c.abs().max(m));
            assert!(scale > 0.);
            assert!(
                stored
                    .grain
                    .iter()
                    .zip(stored.charge)
                    .all(|(g, q)| *g >= q.abs())
            );
            for j in 0..N - 1 {
                let h = 1e-5;
                let at = |d: f64| {
                    let mut volts = *point;
                    volts[j] += d;
                    let charge = model.stored(&volts).unwrap().charge;
                    let mut sums = [0.; N];
                    for ([from, to], q) in M::STORES.iter().zip(charge) {
                        sums[*from] += q;
                        sums[*to] -= q;
                    }
                    sums
                };
                let (up, down) = (at(h), at(-h));
                for k in 0..N {
                    let slope = (up[k] - down[k]) / (2. * h);
                    let error = (slope - stored.slope[k][j]).abs();
                    assert!(error <= 1e-5 * scale, "{point:?} {k} {j}: {slope} {error}");
                }
            }
            for row in stored.slope {
                assert!(row.iter().sum::<f64>().abs() <= 1e-14 * scale);
            }
        }
    }

    #[test]
    fn capacitances_are_derivatives_of_charges() {
        let (volt, number) = (ElectricPotential::from_base, Dimensionless::from_base);
        let (farad, second) = (Capacitance::from_base, Time::from_base);
        let layer = |c: f64| DepletionSpec {
            zero_bias: farad(c),
            built_in: volt(0.7),
            grading: number(0.4),
            ..Default::default()
        };
        let charged = |series: f64| {
            let part = diode(series).with_depletion(Depletion::new(&layer(1e-10)).unwrap());
            part.with_transit(second(5e-9)).unwrap()
        };
        check_charges(&charged(0.), &[[-9., 0.], [0.1, 0.], [0.6, 0.]]);
        // Behind a resistance the charge has no value at the terminals.
        assert!(charged(0.5).stored(&[0.1, 0.]).is_none());
        assert_eq!(diode(0.5).stored(&[0.1, 0.]).unwrap().charge, [0.; 2]);
        for polarity in [Polarity::N, Polarity::P] {
            let sign = if polarity == Polarity::N { 1. } else { -1. };
            let spec = BipolarSpec {
                polarity,
                saturation: ElectricCurrent::from_base(1e-14),
                depletion: [layer(8e-12), layer(4e-12)],
                inner_collector: number(0.6),
                transit: [second(3e-10), second(5e-8)],
                transit_growth: number(3.),
                transit_voltage: volt(4.),
                transit_current: ElectricCurrent::from_base(0.02),
                ..Default::default()
            };
            let points = [
                [5., 0.7, 0.68, 0.],
                [0.1, 0.75, 0.7, 0.],
                [3., -1., -1.1, 0.],
            ];
            let points = points.map(|p| p.map(|v| sign * v));
            check_charges(&Bipolar::new(&spec, room()).unwrap(), &points);
            let spec = PowerMosfetSpec {
                polarity,
                gate_source: farad(1e-9),
                gate_drain: [farad(5e-11), farad(2e-9)],
                ..Default::default()
            };
            let part = PowerMosfet::new(&spec, charged(0.1), room()).unwrap();
            let points = [[40., 5., 0.], [1., 3., 0.], [-0.5, 10., 0.]];
            check_charges(part.channel(), &points.map(|p| p.map(|v| sign * v)));
            assert!(part.stored(&[0.; 3]).is_none());
        }
        // EKV 2.6 + Cryo-CMOS Ward-Dutton 4-terminal charge transcapacitances across all regimes
        // (cutoff, weak, moderate, triode, strong saturation, reverse) at 300 K and 4.2 K:
        for (polarity, temp, cryo) in [
            (Polarity::N, 300.15, CryoCmosParams::default()),
            (Polarity::P, 300.15, CryoCmosParams::default()),
            (Polarity::N, 4.2, CryoCmosParams::bulk_si_cryo()),
            (Polarity::P, 4.2, CryoCmosParams::bulk_si_cryo()),
        ] {
            let sign = if polarity == Polarity::N { 1. } else { -1. };
            let spec = EkvSpec {
                polarity,
                oxide_capacitance: farad(80e-15),
                overlap_capacitance: farad(8e-15),
                cryo,
                ..Default::default()
            };
            let ekv = EkvMosfet::new(&spec, ThermodynamicTemperature::from_base(temp))
                .unwrap()
                .with_overlap_capacitances(6e-15, 9e-15)
                .unwrap();
            // Terminal order: [V_DS, V_GS, V_BS, 0].
            let points = [
                [0.8, -0.5, 0.0, 0.0],  // accumulation / cutoff
                [0.5, 0.25, -0.2, 0.0], // weak inversion
                [0.5, 0.65, -0.1, 0.0], // moderate inversion
                [0.05, 1.5, 0.0, 0.0],  // deep triode
                [1.2, 1.5, -0.3, 0.0],  // strong saturation
                [-0.5, 1.2, -0.2, 0.0], // reverse drain-source
            ];
            let signed = points.map(|p| p.map(|v| sign * v));
            check(&ekv, &signed);
            check_charges(&ekv, &signed);
        }
    }

    #[test]
    fn a_limited_step_moves_towards_the_new_voltage() {
        let part = diode(0.);
        let step = |new: f64, old: f64| part.limit([new, 0.], &[old, 0.])[0];
        // Small steps and steps in the blocking direction pass.
        assert_eq!((step(0.61, 0.6), step(-9., 0.6)), (0.61, -9.));
        let near = step(5., 0.6);
        assert!(near > 0.6 && near < 0.8, "{near}");
        let first = step(5., 0.);
        assert!(first > 0. && first < 0.3, "{first}");
        // A step that nothing limits returns the very voltages, also with a reversed drain.
        let reversed = [-0.41, 0.23, -0.07, 0.];
        let part = Mosfet::new(&MosfetSpec::default(), room()).unwrap();
        assert_eq!(part.limit(reversed, &reversed), reversed);
        let part = PowerMosfet::new(&PowerMosfetSpec::default(), diode(0.), room()).unwrap();
        assert_eq!(
            part.limit([-0.41, 0.23, 0.], &[-0.41, 0.23, 0.]),
            [-0.41, 0.23, 0.]
        );
        assert_eq!(gate(9., 0., 3.), 3.5);
        assert_eq!(gate(0., 9., 3.), 2.5);
        assert_eq!((drain(400., 0.), drain(-7., 5.)), (4., -0.5));
    }
}

#[test]
fn check_every_terminal_and_derivative_for_nonfinite_values() {
    fn check<const N: usize>() {
        let values = [f64::MAX; N];
        let slopes = [[-f64::MAX; N]; N];
        assert!(finite(&values, &slopes));
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for i in 0..N {
                let mut v = values;
                v[i] = bad;
                assert!(!finite(&v, &slopes));
                for j in 0..N {
                    let mut s = slopes;
                    s[i][j] = bad;
                    assert!(!finite(&values, &s));
                }
            }
        }
    }
    check::<2>();
    check::<3>();
    check::<4>();
}
