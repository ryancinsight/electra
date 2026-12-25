//! Terminal currents of each device and the limits of one Newton step.
//!
//! Voltages are to the last terminal and in SI base units.
use crate::semiconductor::{Bipolar, DiodeModel, Mosfet, PowerMosfet};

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
    fn branch<const C: usize>(
        &mut self,
        [from, to]: [usize; 2],
        current: f64,
        controls: [([usize; 2], f64); C],
    ) {
        self.current[from] += current;
        self.current[to] -= current;
        for ([plus, minus], conductance) in controls {
            self.slope[from][plus] += conductance;
            self.slope[from][minus] -= conductance;
            self.slope[to][plus] -= conductance;
            self.slope[to][minus] += conductance;
        }
    }

    pub fn is_finite(&self) -> bool {
        let slopes = self.slope.iter().flatten();
        self.current.iter().chain(slopes).all(|x| x.is_finite())
    }
}

/// Static model of a device with `N` terminals.
pub(super) trait Model<const N: usize> {
    /// Pairs of terminals that direct current can connect.
    const PATHS: &'static [[usize; 2]];
    /// Pairs of terminals with a blocking junction. A small conductance beside each keeps a
    /// node between two of them defined.
    const JUNCTIONS: &'static [[usize; 2]];

    /// Currents at terminal voltages, or `None` outside the range of the model.
    fn load(&self, volts: &[f64; N]) -> Option<Load<N>>;
    /// Voltages for the first linearization of a circuit at rest.
    fn start(&self) -> [f64; N];
    /// Voltages closer to the last linearization at `old`, where a step to `new` leaves
    /// the region in which that linearization says something.
    fn limit(&self, new: [f64; N], old: &[f64; N]) -> [f64; N];

    /// Currents with the conductance `shunt` beside each junction.
    fn shunted(&self, volts: &[f64; N], shunt: f64) -> Option<Load<N>> {
        let mut load = self.load(volts)?;
        for &pair in Self::JUNCTIONS {
            let current = shunt * (volts[pair[0]] - volts[pair[1]]);
            load.branch(pair, current, [(pair, shunt)]);
        }
        load.is_finite().then_some(load)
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
    let (slope, critical) = (law[0], critical(law));
    if new <= critical || (new - old).abs() <= 2. * slope {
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

    fn load(&self, volts: &[f64; 2]) -> Option<Load<2>> {
        let [current, conductance] = self.evaluate(volts[0])?;
        let mut load = Load::ZERO;
        load.branch([0, 1], current, [([0, 1], conductance)]);
        Some(load)
    }
    fn start(&self) -> [f64; 2] {
        [critical(self.exponential()), 0.]
    }
    fn limit(&self, new: [f64; 2], old: &[f64; 2]) -> [f64; 2] {
        [self.limited(new[0], old[0]), 0.]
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
        if argument(new) <= critical(law) || (new - old).abs() <= 2. * law[0] {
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

/// Drain, gate, source.
impl Model<3> for PowerMosfet {
    const PATHS: &'static [[usize; 2]] = &[[0, 2]];
    const JUNCTIONS: &'static [[usize; 2]] = &[[2, 0]];

    fn load(&self, volts: &[f64; 3]) -> Option<Load<3>> {
        let [current, gm, gds] = self.evaluate(volts[1], volts[0])?;
        let mut load = Load::ZERO;
        load.branch([0, 2], current, [([1, 2], gm), ([0, 2], gds)]);
        Some(load)
    }
    fn start(&self) -> [f64; 3] {
        [0.; 3]
    }
    fn limit(&self, new: [f64; 3], old: &[f64; 3]) -> [f64; 3] {
        let sign = self.sign();
        let mut v = new.map(|v| sign * v);
        let last = old.map(|v| sign * v);
        [v[0], v[1]] = channel([v[0], v[1]], [last[0], last[1]], self.threshold());
        if v[0] < 0. {
            v[0] = -self.body().limited(-v[0], -last[0]);
        }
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
    use crate::{Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance};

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
