//! Devices with their ratings, and the largest values that a run puts on them.
use super::super::{
    CapacitanceCurve, Capacitor, CircuitError, Diode, Element, Interval, Node, Switch,
    SwitchedNetlist,
    phase::{Row, value},
};
use crate::{
    ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{ModeError, Time},
};
use aequitas::systems::si::quantities::{ElectricCharge, Energy};

/// Limits of a device that a design allows, both as magnitudes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rating {
    /// Voltage across the device.
    pub voltage: ElectricPotential,
    /// Current through it, usually the pulsed one of the data sheet.
    pub current: ElectricCurrent,
    /// Total time in a run for which the current can be higher. A transistor that turns on
    /// against a voltage discharges its own output capacitance within the channel for a
    /// fraction of a nanosecond, which a data sheet leaves out. Zero allows nothing.
    pub spike: Time,
}
impl Rating {
    /// The given shares of both limits, as a derating rule sets them.
    #[must_use]
    pub fn share(self, voltage: f64, current: f64) -> Self {
        Self {
            voltage: ElectricPotential::from_base(voltage * self.voltage.into_base()),
            current: ElectricCurrent::from_base(current * self.current.into_base()),
            ..self
        }
    }
}

/// Data of a field effect transistor that conducts in reverse with its gate off, by its
/// body diode or as a gallium nitride part does.
#[derive(Clone, Debug)]
pub struct TransistorSpec {
    /// Resistance of the channel.
    pub on: ElectricalImpedance,
    /// Current at which the channel saturates.
    pub saturation: ElectricCurrent,
    /// Voltage from source to drain at which it conducts with the gate off.
    pub reverse: ElectricPotential,
    /// Output capacitance over the voltage from drain to source.
    pub capacitance: CapacitanceCurve,
}

/// Parts that [`SwitchedNetlist::transistor`] places.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Transistor {
    /// Channel from drain to source.
    pub channel: Switch,
    /// Reverse conduction from source to drain.
    pub reverse: Diode,
    /// Output capacitance.
    pub charge: Capacitor,
}

/// Physical part: one or more elements between the same two nodes with a common rating.
#[derive(Clone, Debug, PartialEq)]
pub struct Device {
    /// Name in the reports.
    pub name: String,
    /// Limits.
    pub rating: Rating,
    pub(super) ends: [Node; 2],
    /// Elements that carry its current, with their sign.
    pub(super) parts: Vec<(Element, f64)>,
}
impl Device {
    /// Nodes that it joins.
    #[must_use]
    pub fn ends(&self) -> [Node; 2] {
        self.ends
    }
    /// Elements of the device.
    pub fn parts(&self) -> impl Iterator<Item = Element> + '_ {
        self.parts.iter().map(|p| p.0)
    }
}

/// Largest values on one device.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Stress {
    /// Largest magnitude of the voltage.
    pub voltage: ElectricPotential,
    /// Largest magnitude of the current.
    pub current: ElectricCurrent,
    /// Time for which the current was above its rating.
    pub over: Time,
    /// Energy turned into heat.
    pub heat: Energy,
    /// Charge that passed since time zero, in either direction, by the net current of all parts
    /// of the device. A junction diode gives back at most what passed it, so for a device that
    /// is one diode this times the reverse voltage bounds the loss of its recovery, which the
    /// model of a switched circuit leaves out.
    pub charge: ElectricCharge,
}
impl Stress {
    /// Whether both values are within a rating.
    #[must_use]
    pub fn within(&self, rating: &Rating) -> bool {
        self.voltage <= rating.voltage
            && (self.current <= rating.current
                || (rating.spike.into_base() > 0. && self.over <= rating.spike))
    }
}

impl SwitchedNetlist {
    /// Place a transistor: a channel that saturates, reverse conduction with the gate off,
    /// and the output capacitance.
    pub fn transistor(
        &mut self,
        drain: Node,
        source: Node,
        spec: &TransistorSpec,
    ) -> Result<Transistor, CircuitError> {
        Ok(Transistor {
            channel: self.limited_switch(drain, source, spec.on, spec.saturation)?,
            reverse: self.diode(source, drain, spec.reverse, spec.on)?,
            charge: self.nonlinear_capacitor(drain, source, &spec.capacitance)?,
        })
    }

    /// Name a physical part. All elements must join the same two nodes. Leave out its
    /// capacitance: the current of a data sheet is that of the channel.
    pub fn device(
        &self,
        name: impl Into<String>,
        parts: &[Element],
        rating: Rating,
    ) -> Result<Device, CircuitError> {
        let missing = CircuitError::Connection;
        let ends = self.joins(*parts.first().ok_or(missing)?).ok_or(missing)?;
        let parts = parts
            .iter()
            .map(|&part| match self.joins(part) {
                Some(own) if own == ends => Ok((part, 1.)),
                Some([a, b]) if [b, a] == ends => Ok((part, -1.)),
                _ => Err(missing),
            })
            .collect::<Result<_, _>>()?;
        Ok(Device {
            name: name.into(),
            rating,
            ends: ends.map(Node),
            parts,
        })
    }

    /// Nodes of a part, the first one first. `None` for a part of another netlist.
    #[must_use]
    pub fn nodes_of(&self, part: impl Into<Element>) -> Option<[Node; 2]> {
        self.joins(part.into()).map(|ends| ends.map(Node))
    }

    fn joins(&self, part: Element) -> Option<[usize; 2]> {
        match part {
            Element::Resistor(k) => self.resistors.get(k.0).map(|p| p.ends),
            Element::Capacitor(k) => self.capacitors.get(k.0).map(|p| p.ends),
            Element::Inductor(k) => self.inductors.get(k.0).map(|p| p.ends),
            Element::VoltageSource(k) => self.voltages.get(k.0).map(|p| p.ends),
            Element::CurrentSource(k) => self.currents.get(k.0).map(|p| p.ends),
            Element::Switch(k) => self.switches.get(k.0).map(|p| p.ends),
            Element::Diode(k) => self.diodes.get(k.0).map(|p| p.ends),
        }
    }

    /// Switches and diodes that belong to no device, so that no check covers them.
    #[must_use]
    pub fn unrated(&self, devices: &[Device]) -> Vec<Element> {
        let switches = (0..self.switches.len()).map(|k| Element::Switch(Switch(k)));
        let diodes = (0..self.diodes.len()).map(|k| Element::Diode(Diode(k)));
        switches
            .chain(diodes)
            .filter(|part| !devices.iter().any(|d| d.parts().any(|p| p == *part)))
            .collect()
    }
}

/// Collects the largest voltage and current of every device over the intervals of a run.
///
/// Inside an interval it follows the exact solution. It halves its step until the curve
/// between two instants agrees with their values and slopes to 1e-4 of the largest value,
/// and takes the peak from there.
///
/// ```
/// # use electra_circuit::{ElectricCurrent, ElectricPotential, ElectricalImpedance};
/// # use electra_circuit::transient::{Capacitance, Inductance, Time};
/// # use electra_circuit::transient::circuit::{GROUND, SwitchedNetlist};
/// use electra_circuit::transient::circuit::qualify::{Rating, Watch};
/// // 1 A in 1 uH rings against 100 pF once the switch opens: 100 V.
/// let mut net = SwitchedNetlist::new();
/// let node = net.node();
/// let coil = net.inductor(node, GROUND, Inductance::from_base(1e-6))?;
/// net.capacitor(node, GROUND, Capacitance::from_base(100e-12))?;
/// let switch = net.switch(node, GROUND, ElectricalImpedance::from_base(0.1))?;
/// let rating = Rating {
///     voltage: ElectricPotential::from_base(80.),
///     current: ElectricCurrent::from_base(2.),
///     spike: Time::default(),
/// };
/// let device = net.device("Q1", &[switch.into()], rating)?;
/// let circuit = net.prepare::<2>()?;
/// let mut state = circuit.rest();
/// circuit.set_current(&mut state, coil, ElectricCurrent::from_base(1.))?;
///
/// let devices = [device];
/// let mut watch = Watch::new(&devices, Time::from_base(2e-9));
/// let mut run = circuit.run(state)?;
/// let mut result = Ok(());
/// run.advance(&circuit.gates(&[]), Time::from_base(60e-9), |interval| {
///     result = result.and(watch.add(&interval));
/// })?;
/// result?;
/// assert!((watch.stress()[0].voltage.into_base() - 100.).abs() < 1e-3);
/// assert!(!watch.stress()[0].within(&rating));
/// # Ok::<(), electra_circuit::transient::circuit::CircuitError>(())
/// ```
#[derive(Clone, Debug)]
pub struct Watch<'a> {
    devices: &'a [Device],
    step: Time,
    stress: Vec<Stress>,
}

/// Part of the curve of one output between two instants.
#[derive(Clone, Copy)]
pub(super) struct Piece {
    /// Length in seconds.
    pub(super) length: f64,
    /// Values at both ends.
    pub(super) ends: [f64; 2],
    /// Slopes there times the length.
    slopes: [f64; 2],
}
impl Piece {
    /// Value of the cubic at a share `t` of the length.
    fn at(&self, t: f64) -> f64 {
        let ([y, _], [a, b, c]) = (self.ends, self.slope());
        y + t * (c + t * (0.5 * b + t * a / 3.))
    }

    /// Slope of the cubic, `a t^2 + b t + c`.
    fn slope(&self) -> [f64; 3] {
        let (y, d) = (self.ends, self.slopes);
        let rise = y[1] - y[0];
        [
            3. * (d[0] + d[1] - 2. * rise),
            2. * (3. * rise - 2. * d[0] - d[1]),
            d[0],
        ]
    }

    /// Largest magnitude of the slope of the cubic, per second.
    pub(super) fn steepest(&self) -> f64 {
        let [a, b, c] = self.slope();
        let middle = -0.5 * b / a;
        let middle = if middle > 0. && middle < 1. {
            middle
        } else {
            0.
        };
        let slope = |t: f64| (c + t * (b + t * a)).abs();
        slope(0.).max(slope(1.)).max(slope(middle)) / self.length
    }

    /// Shares of the length at which the cubic turns, in order, with both ends.
    fn turns(&self) -> [f64; 4] {
        let [a, b, c] = self.slope();
        let root = (b * b - 4. * a * c).max(0.).sqrt();
        let q = -0.5 * (b + root.copysign(b));
        // One outside, or not a number, counts as an end.
        let [s, t] = [q / a, c / q].map(|t| if t > 0. && t < 1. { t } else { 0. });
        [0., s.min(t), s.max(t), 1.]
    }

    /// Least and largest value of the cubic.
    pub(super) fn extremes(&self) -> [f64; 2] {
        let values = self.turns().map(|t| self.at(t));
        let ends = [f64::INFINITY, f64::NEG_INFINITY];
        let values = values.into_iter().chain(self.ends);
        values.fold(ends, |[low, high], y| [low.min(y), high.max(y)])
    }

    /// Integral of the magnitude of the cubic over its length.
    fn passed(&self) -> f64 {
        let ([y, _], [a, b, c]) = (self.ends, self.slope());
        let sum = |t: f64| t * (y + t * (0.5 * c + t * (b / 6. + t * a / 12.)));
        // The cubic crosses zero at most once between two turns.
        let turns = self.turns();
        let parts = turns.windows(2).map(|w| {
            let up = self.at(w[0]) > 0.;
            let [mut low, mut high] = [w[0], w[1]];
            if up != (self.at(high) > 0.) {
                for _ in 0..40 {
                    let middle = 0.5 * (low + high);
                    *(if (self.at(middle) > 0.) == up {
                        &mut low
                    } else {
                        &mut high
                    }) = middle;
                }
            }
            (sum(high) - sum(w[0])).abs() + (sum(w[1]) - sum(high)).abs()
        });
        self.length * parts.sum::<f64>()
    }

    /// Time for which the magnitude of the cubic is above a limit.
    fn above(&self, limit: f64) -> f64 {
        // The cubic crosses a level at most once between two turns.
        let time = |sign: f64| -> f64 {
            let over = |t: f64| sign * self.at(t) - limit > 0.;
            let turns = self.turns();
            let parts = turns.windows(2).map(|w| match [over(w[0]), over(w[1])] {
                [false, false] => 0.,
                [true, true] => w[1] - w[0],
                [first, _] => {
                    let [mut inside, mut outside] = if first { [w[0], w[1]] } else { [w[1], w[0]] };
                    for _ in 0..40 {
                        let middle = 0.5 * (inside + outside);
                        *(if over(middle) {
                            &mut inside
                        } else {
                            &mut outside
                        }) = middle;
                    }
                    (inside - if first { w[0] } else { w[1] }).abs()
                }
            });
            parts.sum()
        };
        self.length * (time(1.) + time(-1.))
    }
}

/// Part of the largest value to which a cubic has to meet the curve.
const CLOSE: f64 = 1e-4;
/// Part of the terms of an output that counts as its value at least.
const REST: f64 = 1e-5;
/// Largest number of halvings of a step.
const HALVINGS: u32 = 40;

/// Follow some outputs over an interval in pieces that a cubic describes. `each` receives the
/// place of the output and the piece.
pub(super) fn follow<const N: usize>(
    interval: &Interval<'_, N>,
    outputs: &[Row<N>],
    step: Time,
    mut each: impl FnMut(usize, Piece),
) -> Result<(), CircuitError> {
    let step_s = step.into_base();
    if !(step_s.is_finite() && step_s > 0.) {
        return Err(CircuitError::Mode(ModeError::Interval));
    }
    if outputs.is_empty() {
        return Ok(());
    }
    let duration = interval.duration.into_base();
    let parts = (duration / step_s).ceil().max(1.);
    if parts.is_nan() || parts > 1e7 {
        return Err(CircuitError::Events);
    }
    // Values and slopes at an instant, in a buffer that comes back.
    let mut spare: Vec<Vec<[f64; 2]>> = Vec::new();
    let sample = |at: f64, spare: &mut Vec<Vec<[f64; 2]>>| -> Result<_, CircuitError> {
        let state = interval.state(Time::from_base(at))?.values;
        let rate = interval.phase.mode().rate(&state);
        let both = |(w, offset): &Row<N>| [value(w, *offset, &state), value(w, 0., &rate)];
        let mut values = spare.pop().unwrap_or_default();
        values.clear();
        values.extend(outputs.iter().map(both));
        Ok(values)
    };
    let piece = |a: [f64; 2], b: [f64; 2], length: f64| Piece {
        length,
        ends: [a[0], b[0]],
        slopes: [a[1] * length, b[1] * length],
    };
    let mut before = sample(0., &mut spare)?;
    // Largest value of each output. One that is the small rest of large terms counts as at
    // least `REST` of them, so that its rounding is not followed.
    let terms = |(w, offset): &Row<N>| -> f64 {
        let terms = w
            .iter()
            .zip(&interval.start.values)
            .map(|(w, x)| (w * x).abs());
        terms.sum::<f64>() + offset.abs()
    };
    let mut size: Vec<f64> = outputs.iter().map(|o| REST * terms(o)).collect();
    // A fast part of the solution can decay before the first step ends, so that neither its end
    // nor its middle shows it. The first steps grow from the shortest time constant.
    let rows = interval.phase.equations.0.iter();
    let fastest = rows
        .map(|row| row.iter().map(|a| a.abs()).sum())
        .fold(0., f64::max);
    let first = duration / parts;
    let growing = (first * fastest)
        .log2()
        .ceil()
        .clamp(0., f64::from(HALVINGS)) as i32;
    let ends = (1..=growing).rev().map(|k| first * 0.5_f64.powi(k));
    let ends = ends.chain((1..=parts as u64).map(|k| k as f64 * duration / parts));
    let mut from = 0.;
    let mut open = Vec::new();
    for to in ends {
        open.push((from, to, sample(to, &mut spare)?, 0));
        from = to;
        // Pieces from left to right. `before` is the sample at the start of the next one.
        while let Some((from, to, right, depth)) = open.pop() {
            let middle = sample(0.5 * (from + to), &mut spare)?;
            let mut good = true;
            for (n, size) in size.iter_mut().enumerate() {
                *size = size.max(right[n][0].abs()).max(middle[n][0].abs());
                let whole = piece(before[n], right[n], to - from);
                good &= (whole.at(0.5) - middle[n][0]).abs() <= CLOSE * *size;
            }
            if good || depth == HALVINGS {
                for n in 0..outputs.len() {
                    each(n, piece(before[n], middle[n], 0.5 * (to - from)));
                    each(n, piece(middle[n], right[n], 0.5 * (to - from)));
                }
                spare.push(middle);
                spare.push(std::mem::replace(&mut before, right));
            } else {
                let half = 0.5 * (from + to);
                open.push((half, to, right, depth + 1));
                open.push((from, half, middle, depth + 1));
            }
        }
    }
    Ok(())
}

impl<'a> Watch<'a> {
    /// Watch some devices. The step has to be shorter than half a period of the fastest
    /// ringing; it gets shorter by itself where that is needed.
    #[must_use]
    pub fn new(devices: &'a [Device], step: Time) -> Self {
        Self {
            devices,
            step,
            stress: vec![Stress::default(); devices.len()],
        }
    }

    /// Largest values so far, in the order of the devices.
    #[must_use]
    pub fn stress(&self) -> &[Stress] {
        &self.stress
    }

    /// Take up one interval of a run of the netlist that the devices came from.
    pub fn add<const STATES: usize>(
        &mut self,
        interval: &Interval<'_, STATES>,
    ) -> Result<(), CircuitError> {
        let phase = &interval.phase;
        // Voltage and current of each device.
        let mut outputs = Vec::with_capacity(2 * self.devices.len());
        for (device, stress) in self.devices.iter().zip(&mut self.stress) {
            let voltage = phase.voltage(device.ends[0], device.ends[1])?;
            let mut current = ([0.; STATES], 0.);
            for &(part, sign) in &device.parts {
                let own = phase.current(part)?;
                for (sum, w) in current.0.iter_mut().zip(own.weight()) {
                    *sum += sign * w;
                }
                current.1 += sign * own.offset();
                stress.heat += interval.energy(part)?;
            }
            outputs.extend([(*voltage.weight(), voltage.offset()), current]);
        }
        let (devices, stress) = (self.devices, &mut self.stress);
        follow(interval, &outputs, self.step, |n, piece| {
            let [low, high] = piece.extremes();
            let most = high.max(-low);
            let stress = &mut stress[n / 2];
            if n % 2 == 0 {
                stress.voltage = stress.voltage.max(ElectricPotential::from_base(most));
                return;
            }
            stress.current = stress.current.max(ElectricCurrent::from_base(most));
            stress.charge += ElectricCharge::from_base(piece.passed());
            let limit = devices[n / 2].rating.current.into_base();
            if most > limit {
                stress.over += Time::from_base(piece.above(limit));
            }
        })
    }
}
