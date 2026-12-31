//! Voltage against which each switch closes, and how much it moves around that instant.
use super::{
    super::{
        CircuitError, Conduction, GROUND, Node, Run, Switch, SwitchedCircuit, netlist::Groups,
        phase::Row,
    },
    Timeline, Wiring,
    stress::{Piece, follow},
};
use crate::{
    ElectricPotential,
    transient::{ModeError, Time},
};

/// Parts of a span in which the voltage is followed.
const PARTS: f64 = 16.;

/// How far the instant of a closing can move against the voltage of its node.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Drift {
    /// Error of the driver.
    pub edge: Time,
    /// Relative error of the period of a ring, which is half of that of its inductance or
    /// capacitance. It counts from the last edge of a switch at the same node before the closing.
    pub ring: f64,
}

/// Magnitude of the voltage across a switch at the instant at which it turns on.
///
/// The charge of the node behind an open switch often rings. The switch then closes against
/// little or much of this voltage, depending on the phase, and each closing turns the
/// energy of the difference into heat. A nominal run shows one phase only. The tolerance of an
/// inductor, of a capacitance or of a driver gives another one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Closing {
    /// The switch.
    pub switch: Switch,
    /// Instant of the pattern. Of a periodic pattern it lies within the first period.
    pub at: Time,
    /// Time by which it can move, from the [`Drift`].
    pub span: Time,
    /// Voltage just before.
    pub voltage: ElectricPotential,
    /// Least and largest voltage that the switch would meet if it closed up to the span
    /// earlier or later. The largest is infinite if a coil would be left without a path.
    pub range: [ElectricPotential; 2],
}
impl Closing {
    /// Largest difference between the voltage and one within the span.
    #[must_use]
    pub fn change(&self) -> ElectricPotential {
        let [low, high] = self.range;
        if high.into_base().is_infinite() {
            return high;
        }
        (self.voltage - low).max(high - self.voltage)
    }
}

/// Least and largest magnitude of a voltage over some pieces of its curve.
#[derive(Clone, Copy)]
struct Seen {
    range: [f64; 2],
    first: f64,
    last: f64,
}
impl Seen {
    fn with(seen: Option<Self>, piece: &Piece) -> Self {
        let [low, high] = piece.extremes();
        let least = if low <= 0. && high >= 0. {
            0.
        } else {
            low.abs().min(high.abs())
        };
        let own = Self {
            range: [least, low.abs().max(high.abs())],
            first: piece.ends[0].abs(),
            last: piece.ends[1].abs(),
        };
        seen.map_or(own, |seen| Self {
            range: seen.joined(own.range),
            last: own.last,
            ..seen
        })
    }
    fn joined(&self, [low, high]: [f64; 2]) -> [f64; 2] {
        [self.range[0].min(low), self.range[1].max(high)]
    }
}

/// One closing of the pattern before its voltage is known.
struct Edge {
    switch: Switch,
    at: Time,
    /// Instant of the run, in seconds.
    now: f64,
    /// In seconds.
    span: f64,
    /// Voltage since the start of the span, as long as the switch is open.
    seen: Option<Seen>,
}

/// Advance a run and hand every piece of the voltages between the given nodes to `each`.
pub(super) fn watch<'a, const STATES: usize>(
    run: &mut Run<'a, STATES>,
    gates: &Conduction,
    duration: Time,
    ends: &[[Node; 2]],
    step: Time,
    mut each: impl FnMut(usize, &Piece),
) -> Result<(), CircuitError> {
    if ends.is_empty() {
        return run.advance(gates, duration, |_| {});
    }
    let mut result = Ok(());
    let mut rows: Vec<Row<STATES>> = Vec::with_capacity(ends.len());
    let ended = run.advance(gates, duration, |interval| {
        if result.is_err() {
            return;
        }
        rows.clear();
        for &[a, b] in ends {
            match interval.phase.voltage(a, b) {
                Ok(output) => rows.push((*output.weight(), output.offset())),
                Err(error) => {
                    result = Err(error);
                    return;
                }
            }
        }
        result = follow(&interval, &rows, step, |n, piece| each(n, &piece));
    });
    result.and(ended)
}

impl<const STATES: usize> SwitchedCircuit<STATES> {
    /// Voltage against which each switch closes in a gate pattern, and its range within the
    /// time by which the instant can move. A ring that began five periods of 25 ns before the
    /// closing moves by 6 ns against it if its inductor is off by a tenth.
    ///
    /// `start` is the state at time zero. For a periodic pattern it has to be the steady one,
    /// for example of [`Self::periodic`]. A window of a pattern that runs once and begins
    /// before zero has no closing. What comes after an edge is a run in which only this
    /// switch stays open, also beyond the end of its pulse.
    ///
    /// ```
    /// # use electra_circuit::{ElectricPotential, ElectricalImpedance};
    /// # use electra_circuit::transient::{Capacitance, Inductance, Time};
    /// use electra_circuit::transient::circuit::{GROUND, SwitchedNetlist};
    /// use electra_circuit::transient::circuit::qualify::{Drift, Timeline, Window};
    /// // 10 V on 100 pF ring in 1 uH: a period of 62.8 ns. The switch closes at the first zero.
    /// let ns = |t: f64| Time::from_base(t * 1e-9);
    /// let mut net = SwitchedNetlist::new();
    /// let node = net.node();
    /// net.inductor(node, GROUND, Inductance::from_base(1e-6))?;
    /// let charge = net.capacitor(node, GROUND, Capacitance::from_base(100e-12))?;
    /// let switch = net.switch(node, GROUND, ElectricalImpedance::from_base(1.))?;
    /// let gates = Timeline::new(&[Window { switch, on: ns(15.708), off: ns(30.) }])?;
    /// let circuit = net.prepare::<2>()?;
    /// let mut start = circuit.rest();
    /// circuit.set_voltage(&mut start, charge, ElectricPotential::from_base(10.))?;
    ///
    /// let drift = Drift { edge: ns(5.236), ring: 0. };
    /// let closing = circuit.closings(&gates, start, drift)?[0];
    /// assert!(closing.voltage.into_base() < 1e-3);
    /// // A twelfth of a period earlier or later it is half of the peak.
    /// assert!((closing.change().into_base() - 5.).abs() < 1e-2);
    /// # Ok::<(), electra_circuit::transient::circuit::CircuitError>(())
    /// ```
    pub fn closings(
        &self,
        gates: &Timeline,
        start: crate::transient::circuit::CircuitState<STATES>,
        drift: Drift,
    ) -> Result<Vec<Closing>, CircuitError> {
        let (fixed, share) = (drift.edge.into_base(), drift.ring);
        if !(fixed > 0. && fixed.is_finite() && share >= 0. && share.is_finite()) {
            return Err(ModeError::Interval.into());
        }
        let count = self.parts.switches.len();
        if gates.windows().iter().any(|w| w.switch.0 >= count) {
            return Err(CircuitError::Connection);
        }
        let steps = gates.steps();
        // The first period of a periodic pattern only fills the past of its first edges.
        let turns = if gates.is_periodic() { 2 } else { 1 };
        let walk = || (0..turns).flat_map(|turn| (0..steps.len()).map(move |n| (turn, n)));
        let mut edges: Vec<Edge> = Vec::new();
        let (mut now, mut at) = (0., Time::default());
        // What is on before time zero does not close there.
        let first = gates.closed(at);
        // Instant of the last edge and the time from the one before. The start of a period is no
        // edge by itself, and edges within rounding are one instant.
        let nets = self.nets();
        let (mut last, mut since) = (vec![0.; count], vec![0.; count]);
        // The time of a pattern that runs once counts from zero: two instants are the same only
        // within its rounding error, however long the pattern is. In a periodic one an edge can
        // lie on either side of the period, and a share of the period or step decides.
        let same_instant = |time: f64, share: f64| match turns {
            1 => share.min(8. * f64::EPSILON * time),
            _ => share,
        };
        // One turn of the pattern: `end` counts every period.
        let turn: f64 = steps.iter().map(|step| step.1.into_base()).sum();
        let near = 1e-9 * turn;
        for (turn, n) in walk() {
            if n == 0 {
                at = Time::default();
            }
            let before = match n {
                0 if turn == 0 => &first,
                0 => &steps[steps.len() - 1].0,
                _ => &steps[n - 1].0,
            };
            let changed: Vec<usize> = (0..count)
                .filter(|&k| before.contains(&Switch(k)) != steps[n].0.contains(&Switch(k)))
                .collect();
            for k in 0..count {
                let beside = |j: &usize| *j == k || (nets[k].is_some() && nets[*j] == nets[k]);
                if changed.iter().any(beside) && now - last[k] > same_instant(now, near) {
                    since[k] = now - last[k];
                    last[k] = now;
                }
            }
            let new = |s: &&Switch| !before.contains(s);
            // Of a periodic pattern the last period counts.
            for &switch in steps[n].0.iter().filter(new).filter(|_| turn + 1 == turns) {
                edges.push(Edge {
                    switch,
                    at,
                    now,
                    span: fixed + share * since[switch.0],
                    seen: None,
                });
            }
            now += steps[n].1.into_base();
            at += steps[n].1;
        }
        let mut closings = Vec::with_capacity(edges.len());
        let mut run = self.run(start)?;
        now = 0.;
        // First edge that has not come yet.
        let mut next = 0;
        for (_, n) in walk() {
            let (closed, duration) = &steps[n];
            while let Some(edge) = edges.get(next).filter(|e| e.now <= now) {
                closings.push(self.closing(edge, &steps, n, turns == 2, *run.state())?);
                next += 1;
            }
            let pattern = self.gates(closed);
            let end = now + duration.into_base();
            while now < end {
                // A piece begins where the span of an edge begins.
                let begins = edges[next..].iter().map(|e| e.now - e.span);
                let same = same_instant(end, 1e-9 * (end - now));
                let to = begins.filter(|t| *t > now + same).fold(end, f64::min);
                let to = if to > end - same { end } else { to };
                let mut own = Vec::new();
                let mut step = f64::INFINITY;
                for (k, edge) in edges.iter_mut().enumerate().skip(next) {
                    if edge.now - edge.span > now + same {
                        continue;
                    }
                    if closed.contains(&edge.switch) {
                        edge.seen = None;
                    } else {
                        own.push(k);
                        step = step.min(edge.span / PARTS);
                    }
                }
                let ends: Vec<[Node; 2]> = own
                    .iter()
                    .filter_map(|&k| self.parts.nodes_of(edges[k].switch))
                    .collect();
                let (part, step) = (Time::from_base(to - now), Time::from_base(step));
                watch(&mut run, &pattern, part, &ends, step, |k, piece| {
                    let seen = &mut edges[own[k]].seen;
                    *seen = Some(Seen::with(*seen, piece));
                })?;
                now = to;
            }
        }
        Ok(closings)
    }

    /// Net of each switch: the nodes that switches, diodes and wires join without a coil and
    /// without passing a supply. `None` between two supplies.
    fn nets(&self) -> Vec<Option<usize>> {
        let (net, wiring) = (&self.parts, Wiring::default());
        let least = wiring.resistance.into_base().recip();
        let mut wires = Groups::new(net.nodes + 1);
        for part in net
            .resistors
            .iter()
            .filter(|r| r.value.into_base() >= least)
        {
            wires.join(part.ends);
        }
        for part in net
            .inductors
            .iter()
            .filter(|l| l.value <= wiring.inductance)
        {
            wires.join(part.ends);
        }
        let sources = net.voltages.iter().flat_map(|v| v.ends);
        let held: Vec<usize> = sources.chain([GROUND.0]).map(|n| wires.of(n)).collect();
        let mut free = |n: usize| Some(wires.of(n)).filter(|n| !held.contains(n));
        let switches: Vec<_> = net.switches.iter().map(|s| s.ends.map(&mut free)).collect();
        let diodes: Vec<_> = net.diodes.iter().map(|d| d.ends.map(&mut free)).collect();
        let mut joined = Groups::new(net.nodes + 1);
        for ends in switches.iter().chain(&diodes) {
            if let [Some(a), Some(b)] = *ends {
                joined.join([a, b]);
            }
        }
        let of = |[a, b]: &[Option<usize>; 2]| a.or(*b).map(|n| joined.of(n));
        switches.iter().map(of).collect()
    }

    /// The closing of an edge at the start of step `first`, from what was seen before it and a
    /// run in which its switch stays open.
    fn closing(
        &self,
        edge: &Edge,
        steps: &[(Vec<Switch>, Time)],
        first: usize,
        periodic: bool,
        state: crate::transient::circuit::CircuitState<STATES>,
    ) -> Result<Closing, CircuitError> {
        let ends = self.parts.nodes_of(edge.switch);
        let ends = [ends.ok_or(CircuitError::Connection)?];
        let step = Time::from_base(edge.span / PARTS);
        let mut later: Option<Seen> = None;
        let mut run = self.run(state)?;
        let mut left = edge.span;
        let mut interrupted = false;
        let after = steps[first..].iter();
        let again = if periodic { steps } else { &[] }.iter().cycle();
        for (closed, duration) in after.chain(again) {
            if left <= 0. {
                break;
            }
            let others = closed.iter().copied().filter(|s| *s != edge.switch);
            let pattern = self.gates(&others.collect::<Vec<_>>());
            let duration = duration.into_base().min(left);
            let part = Time::from_base(duration);
            match watch(&mut run, &pattern, part, &ends, step, |_, piece| {
                later = Some(Seen::with(later, piece));
            }) {
                Err(CircuitError::InterruptedCurrent) => {
                    interrupted = true;
                    break;
                }
                other => other?,
            }
            left -= duration;
        }
        // A switch that closes at the start of the run has no past.
        let voltage = match (&edge.seen, &later) {
            (Some(before), _) => before.last,
            (None, Some(later)) => later.first,
            (None, None) => {
                if interrupted {
                    f64::INFINITY
                } else {
                    0.
                }
            }
        };
        let mut range = match (&edge.seen, &later) {
            (Some(before), Some(later)) => before.joined(later.range),
            (Some(before), None) => before.range,
            (None, Some(later)) => later.range,
            (None, None) => [0., 0.],
        };
        if interrupted {
            range[1] = f64::INFINITY;
        }
        let low = if voltage.is_finite() {
            range[0].min(voltage)
        } else {
            range[0]
        };
        let high = range[1].max(voltage);
        Ok(Closing {
            switch: edge.switch,
            at: edge.at,
            span: Time::from_base(edge.span),
            voltage: ElectricPotential::from_base(voltage),
            range: [low, high].map(ElectricPotential::from_base),
        })
    }
}
