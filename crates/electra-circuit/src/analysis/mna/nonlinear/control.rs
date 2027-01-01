//! Controllers that act on a circuit while a transient runs.
use super::NonlinearError;
use crate::{Circuit, ElectricCurrent, ElectricPotential, Element, Time, TranSignal};

/// Rounding of a signal over the largest voltage that it comes from, and over its allowed error.
pub(super) const SLACK: [f64; 2] = [1e-12, 1e-3];
/// Most changes of comparators within a part of the longest step.
const CHANGES: usize = 1_000_000;
const PART: f64 = 1. / 16.;

/// Logic that reads comparators and drives voltage sources during a transient.
///
/// The run stops where a comparator changes and where the controller has an event of its own, and
/// calls [`act`](Self::act) there. Steps in between are as long as the accuracy allows.
pub trait Controller {
    /// Time of the next event that does not come from a comparator. It has to be later than the
    /// last time given to [`act`](Self::act).
    fn next_event(&mut self) -> Option<Time>;

    /// React at `now`, first at time zero. `above` has one value for each comparator: whether its
    /// signal is above, and `None` if it has been between the two levels since the start.
    ///
    /// # Errors
    ///
    /// A message ends the run with [`NonlinearError::Source`] at this instant.
    fn act(
        &mut self,
        now: Time,
        above: &[Option<bool>],
        outputs: &mut Outputs<'_>,
    ) -> Result<(), String>;
}

/// Signal with two levels. It counts as above from `high` on until it falls below `low`. A signal
/// that settles at a level counts as there, whatever its rounding.
#[derive(Clone, Debug)]
pub struct Comparator {
    signal: TranSignal,
    low: f64,
    high: f64,
}

impl Comparator {
    /// Voltage from `plus` to `minus`. With equal levels there is no hysteresis.
    pub fn voltage(
        plus: impl Into<String>,
        minus: impl Into<String>,
        low: ElectricPotential,
        high: ElectricPotential,
    ) -> Self {
        Self {
            signal: TranSignal::VoltageDiff(plus.into(), minus.into()),
            low: low.into_base(),
            high: high.into_base(),
        }
    }

    /// Current through a voltage source, an inductor, or a controlled source of voltage.
    pub fn current(part: impl Into<String>, low: ElectricCurrent, high: ElectricCurrent) -> Self {
        Self {
            signal: TranSignal::Current(part.into()),
            low: low.into_base(),
            high: high.into_base(),
        }
    }
}

/// What a controller is connected to.
pub struct Control<'c> {
    /// What it reads.
    pub comparators: &'c [Comparator],
    /// Names of the voltage sources that it drives. They begin with their direct voltage.
    pub sources: &'c [&'c str],
    /// The controller itself.
    pub controller: &'c mut dyn Controller,
    /// Signals to keep in the samples, or all of them.
    pub signals: Option<&'c [TranSignal]>,
}

/// Voltage of a source that goes from one value to the next in a straight line.
pub(super) struct Ramp {
    part: usize,
    from: f64,
    to: f64,
    start: f64,
    end: f64,
}

impl Ramp {
    fn at(&self, t: f64) -> f64 {
        if t >= self.end {
            self.to
        } else if t <= self.start {
            self.from
        } else {
            let part = (t - self.start) / (self.end - self.start);
            (self.to - self.from).mul_add(part, self.from)
        }
    }
}

/// Sources of a [`Controller`].
pub struct Outputs<'r> {
    ramps: &'r mut [Ramp],
    now: f64,
    /// Shortest ramp that the run can follow.
    least: f64,
    changed: bool,
    refused: Option<String>,
}

impl Outputs<'_> {
    /// Move source number `source` of [`Control::sources`] from its present voltage to another one
    /// along a straight line. The times are those for a lower and for a higher voltage. This
    /// replaces a line that has not ended.
    ///
    /// To ask again for the voltage to which the source is on its way changes nothing, also with
    /// other times.
    ///
    /// A line that the run cannot follow ends it: one without length, or shorter than some 1e-9
    /// of the longest step.
    pub fn ramp(&mut self, source: usize, to: ElectricPotential, [fall, rise]: [Time; 2]) {
        let to = to.into_base();
        let Some(ramp) = self.ramps.get_mut(source) else {
            self.refused = Some(format!("the controller has no source number {source}"));
            return;
        };
        let over = if to < ramp.at(self.now) { fall } else { rise };
        let over = over.into_base();
        if !(to.is_finite() && over.is_finite() && over >= self.least) {
            self.refused = Some(format!(
                "the controller asks for a line to {to} V within {over} s"
            ));
            return;
        }
        if ramp.to == to {
            // It is there already or on its way.
            return;
        }
        *ramp = Ramp {
            part: ramp.part,
            from: ramp.at(self.now),
            to,
            start: self.now,
            end: self.now + over,
        };
        self.changed = true;
    }
}

/// Where the value of a signal is found.
#[derive(Clone, Copy)]
pub(super) enum Place {
    Nodes(usize, usize),
    Part(usize),
}

pub(super) struct Watch {
    pub place: Place,
    low: f64,
    high: f64,
}

impl Watch {
    /// Side of a value, or `None` between the levels. Once above, a value has to fall below `low`.
    /// One that is meant to be at a level can be less by its rounding.
    pub fn state(&self, above: Option<bool>, value: f64, rounding: f64) -> Option<bool> {
        let value = value + rounding;
        match above {
            Some(true) => (value < self.low).then_some(false),
            Some(false) => (value >= self.high).then_some(true),
            None if value >= self.high => Some(true),
            None => (value < self.low).then_some(false),
        }
    }

    /// Heights of a value over the levels that it has not passed yet, in the direction of each.
    pub fn open(&self, above: Option<bool>) -> impl Iterator<Item = impl Fn(f64) -> f64> {
        let rise = (above != Some(true)).then_some((1., self.high));
        let fall = (above != Some(false)).then_some((-1., self.low));
        let both = rise.into_iter().chain(fall);
        both.map(|(sign, level)| move |value: f64| sign * (value - level))
    }
}

/// A controller within a run.
pub(super) struct Pilot<'c> {
    controller: &'c mut dyn Controller,
    pub watches: Vec<Watch>,
    pub above: Vec<Option<bool>>,
    ramps: Vec<Ramp>,
    /// Time of the last call, and of the next event.
    latest: f64,
    next: f64,
    /// Changes of comparators since this time.
    changes: (usize, f64),
}

impl<'c> Pilot<'c> {
    /// Find the signals and sources in the circuit.
    pub fn new(circuit: &Circuit, control: Control<'c>) -> Result<Self, NonlinearError> {
        let wrong = |text: String| NonlinearError::Source(text);
        let mut watches = Vec::with_capacity(control.comparators.len());
        for Comparator { signal, low, high } in control.comparators {
            let name = signal.display_name();
            let place = place(circuit, signal)
                .ok_or_else(|| wrong(format!("no signal {name} for a comparator")))?;
            let (low, high) = (*low, *high);
            if !(low.is_finite() && high.is_finite() && low <= high) {
                return Err(wrong(format!(
                    "the comparator of {name} needs a low level that is not above the high one"
                )));
            }

            watches.push(Watch { place, low, high });
        }
        let mut ramps: Vec<Ramp> = Vec::with_capacity(control.sources.len());
        for name in control.sources {
            let part = part(circuit, name);
            let volts = part.and_then(|at| match circuit.parts[at] {
                crate::Part {
                    element: Element::Voltage { volts },
                    waveform: None,
                    ..
                } => Some(volts.into_base()),
                _ => None,
            });
            let (Some(part), Some(volts)) = (part, volts) else {
                return Err(wrong(format!(
                    "a controller cannot drive {name}, it needs a voltage source with a direct voltage"
                )));
            };
            if ramps.iter().any(|ramp| ramp.part == part) {
                return Err(wrong(format!("{name} is twice among the driven sources")));
            }
            ramps.push(Ramp {
                part,
                from: volts,
                to: volts,
                start: 0.,
                end: 0.,
            });
        }
        Ok(Self {
            controller: control.controller,
            above: vec![None; watches.len()],
            watches,
            ramps,
            latest: 0.,
            next: f64::INFINITY,
            changes: (0, 0.),
        })
    }

    /// The same for a shorter time. Only its controller keeps the compiler from seeing this.
    pub fn shorter<'s>(self) -> Pilot<'s>
    where
        'c: 's,
    {
        Pilot {
            controller: self.controller,
            watches: self.watches,
            above: self.above,
            ramps: self.ramps,
            latest: self.latest,
            next: self.next,
            changes: self.changes,
        }
    }

    /// Put the sources at their voltages at `t`.
    pub fn apply(&self, circuit: &mut Circuit, t: f64) {
        for ramp in &self.ramps {
            let volts = ElectricPotential::from_base(ramp.at(t));
            circuit.parts[ramp.part].element = Element::Voltage { volts };
        }
    }

    /// Next time after `t` at which a ramp ends or the controller has an event.
    pub fn due(&self, t: f64) -> f64 {
        let ends = self.ramps.iter().map(|ramp| ramp.end);
        ends.filter(|end| *end > t).fold(self.next, f64::min)
    }

    /// Whether a ramp ends closer to `t` than `least`.
    pub fn ends_near(&self, t: f64, least: f64) -> bool {
        let mut ramps = self.ramps.iter().filter(|ramp| ramp.end > 0.);
        ramps.any(|ramp| (ramp.end - t).abs() <= least)
    }

    /// Whether the controller has an event up to `t`.
    pub fn is_due(&self, t: f64) -> bool {
        self.next <= t
    }

    /// Count a change of a comparator at `t`. Too many of them within a part of the longest step
    /// are an error.
    pub fn count(&mut self, t: f64, longest: f64) -> Result<(), NonlinearError> {
        let window = PART * longest;
        if t - self.changes.1 > window {
            self.changes = (0, t);
        }
        self.changes.0 += 1;
        if self.changes.0 > CHANGES {
            return Err(NonlinearError::Source(format!(
                "comparators have changed {CHANGES} times within {window} s. If they chatter, give them two levels that are further apart, and else the run a shorter longest step"
            )));
        }
        Ok(())
    }

    /// Call the controller at `t`, or at its event that is due there. Returns whether a source
    /// begins to move.
    pub fn act(&mut self, t: f64, least: f64) -> Result<bool, NonlinearError> {
        let now = if self.next.is_finite() && (self.next - t).abs() <= least {
            self.next
        } else {
            t
        };
        self.latest = now.max(self.latest);
        let mut outputs = Outputs {
            ramps: &mut self.ramps,
            now: t,
            least: 8. * least,
            changed: false,
            refused: None,
        };
        let at = Time::from_base(self.latest);
        let done = self.controller.act(at, &self.above, &mut outputs);
        let changed = outputs.changed;
        if let Some(text) = done.err().or(outputs.refused) {
            return Err(NonlinearError::Source(text));
        }
        let next = self.controller.next_event().map(Time::into_base);
        self.next = next.unwrap_or(f64::INFINITY);
        // This also finds what is not a number.
        if self.next > self.latest {
            Ok(changed)
        } else {
            Err(NonlinearError::Source(format!(
                "the next event of the controller at {} s is not after the present one",
                self.next
            )))
        }
    }
}

fn part(circuit: &Circuit, name: &str) -> Option<usize> {
    let mut names = circuit.part_names.iter();
    names.position(|n| n.eq_ignore_ascii_case(name))
}

fn place(circuit: &Circuit, signal: &TranSignal) -> Option<Place> {
    let node = |name: &str| {
        let mut names = circuit.names.iter();
        let found = names.position(|n| n.eq_ignore_ascii_case(name));
        found.or_else(|| name.eq_ignore_ascii_case("gnd").then_some(0))
    };
    match signal {
        TranSignal::Voltage(a) => Some(Place::Nodes(node(a)?, 0)),
        TranSignal::VoltageDiff(a, b) => Some(Place::Nodes(node(a)?, node(b)?)),
        TranSignal::Current(name) => {
            let at = part(circuit, name)?;
            circuit
                .voltage_output(&circuit.parts[at])
                .then_some(Place::Part(at))
        }
    }
}
