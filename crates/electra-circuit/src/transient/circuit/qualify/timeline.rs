//! Gate patterns as edges in time, and their margin against the errors of a driver.
use super::{
    super::{CircuitError, Switch},
    Short,
};
use crate::transient::{ModeError, Time};

/// Relative difference of two lengths that counts as rounding.
const SAME: f64 = 1e-9;
/// A window that is empty, too long or meets the next one.
const INTERVAL: CircuitError = CircuitError::Mode(ModeError::Interval);

/// Time during which the gate of one switch is on.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Window {
    /// The switch.
    pub switch: Switch,
    /// Edge that turns it on.
    pub on: Time,
    /// Edge that turns it off, later than `on`.
    pub off: Time,
}

/// Limits of a gate driver with everything before it, from its data sheet.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GateDriver {
    /// Largest difference between the delays of any two edges: matching of the outputs,
    /// rising against falling edge, part to part and jitter. Add the time that a
    /// transistor needs to turn off.
    pub mismatch: Time,
    /// Shortest pulse that passes. A shorter one can be lost.
    pub pulse: Time,
}

/// Change of one gate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Edge {
    /// The instant.
    pub at: Time,
    /// The switch.
    pub switch: Switch,
    /// It turns on.
    pub on: bool,
}

/// Set of switches that a driver error can close together.
#[derive(Clone, Debug, PartialEq)]
pub struct Gap {
    /// The set, from [`SwitchedNetlist::shorts`].
    pub short: Short,
    /// Middle of the time at which the set comes closest to closing.
    pub at: Time,
    /// Difference of delays that closes it. Zero or less if the pattern itself does.
    pub gap: Time,
}

/// Gate pattern of a circuit.
#[derive(Clone, Debug, PartialEq)]
pub struct Timeline {
    windows: Vec<Window>,
    /// Period and number of repetitions.
    cycle: Option<(Time, u32)>,
}

impl Timeline {
    /// Pattern that runs once.
    pub fn new(windows: &[Window]) -> Result<Self, CircuitError> {
        // The time counts from zero, so a pause late in a long run is known less exactly.
        Self::sorted(windows, |last| 8. * f64::EPSILON * last)
    }

    /// Windows sorted by switch and time. Those of one switch that are no further apart than
    /// `rounding`, a function of the later time, leave no pause and are refused.
    fn sorted(windows: &[Window], rounding: impl Fn(f64) -> f64) -> Result<Self, CircuitError> {
        let valid = |w: &Window| {
            let (on, off) = (w.on.into_base(), w.off.into_base());
            on.is_finite() && off.is_finite() && on < off
        };
        let mut windows = windows.to_vec();
        windows.sort_by(|a, b| {
            let on = a.on.into_base().total_cmp(&b.on.into_base());
            a.switch.0.cmp(&b.switch.0).then(on)
        });
        let apart = |w: &[Window]| {
            let [off, on] = [w[0].off, w[1].on].map(Time::into_base);
            w[0].switch != w[1].switch || on - off > rounding(on.abs().max(off.abs()))
        };
        if windows.iter().all(valid) && windows.windows(2).all(apart) {
            let cycle = None;
            Ok(Self { windows, cycle })
        } else {
            Err(INTERVAL)
        }
    }

    /// Pattern of one `period` that comes `count` times from time zero. A window can
    /// begin before zero or end beyond the period; it then reaches into the next one. One
    /// that is as long as the period keeps its switch on all the time, without an edge.
    pub fn periodic(windows: &[Window], period: Time, count: u32) -> Result<Self, CircuitError> {
        let t = period.into_base();
        if !(t > 0. && t.is_finite()) || count == 0 {
            return Err(INTERVAL);
        }
        // Begin every window within the first period.
        let moved = |w: &Window| {
            let turns = (w.on.into_base() / t).floor();
            let shift = Time::from_base(turns * t);
            let on = w.on - shift;
            let whole = ((w.off - w.on).into_base() - t).abs() <= SAME * t;
            let off = if whole { on + period } else { w.off - shift };
            Window { on, off, ..*w }
        };
        let windows: Vec<Window> = windows.iter().map(moved).collect();
        let mut pattern = Self::sorted(&windows, |_| SAME * t)?;
        // Windows of one switch must not meet across the end of a period either.
        let mut groups = pattern.windows.chunk_by(|a, b| a.switch == b.switch);
        let meets = |w: &[Window]| match w {
            [only] => only.off > only.on + period,
            [first, .., last] => (first.on + period - last.off).into_base() <= SAME * t,
            [] => false,
        };
        if groups.any(meets) {
            return Err(INTERVAL);
        }
        pattern.cycle = Some((period, count));
        Ok(pattern)
    }

    /// The windows, sorted by switch and time. Those of a periodic pattern begin within the
    /// first period.
    #[must_use]
    pub fn windows(&self) -> &[Window] {
        &self.windows
    }

    /// The same pattern with every edge on the nearest multiple of `step`, as a digital
    /// timer makes it. A window that becomes empty returns an error.
    pub fn rounded(&self, step: Time) -> Result<Self, CircuitError> {
        let step_s = step.into_base();
        if !(step_s.is_finite() && step_s > 0.) {
            return Err(INTERVAL);
        }
        let near = |t: Time| {
            let count: f64 = (t.into_base() / step.into_base()).round();
            Time::from_base(count * step.into_base())
        };
        let round = |w: &Window| {
            let on = near(w.on);
            // A switch that is always on stays so.
            let whole = self.cycle.filter(|c| w.off == w.on + c.0);
            let off = whole.map_or_else(|| near(w.off), |c| on + near(c.0));
            Window { on, off, ..*w }
        };
        let windows: Vec<Window> = self.windows.iter().map(round).collect();
        match self.cycle {
            Some((period, count)) => Self::periodic(&windows, near(period), count),
            None => Self::new(&windows),
        }
    }

    /// Every edge in time order. Those of a periodic pattern before time zero are left
    /// out; [`Self::closed`] gives the switches that are on then.
    #[must_use]
    pub fn edges(&self) -> Vec<Edge> {
        let mut edges = Vec::new();
        // A switch that is always on has no edge.
        let whole = |w: &Window| self.cycle.is_some_and(|c| w.off == w.on + c.0);
        let mut add = |w: &Window, shift: Time| {
            for (at, on) in [(w.on, true), (w.off, false)] {
                let at = at + shift;
                let switch = w.switch;
                edges.push(Edge { at, switch, on });
            }
        };
        match self.cycle {
            None => self.windows.iter().for_each(|w| add(w, Time::default())),
            Some((period, count)) => {
                for k in -1..=i64::from(count) {
                    let shift = Time::from_base(k as f64 * period.into_base());
                    let changing = self.windows.iter().filter(|w| !whole(w));
                    changing.for_each(|w| add(w, shift));
                }
                let end = f64::from(count) * period.into_base();
                edges.retain(|e| (0. ..end).contains(&e.at.into_base()));
            }
        }
        // An edge that turns off comes first at one instant.
        edges.sort_by(|a, b| {
            let time = a.at.into_base().total_cmp(&b.at.into_base());
            time.then(a.on.cmp(&b.on))
        });
        edges
    }

    /// Whether the pattern repeats.
    #[must_use]
    pub fn is_periodic(&self) -> bool {
        self.cycle.is_some()
    }

    /// Last edge of a pattern that runs once, or the end of the last period.
    #[must_use]
    pub fn end(&self) -> Time {
        match self.cycle {
            Some((period, count)) => Time::from_base(f64::from(count) * period.into_base()),
            None => {
                let ends = self.windows.iter().map(|w| w.off.into_base());
                Time::from_base(ends.fold(0., f64::max))
            }
        }
    }

    /// Switches that are on just before `at`.
    #[must_use]
    pub fn closed(&self, at: Time) -> Vec<Switch> {
        let count = self.cycle.map_or(0, |c| i64::from(c.1));
        // The windows of one period that is always on meet at its ends within rounding.
        let whole = |w: &Window| self.cycle.is_some_and(|c| w.off == w.on + c.0);
        let on = |w: &&Window| {
            let [first, last] = [self.image(w, -1).on, self.image(w, count).off];
            if whole(w) {
                return first < at && at <= last;
            }
            (-1..=count).any(|k| {
                let w = self.image(w, k);
                w.on < at && at <= w.off
            })
        };
        let mut closed: Vec<Switch> = self.windows.iter().filter(on).map(|w| w.switch).collect();
        closed.dedup();
        closed
    }

    /// Closed switches and length of every step between two edges, over one period of a
    /// periodic pattern. [`SwitchedCircuit::gates`] turns them into the pattern of
    /// [`SwitchedCircuit::periodic`].
    #[must_use]
    pub fn steps(&self) -> Vec<(Vec<Switch>, Time)> {
        let end = self.cycle.map_or_else(|| self.end(), |c| c.0);
        let inside = |e: &Edge| Time::default() < e.at && e.at < end;
        let mut marks = vec![Time::default()];
        marks.extend(self.edges().iter().filter(|e| inside(e)).map(|e| e.at));
        marks.push(end);
        marks.dedup();
        marks
            .windows(2)
            .map(|w| (self.closed(w[1]), w[1] - w[0]))
            .collect()
    }

    /// A window `turns` periods later.
    fn image(&self, w: &Window, turns: i64) -> Window {
        let shift = Time::from_base(turns as f64 * self.cycle.unwrap_or_default().0.into_base());
        Window {
            on: w.on + shift,
            off: w.off + shift,
            ..*w
        }
    }

    /// Sets of switches that a difference of delays up to `driver.mismatch` can close
    /// together, the tightest first.
    ///
    /// Every edge can move by half of the mismatch either way. The gap of a set is the
    /// least mismatch with which all of its windows meet at some instant. Two switches
    /// that change over with a dead time have that dead time as their gap.
    #[must_use]
    pub fn tight(&self, shorts: &[Short], driver: &GateDriver) -> Vec<Gap> {
        let mut list: Vec<Gap> = shorts
            .iter()
            .filter_map(|short| {
                if short.closed.is_empty() {
                    return Some(Gap {
                        short: short.clone(),
                        at: Time::default(),
                        gap: Time::from_base(f64::NEG_INFINITY),
                    });
                }
                let (gap, at) = self.gap(&short.closed)?;
                let short = short.clone();
                (gap <= driver.mismatch).then_some(Gap { short, at, gap })
            })
            .collect();
        list.sort_by(|a, b| a.gap.into_base().total_cmp(&b.gap.into_base()));
        list
    }

    /// Whether a periodic window keeps its switch on continuously for the whole period,
    /// without any edge.
    fn whole(&self, w: &Window) -> bool {
        self.cycle.is_some_and(|c| w.off == w.on + c.0)
    }

    /// Least mismatch with which all of the switches are on at one instant, and that
    /// instant. `None` if one of them never turns on or the set is empty.
    #[must_use]
    pub fn gap(&self, switches: &[Switch]) -> Option<(Time, Time)> {
        if switches.is_empty() {
            return None;
        }
        // The periods before and after hold every window that reaches into this one.
        let turns = if self.cycle.is_some() { -1..=1 } else { 0..=0 };
        let mut sets: Vec<Vec<[f64; 2]>> = Vec::with_capacity(switches.len());
        for s in switches {
            let mut has_window = false;
            let mut always_on = false;
            let mut intervals = Vec::new();
            for w in self.windows.iter().filter(|w| w.switch == *s) {
                has_window = true;
                if self.whole(w) {
                    always_on = true;
                    break;
                }
                for k in turns.clone() {
                    let img = self.image(w, k);
                    intervals.push([img.on.into_base(), img.off.into_base()]);
                }
            }
            if !has_window {
                return None;
            }
            // An always-on periodic switch is closed at every instant with no edge (distance -inf).
            if !always_on {
                sets.push(intervals);
            }
        }
        if sets.is_empty() {
            return Some((Time::from_base(f64::NEG_INFINITY), Time::default()));
        }
        // Half of the mismatch that turns one switch on at `t`. Negative inside a window.
        let away = |set: &Vec<[f64; 2]>, t: f64| {
            let distance = |[on, off]: &[f64; 2]| (on - t).max(t - off);
            set.iter().map(distance).fold(f64::INFINITY, f64::min)
        };
        let worst = |t: f64| sets.iter().map(|s| away(s, t)).fold(f64::MIN, f64::max);
        // The largest distance falls and rises with slope one, so its least value lies
        // midway between an edge that turns on and one that turns off.
        let ons = || sets.iter().flatten().map(|w| w[0]);
        let offs = || sets.iter().flatten().map(|w| w[1]);
        let middles = ons().flat_map(|a| offs().map(move |b| 0.5 * (a + b)));
        // A periodic pattern has the same gap in each of its periods.
        let (first, last) = match self.cycle {
            Some((period, _)) => (0., period.into_base()),
            None => (f64::MIN, f64::MAX),
        };
        middles
            .filter(|t| (first..=last).contains(t))
            .map(|t| (worst(t), t))
            .filter(|(gap, _)| gap.is_finite())
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(gap, t)| (Time::from_base(2. * gap), Time::from_base(t)))
    }

    /// Pulses and pauses of one gate that the driver can lose: shorter than its shortest
    /// pulse once the mismatch has taken its part. The flag tells a pulse from a pause.
    #[must_use]
    pub fn brief(&self, driver: &GateDriver) -> Vec<(Window, bool)> {
        let limit = driver.pulse + driver.mismatch;
        let period = self.cycle.map(|c| c.0);
        let mut list = Vec::new();
        for own in self.windows.chunk_by(|a, b| a.switch == b.switch) {
            for (k, w) in own.iter().enumerate() {
                // A periodic always-on switch has no edges and therefore no pulse or pause.
                if self.whole(w) {
                    continue;
                }
                if w.off - w.on < limit {
                    list.push((*w, true));
                }
                let next = match (own.get(k + 1), period) {
                    (Some(next), _) => next.on,
                    (None, Some(period)) => own[0].on + period,
                    (None, None) => continue,
                };
                let pause = Window {
                    on: w.off,
                    off: next,
                    ..*w
                };
                if pause.off > pause.on && pause.off - pause.on < limit {
                    list.push((pause, false));
                }
            }
        }
        list
    }
}

#[cfg(doc)]
use super::super::{SwitchedCircuit, SwitchedNetlist};
