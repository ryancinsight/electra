//! Gate patterns as edges in time, and their margin against the errors of a driver.
use super::{
    super::{CircuitError, Switch},
    Short,
    switching_time::DriverTiming,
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

impl GateDriver {
    /// Construct and validate a [`GateDriver`] requiring finite non-negative `mismatch` and `pulse`.
    pub fn new(mismatch: Time, pulse: Time) -> Result<Self, CircuitError> {
        let driver = Self { mismatch, pulse };
        if driver.is_valid() {
            Ok(driver)
        } else {
            Err(INTERVAL)
        }
    }

    /// True when both `mismatch` and `pulse` are finite and non-negative.
    #[must_use]
    pub fn is_valid(&self) -> bool {
        let (m, p) = (self.mismatch.into_base(), self.pulse.into_base());
        m.is_finite() && m >= 0. && p.is_finite() && p >= 0.
    }
}

/// Per-switch lead-time pre-compensation advancing turn-on and turn-off commands.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct EdgeCompensation {
    /// Amount by which to advance the turn-on command (`on' = on - advance_on`).
    pub advance_on: Time,
    /// Amount by which to advance the turn-off command (`off' = off - advance_off`).
    pub advance_off: Time,
}

/// Signed shift mapping commanded switch windows `[on, off]` to worst-case effective
/// conduction intervals `[on + on_shift, off + off_shift]`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct EdgeWindowShift {
    /// Shift applied to the turn-on edge (negative expands earlier, positive delays later).
    pub on_shift: Time,
    /// Shift applied to the turn-off edge (positive expands later, negative ends earlier).
    pub off_shift: Time,
}

/// Asymmetric worst-case shoot-through margin for one short-circuit switch set.
#[derive(Clone, Debug, PartialEq)]
pub struct AsymmetricGap {
    /// The set, from [`SwitchedNetlist::shorts`].
    pub short: Short,
    /// Instant at which the shifted conduction envelopes come closest (or overlap most).
    pub at: Time,
    /// Nominal gap between commanded windows before applying edge shifts.
    pub nominal_gap: Time,
    /// Effective gap after applying per-switch [`EdgeWindowShift`] bounds.
    /// Zero or negative indicates shoot-through overlap.
    pub effective_gap: Time,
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

    /// Period of a periodic pattern, or `None` for a single-shot pattern.
    #[must_use]
    pub fn period(&self) -> Option<Time> {
        self.cycle.map(|(period, _)| period)
    }

    /// Repetition count of a periodic pattern, or `None` for a single-shot pattern.
    #[must_use]
    pub fn repetitions(&self) -> Option<u32> {
        self.cycle.map(|(_, count)| count)
    }

    /// Relative switching-frequency drift `|f_quantized - f_nominal| / f_nominal` introduced
    /// when [`Self::rounded`] rounds a periodic pattern's period onto multiples of `step`.
    ///
    /// Returns `Ok(None)` for a single-shot pattern, or `Err` if `step` is invalid or rounds the
    /// period to zero.
    pub fn rounded_period_drift(&self, step: Time) -> Result<Option<f64>, CircuitError> {
        let step_s = step.into_base();
        if !(step_s.is_finite() && step_s > 0.) {
            return Err(INTERVAL);
        }
        let Some((period, _)) = self.cycle else {
            return Ok(None);
        };
        let p = period.into_base();
        let p_q = (p / step_s).round() * step_s;
        if !(p_q.is_finite() && p_q > 0.) {
            return Err(INTERVAL);
        }
        Ok(Some(((p - p_q) / p_q).abs()))
    }

    /// Pre-compensate every non-always-on switch window by advancing its turn-on and turn-off
    /// edges according to `compensation(switch)`: `[on - advance_on, off - advance_off]`.
    pub fn precompensated(
        &self,
        compensation: impl Fn(Switch) -> EdgeCompensation,
    ) -> Result<Self, CircuitError> {
        self.precompensated_shifted(compensation, Time::default())
    }

    /// Pre-compensate every non-always-on switch window and apply an additional `global_shift`
    /// (for example to keep all commanded edges of a single-shot pattern non-negative).
    pub fn precompensated_shifted(
        &self,
        compensation: impl Fn(Switch) -> EdgeCompensation,
        global_shift: Time,
    ) -> Result<Self, CircuitError> {
        let shift = global_shift.into_base();
        if !shift.is_finite() {
            return Err(INTERVAL);
        }
        let mut windows = Vec::with_capacity(self.windows.len());
        for w in &self.windows {
            if self.whole(w) {
                windows.push(*w);
                continue;
            }
            let comp = compensation(w.switch);
            let adv_on = comp.advance_on.into_base();
            let adv_off = comp.advance_off.into_base();
            if !(adv_on.is_finite() && adv_off.is_finite()) {
                return Err(INTERVAL);
            }
            let on = Time::from_base(w.on.into_base() - adv_on + shift);
            let off = Time::from_base(w.off.into_base() - adv_off + shift);
            windows.push(Window { on, off, ..*w });
        }
        match self.cycle {
            Some((period, count)) => Self::periodic(&windows, period, count),
            None => Self::new(&windows),
        }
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
    ///
    /// Non-finite (`NaN`) mismatch is treated conservatively as `+∞` and negative mismatch
    /// is clamped to `0` so shoot-through (`gap <= 0`) can never be hidden. Use
    /// [`Self::tight_checked`] to reject invalid [`GateDriver`] values explicitly.
    #[must_use]
    pub fn tight(&self, shorts: &[Short], driver: &GateDriver) -> Vec<Gap> {
        let m = driver.mismatch.into_base();
        let threshold = if m.is_nan() {
            Time::from_base(f64::INFINITY)
        } else {
            Time::from_base(m.max(0.))
        };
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
                (gap <= threshold).then_some(Gap { short, at, gap })
            })
            .collect();
        list.sort_by(|a, b| a.gap.into_base().total_cmp(&b.gap.into_base()));
        list
    }

    /// Checked version of [`Self::tight`] that rejects invalid (negative or non-finite)
    /// [`GateDriver`] parameters.
    pub fn tight_checked(
        &self,
        shorts: &[Short],
        driver: &GateDriver,
    ) -> Result<Vec<Gap>, CircuitError> {
        if !driver.is_valid() {
            return Err(INTERVAL);
        }
        Ok(self.tight(shorts, driver))
    }

    /// Sets of switches whose worst-case asymmetric conduction envelopes (`[on + on_shift,
    /// off + off_shift]`) overlap (`effective_gap <= 0`), tightest first.
    pub fn tight_asymmetric(
        &self,
        shorts: &[Short],
        shift: impl Fn(Switch) -> EdgeWindowShift,
    ) -> Result<Vec<AsymmetricGap>, CircuitError> {
        self.tight_asymmetric_within(shorts, shift, Time::default())
    }

    /// Sets of switches whose worst-case asymmetric conduction envelopes come within
    /// `min_margin` (`effective_gap <= min_margin`), tightest first.
    pub fn tight_asymmetric_within(
        &self,
        shorts: &[Short],
        shift: impl Fn(Switch) -> EdgeWindowShift,
        min_margin: Time,
    ) -> Result<Vec<AsymmetricGap>, CircuitError> {
        let margin = min_margin.into_base();
        if !(margin.is_finite() && margin >= 0.) {
            return Err(INTERVAL);
        }
        let mut list = Vec::new();
        for short in shorts {
            if short.closed.is_empty() {
                list.push(AsymmetricGap {
                    short: short.clone(),
                    at: Time::default(),
                    nominal_gap: Time::from_base(f64::NEG_INFINITY),
                    effective_gap: Time::from_base(f64::NEG_INFINITY),
                });
                continue;
            }
            let Some((effective_gap, at)) = self.shifted_gap(&short.closed, &shift)? else {
                continue;
            };
            if effective_gap <= min_margin {
                let nominal_gap = self.gap(&short.closed).map_or(effective_gap, |(g, _)| g);
                list.push(AsymmetricGap {
                    short: short.clone(),
                    at,
                    nominal_gap,
                    effective_gap,
                });
            }
        }
        list.sort_by(|a, b| {
            a.effective_gap
                .into_base()
                .total_cmp(&b.effective_gap.into_base())
        });
        Ok(list)
    }

    /// Effective gap between switches after applying per-switch [`EdgeWindowShift`] bounds.
    fn shifted_gap(
        &self,
        switches: &[Switch],
        shift: &impl Fn(Switch) -> EdgeWindowShift,
    ) -> Result<Option<(Time, Time)>, CircuitError> {
        if switches.is_empty() {
            return Ok(None);
        }
        let turns = if self.cycle.is_some() { -1..=1 } else { 0..=0 };
        let period = self.cycle.map(|(p, _)| p.into_base());
        let merge_sorted = |mut raw: Vec<[f64; 2]>, fixed_tol: Option<f64>| -> Vec<[f64; 2]> {
            raw.sort_by(|a, b| a[0].total_cmp(&b[0]).then_with(|| a[1].total_cmp(&b[1])));
            let mut merged: Vec<[f64; 2]> = Vec::with_capacity(raw.len());
            for [on, off] in raw {
                if let Some(last) = merged.last_mut() {
                    let tol = fixed_tol
                        .unwrap_or_else(|| 8.0 * f64::EPSILON * on.abs().max(last[1].abs()));
                    if on <= last[1] + tol {
                        last[1] = last[1].max(off);
                        continue;
                    }
                }
                merged.push([on, off]);
            }
            merged
        };
        let mut sets: Vec<Vec<[f64; 2]>> = Vec::with_capacity(switches.len());
        for s in switches {
            let sh = shift(*s);
            let (on_sh, off_sh) = (sh.on_shift.into_base(), sh.off_shift.into_base());
            if !(on_sh.is_finite() && off_sh.is_finite()) {
                return Err(INTERVAL);
            }
            let mut has_active_window = false;
            let mut always_on = false;
            let mut raw = Vec::new();
            let mut max_abs = period.unwrap_or(0.0);
            for w in self.windows.iter().filter(|w| w.switch == *s) {
                if self.whole(w) {
                    has_active_window = true;
                    always_on = true;
                    break;
                }
                let s_on = w.on.into_base() + on_sh;
                let s_off = w.off.into_base() + off_sh;
                if !(s_on.is_finite() && s_off.is_finite()) {
                    return Err(INTERVAL);
                }
                let shifted_dur = s_off - s_on;
                if shifted_dur <= 0. {
                    // Shifted conduction envelope vanished; this pulse never conducts.
                    continue;
                }
                has_active_window = true;
                max_abs = max_abs.max(s_on.abs()).max(s_off.abs());
                if let Some(p) = period {
                    if shifted_dur >= p - 8.0 * f64::EPSILON * p {
                        always_on = true;
                        break;
                    }
                    // Normalize modulo period into [0, p) and split arcs crossing p into [0, p]
                    // so overlapping/adjacent shifted pulses merge cleanly before tiling turns.
                    let wrap = (s_on / p).floor() * p;
                    let mut base_on = (s_on - wrap).max(0.0);
                    if base_on >= p {
                        base_on = 0.0;
                    }
                    let base_off = base_on + shifted_dur;
                    if base_off <= p {
                        raw.push([base_on, base_off]);
                    } else {
                        raw.push([base_on, p]);
                        raw.push([0.0, (base_off - p).min(p)]);
                    }
                } else {
                    raw.push([s_on, s_off]);
                }
            }
            if !has_active_window {
                return Ok(None);
            }
            if !always_on {
                if let Some(p) = period {
                    // Bridge IEEE 754 ULP roundoff from modulo-period wrapping (matching
                    // `Timeline::new`'s `8 * EPSILON` tolerance) without merging genuine gaps.
                    let tol = 8.0 * f64::EPSILON * max_abs.min(1e3 * p);
                    let mut merged = merge_sorted(raw, Some(tol));
                    if merged.len() == 1 && merged[0][0] <= tol && merged[0][1] >= p - tol {
                        always_on = true;
                    } else if merged.len() >= 2
                        && merged[0][0] <= tol
                        && merged.last().is_some_and(|w| w[1] >= p - tol)
                    {
                        let first = merged.remove(0);
                        let last = merged.pop().unwrap();
                        let wrapped = [last[0], p + first[1]];
                        if wrapped[1] - wrapped[0] >= p - tol {
                            always_on = true;
                        } else {
                            merged.push(wrapped);
                        }
                    }
                    if !always_on {
                        let mut tiled = Vec::with_capacity(merged.len() * 3);
                        for [a, b] in merged {
                            for k in turns.clone() {
                                let k_shift = (k as f64) * p;
                                tiled.push([a + k_shift, b + k_shift]);
                            }
                        }
                        sets.push(tiled);
                    }
                } else {
                    sets.push(merge_sorted(raw, None));
                }
            }
        }
        if sets.is_empty() {
            return Ok(Some((Time::from_base(f64::NEG_INFINITY), Time::default())));
        }
        let away = |set: &Vec<[f64; 2]>, t: f64| {
            let distance = |[on, off]: &[f64; 2]| (on - t).max(t - off);
            set.iter().map(distance).fold(f64::INFINITY, f64::min)
        };
        let worst = |t: f64| sets.iter().map(|s| away(s, t)).fold(f64::MIN, f64::max);
        let ons = || sets.iter().flatten().map(|w| w[0]);
        let offs = || sets.iter().flatten().map(|w| w[1]);
        let middles = ons().flat_map(|a| offs().map(move |b| 0.5 * (a + b)));
        let (first, last) = match self.cycle {
            Some((period, _)) => (0., period.into_base()),
            None => (f64::MIN, f64::MAX),
        };
        Ok(middles
            .filter(|t| (first..=last).contains(t))
            .map(|t| (worst(t), t))
            .filter(|(gap, _)| gap.is_finite())
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(gap, t)| (Time::from_base(2. * gap), Time::from_base(t))))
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
    ///
    /// Non-finite (`NaN`) parameters are treated conservatively as `+∞` and negative parameters
    /// are clamped to `0`. Use [`Self::brief_checked`] to reject invalid [`GateDriver`] values.
    #[must_use]
    pub fn brief(&self, driver: &GateDriver) -> Vec<(Window, bool)> {
        let (p, m) = (driver.pulse.into_base(), driver.mismatch.into_base());
        let limit = if p.is_nan() || m.is_nan() {
            Time::from_base(f64::INFINITY)
        } else {
            Time::from_base(p.max(0.) + m.max(0.))
        };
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

    /// Checked version of [`Self::brief`] that rejects invalid (negative or non-finite)
    /// [`GateDriver`] parameters.
    pub fn brief_checked(&self, driver: &GateDriver) -> Result<Vec<(Window, bool)>, CircuitError> {
        if !driver.is_valid() {
            return Err(INTERVAL);
        }
        Ok(self.brief(driver))
    }

    /// Asymmetric pulse and pause check using directional [`DriverTiming::on_pulse_shrinkage`]
    /// for high pulses and [`DriverTiming::off_pause_shrinkage`] for low pauses.
    pub fn brief_asymmetric(
        &self,
        timing: impl Fn(Switch) -> DriverTiming,
    ) -> Result<Vec<(Window, bool)>, CircuitError> {
        let period = self.cycle.map(|c| c.0);
        let mut list = Vec::new();
        for own in self.windows.chunk_by(|a, b| a.switch == b.switch) {
            let drv = timing(own[0].switch);
            drv.validate()?;
            let on_limit = drv.min_pulse + drv.on_pulse_shrinkage();
            let off_limit = drv.min_pulse + drv.off_pause_shrinkage();
            for (k, w) in own.iter().enumerate() {
                if self.whole(w) {
                    continue;
                }
                if w.off - w.on < on_limit {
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
                if pause.off > pause.on && pause.off - pause.on < off_limit {
                    list.push((pause, false));
                }
            }
        }
        Ok(list)
    }
}

#[cfg(doc)]
use super::super::{SwitchedCircuit, SwitchedNetlist};
