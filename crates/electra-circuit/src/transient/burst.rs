//! Response of a piezoelectric port to a burst with a shaped envelope.
use super::{LinearMode, ModeError, StateMap, Time, circuit::dense::Factor, piezo};
use crate::{Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance};
use electra_ac::Frequency;
use electra_ac::piezo::{
    BvdLoad,
    burst::{BurstEnvelope, BurstTiming, EnvelopeShape},
};
use std::f64::consts::{PI, TAU};

/// States that generate the drive: the carrier, the carrier times the envelope, and the
/// carrier times the slope of the envelope, each with its quadrature part.
const DRIVE: usize = 6;
/// Samples per cycle of the fastest beat in a search over the envelope.
const SAMPLES: f64 = 16.;
/// Share of the drop beside a crest by which the parabola through three samples can miss it.
const MARGIN: f64 = 0.05;
/// Room for crests before those that cannot be the largest are dropped.
const CRESTS: usize = 64;
/// Growth of the sample spacing after a switching edge.
const GROWTH: f64 = 1.3;
/// Largest number of samples in one search, a few seconds of work.
const MAX_SAMPLES: usize = 50_000_000;
/// Distance from the continuous response that no longer matters to a search.
const SETTLED: f64 = 1e-10;

/// Response to the carrier `cos(2πft)` and to `sin(2πft)`. Its magnitude is the envelope.
type Pair<const N: usize> = [[f64; N]; 2];

/// Stretch of a period with one formula for the envelope.
#[derive(Clone, Debug)]
struct Stretch<const N: usize> {
    start: f64,
    length: f64,
    mode: LinearMode<N>,
    /// State at the start, with the drive states set.
    state: Pair<N>,
    /// Envelope that holds for the whole stretch, if it is constant.
    level: Option<f64>,
}

/// Source voltage of one burst train behind its source resistance.
///
/// It takes a [`BurstEnvelope`] and the open-circuit amplitude that it scales. An
/// `electra_ac` `BurstDrive` states the voltage or field of a bimorph layer instead.
#[derive(Clone, Copy, Debug)]
pub struct BurstSource {
    /// Commanded envelope. It must be a pulsed train.
    pub envelope: BurstEnvelope,
    /// Carrier frequency.
    pub carrier: Frequency,
    /// Open-circuit amplitude at the top of the envelope.
    pub peak: ElectricPotential,
    /// Source resistance. It must be positive.
    pub resistance: ElectricalImpedance,
}

/// What reaches the load of one voltage or current over a repetition period.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Delivered<Quantity> {
    /// Amplitude under a continuous carrier.
    pub steady: Quantity,
    /// Largest amplitude in the period.
    pub peak: Quantity,
    /// Mean square of the amplitude over the period, relative to the continuous carrier.
    /// The commanded value is [`BurstEnvelope::mean_square`].
    pub mean_square: Dimensionless,
    /// Time from the end of the commanded burst until the amplitude stays below a tenth
    /// of `steady`. Zero when it does so before the end, and `None` when it does not
    /// within the period.
    pub ring_down: Option<Time>,
}

/// Electrode voltage and motional currents of a Butterworth–Van Dyke element under a
/// [`BurstSource`].
///
/// `STATES` must equal `2 * MODES + 7`; another value does not compile. The carrier and the
/// ramps are states of the same linear network, so the response has no time-step error.
/// It covers the element and the source resistance. Slew, limiting and droop of the
/// amplifier are outside this model.
///
/// ```
/// use electra_ac::{Capacitance, Dimensionless, Frequency, Inductance, piezo::{BvdLoad, burst::*}};
/// use electra_circuit::{ElectricPotential, ElectricalImpedance};
/// use electra_circuit::transient::{BurstResponse, BurstSource, Time};
/// let element = BvdLoad::new(
///     ElectricalImpedance::from_base(318.),
///     Inductance::from_base(76e-6),
///     Capacitance::from_base(83e-12),
///     Capacitance::from_base(250e-12),
/// ).unwrap();
/// let train = PulseTrain::from_burst_and_duty(
///     Time::from_base(5e-6),
///     Dimensionless::from_base(0.1),
/// ).unwrap();
/// let ramp = EnvelopeShape::RaisedCosine { ramp: Time::from_base(1e-6) };
/// let source = BurstSource {
///     envelope: BurstEnvelope::new(BurstTiming::Pulsed(train), ramp).unwrap(),
///     carrier: Frequency::from_base(2e6),
///     peak: ElectricPotential::from_base(50.),
///     resistance: ElectricalImpedance::from_base(50.),
/// };
/// let response: BurstResponse<1, 9> = BurstResponse::first(&element, &source).unwrap();
/// let current = response.motional(0).unwrap();
/// assert!(current.peak < current.steady * 1.01);
/// ```
#[derive(Clone, Debug)]
pub struct BurstResponse<const MODES: usize, const STATES: usize> {
    stretches: Vec<Stretch<STATES>>,
    burst: f64,
    period: f64,
    /// Highest frequency in the squared amplitude.
    beat: f64,
    /// Amplitude of the drive.
    peak: f64,
    /// Response to a continuous carrier, at the instant of its peak.
    steady: Pair<STATES>,
    /// Square root of twice the energy of a unit of each element state.
    weight: [f64; STATES],
}

/// Envelope at the start of a stretch and the constants of its equations
/// `a' = rate b`, `b' = pull (1/2 - a)`.
struct Shape {
    length: f64,
    value: f64,
    slope: f64,
    rate: f64,
    pull: f64,
}

/// Stretches of one period in time order. Empty ones are left out.
fn shapes(shape: EnvelopeShape, burst: f64, period: f64) -> impl Iterator<Item = Shape> {
    let hold = |length: f64, value: f64| Shape {
        length,
        value,
        slope: 0.,
        rate: 0.,
        pull: 0.,
    };
    let (ramp, up, down) = match shape {
        EnvelopeShape::Rectangular => (0., hold(0., 0.), hold(0., 1.)),
        EnvelopeShape::LinearRamp { ramp } => {
            let ramp = ramp.into_base();
            let line = |value: f64, rate: f64| Shape {
                length: ramp,
                value,
                slope: 1.,
                rate,
                pull: 0.,
            };
            (ramp, line(0., ramp.recip()), line(1., -ramp.recip()))
        }
        EnvelopeShape::RaisedCosine { ramp } => {
            let ramp = ramp.into_base();
            let wave = |value: f64| Shape {
                length: ramp,
                value,
                slope: 0.,
                rate: PI / ramp,
                pull: PI / ramp,
            };
            (ramp, wave(0.), wave(1.))
        }
    };
    let plateau = hold(burst - 2. * ramp, 1.);
    [up, plateau, down, hold(period - burst, 0.)]
        .into_iter()
        .filter(|shape| shape.length > 0.)
}

impl<const MODES: usize, const STATES: usize> BurstResponse<MODES, STATES> {
    /// Response to the first burst of the train, from rest.
    ///
    /// A continuous envelope returns [`ModeError::Input`]. Its response is the phasor of
    /// [`BvdLoad::at`].
    pub fn first(load: &BvdLoad<MODES>, source: &BurstSource) -> Result<Self, ModeError> {
        Self::build(load, source, false)
    }

    /// Response in any period after the train has settled, so that each burst meets the
    /// ringing of those before it. The carrier runs on through the pauses.
    ///
    /// A train that no loss settles returns [`ModeError::Singular`].
    pub fn settled(load: &BvdLoad<MODES>, source: &BurstSource) -> Result<Self, ModeError> {
        Self::build(load, source, true)
    }

    fn build(load: &BvdLoad<MODES>, source: &BurstSource, settle: bool) -> Result<Self, ModeError> {
        const {
            assert!(
                STATES == 2 * MODES + 1 + DRIVE,
                "STATES must be 2 * MODES + 7"
            )
        };
        let BurstTiming::Pulsed(train) = source.envelope.timing() else {
            return Err(ModeError::Input);
        };
        let (carrier, peak) = (source.carrier.into_base(), source.peak.into_base());
        if !(carrier.is_finite() && carrier > 0. && peak.is_finite() && peak > 0.) {
            return Err(ModeError::Input);
        }
        let (burst, period) = (train.burst_length().into_base(), train.period().into_base());
        let element = element_matrix::<MODES, STATES>(load, source.resistance)?;
        let mut stretches = Vec::with_capacity(4);
        let mut start = 0.;
        for shape in shapes(source.envelope.shape(), burst, period) {
            let mode = driven_mode(&element, 2 * MODES + 1, TAU * carrier, &shape)?;
            let mut state = [[0.; STATES]; 2];
            // Whole cycles drop out before the angle is formed.
            let (sin, cos) = (TAU * (carrier * start).fract()).sin_cos();
            for (state, (p, q)) in state.iter_mut().zip([(cos, sin), (sin, -cos)]) {
                let drive = [
                    p,
                    q,
                    shape.value * p,
                    shape.value * q,
                    shape.slope * p,
                    shape.slope * q,
                ];
                state[2 * MODES + 1..].copy_from_slice(&drive.map(|v| v * peak));
            }
            stretches.push(Stretch {
                start,
                length: shape.length,
                mode,
                state,
                level: (shape.rate == 0.).then_some(shape.value),
            });
            start += shape.length;
        }
        // Free oscillations beat with the carrier and with each other.
        let highest = natural(load, source.resistance);
        let beat = highest + highest.max(carrier);
        let mut response = Self {
            stretches,
            burst,
            period,
            beat,
            peak,
            steady: steady::<MODES, STATES>(&element, TAU * carrier, peak)?,
            weight: weights(load),
        };
        let maps = response
            .stretches
            .iter()
            .map(|s| s.mode.over(Time::from_base(s.length)))
            .collect::<Result<Vec<_>, _>>()?;
        response.run(&maps, &[[0.; STATES]; 2])?;
        if settle {
            response.settle(&maps, (carrier * period).fract())?;
        }
        Ok(response)
    }

    /// Carry the element through one period from `start`. Sets the start of every stretch
    /// and returns the end.
    fn run(
        &mut self,
        maps: &[StateMap<STATES>],
        start: &Pair<STATES>,
    ) -> Result<Pair<STATES>, ModeError> {
        let mut state = *start;
        for (stretch, map) in self.stretches.iter_mut().zip(maps) {
            for (own, carried) in stretch.state.iter_mut().zip(&mut state) {
                own[..2 * MODES + 1].copy_from_slice(&carried[..2 * MODES + 1]);
                *carried = map.apply(own)?;
            }
        }
        Ok(state)
    }

    /// Start every period with the state that the period reproduces. The carrier has turned
    /// by `turn` cycles then, and the response `x` with it: `e^(jθ) x = Φ x + g`.
    fn settle(&mut self, maps: &[StateMap<STATES>], turn: f64) -> Result<(), ModeError> {
        let size = 2 * MODES + 1;
        let (first, rest) = maps.split_first().ok_or(ModeError::Input)?;
        let whole = rest.iter().fold(*first, |whole, map| whole.then(map));
        let change = whole.change();
        let (sin, cos) = (TAU * turn).sin_cos();
        // `cos θ - 1` without cancellation.
        let less = -2. * (PI * turn).sin().powi(2);
        let equations = complex_system(size, sin, |i, j| {
            if i == j {
                less - change[i][j]
            } else {
                -change[i][j]
            }
        });
        let factor = Factor::new(equations, 2 * size).ok_or(ModeError::Singular)?;
        let mut start = [[0.; STATES]; 2];
        // The second pass removes the rounding of the first.
        for _ in 0..2 {
            let end = self.run(maps, &start)?;
            let mut rest: Vec<[f64; 1]> = (0..size)
                .map(|i| [end[0][i] - (cos * start[0][i] - sin * start[1][i])])
                .chain((0..size).map(|i| [end[1][i] - (cos * start[1][i] + sin * start[0][i])]))
                .collect();
            factor.solve(&mut rest);
            for i in 0..size {
                start[0][i] += rest[i][0];
                start[1][i] += rest[size + i][0];
            }
        }
        self.run(maps, &start).map(drop)
    }

    /// State at `time` within the period.
    fn state(&self, time: Time) -> Result<Pair<STATES>, ModeError> {
        let t = time.into_base();
        if !(0. ..=self.period).contains(&t) {
            return Err(ModeError::Interval);
        }
        let at = self.stretches.partition_point(|s| s.start <= t).max(1) - 1;
        let stretch = &self.stretches[at];
        let map = stretch.mode.over(Time::from_base(t - stretch.start))?;
        Ok([map.apply(&stretch.state[0])?, map.apply(&stretch.state[1])?])
    }

    /// Electrode voltage at a time from 0 to one period, for the carrier `cos(2πft)`.
    pub fn electrode_at(&self, time: Time) -> Result<ElectricPotential, ModeError> {
        Ok(ElectricPotential::from_base(self.state(time)?[0][0]))
    }

    /// Current of motional branch `mode` at a time from 0 to one period, for the carrier
    /// `cos(2πft)`.
    pub fn motional_at(&self, mode: usize, time: Time) -> Result<ElectricCurrent, ModeError> {
        let index = Self::branch(mode)?;
        Ok(ElectricCurrent::from_base(self.state(time)?[0][index]))
    }

    /// Amplitude of the electrode voltage, whatever the phase of the carrier.
    pub fn electrode_envelope(&self, time: Time) -> Result<ElectricPotential, ModeError> {
        Ok(ElectricPotential::from_base(size(&self.state(time)?, 0)))
    }

    /// Amplitude of the current of motional branch `mode`, whatever the phase of the carrier.
    pub fn motional_envelope(&self, mode: usize, time: Time) -> Result<ElectricCurrent, ModeError> {
        let index = Self::branch(mode)?;
        Ok(ElectricCurrent::from_base(size(&self.state(time)?, index)))
    }

    /// Summary for the electrode voltage.
    ///
    /// The search follows the amplitude until it settles. That takes about eight cycles for
    /// each unit of quality factor, so a burst that long needs seconds at a quality factor
    /// of 1e5, and far above it returns [`ModeError::Interval`]. The waveform has no such
    /// limit.
    pub fn electrode(&self) -> Result<Delivered<ElectricPotential>, ModeError> {
        Ok(self.delivered(0)?.map(ElectricPotential::from_base))
    }

    /// Summary for the current of motional branch `mode`. The current is proportional to
    /// the velocity of that mode.
    pub fn motional(&self, mode: usize) -> Result<Delivered<ElectricCurrent>, ModeError> {
        let index = Self::branch(mode)?;
        Ok(self.delivered(index)?.map(ElectricCurrent::from_base))
    }

    fn branch(mode: usize) -> Result<usize, ModeError> {
        if mode < MODES {
            Ok(2 * mode + 1)
        } else {
            Err(ModeError::Input)
        }
    }

    fn delivered(&self, index: usize) -> Result<Delivered<f64>, ModeError> {
        let mut weight = [0.; STATES];
        weight[index] = 1.;
        let mut square = 0.;
        for stretch in &self.stretches {
            let length = Time::from_base(stretch.length);
            for state in &stretch.state {
                square += stretch.mode.square_integral(state, &weight, 0., length)?;
            }
        }
        let steady = size(&self.steady, index);
        let (peak, last) = self.scan(index, steady / 10.)?;
        Ok(Delivered {
            steady,
            peak,
            mean_square: Dimensionless::from_base(square / self.period / (steady * steady)),
            ring_down: last.map(|t| Time::from_base((t - self.burst).max(0.))),
        })
    }

    /// Bound on how far the amplitude of state `index` can still get from `level` times the
    /// continuous one while the envelope holds that level. The energy of the difference
    /// between both responses only falls.
    fn distance(&self, state: &Pair<STATES>, index: usize, level: f64) -> f64 {
        let drive = 2 * MODES + 1;
        // Present phase of the carrier.
        let (cos, sin) = (
            level * state[0][drive] / self.peak,
            level * state[1][drive] / self.peak,
        );
        let energy: f64 = (0..drive)
            .map(|i| {
                let re = state[0][i] - (cos * self.steady[0][i] - sin * self.steady[1][i]);
                let im = state[1][i] - (cos * self.steady[1][i] + sin * self.steady[0][i]);
                self.weight[i].powi(2) * (re * re + im * im)
            })
            .sum();
        energy.sqrt() / self.weight[index]
    }

    /// Largest amplitude, and the last time at which the amplitude falls to `level`.
    fn scan(&self, index: usize, level: f64) -> Result<(f64, Option<f64>), ModeError> {
        let steady = size(&self.steady, index);
        let regular = 1. / (self.beat * SAMPLES);
        // Largest sample, a value that some crest surely reaches, and the crests between
        // samples that may be larger, each with its upper bound.
        let (mut largest, mut reached) = (0_f64, 0_f64);
        let mut crests: Vec<(f64, Span<STATES>)> = Vec::with_capacity(CRESTS);
        // Last sample above the level, and last crest that may pass it between samples.
        let mut above: Option<Span<STATES>> = None;
        let mut between: Option<(Span<STATES>, f64)> = None;
        let mut ends_above = false;
        let mut samples = 0;
        for stretch in &self.stretches {
            // An edge can excite parts that settle much faster than one beat, and a crest can
            // follow it closely, so the samples start close together.
            let mut step = stretch.mode.time_scale().min(regular / 64.);
            let mut map = stretch.mode.over(Time::from_base(step))?;
            let mut now = 0.;
            let mut state = stretch.state;
            let mut value = size(&state, index);
            let mut before: Option<(Pair<STATES>, f64, f64)> = None;
            largest = largest.max(value);
            while now < stretch.length {
                if let Some(hold) = stretch.level {
                    let rest = self.distance(&state, index, hold);
                    let (low, high) = (hold * steady - rest, hold * steady + rest);
                    let known = low > level || high < level;
                    if known && (high <= largest || rest <= SETTLED * steady) {
                        largest = largest.max(hold * steady);
                        ends_above = low > level;
                        break;
                    }
                }
                samples += 1;
                if samples > MAX_SAMPLES {
                    return Err(ModeError::Interval);
                }
                let left = stretch.length - now;
                if step >= left {
                    step = left;
                    map = stretch.mode.over(Time::from_base(step))?;
                }
                let next = [map.apply(&state[0])?, map.apply(&state[1])?];
                let after = size(&next, index);
                if value > level {
                    above = Some(Span::new(stretch, state, now, step));
                }
                if let Some((from, earlier, width)) = before
                    && value > earlier.min(after)
                    && value >= earlier.max(after)
                {
                    // Top of the parabola through three samples.
                    let (left, right) = ((value - earlier) / width, (after - value) / step);
                    let slope = (left * step + right * width) / (width + step);
                    let bend = (left - right) / (width + step);
                    let top = value + slope * slope / (4. * bend);
                    let miss = MARGIN * (top - earlier.min(after));
                    let span = Span::new(stretch, from, now - width, width + step);
                    reached = reached.max(top - miss);
                    if top + miss > reached.max(largest) {
                        if crests.len() == crests.capacity() {
                            crests.retain(|(bound, _)| *bound > reached.max(largest));
                        }
                        crests.push((top + miss, span));
                    }
                    if top + miss > level && value <= level {
                        let (offset, top) = span.top(index)?;
                        if top > level {
                            between = Some((span, offset));
                        }
                    }
                }
                // A crest in the last step before an edge has no sample after it.
                if step == left && after > value {
                    let span = Span::new(stretch, state, now, step);
                    if span.value(index, 0.999 * step)? > after {
                        let (offset, top) = span.top(index)?;
                        largest = largest.max(top);
                        if top > level && after <= level {
                            between = Some((span, offset));
                        }
                    }
                }
                before = Some((state, value, step));
                now = if step < left {
                    now + step
                } else {
                    stretch.length
                };
                (state, value) = (next, after);
                largest = largest.max(value);
                ends_above = value > level;
                if step < regular {
                    step = (step * GROWTH).min(regular);
                    map = stretch.mode.over(Time::from_base(step))?;
                }
            }
        }
        let mut peak = largest;
        for (bound, span) in crests {
            if bound > peak {
                peak = peak.max(span.top(index)?.1);
            }
        }
        if ends_above {
            return Ok((peak, None));
        }
        if let Some((span, offset)) = between
            && above.is_none_or(|above| above.start < span.start)
        {
            return Ok((peak, Some(span.fall(index, level, offset)?)));
        }
        let last = above.map_or(Ok(0.), |span| span.fall(index, level, 0.))?;
        Ok((peak, Some(last)))
    }
}

impl Delivered<f64> {
    fn map<Quantity>(self, quantity: impl Fn(f64) -> Quantity) -> Delivered<Quantity> {
        Delivered {
            steady: quantity(self.steady),
            peak: quantity(self.peak),
            mean_square: self.mean_square,
            ring_down: self.ring_down,
        }
    }
}

/// Part of a stretch that holds a crest or a crossing.
#[derive(Clone, Copy)]
struct Span<'a, const N: usize> {
    mode: &'a LinearMode<N>,
    state: Pair<N>,
    /// Time of the state within the period.
    start: f64,
    length: f64,
}

impl<'a, const N: usize> Span<'a, N> {
    fn new(stretch: &'a Stretch<N>, state: Pair<N>, now: f64, length: f64) -> Self {
        Self {
            mode: &stretch.mode,
            state,
            start: stretch.start + now,
            length,
        }
    }

    /// Amplitude a time `after` the start.
    fn value(&self, index: usize, after: f64) -> Result<f64, ModeError> {
        let map = self.mode.over(Time::from_base(after))?;
        Ok(size(
            &[map.apply(&self.state[0])?, map.apply(&self.state[1])?],
            index,
        ))
    }

    /// Position and size of the crest, by golden section.
    fn top(&self, index: usize) -> Result<(f64, f64), ModeError> {
        let golden = 0.5 * (5_f64.sqrt() - 1.);
        let (mut low, mut high) = (0., self.length);
        let sample = |at: f64| Ok::<_, ModeError>((at, self.value(index, at)?));
        let mut left = sample(high - golden * high)?;
        let mut right = sample(golden * high)?;
        // The width falls to 1e-7 of the start, where the amplitude is flat to rounding.
        for _ in 0..34 {
            if left.1 > right.1 {
                (high, right) = (right.0, left);
                left = sample(high - golden * (high - low))?;
            } else {
                (low, left) = (left.0, right);
                right = sample(low + golden * (high - low))?;
            }
        }
        Ok(if left.1 > right.1 { left } else { right })
    }

    /// Time at which the amplitude falls to `level`, after an `offset` where it is above.
    fn fall(&self, index: usize, level: f64, offset: f64) -> Result<f64, ModeError> {
        let (mut low, mut high) = (offset, self.length);
        for _ in 0..50 {
            let middle = 0.5 * (low + high);
            if self.value(index, middle)? > level {
                low = middle;
            } else {
                high = middle;
            }
        }
        Ok(self.start + high)
    }
}

/// Amplitude of one state.
fn size<const N: usize>(state: &Pair<N>, index: usize) -> f64 {
    state[0][index].hypot(state[1][index])
}

/// Element and source resistance, with the drive that the first drive output will supply.
fn element_matrix<const MODES: usize, const STATES: usize>(
    load: &BvdLoad<MODES>,
    resistance: ElectricalImpedance,
) -> Result<[[f64; STATES]; STATES], ModeError> {
    let ohms = resistance.into_base();
    if !(ohms.is_finite() && ohms > 0.) {
        return Err(ModeError::Input);
    }
    let clamped = load.clamped().into_base();
    let mut a = [[0.; STATES]; STATES];
    piezo::equations(load, ohms.recip(), &mut a);
    // Third drive state: carrier times envelope.
    a[0][2 * MODES + 1 + 2] = ohms.recip() / clamped;
    Ok(a)
}

/// Add the equations of the carrier and the envelope behind the `first` drive state.
fn driven_mode<const N: usize>(
    element: &[[f64; N]; N],
    first: usize,
    angular: f64,
    shape: &Shape,
) -> Result<LinearMode<N>, ModeError> {
    let mut a = *element;
    for pair in [first, first + 2, first + 4] {
        a[pair][pair + 1] = -angular;
        a[pair + 1][pair] = angular;
    }
    for part in [first, first + 1] {
        let (value, slope) = (part + 2, part + 4);
        a[value][slope] = shape.rate;
        a[slope][value] = -shape.pull;
        a[slope][part] = 0.5 * shape.pull;
    }
    LinearMode::new(a, [0.; N])
}

/// Real form of the complex system `(M + j turn I)`, with the real parts of the unknowns
/// first.
fn complex_system(size: usize, turn: f64, entry: impl Fn(usize, usize) -> f64) -> Vec<f64> {
    let width = 2 * size;
    let mut a = vec![0.; width * width];
    for i in 0..size {
        for j in 0..size {
            a[width * i + j] = entry(i, j);
            a[width * (size + i) + size + j] = entry(i, j);
        }
        a[width * i + size + i] = -turn;
        a[width * (size + i) + i] = turn;
    }
    a
}

/// Response to a continuous carrier behind the source resistance, `(jω - A) x = b`.
fn steady<const MODES: usize, const N: usize>(
    element: &[[f64; N]; N],
    angular: f64,
    peak: f64,
) -> Result<Pair<N>, ModeError> {
    let size = 2 * MODES + 1;
    let equations = complex_system(size, angular, |i, j| -element[i][j]);
    let mut x = vec![[0.]; 2 * size];
    x[0][0] = element[0][size + 2] * peak;
    Factor::new(equations, 2 * size)
        .ok_or(ModeError::Singular)?
        .solve(&mut x);
    let mut state = [[0.; N]; 2];
    for i in 0..size {
        state[0][i] = x[i][0];
        state[1][i] = x[size + i][0];
    }
    Ok(state)
}

/// Bound on the natural frequencies of the element behind its source. The modes share the
/// clamped capacitance, so each adds its stiffness to the highest open-circuit frequency.
fn natural<const MODES: usize>(load: &BvdLoad<MODES>, resistance: ElectricalImpedance) -> f64 {
    let clamped = load.clamped().into_base();
    let (mut series, mut stiffening) = (0_f64, 0.);
    for mode in load.modes() {
        let (l, c) = (mode.inductance.into_base(), mode.capacitance.into_base());
        series = series.max((l * c).recip());
        stiffening += (l * clamped).recip();
    }
    let open = (series + stiffening).sqrt();
    // A source far below the reactance of the clamped capacitance shorts it.
    let shorted = open * clamped * resistance.into_base() < 0.1;
    (if shorted { series.sqrt() } else { open }) / TAU
}

/// Weights with which the squares of the states add up to twice the stored energy.
fn weights<const MODES: usize, const N: usize>(load: &BvdLoad<MODES>) -> [f64; N] {
    let mut weight = [0.; N];
    weight[0] = load.clamped().into_base().sqrt();
    for (k, mode) in load.modes().iter().enumerate() {
        weight[2 * k + 1] = mode.inductance.into_base().sqrt();
        weight[2 * k + 2] = mode.capacitance.into_base().sqrt();
    }
    weight
}
