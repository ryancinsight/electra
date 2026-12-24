//! Response of a piezoelectric port to a burst with a shaped envelope.
use super::{LinearMode, ModeError, Time, piezo};
use crate::{ElectricCurrent, ElectricPotential, ElectricalImpedance};
use electra_ac::Frequency;
use electra_ac::piezo::{
    BvdLoad,
    burst::{BurstEnvelope, BurstTiming, EnvelopeShape},
};
use std::f64::consts::{PI, TAU};

/// States that generate the drive: the carrier, the carrier times the envelope, and the
/// carrier times the slope of the envelope, each with its quadrature part.
const DRIVE: usize = 6;
/// Samples per carrier cycle in a search over the envelope.
const SAMPLES: f64 = 8.;
/// Largest number of samples in one search.
const MAX_SAMPLES: f64 = 1e8;
/// Largest number of repetition periods until the train settles.
const MAX_PERIODS: usize = 10_000_000;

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
}

/// Source voltage of one burst train behind its source resistance.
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
    pub mean_square: f64,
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
    cycle: f64,
    steady_electrode: f64,
    steady_motional: [f64; MODES],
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
    /// Without a loss that settles the train the result is [`ModeError::Singular`].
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
            });
            start += shape.length;
        }
        let (steady_electrode, steady_motional) = steady(load, source)?;
        let mut response = Self {
            stretches,
            burst,
            period,
            cycle: carrier.recip(),
            steady_electrode,
            steady_motional,
        };
        let maps = response
            .stretches
            .iter()
            .map(|s| s.mode.over(Time::from_base(s.length)))
            .collect::<Result<Vec<_>, _>>()?;
        let turn = TAU * (carrier * period).fract();
        let mut start = [[0.; STATES]; 2];
        for _ in 0..MAX_PERIODS {
            let mut state = start;
            for (stretch, map) in response.stretches.iter_mut().zip(&maps) {
                for (own, carried) in stretch.state.iter_mut().zip(&mut state) {
                    own[..2 * MODES + 1].copy_from_slice(&carried[..2 * MODES + 1]);
                    *carried = map.apply(own)?;
                }
            }
            if !settle {
                return Ok(response);
            }
            // The next period starts at another carrier phase. Turn its response back.
            let (sin, cos) = turn.sin_cos();
            let next: Pair<STATES> = [
                std::array::from_fn(|i| cos * state[0][i] + sin * state[1][i]),
                std::array::from_fn(|i| cos * state[1][i] - sin * state[0][i]),
            ];
            let still = (0..2 * MODES + 1).all(|i| {
                let change = (next[0][i] - start[0][i]).hypot(next[1][i] - start[1][i]);
                change <= 1e-14 * state[0][i].hypot(state[1][i])
            });
            if still {
                return Ok(response);
            }
            start = next;
        }
        Err(ModeError::Singular)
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
    pub fn electrode(&self) -> Result<Delivered<ElectricPotential>, ModeError> {
        self.delivered(0, self.steady_electrode, ElectricPotential::from_base)
    }

    /// Summary for the current of motional branch `mode`. The current is proportional to
    /// the velocity of that mode.
    pub fn motional(&self, mode: usize) -> Result<Delivered<ElectricCurrent>, ModeError> {
        let index = Self::branch(mode)?;
        self.delivered(
            index,
            self.steady_motional[mode],
            ElectricCurrent::from_base,
        )
    }

    fn branch(mode: usize) -> Result<usize, ModeError> {
        if mode < MODES {
            Ok(2 * mode + 1)
        } else {
            Err(ModeError::Input)
        }
    }

    fn delivered<Q>(
        &self,
        index: usize,
        steady: f64,
        quantity: impl Fn(f64) -> Q,
    ) -> Result<Delivered<Q>, ModeError> {
        let mut weight = [0.; STATES];
        weight[index] = 1.;
        let mut square = 0.;
        for stretch in &self.stretches {
            for state in &stretch.state {
                square += stretch.mode.square_integral(
                    state,
                    &weight,
                    0.,
                    Time::from_base(stretch.length),
                )?;
            }
        }
        let (peak, last) = self.scan(index, steady / 10.)?;
        Ok(Delivered {
            steady: quantity(steady),
            peak: quantity(peak),
            mean_square: square / self.period / (steady * steady),
            ring_down: last.map(|t| Time::from_base((t - self.burst).max(0.))),
        })
    }

    /// Largest amplitude, and the last time at which the amplitude falls to `level`.
    fn scan(&self, index: usize, level: f64) -> Result<(f64, Option<f64>), ModeError> {
        let mut peak = 0_f64;
        // Last sample above the level: its stretch, its state and the step after it.
        let mut above = None;
        let mut ends_above = false;
        let mut highest = None;
        for stretch in &self.stretches {
            let count = (stretch.length / self.cycle * SAMPLES).ceil().max(1.);
            if count > MAX_SAMPLES {
                return Err(ModeError::Interval);
            }
            let step = stretch.length / count;
            let map = stretch.mode.over(Time::from_base(step))?;
            let mut state = stretch.state;
            let mut before = None;
            for k in 0..count as usize {
                let value = size(&state, index);
                if value > peak {
                    peak = value;
                    // The top lies within one step of this sample.
                    let before = before.map(|state| (state, 2. * step));
                    let (from, span) = before.unwrap_or((state, step));
                    highest = Some((&stretch.mode, from, span));
                }
                ends_above = value > level;
                if ends_above {
                    above = Some((stretch, state, step, stretch.start + k as f64 * step));
                }
                before = Some(state);
                state = [map.apply(&state[0])?, map.apply(&state[1])?];
            }
            let end = size(&state, index);
            peak = peak.max(end);
            ends_above = end > level;
        }
        if let Some((mode, state, span)) = highest {
            peak = peak.max(top(mode, &state, index, span)?);
        }
        if ends_above {
            return Ok((peak, None));
        }
        let Some((stretch, state, step, start)) = above else {
            return Ok((peak, Some(0.)));
        };
        let (mut low, mut high) = (0., step);
        for _ in 0..50 {
            let middle = 0.5 * (low + high);
            if value(&stretch.mode, &state, index, middle)? > level {
                low = middle;
            } else {
                high = middle;
            }
        }
        Ok((peak, Some(start + high)))
    }
}

/// Amplitude of one state.
fn size<const N: usize>(state: &Pair<N>, index: usize) -> f64 {
    state[0][index].hypot(state[1][index])
}

/// Amplitude a time `after` the given state.
fn value<const N: usize>(
    mode: &LinearMode<N>,
    state: &Pair<N>,
    index: usize,
    after: f64,
) -> Result<f64, ModeError> {
    let map = mode.over(Time::from_base(after))?;
    Ok(size(&[map.apply(&state[0])?, map.apply(&state[1])?], index))
}

/// Largest amplitude within `span` after `state`, by golden section.
fn top<const N: usize>(
    mode: &LinearMode<N>,
    state: &Pair<N>,
    index: usize,
    span: f64,
) -> Result<f64, ModeError> {
    let golden = 0.5 * (5_f64.sqrt() - 1.);
    let (mut low, mut high) = (0., span);
    let mut best = 0_f64;
    for _ in 0..30 {
        let width = golden * (high - low);
        let left = value(mode, state, index, high - width)?;
        let right = value(mode, state, index, low + width)?;
        best = best.max(left).max(right);
        if left > right {
            high = low + width;
        } else {
            low = high - width;
        }
    }
    Ok(best)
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

/// Amplitudes under a continuous carrier.
fn steady<const MODES: usize>(
    load: &BvdLoad<MODES>,
    source: &BurstSource,
) -> Result<(f64, [f64; MODES]), ModeError> {
    let range = |_| ModeError::Range;
    let branches = load.motional_admittance(source.carrier).map_err(range)?;
    let angular = TAU * source.carrier.into_base();
    let (mut re, mut im) = (0., angular * load.clamped().into_base());
    for branch in &branches {
        re += branch.into_base().re;
        im += branch.into_base().im;
    }
    let ohms = source.resistance.into_base();
    let electrode = source.peak.into_base() / (1. + ohms * re).hypot(ohms * im);
    let motional = branches.map(|b| b.into_base().norm() * electrode);
    Ok((electrode, motional))
}
