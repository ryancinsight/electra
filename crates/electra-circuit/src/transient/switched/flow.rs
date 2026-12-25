//! States of one mode at many instants.
use super::{
    LinearMode, MAX_DOUBLINGS, ModeError, STEP_NORM, StateMap, TERMS, Time, apply,
    crossing::exponent, step, sum,
};
use std::{borrow::Cow, sync::OnceLock};

/// Largest power of two up to a value. A value of zero or below the normal numbers stays.
fn power(value: f64) -> f64 {
    if value.is_normal() {
        f64::from_bits(value.to_bits() & (0x7ff << 52))
    } else {
        value
    }
}

/// Exact maps of a mode over a fixed power-of-two step and its doublings. They do
/// not depend on a duration, so one set serves every instant: the binary digits of
/// the number of whole steps select the maps, and a Taylor series carries the state
/// over the rest. A map is made when it is first needed. Event searches use them too.
pub(in crate::transient) struct Flow<const N: usize> {
    step: f64,
    maps: Kept<N>,
    /// Maps over halves of the step, `step / 2^(k + 1)`, for searches of short spans.
    halves: OnceLock<Kept<N>>,
}
/// Maps that are made when they are first needed.
type Kept<const N: usize> = Box<[OnceLock<Box<StateMap<N>>>; MAX_DOUBLINGS as usize]>;
fn none<const N: usize>() -> Kept<N> {
    Box::new([const { OnceLock::new() }; MAX_DOUBLINGS as usize])
}

impl<const N: usize> Flow<N> {
    pub(in crate::transient) fn new(mode: &LinearMode<N>) -> Self {
        // Without a time constant any step does.
        let norm = mode.norm();
        let step = if norm == 0. {
            1.
        } else {
            (STEP_NORM / norm).log2().floor().exp2()
        };
        Self {
            step,
            maps: none(),
            halves: OnceLock::new(),
        }
    }

    fn map(&self, mode: &LinearMode<N>, level: usize) -> &StateMap<N> {
        self.maps[level].get_or_init(|| {
            Box::new(if level == 0 {
                mode.short(self.step)
            } else {
                let half = self.map(mode, level - 1);
                half.then(half)
            })
        })
    }

    /// Whole steps in `dt` and the rest. Both are exact, because the step is a power
    /// of two.
    fn split(&self, dt: Time) -> Result<(u64, f64), ModeError> {
        let dt = step::interval(dt).map_err(|_| ModeError::Interval)?;
        let steps = (dt / self.step).floor();
        if steps >= f64::from(MAX_DOUBLINGS).exp2() || self.step == 0. {
            return Err(ModeError::Interval);
        }
        let rest = if steps > 0. {
            dt - steps * self.step
        } else {
            dt
        };
        Ok((steps as u64, rest))
    }

    /// Maps for a search through `total`.
    pub(in crate::transient) fn ladder<'a>(
        &'a self,
        mode: &'a LinearMode<N>,
        total: Time,
    ) -> Result<Ladder<'a, N>, ModeError> {
        let (steps, _) = self.split(total)?;
        if steps > 0 {
            let doublings = (u64::BITS - steps.leading_zeros()).min(MAX_DOUBLINGS - 1);
            return Ok(Ladder {
                mode,
                flow: self,
                own: None,
                h: self.step,
                doublings: doublings as usize,
            });
        }
        // A span below the step takes one or two steps of the largest half that fits, so
        // the rounding level of the search fits the span. Spans of similar length share it.
        let h = power(total.into_base());
        // Both are powers of two. A span below the normal numbers has no level.
        let ratio = self.step / h;
        let level = if ratio.is_finite() {
            exponent(ratio)
        } else {
            0
        };
        let own = match level.checked_sub(1) {
            Some(k) if k < MAX_DOUBLINGS as usize => Cow::Borrowed(
                &**self.halves.get_or_init(none)[k].get_or_init(|| Box::new(mode.short(h))),
            ),
            _ => Cow::Owned(mode.short(h)),
        };
        Ok(Ladder {
            mode,
            flow: self,
            own: Some(own),
            h,
            doublings: 0,
        })
    }

    /// [`LinearMode::over`] from the maps that the flow keeps.
    pub(in crate::transient) fn over(
        &self,
        mode: &LinearMode<N>,
        dt: Time,
    ) -> Result<StateMap<N>, ModeError> {
        let (mut digits, rest) = self.split(dt)?;
        // The maps of one mode commute, so their order does not matter.
        let mut map = if rest > 0. || digits == 0 {
            mode.short(rest)
        } else {
            let first = digits.trailing_zeros();
            digits &= digits - 1;
            *self.map(mode, first as usize)
        };
        while digits != 0 {
            map = map.then(self.map(mode, digits.trailing_zeros() as usize));
            digits &= digits - 1;
        }
        mode.unbalanced(&map, dt)
    }

    /// State `dt` after `state`, with the accuracy of [`LinearMode::over`] but
    /// without a matrix product. `mode` is the one that the flow was made for.
    pub(in crate::transient) fn state(
        &self,
        mode: &LinearMode<N>,
        state: &[f64; N],
        dt: Time,
    ) -> Result<[f64; N], ModeError> {
        if !state.iter().all(|v| v.is_finite()) {
            return Err(ModeError::Input);
        }
        let (mut digits, rest) = self.split(dt)?;
        let mut x: [f64; N] = std::array::from_fn(|i| state[i] / mode.scale[i]);
        while digits != 0 {
            let level = digits.trailing_zeros();
            x = self.map(mode, level as usize).carry(&x);
            digits &= digits - 1;
        }
        if rest > 0. {
            // x + t (r + t/2 A (r + t/3 A (r + ...))) with the rate r = A x + b.
            let rate = sum(&apply(&mode.a, &x), &mode.b);
            let mut mean = rate;
            for k in (2..=TERMS).rev() {
                let factor = rest / f64::from(k);
                let turned = apply(&mode.a, &mean);
                mean = std::array::from_fn(|i| rate[i] + factor * turned[i]);
            }
            x = std::array::from_fn(|i| x[i] + rest * mean[i]);
        }
        let end: [f64; N] = std::array::from_fn(|i| x[i] * mode.scale[i]);
        if end.iter().all(|v| v.is_finite()) {
            Ok(end)
        } else {
            Err(ModeError::Range)
        }
    }
}

/// Maps of one mode over `h`, `2 h`, `4 h`, ... that resolve every time constant of
/// the mode on the way through a span, in balanced coordinates.
pub(in crate::transient) struct Ladder<'a, const N: usize> {
    mode: &'a LinearMode<N>,
    flow: &'a Flow<N>,
    /// Map over `h` when that is less than the step of the flow.
    own: Option<Cow<'a, StateMap<N>>>,
    pub(super) h: f64,
    pub(super) doublings: usize,
}

impl<const N: usize> Ladder<'_, N> {
    /// Units of the balanced coordinates.
    pub(super) fn scale(&self) -> &[f64; N] {
        &self.mode.scale
    }
    pub(super) fn map(&self, level: usize) -> &StateMap<N> {
        match &self.own {
            Some(map) => map,
            None => self.flow.map(self.mode, level),
        }
    }
}
