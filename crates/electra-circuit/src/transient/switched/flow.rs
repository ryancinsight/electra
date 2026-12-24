//! States of one mode at many instants.
use super::{
    LinearMode, MAX_DOUBLINGS, ModeError, STEP_NORM, StateMap, TERMS, Time, apply, step, sum,
};
use std::sync::OnceLock;

/// Exact maps of a mode over a fixed power-of-two step and its doublings. They do
/// not depend on a duration, so one set serves every instant: the binary digits of
/// the number of whole steps select the maps, and a Taylor series carries the state
/// over the rest. A map is made when it is first needed.
pub(in crate::transient) struct Flow<const N: usize> {
    step: f64,
    maps: Vec<OnceLock<Box<StateMap<N>>>>,
}

impl<const N: usize> Flow<N> {
    pub(in crate::transient) fn new(mode: &LinearMode<N>) -> Self {
        // Without a finite step the series covers every duration.
        let step = (STEP_NORM / mode.norm()).log2().floor().exp2();
        Self {
            step,
            maps: vec![OnceLock::new(); MAX_DOUBLINGS as usize],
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
        let dt = step::interval(dt).map_err(|_| ModeError::Interval)?;
        // Both are exact, because the step is a power of two.
        let steps = (dt / self.step).floor();
        if steps >= f64::from(MAX_DOUBLINGS).exp2() || self.step == 0. {
            return Err(ModeError::Interval);
        }
        let rest = if steps > 0. {
            dt - steps * self.step
        } else {
            dt
        };
        let mut x: [f64; N] = std::array::from_fn(|i| state[i] / mode.scale[i]);
        let mut digits = steps as u64;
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
