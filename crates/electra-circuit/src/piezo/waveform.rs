use super::ModalError;
use crate::{ElectricPotential, ElectricalImpedance, Instant};

/// Behavior outside the recorded time interval, including the pre-trigger interval.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WaveformBoundary {
    /// Extend endpoint voltages, including DC bias.
    Hold,
    /// Use a zero source voltage outside a finite burst.
    Zero,
    /// Reject missing coverage.
    Reject,
}

/// A validated, borrowed DAC waveform. Construction scans the input once.
/// Sampling requires no allocation, copying of buffers, or rescan.
#[derive(Clone, Copy, Debug)]
pub struct SampledDriveView<'a> {
    pub(super) times: &'a [Instant],
    pub(super) voltages: &'a [ElectricPotential],
    pub(super) source_impedance: ElectricalImpedance,
}

impl<'a> SampledDriveView<'a> {
    /// Reject empty, incomplete, unordered and non-finite records before interpolation.
    pub fn new(
        times: &'a [Instant],
        voltages: &'a [ElectricPotential],
        source_impedance: ElectricalImpedance,
    ) -> Result<Self, ModalError> {
        if times.len() != voltages.len() {
            return Err(ModalError::DimensionMismatch {
                expected: times.len(),
                got: voltages.len(),
            });
        }
        let r = source_impedance.into_base();
        if times.is_empty()
            || !r.is_finite()
            || r < 0.0
            || times
                .windows(2)
                .any(|p| p[0].into_time().into_base() >= p[1].into_time().into_base())
            || voltages.iter().any(|v| !v.into_base().is_finite())
        {
            return Err(ModalError::InvalidParameter(
                "invalid sampled waveform or source resistance",
            ));
        }
        Ok(Self {
            times,
            voltages,
            source_impedance,
        })
    }

    /// Interpolate within the closed interval, applying the requested boundary policy outside.
    pub fn sample(
        &self,
        time: Instant,
        boundary: WaveformBoundary,
    ) -> Result<(ElectricPotential, ElectricalImpedance), ModalError> {
        let t = time.into_time().into_base();
        let n = self.times.len();
        let before = t < self.times[0].into_time().into_base();
        if before || t > self.times[n - 1].into_time().into_base() {
            let voltage = match boundary {
                WaveformBoundary::Hold => self.voltages[if before { 0 } else { n - 1 }],
                WaveformBoundary::Zero => ElectricPotential::default(),
                WaveformBoundary::Reject => {
                    return Err(ModalError::InvalidStep(
                        "waveform does not cover sample time",
                    ));
                }
            };
            return Ok((voltage, self.source_impedance));
        }
        let i = self
            .times
            .partition_point(|ti| ti.into_time().into_base() <= t)
            - 1;
        let t0 = self.times[i].into_time().into_base();
        if t == t0 {
            return Ok((self.voltages[i], self.source_impedance));
        }
        let t1 = self.times[i + 1].into_time().into_base();
        let alpha = (t - t0) / (t1 - t0);
        let lo = self.voltages[i].into_base();
        let hi = self.voltages[i + 1].into_base();
        let v = if lo.is_sign_negative() == hi.is_sign_negative() {
            lo + alpha * (hi - lo)
        } else {
            (1.0 - alpha) * lo + alpha * hi
        };
        Ok((ElectricPotential::from_base(v), self.source_impedance))
    }
}
