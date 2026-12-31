//! Ultrasound receiver-chain model: input-referred thermal noise, T/R gain/blanking state,
//! and single-rounding ADC quantization with a background-referenced signed rail.
//!
//! Models the post-analog-sum receiver electronics chain (matching the acoustic-pressure
//! interface of ultrasound array simulators such as `twsim`, arXiv:2612.37103):
//!
//! 1. **Input-referred acoustic-equivalent thermal noise**: white Gaussian noise with variance
//!    `σ_p² = k_B T Z F Δf / A` (using exact CODATA 2018 `BOLTZMANN_CONSTANT` from `aequitas`
//!    and counter-addressed deterministic streams from `tyche_core`).
//! 2. **Gain and T/R blanking stage**: samples inside any transmit blanking window `[t_start, t_end)`
//!    are forced to [`ReceiverState::Blanked`] (zero output); active samples are scaled by linear
//!    front-end gain `G` so input-referred SNR is gain-invariant.
//! 3. **Single-rounding signed ADC quantization**: a signed full-scale rail `R = headroom × peak_bg`
//!    is established from the peak magnitude in a designated background gate (typically `2×` peak
//!    in gate), and each summed sample undergoes **one** rounding (`round_ties_even`) onto the
//!    `B`-bit signed grid `[-2^(B-1), 2^(B-1) - 1]` with step `Δ = R / 2^(B-1)` (or passes through
//!    unquantized when [`AdcResolution::Unquantized`] is selected).

use crate::{Dimensionless, ElectricPotential, Frequency, Instant, Time};
use aequitas::systems::si::constants::BOLTZMANN_CONSTANT;
use aequitas::systems::si::quantities::{
    AcousticImpedance, Area, Pressure, PressureNoisePsd, ThermodynamicTemperature,
};
use std::error::Error;
use std::fmt;
use std::ops::{Div, Range};
use tyche_core::{Counter, Seed, SplitMix64, StandardNormal, UserDomain};

const RECEIVER_NOISE_DOMAIN: u64 = u64::from_le_bytes(*b"elrxnois");
type ReceiverNoiseStream = Counter<UserDomain<RECEIVER_NOISE_DOMAIN>, SplitMix64>;

/// Transducer receive sensitivity (`V / Pa`) converting acoustic pressure to voltage.
pub type ReceiveSensitivity = <ElectricPotential as Div<Pressure>>::Output;

/// Errors returned by ultrasound receiver-chain construction or execution.
#[derive(Clone, Debug, PartialEq)]
pub enum ReceiverError {
    /// Thermal noise parameters are non-finite or outside physical bounds.
    InvalidThermalNoise(&'static str),
    /// Receiver front-end gain is non-finite or non-positive.
    InvalidGain(&'static str),
    /// A blanking window, sample rate, or timestamp vector is invalid.
    InvalidBlanking(&'static str),
    /// ADC bit depth is outside the supported `1..=52` range.
    InvalidAdcBits(u8),
    /// Rail headroom factor is non-finite or non-positive.
    InvalidRailHeadroom,
    /// The background reference gate is empty or out of bounds.
    EmptyGate,
    /// Peak magnitude in the background reference gate is zero or non-finite.
    ZeroBackgroundRail,
    /// An input acoustic pressure sample is NaN or infinite.
    NonFiniteSample {
        /// Zero-based index of the offending sample.
        index: usize,
    },
    /// Timestamp and pressure sample slice lengths do not match.
    LengthMismatch {
        /// Length of the timestamp slice.
        times: usize,
        /// Length of the pressure slice.
        samples: usize,
    },
}

impl fmt::Display for ReceiverError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidThermalNoise(msg) => write!(f, "invalid thermal noise spec: {msg}"),
            Self::InvalidGain(msg) => write!(f, "invalid receiver gain: {msg}"),
            Self::InvalidBlanking(msg) => write!(f, "invalid blanking/timing config: {msg}"),
            Self::InvalidAdcBits(bits) => {
                write!(f, "ADC bit depth {bits} must lie in 1..=52")
            }
            Self::InvalidRailHeadroom => {
                f.write_str("ADC rail headroom factor must be finite and positive")
            }
            Self::EmptyGate => {
                f.write_str("background reference gate must be non-empty and in bounds")
            }
            Self::ZeroBackgroundRail => f.write_str(
                "background reference gate has zero peak magnitude; cannot set ADC rail",
            ),
            Self::NonFiniteSample { index } => {
                write!(f, "non-finite acoustic pressure sample at index {index}")
            }
            Self::LengthMismatch { times, samples } => write!(
                f,
                "receiver trace length mismatch: {times} timestamps vs {samples} samples"
            ),
        }
    }
}

impl Error for ReceiverError {}

/// Input-referred acoustic-equivalent white thermal noise specification:
/// `σ_p² = k_B T Z F Δf / A`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ThermalNoiseSpec {
    /// Medium / front-end absolute temperature `T` (e.g. `310.15 K`).
    pub temperature: ThermodynamicTemperature,
    /// Characteristic acoustic impedance `Z` of the medium (e.g. `1.48 MRayl`).
    pub acoustic_impedance: AcousticImpedance,
    /// Linear system noise factor `F >= 1.0` (e.g. `10^(14/10)` for `14 dB`).
    pub noise_factor: Dimensionless,
    /// Receiver noise bandwidth `Δf` (e.g. `20 MHz`).
    pub bandwidth: Frequency,
    /// Effective per-element active area `A` (in `m²`).
    pub element_area: Area,
}

impl ThermalNoiseSpec {
    /// Construct and validate a thermal noise specification from linear noise factor `F >= 1`.
    pub fn new(
        temperature: ThermodynamicTemperature,
        acoustic_impedance: AcousticImpedance,
        noise_factor: Dimensionless,
        bandwidth: Frequency,
        element_area: Area,
    ) -> Result<Self, ReceiverError> {
        let spec = Self {
            temperature,
            acoustic_impedance,
            noise_factor,
            bandwidth,
            element_area,
        };
        spec.validate()?;
        Ok(spec)
    }

    /// Construct from system noise figure in decibels (`NF_dB >= 0`, `F = 10^(NF_dB / 10)`).
    pub fn from_noise_figure_db(
        temperature: ThermodynamicTemperature,
        acoustic_impedance: AcousticImpedance,
        noise_figure_db: f64,
        bandwidth: Frequency,
        element_area: Area,
    ) -> Result<Self, ReceiverError> {
        if !noise_figure_db.is_finite() || noise_figure_db < 0.0 {
            return Err(ReceiverError::InvalidThermalNoise(
                "noise figure in dB must be finite and nonnegative",
            ));
        }
        let factor = 10.0_f64.powf(noise_figure_db / 10.0);
        Self::new(
            temperature,
            acoustic_impedance,
            Dimensionless::from_base(factor),
            bandwidth,
            element_area,
        )
    }

    /// Reference `twsim` (arXiv:2612.37103) thermal noise parameters:
    /// `T = 310.15 K`, `Z = 1.48 MRayl`, `NF = 14 dB`, `Δf = 20 MHz`, and per-element `area`.
    pub fn twsim_reference(element_area: Area) -> Result<Self, ReceiverError> {
        Self::from_noise_figure_db(
            ThermodynamicTemperature::from_base(310.15),
            AcousticImpedance::from_base(1.48e6),
            14.0,
            Frequency::from_base(20.0e6),
            element_area,
        )
    }

    /// Validate all physical parameters for finiteness and domain bounds.
    pub fn validate(&self) -> Result<(), ReceiverError> {
        let t = self.temperature.into_base();
        let z = self.acoustic_impedance.into_base();
        let f = self.noise_factor.into_base();
        let bw = self.bandwidth.into_base();
        let area = self.element_area.into_base();
        if !t.is_finite() || t <= 0.0 {
            return Err(ReceiverError::InvalidThermalNoise(
                "temperature must be finite and positive",
            ));
        }
        if !z.is_finite() || z <= 0.0 {
            return Err(ReceiverError::InvalidThermalNoise(
                "acoustic impedance must be finite and positive",
            ));
        }
        if !f.is_finite() || f < 1.0 {
            return Err(ReceiverError::InvalidThermalNoise(
                "linear noise factor F must be finite and >= 1.0",
            ));
        }
        if !bw.is_finite() || bw <= 0.0 {
            return Err(ReceiverError::InvalidThermalNoise(
                "bandwidth must be finite and positive",
            ));
        }
        if !area.is_finite() || area <= 0.0 {
            return Err(ReceiverError::InvalidThermalNoise(
                "element area must be finite and positive",
            ));
        }
        let var = self.variance_pa2();
        if !var.is_finite() || var <= 0.0 {
            return Err(ReceiverError::InvalidThermalNoise(
                "computed noise variance is not finite and positive",
            ));
        }
        Ok(())
    }

    /// One-sided acoustic-equivalent pressure noise power spectral density `k_B T Z F / A` (`Pa²/Hz`).
    #[must_use]
    pub fn psd(&self) -> PressureNoisePsd {
        let kb = *BOLTZMANN_CONSTANT.as_base();
        let psd = kb
            * self.temperature.into_base()
            * self.acoustic_impedance.into_base()
            * self.noise_factor.into_base()
            / self.element_area.into_base();
        PressureNoisePsd::from_base(psd)
    }

    /// Integrated white pressure noise variance `σ_p² = k_B T Z F Δf / A` in `Pa²`.
    #[must_use]
    pub fn variance_pa2(&self) -> f64 {
        self.psd().into_base() * self.bandwidth.into_base()
    }

    /// RMS acoustic-equivalent thermal noise pressure `σ_p = sqrt(k_B T Z F Δf / A)`.
    #[must_use]
    pub fn rms_pressure(&self) -> Pressure {
        Pressure::from_base(self.variance_pa2().sqrt())
    }

    /// Generate `count` independent, counter-addressed deterministic white Gaussian noise
    /// samples drawn from `N(0, σ_p²)` via [`tyche_core`].
    pub fn sample_noise(
        &self,
        seed: u64,
        stream_id: u64,
        count: usize,
    ) -> Result<Vec<Pressure>, ReceiverError> {
        self.validate()?;
        let sigma = self.rms_pressure().into_base();
        let stream_seed = Seed::new(ReceiverNoiseStream::word(Seed::new(seed), stream_id, 0));
        let mut out = Vec::with_capacity(count);
        for idx in 0..count {
            let z = StandardNormal::<f64, SplitMix64>::at(stream_seed, idx as u64, 0);
            out.push(Pressure::from_base(sigma * z));
        }
        Ok(out)
    }
}

/// Instantaneous receiver front-end operating state.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ReceiverState {
    /// T/R switch blanked (transmit dead-zone): receiver output forced to zero.
    Blanked,
    /// Active receive with linear amplitude gain `gain > 0`.
    Active {
        /// Linear receiver front-end gain.
        gain: Dimensionless,
    },
}

/// Half-open transmit blanking interval `[start, end)` during which the receiver is blanked.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BlankingWindow {
    start: Instant,
    end: Instant,
}

impl BlankingWindow {
    /// Construct a validated blanking interval `[start, end)` (`0 <= start <= end`).
    pub fn new(start: Instant, end: Instant) -> Result<Self, ReceiverError> {
        let s = start.into_time().into_base();
        let e = end.into_time().into_base();
        if !s.is_finite() || !e.is_finite() || s < 0.0 || e < s {
            return Err(ReceiverError::InvalidBlanking(
                "blanking window requires finite 0 <= start <= end",
            ));
        }
        Ok(Self { start, end })
    }

    /// Blanking window start instant (inclusive).
    #[must_use]
    pub const fn start(self) -> Instant {
        self.start
    }

    /// Blanking window end instant (exclusive).
    #[must_use]
    pub const fn end(self) -> Instant {
        self.end
    }

    /// True when `t` lies inside `[start, end)`.
    #[must_use]
    pub fn contains(self, t: Instant) -> bool {
        t >= self.start && t < self.end
    }

    /// Length `end - start` of this blanking interval (non-negative).
    #[must_use]
    pub fn duration(self) -> Time {
        self.end.into_time() - self.start.into_time()
    }

    /// True when the half-open intervals `[self.start, self.end)` and
    /// `[other.start, other.end)` share a non-empty subinterval.
    #[must_use]
    pub fn overlaps(self, other: Self) -> bool {
        self.start < self.end
            && other.start < other.end
            && self.start < other.end
            && other.start < self.end
    }

    /// True when the half-open interval `[start, end)` is completely contained in
    /// `[self.start, self.end)` (`start <= end` and both endpoints finite).
    #[must_use]
    pub fn contains_interval(self, start: Instant, end: Instant) -> bool {
        let s = start.into_time().into_base();
        let e = end.into_time().into_base();
        s.is_finite() && e.is_finite() && s <= e && start >= self.start && end <= self.end
    }

    /// Total duration within `[start, end)` that is **not** covered by the union of
    /// `windows`.
    ///
    /// Returns zero when `end <= start` or either endpoint is non-finite. Overlapping,
    /// unsorted, and adjacent blanking windows are merged before computing the uncovered
    /// remainder.
    #[must_use]
    pub fn uncovered_duration(windows: &[Self], start: Instant, end: Instant) -> Time {
        let s = start.into_time().into_base();
        let e = end.into_time().into_base();
        if !s.is_finite() || !e.is_finite() || e <= s {
            return Time::default();
        }
        let mut clipped: Vec<(f64, f64)> = windows
            .iter()
            .filter_map(|w| {
                let lo = w.start.into_time().into_base().max(s);
                let hi = w.end.into_time().into_base().min(e);
                (lo.is_finite() && hi.is_finite() && lo < hi).then_some((lo, hi))
            })
            .collect();
        if clipped.is_empty() {
            return Time::from_base(e - s);
        }
        clipped.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        let mut covered = 0.0;
        let (mut cur_lo, mut cur_hi) = clipped[0];
        for &(lo, hi) in &clipped[1..] {
            if lo <= cur_hi {
                cur_hi = cur_hi.max(hi);
            } else {
                covered += cur_hi - cur_lo;
                cur_lo = lo;
                cur_hi = hi;
            }
        }
        covered += cur_hi - cur_lo;
        Time::from_base(((e - s) - covered).max(0.0))
    }
}

/// Analog front-end gain and T/R switch blanking controller.
#[derive(Clone, Debug, PartialEq)]
pub struct GainBlankingStage {
    gain: Dimensionless,
    blanking_windows: Vec<BlankingWindow>,
}

impl GainBlankingStage {
    /// Construct a gain/blanking stage with linear gain (`gain > 0`) and blanking intervals.
    pub fn new(
        gain: Dimensionless,
        blanking_windows: Vec<BlankingWindow>,
    ) -> Result<Self, ReceiverError> {
        let g = gain.into_base();
        if !g.is_finite() || g <= 0.0 {
            return Err(ReceiverError::InvalidGain(
                "linear gain must be finite and positive",
            ));
        }
        Ok(Self {
            gain,
            blanking_windows,
        })
    }

    /// Construct from amplitude gain in decibels (`G = 10^(gain_db / 20)`).
    pub fn from_gain_db(
        gain_db: f64,
        blanking_windows: Vec<BlankingWindow>,
    ) -> Result<Self, ReceiverError> {
        if !gain_db.is_finite() {
            return Err(ReceiverError::InvalidGain("gain in dB must be finite"));
        }
        let linear = 10.0_f64.powf(gain_db / 20.0);
        Self::new(Dimensionless::from_base(linear), blanking_windows)
    }

    /// Unity-gain stage with no blanking windows.
    #[must_use]
    pub fn unity() -> Self {
        Self {
            gain: Dimensionless::from_base(1.0),
            blanking_windows: Vec::new(),
        }
    }

    /// Configured linear gain.
    #[must_use]
    pub const fn gain(&self) -> Dimensionless {
        self.gain
    }

    /// Configured blanking windows.
    #[must_use]
    pub fn blanking_windows(&self) -> &[BlankingWindow] {
        &self.blanking_windows
    }

    /// Receiver state at instant `t`.
    #[must_use]
    pub fn state_at(&self, t: Instant) -> ReceiverState {
        if self.blanking_windows.iter().any(|w| w.contains(t)) {
            ReceiverState::Blanked
        } else {
            ReceiverState::Active { gain: self.gain }
        }
    }

    /// Apply gain and blanking to a pressure trace sampled at `times`.
    pub fn apply(
        &self,
        times: &[Instant],
        pressure: &[Pressure],
    ) -> Result<(Vec<Pressure>, usize), ReceiverError> {
        if times.len() != pressure.len() {
            return Err(ReceiverError::LengthMismatch {
                times: times.len(),
                samples: pressure.len(),
            });
        }
        let mut out = Vec::with_capacity(pressure.len());
        let mut blanked = 0usize;
        for (idx, (&t, &p)) in times.iter().zip(pressure).enumerate() {
            let p_pa = p.into_base();
            if !p_pa.is_finite() {
                return Err(ReceiverError::NonFiniteSample { index: idx });
            }
            if !t.into_time().into_base().is_finite() {
                return Err(ReceiverError::InvalidBlanking("timestamps must be finite"));
            }
            match self.state_at(t) {
                ReceiverState::Blanked => {
                    blanked += 1;
                    out.push(Pressure::from_base(0.0));
                }
                ReceiverState::Active { gain } => {
                    let scaled = p_pa * gain.into_base();
                    if !scaled.is_finite() {
                        return Err(ReceiverError::NonFiniteSample { index: idx });
                    }
                    out.push(Pressure::from_base(scaled));
                }
            }
        }
        Ok((out, blanked))
    }
}

/// Selectable ADC resolution (matching `twsim` Exp. 1: 14-bit, 16-bit, or unquantized).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AdcResolution {
    /// Pass-through floating-point readout without quantization rounding.
    Unquantized,
    /// Signed `B`-bit quantization on `[-2^(B-1), 2^(B-1) - 1]` (`1 <= B <= 52`).
    Bits(u8),
}

impl AdcResolution {
    /// Standard 14-bit signed ADC (`twsim` Exp. 1).
    pub const BITS_14: Self = Self::Bits(14);
    /// Standard 16-bit signed ADC (`twsim` Exp. 1).
    pub const BITS_16: Self = Self::Bits(16);

    /// Validate bit depth.
    pub fn validate(self) -> Result<(), ReceiverError> {
        match self {
            Self::Unquantized => Ok(()),
            Self::Bits(b) if (1..=52).contains(&b) => Ok(()),
            Self::Bits(b) => Err(ReceiverError::InvalidAdcBits(b)),
        }
    }
}

/// Signed ADC full-scale rail calibrated from the peak background magnitude in a gate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BackgroundRail {
    rail: Pressure,
    peak_background: Pressure,
    headroom: Dimensionless,
}

impl BackgroundRail {
    /// Default rail headroom multiplier (`2.0`, i.e., `2×` peak background magnitude in gate).
    pub const DEFAULT_HEADROOM: f64 = 2.0;

    /// Compute the signed rail `headroom × max_{i in gate} |background[i]|`.
    pub fn from_gate(
        background: &[Pressure],
        gate: Range<usize>,
        headroom: Dimensionless,
    ) -> Result<Self, ReceiverError> {
        let h = headroom.into_base();
        if !h.is_finite() || h <= 0.0 {
            return Err(ReceiverError::InvalidRailHeadroom);
        }
        if gate.is_empty() || gate.end > background.len() {
            return Err(ReceiverError::EmptyGate);
        }
        let mut peak = 0.0_f64;
        for (offset, p) in background[gate.clone()].iter().enumerate() {
            let v = p.into_base();
            if !v.is_finite() {
                return Err(ReceiverError::NonFiniteSample {
                    index: gate.start + offset,
                });
            }
            peak = peak.max(v.abs());
        }
        let rail = peak * h;
        if !(peak > 0.0 && rail.is_finite() && rail > 0.0) {
            return Err(ReceiverError::ZeroBackgroundRail);
        }
        Ok(Self {
            rail: Pressure::from_base(rail),
            peak_background: Pressure::from_base(peak),
            headroom,
        })
    }

    /// Compute the signed rail over all samples whose timestamp falls in `[gate_start, gate_end]`.
    pub fn from_time_gate(
        times: &[Instant],
        background: &[Pressure],
        gate_start: Instant,
        gate_end: Instant,
        headroom: Dimensionless,
    ) -> Result<Self, ReceiverError> {
        if times.len() != background.len() {
            return Err(ReceiverError::LengthMismatch {
                times: times.len(),
                samples: background.len(),
            });
        }
        let s = gate_start.into_time().into_base();
        let e = gate_end.into_time().into_base();
        if !s.is_finite() || !e.is_finite() || e < s {
            return Err(ReceiverError::InvalidBlanking(
                "background time gate requires finite start <= end",
            ));
        }
        let h = headroom.into_base();
        if !h.is_finite() || h <= 0.0 {
            return Err(ReceiverError::InvalidRailHeadroom);
        }
        let mut count = 0usize;
        let mut peak = 0.0_f64;
        for (idx, (&t, &p)) in times.iter().zip(background).enumerate() {
            let ts = t.into_time().into_base();
            if !ts.is_finite() {
                return Err(ReceiverError::InvalidBlanking("timestamps must be finite"));
            }
            if ts >= s && ts <= e {
                let v = p.into_base();
                if !v.is_finite() {
                    return Err(ReceiverError::NonFiniteSample { index: idx });
                }
                peak = peak.max(v.abs());
                count += 1;
            }
        }
        if count == 0 {
            return Err(ReceiverError::EmptyGate);
        }
        let rail = peak * h;
        if !(peak > 0.0 && rail.is_finite() && rail > 0.0) {
            return Err(ReceiverError::ZeroBackgroundRail);
        }
        Ok(Self {
            rail: Pressure::from_base(rail),
            peak_background: Pressure::from_base(peak),
            headroom,
        })
    }

    /// Construct from an explicit pre-calibrated full-scale rail (`rail > 0`).
    pub fn explicit(rail: Pressure) -> Result<Self, ReceiverError> {
        let r = rail.into_base();
        if !r.is_finite() || r <= 0.0 {
            return Err(ReceiverError::ZeroBackgroundRail);
        }
        Ok(Self {
            rail,
            peak_background: Pressure::from_base(r / Self::DEFAULT_HEADROOM),
            headroom: Dimensionless::from_base(Self::DEFAULT_HEADROOM),
        })
    }

    /// Signed full-scale rail magnitude `R`.
    #[must_use]
    pub const fn rail(self) -> Pressure {
        self.rail
    }

    /// Peak background magnitude measured in the gate.
    #[must_use]
    pub const fn peak_background(self) -> Pressure {
        self.peak_background
    }

    /// Headroom multiplier (`rail / peak_background`).
    #[must_use]
    pub const fn headroom(self) -> Dimensionless {
        self.headroom
    }
}

/// Output of single-rounding ADC quantization.
#[derive(Clone, Debug, PartialEq)]
pub struct QuantizedRecord {
    /// Reconstructed pressure samples after single rounding (or untouched if unquantized).
    pub samples: Vec<Pressure>,
    /// Signed integer ADC codes in `[-2^(B-1), 2^(B-1) - 1]`, or `None` when unquantized.
    pub codes: Option<Vec<i64>>,
    /// Signed full-scale rail used for quantization.
    pub rail: Pressure,
    /// Quantization step `Δ = rail / 2^(B-1)`, or `None` when unquantized.
    pub lsb: Option<Pressure>,
    /// Number of samples saturated at the negative or positive ADC rail.
    pub clipped_samples: usize,
}

/// Single-rounding signed ADC quantizer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AdcQuantizer {
    resolution: AdcResolution,
    rail: BackgroundRail,
}

impl AdcQuantizer {
    /// Construct a validated single-rounding quantizer.
    pub fn new(resolution: AdcResolution, rail: BackgroundRail) -> Result<Self, ReceiverError> {
        resolution.validate()?;
        if let AdcResolution::Bits(bits) = resolution {
            let half_levels = (1u64 << (bits - 1)) as f64;
            let step = rail.rail().into_base() / half_levels;
            if !step.is_finite() || step <= 0.0 {
                return Err(ReceiverError::ZeroBackgroundRail);
            }
        }
        Ok(Self { resolution, rail })
    }

    /// Resolution of this quantizer.
    #[must_use]
    pub const fn resolution(self) -> AdcResolution {
        self.resolution
    }

    /// Signed full-scale rail of this quantizer.
    #[must_use]
    pub const fn rail(self) -> BackgroundRail {
        self.rail
    }

    /// Quantization step size `Δ = rail / 2^(B-1)`, or `None` when unquantized.
    #[must_use]
    pub fn lsb(self) -> Option<Pressure> {
        match self.resolution {
            AdcResolution::Unquantized => None,
            AdcResolution::Bits(bits) => {
                let half_levels = (1u64 << (bits - 1)) as f64;
                Some(Pressure::from_base(
                    self.rail.rail().into_base() / half_levels,
                ))
            }
        }
    }

    /// Quantize every sample with **exactly one** rounding onto the signed grid.
    pub fn quantize(self, samples: &[Pressure]) -> Result<QuantizedRecord, ReceiverError> {
        for (idx, p) in samples.iter().enumerate() {
            if !p.into_base().is_finite() {
                return Err(ReceiverError::NonFiniteSample { index: idx });
            }
        }
        match self.resolution {
            AdcResolution::Unquantized => Ok(QuantizedRecord {
                samples: samples.to_vec(),
                codes: None,
                rail: self.rail.rail(),
                lsb: None,
                clipped_samples: 0,
            }),
            AdcResolution::Bits(bits) => {
                let half_levels = 1i64 << (bits - 1);
                let min_code = -half_levels;
                let max_code = half_levels - 1;
                let step = self.rail.rail().into_base() / (half_levels as f64);
                let mut codes = Vec::with_capacity(samples.len());
                let mut out = Vec::with_capacity(samples.len());
                let mut clipped = 0usize;
                for &p in samples {
                    let raw = (p.into_base() / step).round_ties_even();
                    let code = if raw < min_code as f64 {
                        clipped += 1;
                        min_code
                    } else if raw > max_code as f64 {
                        clipped += 1;
                        max_code
                    } else {
                        raw as i64
                    };
                    codes.push(code);
                    out.push(Pressure::from_base((code as f64) * step));
                }
                Ok(QuantizedRecord {
                    samples: out,
                    codes: Some(codes),
                    rail: self.rail.rail(),
                    lsb: Some(Pressure::from_base(step)),
                    clipped_samples: clipped,
                })
            }
        }
    }
}

/// Complete output of one [`UltrasoundReceiverChain`] pass.
#[derive(Clone, Debug, PartialEq)]
pub struct ReceiverOutput {
    /// Post-quantization output samples, codes, rail, LSB, and clip count.
    pub quantized: QuantizedRecord,
    /// Pre-ADC analog output samples (after thermal noise addition, gain, and blanking).
    pub analog_samples: Vec<Pressure>,
    /// Input-referred thermal noise RMS pressure (`0 Pa` if thermal noise is disabled).
    pub input_noise_rms: Pressure,
    /// Number of samples blanked by the T/R switch.
    pub blanked_samples: usize,
}

impl ReceiverOutput {
    /// Convert the digitized acoustic pressure samples into electrical voltages using a
    /// transducer receive sensitivity `S_rx` (`V / Pa`).
    #[must_use]
    pub fn to_voltages(&self, sensitivity: ReceiveSensitivity) -> Vec<ElectricPotential> {
        let s = sensitivity.into_base();
        self.quantized
            .samples
            .iter()
            .map(|p| ElectricPotential::from_base(p.into_base() * s))
            .collect()
    }
}

/// Composable ultrasound receiver electronics chain operating on an analog channel-sum
/// acoustic pressure trace.
#[derive(Clone, Debug, PartialEq)]
pub struct UltrasoundReceiverChain {
    frontend: GainBlankingStage,
    thermal_noise: Option<ThermalNoiseSpec>,
    resolution: AdcResolution,
    rail_headroom: Dimensionless,
}

impl UltrasoundReceiverChain {
    /// Build a validated ultrasound receiver chain.
    pub fn new(
        frontend: GainBlankingStage,
        thermal_noise: Option<ThermalNoiseSpec>,
        resolution: AdcResolution,
        rail_headroom: Dimensionless,
    ) -> Result<Self, ReceiverError> {
        if let Some(noise) = &thermal_noise {
            noise.validate()?;
        }
        resolution.validate()?;
        let h = rail_headroom.into_base();
        if !h.is_finite() || h <= 0.0 {
            return Err(ReceiverError::InvalidRailHeadroom);
        }
        Ok(Self {
            frontend,
            thermal_noise,
            resolution,
            rail_headroom,
        })
    }

    /// Reference `twsim` (arXiv:2612.37103) receiver chain with unity gain, no blanking,
    /// `310.15 K / 1.48 MRayl / 14 dB / 20 MHz` thermal noise, `2×` background gate rail,
    /// and selectable [`AdcResolution`] (`BITS_14`, `BITS_16`, or `Unquantized`).
    pub fn twsim_reference(
        element_area: Area,
        resolution: AdcResolution,
    ) -> Result<Self, ReceiverError> {
        Self::new(
            GainBlankingStage::unity(),
            Some(ThermalNoiseSpec::twsim_reference(element_area)?),
            resolution,
            Dimensionless::from_base(BackgroundRail::DEFAULT_HEADROOM),
        )
    }

    /// Access the gain and blanking stage.
    #[must_use]
    pub const fn frontend(&self) -> &GainBlankingStage {
        &self.frontend
    }

    /// Access the input-referred thermal noise specification, if enabled.
    #[must_use]
    pub const fn thermal_noise(&self) -> Option<&ThermalNoiseSpec> {
        self.thermal_noise.as_ref()
    }

    /// Configured ADC resolution.
    #[must_use]
    pub const fn resolution(&self) -> AdcResolution {
        self.resolution
    }

    /// Configured rail headroom multiplier (default `2.0`).
    #[must_use]
    pub const fn rail_headroom(&self) -> Dimensionless {
        self.rail_headroom
    }

    /// Run the analog front-end (input-referred thermal noise + gain/blanking), calibrate the
    /// signed ADC rail from `background_gate` (`rail_headroom × peak` in gate), and perform
    /// single-rounding ADC quantization.
    pub fn process_with_background_gate(
        &self,
        times: &[Instant],
        summed_pressure: &[Pressure],
        background_gate: Range<usize>,
        seed: u64,
        stream_id: u64,
    ) -> Result<ReceiverOutput, ReceiverError> {
        let (analog, noise_rms, blanked) =
            self.run_analog_stage(times, summed_pressure, seed, stream_id)?;
        let rail = BackgroundRail::from_gate(&analog, background_gate, self.rail_headroom)?;
        let quantizer = AdcQuantizer::new(self.resolution, rail)?;
        let quantized = quantizer.quantize(&analog)?;
        Ok(ReceiverOutput {
            quantized,
            analog_samples: analog,
            input_noise_rms: noise_rms,
            blanked_samples: blanked,
        })
    }

    /// Run the analog front-end and quantize using a pre-calibrated [`BackgroundRail`]
    /// (for example, calibrated from a separate background-only control capture).
    pub fn process_with_rail(
        &self,
        times: &[Instant],
        summed_pressure: &[Pressure],
        rail: BackgroundRail,
        seed: u64,
        stream_id: u64,
    ) -> Result<ReceiverOutput, ReceiverError> {
        let (analog, noise_rms, blanked) =
            self.run_analog_stage(times, summed_pressure, seed, stream_id)?;
        let quantizer = AdcQuantizer::new(self.resolution, rail)?;
        let quantized = quantizer.quantize(&analog)?;
        Ok(ReceiverOutput {
            quantized,
            analog_samples: analog,
            input_noise_rms: noise_rms,
            blanked_samples: blanked,
        })
    }

    fn run_analog_stage(
        &self,
        times: &[Instant],
        summed_pressure: &[Pressure],
        seed: u64,
        stream_id: u64,
    ) -> Result<(Vec<Pressure>, Pressure, usize), ReceiverError> {
        if times.len() != summed_pressure.len() {
            return Err(ReceiverError::LengthMismatch {
                times: times.len(),
                samples: summed_pressure.len(),
            });
        }
        let (noise_draws, noise_rms) = match &self.thermal_noise {
            Some(spec) => (
                Some(spec.sample_noise(seed, stream_id, summed_pressure.len())?),
                spec.rms_pressure(),
            ),
            None => (None, Pressure::from_base(0.0)),
        };
        let mut combined = Vec::with_capacity(summed_pressure.len());
        for (idx, &p) in summed_pressure.iter().enumerate() {
            let v = p.into_base();
            if !v.is_finite() {
                return Err(ReceiverError::NonFiniteSample { index: idx });
            }
            let n = noise_draws
                .as_ref()
                .map_or(0.0, |draws| draws[idx].into_base());
            let sum = v + n;
            if !sum.is_finite() {
                return Err(ReceiverError::NonFiniteSample { index: idx });
            }
            combined.push(Pressure::from_base(sum));
        }
        let (analog, blanked) = self.frontend.apply(times, &combined)?;
        Ok((analog, noise_rms, blanked))
    }
}
