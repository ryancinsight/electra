//! Core loss of a soft magnetic material for sinusoidal and arbitrary flux.
//!
//! The Steinmetz law `p = k f^alpha B^beta` holds for a sine of amplitude `B`. The
//! improved generalized Steinmetz equation extends the same three parameters to any
//! periodic flux (K. Venkatachalam, C. R. Sullivan, T. Abdallah, H. Tacca, *IEEE
//! Workshop on Computers in Power Electronics*, 36, 2002):
//!
//! ```text
//! p = 1/T * integral of k_i |dB/dt|^alpha (peak-to-peak B of the loop)^(beta - alpha) dt
//! ```
//!
//! The waveform is split into its major loop and the minor loops inside it.
//!
//! Limits: the parameters hold near the frequency, flux, temperature and bias at
//! which they were measured. The equation has no loss at constant flux, so it misses
//! the relaxation after a fast edge that some ferrites show.
use aequitas::systems::si::quantities::{
    Area, Dimensionless, ElectricalImpedance, Frequency, MagneticFluxDensity, Time, Volume,
    VolumetricPowerDensity,
};
use eunomia::FloatElement;
use std::f64::consts::TAU;

/// Invalid material, waveform or core.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CoreLossError {
    /// Loss, frequency, flux density and flux exponent must be finite and positive, and
    /// the frequency exponent at least one.
    Material,
    /// Flux densities must be finite, times ascending within one positive period.
    Waveform,
    /// Core area, volume and turns must be positive.
    Core,
    /// A result exceeds the numeric range.
    DynamicRange,
}
impl core::fmt::Display for CoreLossError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Material => {
                "core material needs positive data and a frequency exponent of one or more"
            }
            Self::Waveform => {
                "flux waveform needs finite values at ascending times within its period"
            }
            Self::Core => "core area, volume and turns must be positive",
            Self::DynamicRange => "core loss exceeded the numeric range",
        })
    }
}
impl std::error::Error for CoreLossError {}

/// Loss density of a material for a sinusoidal flux.
#[derive(Clone, Copy, Debug)]
pub struct LossPoint {
    /// Frequency of the flux.
    pub frequency: Frequency,
    /// Amplitude of the flux density, half its peak-to-peak value.
    pub flux: MagneticFluxDensity,
    /// Mean loss per volume.
    pub loss: VolumetricPowerDensity,
}
impl LossPoint {
    fn logarithms(self) -> Option<[f64; 3]> {
        let values = [
            self.frequency.into_base(),
            self.flux.into_base(),
            self.loss.into_base(),
        ];
        values
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
            .then(|| values.map(f64::ln))
    }
}

/// Core shape and turns that turn a loss density into a circuit element.
#[derive(Clone, Copy, Debug)]
pub struct CoreShape {
    /// Cross section that carries the flux.
    pub area: Area,
    /// Volume of the core.
    pub volume: Volume,
    /// Turns of the winding across which the loss appears.
    pub turns: u32,
}

/// Material with a Steinmetz loss law.
///
/// ```
/// use electra_ac::{Frequency, magnetics::{LossPoint, Steinmetz}};
/// use aequitas::systems::si::quantities::{MagneticFluxDensity, VolumetricPowerDensity};
/// let point = |f, b, p| LossPoint { frequency: Frequency::from_base(f),
///     flux: MagneticFluxDensity::from_base(b), loss: VolumetricPowerDensity::from_base(p) };
/// // Three points of a loss chart in Hz, T and W/m^3.
/// let ferrite = Steinmetz::fit([point(100e3, 0.1, 50e3), point(200e3, 0.1, 130e3),
///     point(100e3, 0.2, 280e3)])?;
/// let [alpha, beta] = ferrite.exponents().map(|e| e.into_base());
/// assert!((alpha - 1.379).abs() < 1e-3 && (beta - 2.485).abs() < 1e-3);
/// # Ok::<(), electra_ac::magnetics::CoreLossError>(())
/// ```
#[derive(Clone, Copy, Debug)]
pub struct Steinmetz {
    reference: LossPoint,
    alpha: f64,
    beta: f64,
    /// `k_i` for a period of one, a flux of one and a loss of one.
    coefficient: f64,
}

impl Steinmetz {
    /// Law through one measured point with the exponents of frequency and flux.
    pub fn new(
        reference: LossPoint,
        frequency_exponent: Dimensionless,
        flux_exponent: Dimensionless,
    ) -> Result<Self, CoreLossError> {
        let (alpha, beta) = (frequency_exponent.into_base(), flux_exponent.into_base());
        if reference.logarithms().is_none()
            || !(alpha.is_finite() && alpha >= 1. && beta.is_finite() && beta > 0.)
        {
            return Err(CoreLossError::Material);
        }
        // Integral of |cos|^alpha over a turn is 2 B((alpha + 1)/2, 1/2).
        let ln_denom = (alpha - 1.) * TAU.ln()
            + (beta - alpha + 1.) * core::f64::consts::LN_2
            + (0.5 * (alpha + 1.)).ln_beta(0.5);
        let coefficient = (-ln_denom).exp();
        if !(coefficient.is_finite() && coefficient > 0.) {
            return Err(CoreLossError::DynamicRange);
        }
        Ok(Self {
            reference,
            alpha,
            beta,
            coefficient,
        })
    }

    /// Law through three measured points that differ in frequency and flux.
    pub fn fit(points: [LossPoint; 3]) -> Result<Self, CoreLossError> {
        let mut logarithms = [[0.; 3]; 3];
        for (slot, point) in logarithms.iter_mut().zip(points) {
            *slot = point.logarithms().ok_or(CoreLossError::Material)?;
        }
        let [a, b, c] = logarithms;
        let (f1, b1, p1) = (b[0] - a[0], b[1] - a[1], b[2] - a[2]);
        let (f2, b2, p2) = (c[0] - a[0], c[1] - a[1], c[2] - a[2]);
        let determinant = f1 * b2 - f2 * b1;
        // Points on one line of the chart leave both exponents infinite or undefined.
        Self::new(
            points[0],
            Dimensionless::from_base((p1 * b2 - p2 * b1) / determinant),
            Dimensionless::from_base((f1 * p2 - f2 * p1) / determinant),
        )
    }

    /// Exponents of frequency and flux density.
    pub fn exponents(&self) -> [Dimensionless; 2] {
        [self.alpha, self.beta].map(Dimensionless::from_base)
    }

    /// Loss density for a sinusoidal flux of the given amplitude.
    pub fn sinusoidal(
        &self,
        frequency: Frequency,
        amplitude: MagneticFluxDensity,
    ) -> Result<VolumetricPowerDensity, CoreLossError> {
        let f = frequency.into_base() / self.reference.frequency.into_base();
        let b = amplitude.into_base().abs() / self.reference.flux.into_base();
        if !(f.is_finite() && f >= 0. && b.is_finite()) {
            return Err(CoreLossError::Waveform);
        }
        self.density(f.powf(self.alpha) * b.powf(self.beta))
    }

    /// Loss density for a periodic flux with straight lines between its corners.
    ///
    /// The corners cover one period in ascending time. After the last one the flux
    /// returns to the first corner at the end of the `period`. A sampled waveform is a
    /// list of corners too. The work is linear in the number of corners.
    pub fn periodic(
        &self,
        corners: &[(Time, MagneticFluxDensity)],
        period: Time,
    ) -> Result<VolumetricPowerDensity, CoreLossError> {
        let period = period.into_base() * self.reference.frequency.into_base();
        let corner = |i: usize| {
            let (time, flux) = corners[i];
            (
                time.into_base() * self.reference.frequency.into_base(),
                flux.into_base() / self.reference.flux.into_base(),
            )
        };
        // From the lowest corner the first run rises and the last loop closes there.
        let lowest = (0..corners.len())
            .min_by(|&a, &b| corner(a).1.total_cmp(&corner(b).1))
            .ok_or(CoreLossError::Waveform)?;
        if !(period.is_finite() && period > 0.) {
            return Err(CoreLossError::Waveform);
        }
        let mut loops = Loops::default();
        for i in 0..corners.len() {
            let from = (lowest + i) % corners.len();
            let to = (from + 1) % corners.len();
            let ((start, b0), (end, b1)) = (corner(from), corner(to));
            let time = if to == 0 {
                end - start + period
            } else {
                end - start
            };
            if !(time > 0. && time <= period && b0.is_finite() && b1.is_finite()) {
                return Err(CoreLossError::Waveform);
            }
            if b0 != b1 {
                let weight = ((b1 - b0).abs() / time).powf(self.alpha - 1.);
                loops.run(b0, b1, weight, self.beta - self.alpha);
            }
        }
        self.density(self.coefficient * loops.total / period)
    }

    /// Resistance across the winding that takes the loss of a sinusoidal flux with the
    /// given amplitude. It falls with rising flux when the flux exponent exceeds two.
    pub fn resistance(
        &self,
        core: CoreShape,
        frequency: Frequency,
        amplitude: MagneticFluxDensity,
    ) -> Result<ElectricalImpedance, CoreLossError> {
        let (area, volume) = (core.area.into_base(), core.volume.into_base());
        if !(area.is_finite() && area > 0. && volume.is_finite() && volume > 0.) || core.turns == 0
        {
            return Err(CoreLossError::Core);
        }
        let loss = self.sinusoidal(frequency, amplitude)?.into_base() * volume;
        let peak = crate::angular::angular(frequency).into_base()
            * f64::from(core.turns)
            * area
            * amplitude.into_base();
        let resistance = 0.5 * peak / loss * peak;
        if resistance.is_finite() && resistance > 0. {
            Ok(ElectricalImpedance::from_base(resistance))
        } else {
            Err(CoreLossError::DynamicRange)
        }
    }

    fn density(&self, relative: f64) -> Result<VolumetricPowerDensity, CoreLossError> {
        let loss = self.reference.loss * relative;
        if loss.as_base().is_finite() {
            Ok(loss)
        } else {
            Err(CoreLossError::DynamicRange)
        }
    }
}

/// Splits a flux path into closed loops. The stack holds the runs that are still
/// open, alternately rising and falling, each with its starting level and the sum of
/// `|dB/dt|^(alpha - 1) |dB|` along it.
#[derive(Default)]
struct Loops {
    open: Vec<(f64, f64)>,
    total: f64,
}

impl Loops {
    /// Follow a straight line between two levels. The first line starts at the lowest
    /// level of the path.
    fn run(&mut self, from: f64, to: f64, weight: f64, exponent: f64) {
        let rises = to > from;
        if (self.open.len() % 2 == 1) != rises {
            self.open.push((from, 0.));
        }
        let mut here = from;
        // A run that returns to the level where the one before it began closes a loop.
        while let [.., (level, before), (turn, sum)] = self.open[..] {
            if (rises && to < level) || (!rises && to > level) {
                break;
            }
            let closed = before + sum + weight * (level - here).abs();
            self.total += closed * (level - turn).abs().powf(exponent);
            self.open.truncate(self.open.len() - 2);
            here = level;
            if here == to {
                return;
            }
        }
        if let Some((_, sum)) = self.open.last_mut() {
            *sum += weight * (to - here).abs();
        }
    }
}
