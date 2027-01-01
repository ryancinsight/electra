use super::*;
/// Noise analysis configuration for [`SmallSignal::noise_sweep`].
#[derive(Clone, Debug)]
pub struct NoiseSpec {
    /// Positive output node name.
    pub output_positive: String,
    /// Optional negative output node name (defaults to ground `"0"`).
    pub output_negative: Option<String>,
    /// Optional independent source name for input-referred noise PSD.
    pub input_source: Option<String>,
    /// Device temperature for thermal noise `4 k_B T G`.
    pub temperature: ThermodynamicTemperature,
}

/// Noise spectral density and per-source contributions at one frequency.
#[derive(Clone, Debug)]
pub struct NoisePoint {
    /// Cyclic frequency.
    pub frequency: Frequency,
    /// Total noise of the output voltage.
    pub output: VoltageNoisePsd,
    /// Noise at the input when `input_source` is set and has a gain.
    pub input: Option<InputNoise>,
    /// Noise of the output voltage from each source, by label.
    pub contributions: Vec<(String, VoltageNoisePsd)>,
}

/// Noise in the quantity of the input source that gives the same noise at the output.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum InputNoise {
    /// The input is a voltage source.
    Voltage(VoltageNoisePsd),
    /// The input is a current source.
    Current(CurrentNoisePsd),
}

impl InputNoise {
    /// Noise in series with a voltage source.
    #[must_use]
    pub fn voltage(self) -> Option<VoltageNoisePsd> {
        match self {
            Self::Voltage(density) => Some(density),
            Self::Current(_) => None,
        }
    }
    /// Noise beside a current source.
    #[must_use]
    pub fn current(self) -> Option<CurrentNoisePsd> {
        match self {
            Self::Current(density) => Some(density),
            Self::Voltage(_) => None,
        }
    }
}

/// White noise that a data sheet states for a part, such as the noise at the input of an
/// amplifier whose inside is not in the circuit. All generators are independent.
///
/// ```compile_fail
/// use aequitas::systems::si::spectral::VoltageAmplitudeSpectralDensity;
/// use electra_circuit::nonlinear::NoiseGenerator;
/// let density = VoltageAmplitudeSpectralDensity::from_base(1e-9);
/// let _ = NoiseGenerator::Current { name: "A1", nodes: ["in", "0"], density };
/// ```
#[derive(Clone, Copy, Debug)]
pub enum NoiseGenerator<'a> {
    /// In series with a voltage source of the circuit, which may be one of 0 V.
    Voltage {
        /// Name of the source.
        source: &'a str,
        /// Noise voltage.
        density: VoltageAmplitudeSpectralDensity,
    },
    /// Between two nodes.
    Current {
        /// Label of its contribution.
        name: &'a str,
        /// Ends of the generator.
        nodes: [&'a str; 2],
        /// Noise current.
        density: CurrentAmplitudeSpectralDensity,
    },
}

/// Noise sources that the device models do not have themselves.
#[derive(Clone, Copy, Debug, Default)]
pub struct AddedNoise<'a> {
    /// Flicker noise of devices.
    pub flicker: &'a [FlickerNoise],
    /// White noise from data sheets, labeled with the suffix `:added`.
    pub generators: &'a [NoiseGenerator<'a>],
}

/// Aggregated noise sweep result including trapezoidal RMS integrated output voltage noise.
#[derive(Clone, Debug)]
pub struct NoiseSummary {
    /// Frequency-by-frequency noise results.
    pub points: Vec<NoisePoint>,
    /// Integrated output RMS voltage noise across the swept band.
    pub integrated_rms: ElectricPotential,
}

impl NoiseSummary {
    /// Integrate over the points by the trapezoidal rule, in the order of their frequencies.
    pub(crate) fn new(points: Vec<NoisePoint>) -> Self {
        let mut order: Vec<&NoisePoint> = points.iter().collect();
        order.sort_by(|a, b| a.frequency.into_base().total_cmp(&b.frequency.into_base()));
        let square = order.windows(2).fold(0., |sum, pair| {
            let width = pair[1].frequency.into_base() - pair[0].frequency.into_base();
            sum + 0.5 * width * (pair[0].output + pair[1].output).into_base()
        });
        Self {
            integrated_rms: ElectricPotential::from_base(square.sqrt()),
            points,
        }
    }
}

/// Per-device flicker (`1/f`) noise coefficients (`KF * I^AF / f`).
#[derive(Clone, Debug)]
pub struct FlickerNoise {
    /// Device instance name (case-insensitive match).
    pub device_name: String,
    /// Flicker noise coefficient `KF`.
    pub kf: f64,
    /// Flicker noise current exponent `AF` (default `1.0`).
    pub af: f64,
}
