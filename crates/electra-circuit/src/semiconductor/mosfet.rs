//! Lateral MOSFET with a bulk terminal.
use super::{
    ChannelGain, DiodePoint, JunctionDiode, PerVolt, Polarity, ThermodynamicTemperature, channel,
    not_negative, positive, temperature::silicon_gap, thermal_voltage,
};
use crate::{Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential};

/// Parameters of a lateral MOSFET at the reference temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MosfetSpec {
    /// N or P channel. A P-channel part takes the values of its N-channel mirror image, so
    /// an enhancement type has a positive threshold here, where SPICE writes a negative VTO.
    pub polarity: Polarity,
    /// Threshold voltage with the bulk at the source. SPICE: VTO.
    pub threshold: ElectricPotential,
    /// Gain factor of the drawn channel. SPICE: KP times W over the effective L.
    pub gain: ChannelGain,
    /// Growth of the current with the drain voltage. SPICE: LAMBDA.
    pub modulation: PerVolt,
    /// Square of the body effect coefficient, which is γ in √V. SPICE: GAMMA squared.
    pub body: ElectricPotential,
    /// Surface potential in strong inversion. SPICE: PHI.
    pub surface: ElectricPotential,
    /// Width of the transition into weak inversion, `2 n kT/q` for a slope factor n. Zero
    /// ends the current at the threshold, as in the SPICE level 1 model.
    pub transition: ElectricPotential,
    /// Saturation current of the bulk to source and bulk to drain junctions. SPICE: IS, or
    /// JS times the areas AS and AD. Zero leaves the junction out.
    pub junctions: [ElectricCurrent; 2],
    /// Temperature at which the parameters hold. SPICE: TNOM.
    pub reference: ThermodynamicTemperature,
}

impl Default for MosfetSpec {
    /// The default card of the SPICE level 1 model.
    fn default() -> Self {
        Self {
            polarity: Polarity::N,
            threshold: ElectricPotential::from_base(0.),
            gain: ChannelGain::from_base(2e-5),
            modulation: PerVolt::from_base(0.),
            body: ElectricPotential::from_base(0.),
            surface: ElectricPotential::from_base(0.6),
            transition: ElectricPotential::from_base(0.),
            junctions: [ElectricCurrent::from_base(1e-14); 2],
            reference: ThermodynamicTemperature::from_base(300.15),
        }
    }
}

/// Level 1 (Shichman–Hodges) MOSFET at one temperature, for both signs of the drain voltage.
///
/// The model has the body effect, channel-length modulation, both bulk junctions and the
/// temperature laws of SPICE. Weak inversion is optional and an addition to level 1.
/// It excludes velocity saturation, short-channel effects and all charges. Series
/// resistances belong to the circuit.
///
/// ```
/// use electra_circuit::semiconductor::{ChannelGain, Mosfet, MosfetSpec, PerVolt};
/// use electra_circuit::ElectricPotential;
///
/// let volt = ElectricPotential::from_base;
/// let spec = MosfetSpec {
///     threshold: volt(0.7),
///     gain: ChannelGain::from_base(2e-3),
///     modulation: PerVolt::from_base(0.02),
///     body: volt(0.16),
///     ..Default::default()
/// };
/// let part = Mosfet::new(&spec, spec.reference).unwrap();
/// // 1.3 V above the threshold: 2 mA/V² / 2 · 1.3² · (1 + 0.02 · 5).
/// let on = part.at(volt(2.), volt(5.), volt(0.)).unwrap();
/// assert!((on.channel.into_base() - 1.859e-3).abs() < 1e-15);
/// // Two volts between bulk and source raise the threshold.
/// let biased = part.at(volt(2.), volt(5.), volt(-2.)).unwrap();
/// assert!(biased.channel.into_base() < 0.7 * on.channel.into_base());
/// ```
pub struct Mosfet {
    sign: f64,
    threshold: f64,
    gain: f64,
    modulation: f64,
    body: f64,
    surface: f64,
    transition: f64,
    junctions: [Option<JunctionDiode>; 2],
    /// Whether this is the channel of a JFET, whose BETA is half the gain.
    jfet: bool,
}

/// Channel and junction currents at one operating point. Conductances are derivatives by
/// one voltage to the source with the other two fixed.
pub struct MosfetPoint {
    /// Channel current from drain to source.
    pub channel: ElectricCurrent,
    /// Derivative of the channel current by the gate voltage. SPICE: gm.
    pub gm: ElectricConductance,
    /// Derivative of the channel current by the drain voltage. SPICE: gds.
    pub gds: ElectricConductance,
    /// Derivative of the channel current by the bulk voltage. SPICE: gmbs.
    pub gmb: ElectricConductance,
    /// Current from bulk to source and from bulk to drain through the junctions, with
    /// the conductance of each.
    pub junctions: [DiodePoint; 2],
}

impl MosfetPoint {
    /// Current into the drain terminal.
    #[must_use]
    pub fn drain(&self) -> ElectricCurrent {
        self.channel - self.junctions[1].current
    }
    /// Current into the bulk terminal.
    #[must_use]
    pub fn bulk(&self) -> ElectricCurrent {
        self.junctions[0].current + self.junctions[1].current
    }
    /// Current into the source terminal.
    #[must_use]
    pub fn source(&self) -> ElectricCurrent {
        -self.channel - self.junctions[0].current
    }
}

impl Mosfet {
    /// Prepare a transistor for one temperature with the laws of SPICE: the gain goes with
    /// T^−1.5, and the threshold and surface potential follow the band gap of silicon for a
    /// gate of n-type polysilicon. Returns `None` for a parameter outside its physical range.
    pub fn new(spec: &MosfetSpec, temperature: ThermodynamicTemperature) -> Option<Self> {
        let (t, t0) = (temperature.into_base(), spec.reference.into_base());
        let (threshold, surface) = (spec.threshold.into_base(), spec.surface.into_base());
        let sizes = [
            spec.modulation.into_base(),
            spec.body.into_base(),
            spec.transition.into_base(),
            spec.junctions[0].into_base(),
            spec.junctions[1].into_base(),
        ];
        if !([t, t0, surface, spec.gain.into_base()]
            .into_iter()
            .all(positive)
            && sizes.into_iter().all(not_negative)
            && threshold.is_finite())
        {
            return None;
        }
        let sign = spec.polarity.sign();
        let rise = (t - t0) / t0;
        let (gap, gap0) = (silicon_gap(t), silicon_gap(t0));
        let moved = surface + (surface - gap0) * rise + (gap - gap0)
            - 3. * thermal_voltage(t) * rise.ln_1p();
        if !positive(moved) {
            return None;
        }
        let body = spec.body.into_base().sqrt();
        let growth = (gap0 / thermal_voltage(t0) - gap / thermal_voltage(t)).exp();
        let junction = |current: ElectricCurrent| {
            if current.into_base() == 0. {
                return Some(None);
            }
            let current = ElectricCurrent::from_base(current.into_base() * growth);
            JunctionDiode::new(current, Dimensionless::from_base(1.), temperature).map(Some)
        };
        Some(Self {
            sign,
            threshold: threshold
                + body * (moved.sqrt() - surface.sqrt())
                + 0.5 * (moved - surface)
                + sign * 0.5 * (gap0 - gap),
            gain: spec.gain.into_base() * (t / t0).powf(-1.5),
            modulation: spec.modulation.into_base(),
            body,
            surface: moved,
            transition: spec.transition.into_base(),
            junctions: [junction(spec.junctions[0])?, junction(spec.junctions[1])?],
            jfet: false,
        })
    }

    /// Current and its derivatives by gate, drain and bulk for a positive drain voltage.
    fn forward(&self, gate: f64, drain: f64, bulk: f64) -> [f64; 4] {
        let root = self.surface.sqrt();
        // The tangent continues the square root where the bulk junction conducts.
        let (width, slope) = if bulk <= 0. {
            let width = (self.surface - bulk).sqrt();
            (width, -0.5 / width)
        } else {
            let width = root - 0.5 * bulk / root;
            if width > 0. {
                (width, -0.5 / root)
            } else {
                (0., 0.)
            }
        };
        let above = gate - self.threshold - self.body * (width - root);
        let (over, bend) = channel::overdrive(above, self.transition);
        let [current, by_over, by_drain] = channel::current(over, drain);
        let gain = self.gain * self.modulation.mul_add(drain, 1.);
        let gm = gain * by_over * bend;
        [
            gain * current,
            gm,
            gain * by_drain + self.gain * self.modulation * current,
            -gm * self.body * slope,
        ]
    }

    /// Channel current with its slopes by gate, drain and bulk, then the current and
    /// conductance of the source and of the drain junction. The voltages are those of the
    /// gate, drain and bulk to the source.
    pub(crate) fn evaluate(&self, volts: [f64; 3]) -> Option<[[f64; 4]; 2]> {
        if !volts.iter().all(|v| v.is_finite()) {
            return None;
        }
        let [gate, drain, bulk] = volts.map(|v| self.sign * v);
        let [current, gm, gds, gmb] = if drain >= 0. {
            self.forward(gate, drain, bulk)
        } else {
            // Drain and source change places.
            let [i, g, d, b] = self.forward(gate - drain, -drain, bulk - drain);
            [-i, -g, g + d + b, -b]
        };
        let junction = |k: usize, voltage: f64| match &self.junctions[k] {
            Some(diode) => diode
                .at(ElectricPotential::from_base(voltage))
                .map(|p| [self.sign * p.current.into_base(), p.conductance.into_base()]),
            None => Some([0.; 2]),
        };
        let [source, drain] = [junction(0, bulk)?, junction(1, bulk - drain)?];
        let channel = [self.sign * current, gm, gds, gmb];
        channel
            .iter()
            .all(|x| x.is_finite())
            .then_some([channel, [source[0], source[1], drain[0], drain[1]]])
    }

    pub(crate) fn sign(&self) -> f64 {
        self.sign
    }
    /// The same channel as that of a JFET.
    pub(crate) fn of_jfet(self) -> Self {
        Self { jfet: true, ..self }
    }
    /// BETA of the part: the gain of a MOSFET, and half of it for a JFET.
    pub(crate) fn effective_gain(&self) -> f64 {
        if self.jfet {
            0.5 * self.gain
        } else {
            self.gain
        }
    }
    pub(crate) fn threshold(&self) -> f64 {
        self.threshold
    }
    /// Exponential of the source or drain junction.
    pub(crate) fn exponential(&self, end: usize) -> Option<[f64; 2]> {
        self.junctions[end].as_ref().map(JunctionDiode::exponential)
    }

    /// Currents at the gate, drain and bulk voltage, each to the source.
    pub fn at(
        &self,
        vgs: ElectricPotential,
        vds: ElectricPotential,
        vbs: ElectricPotential,
    ) -> Option<MosfetPoint> {
        let [channel, junctions] = self.evaluate([vgs, vds, vbs].map(|v| v.into_base()))?;
        let slope = ElectricConductance::from_base;
        let junction = |k: usize| DiodePoint {
            current: ElectricCurrent::from_base(junctions[2 * k]),
            conductance: slope(junctions[2 * k + 1]),
        };
        Some(MosfetPoint {
            channel: ElectricCurrent::from_base(channel[0]),
            gm: slope(channel[1]),
            gds: slope(channel[2]),
            gmb: slope(channel[3]),
            junctions: [junction(0), junction(1)],
        })
    }
}
