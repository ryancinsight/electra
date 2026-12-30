//! Vertical power MOSFET.
use super::{
    ChannelGain, ChargePoint, DiodeModel, PerVolt, Polarity, ThermodynamicTemperature,
    VoltPerKelvin, channel, not_negative, positive, positive_sum, root,
};
use crate::transient::Capacitance;
use crate::{
    Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential, ElectricalImpedance,
};
use aequitas::systems::si::quantities::ElectricCharge;

/// Parameters of a power MOSFET at the reference temperature, with the meaning of the
/// `VDMOS` model card of LTspice and ngspice.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PowerMosfetSpec {
    /// N or P channel. A P-channel part takes the values of its N-channel mirror image, so
    /// an enhancement type has a positive threshold here, where SPICE writes a negative VTO.
    pub polarity: Polarity,
    /// Threshold voltage. SPICE: VTO.
    pub threshold: ElectricPotential,
    /// Gain factor of the whole part. SPICE: KP.
    pub gain: ChannelGain,
    /// Growth of the current with the drain voltage. SPICE: LAMBDA.
    pub modulation: PerVolt,
    /// Loss of mobility with the gate voltage. SPICE: THETA.
    pub mobility: PerVolt,
    /// Conductance of the triode region over that of the square law. SPICE: MTRIODE.
    pub triode: Dimensionless,
    /// Width of the transition into weak inversion. The current falls by a factor e for
    /// each half of it. Zero ends the current at the threshold. SPICE: KSUBTHRES.
    pub transition: ElectricPotential,
    /// Resistance of the drift region. SPICE: RD.
    pub drain_resistance: ElectricalImpedance,
    /// Resistance of the source with its bond wires. SPICE: RS.
    pub source_resistance: ElectricalImpedance,
    /// Capacitance between gate and source. SPICE: CGS.
    pub gate_source: Capacitance,
    /// Gate to drain capacitance with the drain far above and far below the gate.
    /// SPICE: CGDMIN and CGDMAX.
    pub gate_drain: [Capacitance; 2],
    /// Steepness of the change between these two. SPICE: A.
    pub gate_drain_slope: PerVolt,
    /// Fall of the threshold with rising temperature. SPICE: TCVTH.
    pub threshold_drift: VoltPerKelvin,
    /// Exponent of the gain over temperature. SPICE: MU.
    pub gain_exponent: Dimensionless,
    /// Exponent of the drift resistance over temperature. SPICE: TEXP0.
    pub drain_exponent: Dimensionless,
    /// Temperature at which the parameters hold. SPICE: TNOM.
    pub reference: ThermodynamicTemperature,
}

impl Default for PowerMosfetSpec {
    /// Square-law part of 1 A/V² without resistances and charges, with a gain that falls
    /// with T^−1.5 and a drift resistance that grows with T^1.5.
    fn default() -> Self {
        let (volt, ohm) = (ElectricPotential::from_base, ElectricalImpedance::from_base);
        Self {
            polarity: Polarity::N,
            threshold: volt(0.),
            gain: ChannelGain::from_base(1.),
            modulation: PerVolt::from_base(0.),
            mobility: PerVolt::from_base(0.),
            triode: Dimensionless::from_base(1.),
            transition: volt(0.),
            drain_resistance: ohm(0.),
            source_resistance: ohm(0.),
            gate_source: Capacitance::from_base(0.),
            gate_drain: [Capacitance::from_base(0.); 2],
            gate_drain_slope: PerVolt::from_base(1.),
            threshold_drift: VoltPerKelvin::from_base(0.),
            gain_exponent: Dimensionless::from_base(-1.5),
            drain_exponent: Dimensionless::from_base(1.5),
            reference: ThermodynamicTemperature::from_base(300.15),
        }
    }
}

/// Power MOSFET at one temperature: channel, series resistances, body diode and charges.
///
/// The channel conducts in both directions. With a negative drain voltage the body diode
/// takes over what the channel does not carry, as in a synchronous rectifier or during the
/// dead time of a bridge. The channel law is that of the `VDMOS` model of ngspice; below
/// `−1 / (2 · modulation)` of drain voltage its prefactor is continued so that it stays
/// positive. In weak inversion this law saturates at a few millivolts of drain voltage,
/// below the 0.1 V of a real part. The model excludes quasi-saturation of the drift region, the gate resistance,
/// self-heating and the output charge beyond the junction of the body diode. Avalanche
/// comes with a body diode that has a breakdown.
///
/// ```
/// use electra_circuit::semiconductor::{
///     ChannelGain, DiodeModel, JunctionDiode, PowerMosfet, PowerMosfetSpec, ThermodynamicTemperature,
/// };
/// use electra_circuit::{Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance};
///
/// let volt = ElectricPotential::from_base;
/// let room = ThermodynamicTemperature::from_base(300.15);
/// let body = || JunctionDiode::new(
///     ElectricCurrent::from_base(1e-11), Dimensionless::from_base(1.1), room,
/// ).map(DiodeModel::new).unwrap();
/// let part = PowerMosfet::new(
///     &PowerMosfetSpec {
///         threshold: volt(3.),
///         gain: ChannelGain::from_base(40.),
///         drain_resistance: ElectricalImpedance::from_base(4e-3),
///         source_resistance: ElectricalImpedance::from_base(1e-3),
///         ..Default::default()
///     },
///     body(),
///     room,
/// ).unwrap();
/// // Switched on it conducts 10 A either way, far below the voltage of its diode.
/// let on = part.at(volt(10.), volt(0.0856)).unwrap();
/// let back = part.at(volt(10.), volt(-0.0856)).unwrap();
/// assert!((on.drain.into_base() - 10.).abs() < 0.1);
/// assert!((back.drain.into_base() + 10.).abs() < 0.1);
/// // Switched off the diode carries the reverse current.
/// let off = part.at(volt(0.), volt(-0.7)).unwrap();
/// assert_eq!(off.drain.into_base(), -off.body.into_base());
/// ```
pub struct PowerMosfet {
    channel: Channel,
    /// Drift and source resistance.
    series: [f64; 2],
    body: DiodeModel,
}

/// Channel and gate of a power MOSFET, inside its resistances and without its body diode.
#[derive(Clone, Copy)]
pub(crate) struct Channel {
    sign: f64,
    threshold: f64,
    gain: f64,
    modulation: f64,
    mobility: f64,
    triode: f64,
    transition: f64,
    gate_source: f64,
    /// Capacitance at no gate to drain voltage and the height of the step around it.
    gate_drain: [f64; 2],
    slope: f64,
}

impl Channel {
    pub fn sign(&self) -> f64 {
        self.sign
    }
    pub fn threshold(&self) -> f64 {
        self.threshold
    }
    pub fn gain(&self) -> f64 {
        self.gain
    }

    /// Current of the N-channel mirror image and its derivatives by gate and drain, both
    /// to the inner source.
    fn conduct(&self, gate: f64, drain: f64) -> [f64; 3] {
        let (long, long_slope) = positive_sum(self.modulation * drain);
        let (field, field_slope) = positive_sum(self.mobility * gate);
        let forward = drain >= 0.;
        // With a negative drain voltage the drain end is the source of the carriers.
        let above = gate - self.threshold - if forward { 0. } else { drain };
        let (over, bend) = channel::overdrive(above, self.transition);
        let [current, by_over, by_drain] = channel::current(over, self.triode * drain.abs());
        let gain = self.gain / field;
        let (by_gate, by_drain) = (long * by_over * bend, long * self.triode * by_drain);
        let sign = if forward { 1. } else { -1. };
        let lost = long * current * self.mobility * field_slope / field;
        let grown = current * self.modulation * long_slope;
        [
            sign * gain * long * current,
            sign * gain * (by_gate - lost),
            gain * (by_drain + if forward { grown } else { by_gate - grown }),
        ]
    }

    /// Current into the drain and its derivatives by the gate and drain voltage.
    pub fn evaluate(&self, vgs: f64, vds: f64) -> [f64; 3] {
        let [current, gm, gds] = self.conduct(self.sign * vgs, self.sign * vds);
        [self.sign * current, gm, gds]
    }

    /// Charge and capacitance between gate and source.
    pub fn gate_source(&self, voltage: f64) -> (f64, f64) {
        (self.gate_source * voltage, self.gate_source)
    }

    /// Charge and capacitance between gate and drain.
    pub fn gate_drain(&self, voltage: f64) -> (f64, f64) {
        let (charge, capacitance) = self.miller(self.sign * voltage);
        (self.sign * charge, capacitance)
    }

    /// Charge and capacitance between gate and drain of the N-channel mirror image.
    fn miller(&self, voltage: f64) -> (f64, f64) {
        let [middle, step] = self.gate_drain;
        let x = self.slope * voltage;
        let (area, height) = if voltage > 0. {
            // ln cosh x without overflow.
            let tail = (-2. * x).exp_m1();
            (x + (0.5 * tail).ln_1p(), -tail / (2. + tail))
        } else {
            let angle = x.atan();
            (x * angle - 0.5 * (x * x).ln_1p(), angle)
        };
        (
            middle.mul_add(voltage, step / self.slope * area),
            step.mul_add(height, middle),
        )
    }
}

/// Currents and slopes at one operating point, with the drain current positive into the drain.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PowerMosfetPoint {
    /// Drain current with the part of the body diode.
    pub drain: ElectricCurrent,
    /// Forward current of the body diode, from source to drain.
    pub body: ElectricCurrent,
    /// Derivative of the drain current by the gate voltage.
    pub gm: ElectricConductance,
    /// Derivative of the drain current by the drain voltage.
    pub gds: ElectricConductance,
    /// Gate to source and drain to source voltage across the channel, inside the resistances.
    pub channel: [ElectricPotential; 2],
}

/// Charges inside the resistances of a power MOSFET, each on the first electrode.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PowerMosfetCharge {
    /// Between gate and source.
    pub gate_source: ChargePoint,
    /// Between gate and drain.
    pub gate_drain: ChargePoint,
    /// Between drain and source, from the body diode.
    pub drain_source: ChargePoint,
}

impl PowerMosfet {
    /// Prepare a part for one temperature. The body diode must hold at that temperature.
    /// Returns `None` for a parameter outside its physical range.
    pub fn new(
        spec: &PowerMosfetSpec,
        body: DiodeModel,
        temperature: ThermodynamicTemperature,
    ) -> Option<Self> {
        let (t, t0) = (temperature.into_base(), spec.reference.into_base());
        let ratio = t / t0;
        let source = spec.source_resistance.into_base();
        let drift = spec.drain_resistance.into_base() * ratio.powf(spec.drain_exponent.into_base());
        let [least, most] = spec.gate_drain.map(|c| c.into_base());
        // The arctangent below zero falls by π/2 and the hyperbolic tangent above rises by 1.
        let step = (most - least) / (1. + std::f64::consts::FRAC_PI_2);
        let part = Channel {
            sign: spec.polarity.sign(),
            threshold: spec.threshold.into_base() - spec.threshold_drift.into_base() * (t - t0),
            gain: spec.gain.into_base() * ratio.powf(spec.gain_exponent.into_base()),
            modulation: spec.modulation.into_base(),
            mobility: spec.mobility.into_base(),
            triode: spec.triode.into_base(),
            transition: spec.transition.into_base(),
            gate_source: spec.gate_source.into_base(),
            gate_drain: [most - step, step],
            slope: spec.gate_drain_slope.into_base(),
        };
        let sizes = [
            part.modulation,
            part.mobility,
            part.transition,
            drift,
            source,
            part.gate_source,
            least,
            step,
        ];
        ([t, t0, part.gain, part.triode, part.slope]
            .into_iter()
            .all(positive)
            && sizes.into_iter().all(not_negative)
            && part.threshold.is_finite())
        .then_some(Self {
            channel: part,
            series: [drift, source],
            body,
        })
    }

    /// Channel current through the series resistances with its slopes, and the voltages
    /// that are left across the channel. Voltages and current of the N-channel mirror image.
    fn conducted(&self, gate: f64, drain: f64) -> ([f64; 3], [f64; 2]) {
        let [drift, source] = self.series;
        let whole = drift + source;
        let inner = |i: f64| [gate - source * i, drain - whole * i];
        let ideal = self.channel.conduct(gate, drain);
        let current = if whole == 0. || ideal[0] == 0. {
            ideal[0]
        } else {
            // With no current the resistances take nothing, and at `drain / whole` they take the
            // whole drain voltage. The current lies between, but not always below that of the
            // channel alone: less voltage can raise the prefactor for a reversed drain, and
            // the mobility of a depletion part.
            let most = drain / whole;
            let bounds = [most.min(0.), most.max(0.)];
            let start = ideal[0].clamp(bounds[0], bounds[1]);
            root::rising(bounds, start, |i| {
                let [gate, drain] = inner(i);
                let [current, gm, gds] = self.channel.conduct(gate, drain);
                (i - current, 1. + gm * source + gds * whole)
            })
        };
        let across = inner(current);
        let [_, gm, gds] = self.channel.conduct(across[0], across[1]);
        let feedback = 1. + gm * source + gds * whole;
        ([current, gm / feedback, gds / feedback], across)
    }

    /// Drain current with the body diode and its slopes, the current of that diode, and the
    /// voltages across the channel.
    fn solve(&self, vgs: f64, vds: f64) -> Option<([f64; 3], f64, [f64; 2])> {
        let (gate, drain) = (self.channel.sign * vgs, self.channel.sign * vds);
        if !(gate.is_finite() && drain.is_finite()) {
            return None;
        }
        let ([current, gm, gds], across) = self.conducted(gate, drain);
        let [body, conductance] = self.body.evaluate(-drain)?;
        let point = [self.channel.sign * (current - body), gm, gds + conductance];
        let across = across.map(|v| self.channel.sign * v);
        let finite = point.iter().all(|x| x.is_finite());
        finite.then_some((point, self.channel.sign * body, across))
    }

    /// Drain current and its slopes by the gate and drain voltage.
    pub(crate) fn evaluate(&self, vgs: f64, vds: f64) -> Option<[f64; 3]> {
        self.solve(vgs, vds).map(|(point, ..)| point)
    }

    /// The part inside the resistances.
    pub(crate) fn channel(&self) -> &Channel {
        &self.channel
    }
    /// Resistance of the drift region at this temperature.
    pub(crate) fn drain_resistance(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(self.series[0])
    }
    pub(crate) fn source_resistance(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(self.series[1])
    }
    pub(crate) fn body(&self) -> &DiodeModel {
        &self.body
    }

    /// Currents at the gate and drain terminal voltages, both to the source terminal.
    ///
    /// The voltages lost in the series resistances are solved here, so a circuit needs no
    /// extra nodes for them.
    pub fn at(&self, vgs: ElectricPotential, vds: ElectricPotential) -> Option<PowerMosfetPoint> {
        let ([drain, gm, gds], body, channel) = self.solve(vgs.into_base(), vds.into_base())?;
        Some(PowerMosfetPoint {
            drain: ElectricCurrent::from_base(drain),
            body: ElectricCurrent::from_base(body),
            gm: ElectricConductance::from_base(gm),
            gds: ElectricConductance::from_base(gds),
            channel: channel.map(ElectricPotential::from_base),
        })
    }

    /// Charges at the voltages across the channel, as [`PowerMosfetPoint::channel`] gives
    /// them. The body diode takes the same drain voltage, without its own series resistance.
    pub fn charge(&self, [gate, drain]: [ElectricPotential; 2]) -> Option<PowerMosfetCharge> {
        Some(PowerMosfetCharge {
            gate_source: ChargePoint::from_base(self.channel.gate_source(gate.into_base()))?,
            gate_drain: self.gate_drain_charge(gate - drain)?,
            drain_source: self.drain_source_charge(drain)?,
        })
    }

    /// Charge between gate and drain at the voltage between these two.
    ///
    /// The charge rises with the voltage, so it can define a capacitor that depends on its
    /// own voltage. So can [`PowerMosfet::drain_source_charge`], [`DiodeModel::charge`] and
    /// [`Depletion::at`](super::Depletion::at).
    pub fn gate_drain_charge(&self, voltage: ElectricPotential) -> Option<ChargePoint> {
        ChargePoint::from_base(self.channel.gate_drain(voltage.into_base()))
    }

    /// Charge between drain and source at the voltage between these two, from the depletion
    /// layer and the transit time of the body diode.
    pub fn drain_source_charge(&self, voltage: ElectricPotential) -> Option<ChargePoint> {
        // The cathode of the body diode is the drain of an N-channel part.
        let junction = ElectricPotential::from_base(-self.channel.sign * voltage.into_base());
        let diode = self.body.charge(junction)?;
        let charge = -self.channel.sign * diode.charge.into_base();
        ChargePoint::from_base((charge, diode.capacitance.into_base()))
    }

    /// Gate voltage at which the drain carries `load` with the full `supply` across it. The
    /// gate stays near this voltage while the drain switches.
    pub fn plateau(
        &self,
        supply: ElectricPotential,
        load: ElectricCurrent,
    ) -> Option<ElectricPotential> {
        let (drain, load) = (
            self.channel.sign * supply.into_base(),
            self.channel.sign * load.into_base(),
        );
        if !(positive(drain) && positive(load)) {
            return None;
        }
        // Each step doubles the voltage above the threshold until the current is reached.
        let excess = |gate: f64| {
            let volts = [gate, drain].map(|v| ElectricPotential::from_base(self.channel.sign * v));
            self.at(volts[0], volts[1]).map(|p| {
                (
                    self.channel.sign * p.drain.into_base() - load,
                    p.gm.into_base(),
                )
            })
        };
        let mut span = 1.;
        while excess(self.channel.threshold + span)?.0 < 0. {
            span *= 2.;
            if span > 1e6 {
                return None;
            }
        }
        let mut low = 1.;
        while excess(self.channel.threshold - low)?.0 > 0. {
            low *= 2.;
            if low > 1e6 {
                return None;
            }
        }
        let bounds = [self.channel.threshold - low, self.channel.threshold + span];
        let gate = root::rising(bounds, bounds[1], |gate| {
            excess(gate).unwrap_or((f64::NAN, f64::NAN))
        });
        Some(ElectricPotential::from_base(self.channel.sign * gate))
    }

    /// Charge that a slow gate drive has delivered on its way from zero to the gate voltage
    /// `vgs`, with an inductive `load` clamped to the `supply`. This is the gate charge curve
    /// of a data sheet.
    ///
    /// The drain stays at the supply until the channel carries the load, falls along the
    /// plateau while the gate voltage hardly moves, and ends at the on voltage. Currents
    /// that charge the output capacitance are left out, as they are small in the slow
    /// circuit that data sheets specify.
    pub fn gate_charge(
        &self,
        vgs: ElectricPotential,
        supply: ElectricPotential,
        load: ElectricCurrent,
    ) -> Option<ElectricCharge> {
        let (drain, load) = (
            self.channel.sign * supply.into_base(),
            self.channel.sign * load.into_base(),
        );
        let gate = self.channel.sign * vgs.into_base();
        if !(positive(drain) && positive(load) && gate.is_finite()) {
            return None;
        }
        let at = |drain: f64| {
            let volts = [gate, drain].map(|v| ElectricPotential::from_base(self.channel.sign * v));
            self.at(volts[0], volts[1])
        };
        let excess = |point: &PowerMosfetPoint| self.channel.sign * point.drain.into_base() - load;
        let mut point = at(drain)?;
        if excess(&point) > 0. {
            let settled = root::rising([0., drain], 0., |drain| {
                at(drain).map_or((f64::NAN, f64::NAN), |p| (excess(&p), p.gds.into_base()))
            });
            point = at(settled)?;
        }
        let [inner_gate, inner_drain] = point.channel.map(|v| self.channel.sign * v.into_base());
        let charge = self.channel.gate_source * inner_gate
            + self.channel.miller(inner_gate - inner_drain).0
            - self.channel.miller(-drain).0;
        charge
            .is_finite()
            .then(|| ElectricCharge::from_base(self.channel.sign * charge))
    }
}
