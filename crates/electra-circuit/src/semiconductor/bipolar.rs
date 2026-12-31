//! Gummel–Poon transistor.
use super::{
    ChargePoint, Depletion, DepletionSpec, Polarity, SaturationLaw, ThermodynamicTemperature,
    not_negative, positive, positive_sum, thermal_voltage,
};
use crate::transient::{Capacitance, Time};
use crate::{
    Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential, ElectricalImpedance,
};
use std::f64::consts::FRAC_PI_2;

/// Parameters of a Gummel–Poon transistor at the reference temperature of its `law`.
///
/// [`Default`] is the ideal transistor of the SPICE default card. An effect is absent
/// while its voltage or current is infinite, or its leakage, resistance, time or
/// capacitance is zero.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BipolarSpec {
    /// NPN or PNP. The other parameters do not change sign for a PNP transistor.
    pub polarity: Polarity,
    /// Transport saturation current. SPICE: IS.
    pub saturation: ElectricCurrent,
    /// Ideal forward and reverse current gain. SPICE: BF and BR.
    pub gain: [Dimensionless; 2],
    /// Forward and reverse emission coefficient. SPICE: NF and NR.
    pub emission: [Dimensionless; 2],
    /// Forward and reverse Early voltage. SPICE: VAF and VAR.
    pub early: [ElectricPotential; 2],
    /// Corner of the forward and reverse gain at high current. SPICE: IKF and IKR.
    pub knee: [ElectricCurrent; 2],
    /// Exponent of the loss of gain above the knee, 0.5 in the original model. SPICE: NKF.
    pub roll_off: Dimensionless,
    /// Leakage saturation current of the emitter and collector junction. SPICE: ISE and ISC.
    pub leakage: [ElectricCurrent; 2],
    /// Emission coefficient of the two leakages. SPICE: NE and NC.
    pub leakage_emission: [Dimensionless; 2],
    /// Base resistance at low current and its least value at high current. SPICE: RB and RBM.
    pub base_resistance: [ElectricalImpedance; 2],
    /// Base current at which the resistance is halfway to its least value. If infinite, the
    /// resistance follows the base charge instead. SPICE: IRB.
    pub crowding: ElectricCurrent,
    /// Resistance of the emitter lead. SPICE: RE.
    pub emitter_resistance: ElectricalImpedance,
    /// Resistance of the collector. SPICE: RC.
    pub collector_resistance: ElectricalImpedance,
    /// Depletion layers of the emitter and collector junction. SPICE: CJE and CJC with
    /// VJE, MJE, VJC, MJC and FC.
    pub depletion: [DepletionSpec; 2],
    /// Part of the collector depletion charge behind the base resistance. SPICE: XCJC.
    pub inner_collector: Dimensionless,
    /// Forward and reverse transit time. SPICE: TF and TR.
    pub transit: [Time; 2],
    /// Growth of the forward transit time at high current. SPICE: XTF.
    pub transit_growth: Dimensionless,
    /// Collector voltage that lowers this growth. SPICE: VTF.
    pub transit_voltage: ElectricPotential,
    /// Current at which this growth sets in. SPICE: ITF, with zero for a growth at any current.
    pub transit_current: ElectricCurrent,
    /// Exponent of the change of both gains with temperature. SPICE: XTB.
    pub gain_exponent: Dimensionless,
    /// Reference temperature, gap and exponent of the saturation current.
    pub law: SaturationLaw,
}

impl Default for BipolarSpec {
    fn default() -> Self {
        let number = Dimensionless::from_base;
        let never = f64::INFINITY;
        Self {
            polarity: Polarity::N,
            saturation: ElectricCurrent::from_base(1e-16),
            gain: [number(100.), number(1.)],
            emission: [number(1.); 2],
            early: [ElectricPotential::from_base(never); 2],
            knee: [ElectricCurrent::from_base(never); 2],
            roll_off: number(0.5),
            leakage: [ElectricCurrent::from_base(0.); 2],
            leakage_emission: [number(1.5), number(2.)],
            base_resistance: [ElectricalImpedance::from_base(0.); 2],
            crowding: ElectricCurrent::from_base(never),
            emitter_resistance: ElectricalImpedance::from_base(0.),
            collector_resistance: ElectricalImpedance::from_base(0.),
            depletion: [DepletionSpec {
                built_in: ElectricPotential::from_base(0.75),
                grading: number(0.33),
                ..Default::default()
            }; 2],
            inner_collector: number(1.),
            transit: [Time::from_base(0.); 2],
            transit_growth: number(0.),
            transit_voltage: ElectricPotential::from_base(never),
            transit_current: ElectricCurrent::from_base(0.),
            gain_exponent: number(0.),
            law: SaturationLaw::silicon(),
        }
    }
}

/// Exponential of one junction: `scale · (exp(v / slope) − 1)`.
#[derive(Clone, Copy, Debug)]
struct Exponential {
    scale: f64,
    slope: f64,
}

impl Exponential {
    /// Current and conductance.
    fn at(self, voltage: f64) -> (f64, f64) {
        if self.scale == 0. {
            return (0., 0.);
        }
        let x = voltage / self.slope;
        (self.scale * x.exp_m1(), self.scale / self.slope * x.exp())
    }
}

/// Gummel–Poon transistor at one temperature.
///
/// The model has the Early effect, the loss of gain at high injection and by leakage, the
/// base resistance with crowding, the charges of both depletion layers and of the
/// minority carriers, and the change of all of them with temperature as in SPICE.
/// It excludes quasi-saturation of the collector, breakdown, the substrate junction, the
/// excess phase and self-heating.
///
/// Its voltages are those inside the series resistances. Add the resistances to the
/// circuit, with the base resistance of each [`BipolarPoint`].
///
/// ```
/// use electra_circuit::semiconductor::{Bipolar, BipolarSpec, Polarity, ThermodynamicTemperature};
/// use electra_circuit::{ElectricCurrent, ElectricPotential};
///
/// let volt = ElectricPotential::from_base;
/// let pnp = Bipolar::new(
///     &BipolarSpec {
///         polarity: Polarity::P,
///         saturation: ElectricCurrent::from_base(1e-14),
///         early: [volt(50.), volt(f64::INFINITY)],
///         ..Default::default()
///     },
///     ThermodynamicTemperature::from_base(300.15),
/// ).unwrap();
/// // Base 0.65 V below the emitter, collector 5 V below it.
/// let point = pnp.at(volt(-0.65), volt(4.35)).unwrap();
/// assert!(point.collector.into_base() < -0.7e-3);
/// // The output resistance is close to the Early voltage over the current.
/// let resistance = 54.35 / -point.collector.into_base();
/// assert!((point.output.into_base() * resistance - 1.).abs() < 0.01);
/// ```
#[derive(Clone, Copy, Debug)]
pub struct Bipolar {
    sign: f64,
    forward: Exponential,
    reverse: Exponential,
    leakage: [Exponential; 2],
    /// Reciprocal gains, Early voltages and knee currents.
    inverse_gain: [f64; 2],
    inverse_early: [f64; 2],
    inverse_knee: [f64; 2],
    roll_off: f64,
    base: [f64; 2],
    crowding: f64,
    emitter: f64,
    collector: f64,
    depletion: [Depletion; 2],
    inner: f64,
    transit: [f64; 2],
    growth: f64,
    inverse_growth_voltage: f64,
    growth_current: f64,
}

/// Currents of the branches of an NPN transistor and their slopes in SI base units.
pub(crate) struct Branches {
    /// From collector to emitter.
    pub transport: f64,
    /// From base to emitter and from base to collector.
    pub emitter: f64,
    pub collector: f64,
    pub transfer: f64,
    pub input: f64,
    pub feedback: f64,
    pub output: f64,
    /// Base resistance and its derivatives by the base-emitter and base-collector voltage.
    pub resistance: [f64; 3],
}

/// Terminal currents, positive into the transistor, and the small-signal conductances of
/// the hybrid-π circuit.
///
/// The conductances are the derivatives of the inner currents: at a fixed collector to
/// emitter voltage the collector current changes by `transfer − feedback` per volt of
/// base voltage, and at a fixed base voltage by `output + feedback` per volt of the
/// collector voltage.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BipolarPoint {
    /// Collector current.
    pub collector: ElectricCurrent,
    /// Base current.
    pub base: ElectricCurrent,
    /// Emitter current.
    pub emitter: ElectricCurrent,
    /// Transconductance of the transport current. SPICE: gm.
    pub transfer: ElectricConductance,
    /// Conductance of the emitter junction to the base. SPICE: gpi.
    pub input: ElectricConductance,
    /// Conductance of the collector junction to the base. SPICE: gmu.
    pub feedback: ElectricConductance,
    /// Output conductance of the transport current. SPICE: go.
    pub output: ElectricConductance,
    /// Resistance between the base terminal and the inner base at this current.
    pub base_resistance: ElectricalImpedance,
}

/// Charges at one operating point, on the p side of each junction of an NPN transistor.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BipolarCharge {
    /// Charge between the inner base and the emitter, and its derivative by the
    /// base-emitter voltage.
    pub emitter: ChargePoint,
    /// Derivative of the emitter charge by the base-collector voltage.
    pub emitter_transfer: Capacitance,
    /// Charge between the inner base and the collector.
    pub collector: ChargePoint,
}

impl Bipolar {
    /// Prepare a transistor for one temperature. Returns `None` for a parameter outside its
    /// physical range.
    pub fn new(spec: &BipolarSpec, temperature: ThermodynamicTemperature) -> Option<Self> {
        let kelvin = temperature.into_base();
        let growth = spec.law.growth(kelvin, 1.)?;
        let thermal = thermal_voltage(kelvin);
        let gain = (kelvin / spec.law.reference.into_base()).powf(spec.gain_exponent.into_base());
        let junction = |scale: f64, emission: f64, least: bool| {
            let (scale, slope) = (scale, thermal * emission);
            let valid = positive(slope)
                && if least {
                    positive(scale)
                } else {
                    not_negative(scale)
                };
            valid.then_some(Exponential { scale, slope })
        };
        let transport = |k: usize| {
            let current = spec.saturation.into_base() * growth.exp();
            junction(current, spec.emission[k].into_base(), true)
        };
        let leakage = |k: usize| {
            let emission = spec.leakage_emission[k].into_base();
            let current = spec.leakage[k].into_base() * (growth / emission).exp() / gain;
            junction(current, emission, false)
        };
        let layer = |k: usize| {
            Depletion::at_temperature(&spec.depletion[k], temperature, spec.law.reference)
        };
        // Infinity stands for an absent effect, and has a reciprocal of zero.
        let inverse = |value: f64| (value > 0.).then(|| value.recip());
        let [low, high] = spec.base_resistance.map(|r| r.into_base());
        let model = Self {
            sign: spec.polarity.sign(),
            forward: transport(0)?,
            reverse: transport(1)?,
            leakage: [leakage(0)?, leakage(1)?],
            inverse_gain: [
                inverse(spec.gain[0].into_base() * gain)?,
                inverse(spec.gain[1].into_base() * gain)?,
            ],
            inverse_early: [
                inverse(spec.early[0].into_base())?,
                inverse(spec.early[1].into_base())?,
            ],
            inverse_knee: [
                inverse(spec.knee[0].into_base())?,
                inverse(spec.knee[1].into_base())?,
            ],
            roll_off: spec.roll_off.into_base(),
            base: [low, high],
            crowding: spec.crowding.into_base(),
            emitter: spec.emitter_resistance.into_base(),
            collector: spec.collector_resistance.into_base(),
            depletion: [layer(0)?, layer(1)?],
            inner: spec.inner_collector.into_base(),
            transit: spec.transit.map(|t| t.into_base()),
            growth: spec.transit_growth.into_base(),
            // The factor 1.44 makes VTF the voltage at which the growth is halved.
            inverse_growth_voltage: inverse(1.44 * spec.transit_voltage.into_base())?,
            growth_current: spec.transit_current.into_base(),
        };
        let finite = [
            model.inverse_gain[0],
            model.inverse_gain[1],
            model.inverse_early[0],
            model.inverse_early[1],
            model.inverse_knee[0],
            model.inverse_knee[1],
            model.inverse_growth_voltage,
        ];
        let sizes = [
            low,
            high,
            model.emitter,
            model.collector,
            model.transit[0],
            model.transit[1],
            model.growth,
            model.growth_current,
        ];
        (finite.into_iter().all(f64::is_finite)
            && sizes.into_iter().all(not_negative)
            && high <= low
            && model.crowding > 0.
            && (0. ..=1.).contains(&model.inner)
            && model.roll_off > 0.
            && model.roll_off <= 1.)
            .then_some(model)
    }

    /// Transistor polarity (`Polarity::N` for NPN, `Polarity::P` for PNP).
    #[must_use]
    pub const fn polarity(&self) -> Polarity {
        if self.sign > 0. {
            Polarity::N
        } else {
            Polarity::P
        }
    }

    /// Resistance of the emitter lead.
    #[must_use]
    pub fn emitter_resistance(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(self.emitter)
    }
    /// Resistance of the collector.
    #[must_use]
    pub fn collector_resistance(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(self.collector)
    }
    /// Base resistance at low current. Zero means that the transistor has none.
    #[must_use]
    pub fn base_resistance(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(self.base[0])
    }

    /// Base charge over its value without bias, and its derivatives by both voltages.
    fn base_charge(&self, [vbe, vbc]: [f64; 2], forward: [f64; 2], reverse: [f64; 2]) -> [f64; 3] {
        // The widths of both depletion layers. The sum is 1 − Vbc/VAF − Vbe/VAR as far as it
        // stays above one half.
        let (width, bend) =
            positive_sum(-(vbc * self.inverse_early[0]) - vbe * self.inverse_early[1]);
        let early = width.recip();
        let grow = early * bend;
        let injected = forward[0].mul_add(self.inverse_knee[0], reverse[0] * self.inverse_knee[1]);
        let (sum, slope) = if self.inverse_knee == [0.; 2] {
            (1., 0.)
        } else {
            let (argument, bend) = positive_sum(4. * injected);
            let power = if self.roll_off == 0.5 {
                argument.sqrt()
            } else {
                argument.powf(self.roll_off)
            };
            (
                0.5 + 0.5 * power,
                2. * self.roll_off * bend * power / argument,
            )
        };
        let charge = early * sum;
        [
            charge,
            grow * charge * self.inverse_early[1]
                + early * slope * forward[1] * self.inverse_knee[0],
            grow * charge * self.inverse_early[0]
                + early * slope * reverse[1] * self.inverse_knee[1],
        ]
    }

    /// Resistance to the inner base at a base charge and a base current, and its
    /// derivatives by both.
    fn spreading(&self, charge: f64, base: f64) -> [f64; 3] {
        let [low, high] = self.base;
        if low == high {
            return [low, 0., 0.];
        }
        let part = low - high;
        if self.crowding == f64::INFINITY {
            let share = part / charge;
            return [high + share, -share / charge, 0.];
        }
        // Current crowding under the emitter: `3 (tan z − z) / (z tan² z)` with SPICE3f5/ngspice's
        // fit constants (`14.59025 ≈ 144/π²`, `2.4317 ≈ 24/π²`) for z tan z = 12 I / (π² IRB).
        // Because `sqrt(14.59025) / 2.4317` slightly exceeds `π/2`, clamp at `z >= π/2 - 1e-14`
        // (or overflowed `root`) to the physical high-current asymptote `R_B = RBM` (`share = 0`),
        // preventing negative `R_B` above `|I_B|/IRB > 5.7845e9` and `NaN` above `~1.2e307`.
        if base.is_nan() {
            return [f64::NAN, 0., f64::NAN];
        }
        const A: f64 = 14.59025;
        const B: f64 = 2.4317;
        let ratio = base.abs() / self.crowding;
        let root = A.mul_add(ratio, 1.).sqrt();
        if !root.is_finite() {
            return [high, 0., 0.];
        }
        // (√(1 + A r) − 1) / (B √r) = A √r / (B (root + 1)) without cancellation.
        let z = A * ratio.sqrt() / (B * (root + 1.));
        if !z.is_finite() || z >= FRAC_PI_2 - 1e-14 {
            return [high, 0., 0.];
        }
        let (share, slope) = if z < 0.05 {
            let square = z * z;
            (
                1. - square * (12. / 45. + square * (12. / 315.)),
                -z * (24. / 45. + square * (48. / 315.)),
            )
        } else {
            let cotangent = z.tan().recip();
            let turn = -cotangent.mul_add(cotangent, 1.);
            (
                3. * cotangent * (z.recip() - cotangent),
                3. * (turn * (z.recip() - 2. * cotangent) - cotangent / (z * z)),
            )
        };
        // d(ln z)/d(ln r) = 1/2 − (root − 1) / (2 root), which is 1 / (2 root).
        let by_base = if base == 0. {
            // Without base current the fall sets in with the current itself.
            -part * 12. / 45. * (0.5 * A / B).powi(2) / self.crowding
        } else {
            part * slope * z / (2. * root * base)
        };
        [part.mul_add(share, high), 0., by_base]
    }

    /// Branch currents and conductances for voltages of the NPN mirror image.
    pub(crate) fn evaluate(&self, v: [f64; 2]) -> Branches {
        let (forward, forward_slope) = self.forward.at(v[0]);
        let (reverse, reverse_slope) = self.reverse.at(v[1]);
        let leak = [self.leakage[0].at(v[0]), self.leakage[1].at(v[1])];
        let [charge, by_be, by_bc] =
            self.base_charge(v, [forward, forward_slope], [reverse, reverse_slope]);
        let transport = (forward - reverse) / charge;
        let output = (reverse_slope + transport * by_bc) / charge;
        let transfer = (forward_slope - transport * by_be) / charge - output;
        let emitter = forward.mul_add(self.inverse_gain[0], leak[0].0);
        let collector = reverse.mul_add(self.inverse_gain[1], leak[1].0);
        let input = forward_slope.mul_add(self.inverse_gain[0], leak[0].1);
        let feedback = reverse_slope.mul_add(self.inverse_gain[1], leak[1].1);
        let [resistance, by_charge, by_base] = self.spreading(charge, emitter + collector);
        Branches {
            transport,
            emitter,
            collector,
            transfer,
            input,
            feedback,
            output,
            resistance: [
                resistance,
                by_charge.mul_add(by_be, by_base * input),
                by_charge.mul_add(by_bc, by_base * feedback),
            ],
        }
    }

    /// Slope and saturation current of the emitter and collector exponential.
    pub(crate) fn junctions(&self) -> [[f64; 2]; 2] {
        [self.forward, self.reverse].map(|e| [e.slope, e.scale])
    }

    /// Sign of the voltages and currents: minus one for PNP.
    pub(crate) fn sign(&self) -> f64 {
        self.sign
    }

    /// Currents and conductances from the inner base to emitter and base to collector voltage.
    pub fn at(&self, vbe: ElectricPotential, vbc: ElectricPotential) -> Option<BipolarPoint> {
        let b = self.evaluate([vbe, vbc].map(|v| self.sign * v.into_base()));
        let collector = b.transport - b.collector;
        let base = b.emitter + b.collector;
        let emitter = -b.transport - b.emitter;
        let resistance = b.resistance[0];
        [
            collector, base, emitter, b.transfer, b.input, b.feedback, b.output, resistance,
        ]
        .iter()
        .all(|x| x.is_finite())
        .then(|| BipolarPoint {
            collector: ElectricCurrent::from_base(self.sign * collector),
            base: ElectricCurrent::from_base(self.sign * base),
            emitter: ElectricCurrent::from_base(self.sign * emitter),
            transfer: ElectricConductance::from_base(b.transfer),
            input: ElectricConductance::from_base(b.input),
            feedback: ElectricConductance::from_base(b.feedback),
            output: ElectricConductance::from_base(b.output),
            base_resistance: ElectricalImpedance::from_base(resistance),
        })
    }

    /// Charges from the inner base to emitter and base to collector voltage.
    ///
    /// The part of the collector depletion charge outside the base resistance is in
    /// [`Bipolar::outer_charge`].
    pub fn charge(&self, vbe: ElectricPotential, vbc: ElectricPotential) -> Option<BipolarCharge> {
        let v = [vbe, vbc].map(|v| self.sign * v.into_base());
        let (forward, forward_slope) = self.forward.at(v[0]);
        let (reverse, reverse_slope) = self.reverse.at(v[1]);
        let (mut emitter, mut by_be) = self.depletion[0].evaluate(v[0]);
        let mut transfer = 0.;
        if self.transit[0] != 0. {
            let [charge, charge_be, charge_bc] =
                self.base_charge(v, [forward, forward_slope], [reverse, reverse_slope]);
            // Longer transit where the collector current pushes the base out.
            let (mut longer, mut slope) = (0., 0.);
            if self.growth != 0. && v[0] > 0. && forward > 0. {
                let share = forward / (forward + self.growth_current);
                longer = self.growth * (v[1] * self.inverse_growth_voltage).exp() * share * share;
                slope = longer * 2. * (1. - share);
            }
            let stored = self.transit[0] * (1. + longer) * forward / charge;
            emitter += stored;
            by_be += self.transit[0] * (1. + longer + slope) * forward_slope / charge
                - stored * charge_be / charge;
            transfer = self.transit[0] * longer * forward * self.inverse_growth_voltage / charge
                - stored * charge_bc / charge;
        }
        let (depleted, depletion) = self.depletion[1].evaluate(v[1]);
        let collector = self.inner * depleted + self.transit[1] * reverse;
        let by_bc = self.inner * depletion + self.transit[1] * reverse_slope;
        transfer.is_finite().then_some(())?;
        Some(BipolarCharge {
            emitter: ChargePoint::from_base((self.sign * emitter, by_be))?,
            emitter_transfer: Capacitance::from_base(transfer),
            collector: ChargePoint::from_base((self.sign * collector, by_bc))?,
        })
    }

    /// Collector depletion charge between the base terminal and the inner collector, from
    /// the voltage between the two.
    pub fn outer_charge(&self, vbc: ElectricPotential) -> Option<ChargePoint> {
        let (charge, capacitance) = self.depletion[1].evaluate(self.sign * vbc.into_base());
        let part = 1. - self.inner;
        ChargePoint::from_base((self.sign * part * charge, part * capacitance))
    }
}
