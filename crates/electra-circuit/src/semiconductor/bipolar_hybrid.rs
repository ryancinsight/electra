//! Bipolar and hybrid transistor families: Darlington pair, Sziklai (complementary Darlington)
//! pair, Schottky-clamped BJT, Heterojunction Bipolar Transistors (SiGe/GaAs/InP HBT),
//! phototransistor, avalanche BJT (Miller multiplication), and UJT / PUT relaxation switches.
use super::fet_families::vdiff;
use super::{Bipolar, BipolarSpec, Dimensionless, Polarity, ThermodynamicTemperature};
use crate::nonlinear::{NonlinearCircuit, NonlinearError};
use crate::{
    BehavioralExpr, Capacitance, ElectricCurrent, ElectricPotential, ElectricalImpedance, Time,
};

/// Composite Darlington pair (two matched NPN or PNP BJTs: `beta_eff ≈ beta_1 * beta_2`).
#[derive(Clone, Copy, Debug)]
pub struct DarlingtonPair<'a> {
    /// Input driver transistor.
    pub driver: &'a Bipolar,
    /// Output power transistor.
    pub output: &'a Bipolar,
}

impl<'a> DarlingtonPair<'a> {
    /// Stamp the Darlington pair between `[collector, base, emitter]` in a [`NonlinearCircuit`].
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'a>,
        name: &str,
        [collector, base, emitter]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        let mid = format!("{name}_b2");
        circuit.bipolar(&format!("{name}_Q1"), [collector, base, &mid], self.driver)?;
        circuit.bipolar(
            &format!("{name}_Q2"),
            [collector, &mid, emitter],
            self.output,
        )
    }
}

/// Complementary Darlington (Sziklai) pair (`V_be,on ≈ 1 diode drop`).
#[derive(Clone, Copy, Debug)]
pub struct SziklaiPair<'a> {
    /// Input driver transistor (e.g., NPN).
    pub driver: &'a Bipolar,
    /// Complementary output transistor (e.g., PNP).
    pub output: &'a Bipolar,
}

impl<'a> SziklaiPair<'a> {
    /// Stamp the Sziklai pair between `[collector, base, emitter]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'a>,
        name: &str,
        [collector, base, emitter]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        let mid = format!("{name}_b2");
        circuit.bipolar(&format!("{name}_Q1"), [&mid, base, emitter], self.driver)?;
        circuit.bipolar(
            &format!("{name}_Q2"),
            [emitter, &mid, collector],
            self.output,
        )
    }
}

/// Schottky-clamped BJT (Baker clamp preventing deep collector-base saturation).
#[derive(Clone, Copy, Debug)]
pub struct SchottkyBipolar<'a> {
    /// Core bipolar transistor.
    pub transistor: &'a Bipolar,
    /// Base-to-collector Schottky clamp diode.
    pub clamp_diode: &'a super::DiodeModel,
}

impl<'a> SchottkyBipolar<'a> {
    /// Stamp the Baker-clamped Schottky BJT between `[collector, base, emitter]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'a>,
        name: &str,
        [collector, base, emitter]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        circuit.bipolar(
            &format!("{name}_Q"),
            [collector, base, emitter],
            self.transistor,
        )?;
        let clamp_pins = match self.transistor.polarity() {
            Polarity::N => [base, collector],
            Polarity::P => [collector, base],
        };
        circuit.diode(&format!("{name}_Ds"), clamp_pins, self.clamp_diode)
    }
}

/// Heterojunction Bipolar Transistor (HBT) material technology.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HbtTechnology {
    /// Silicon-Germanium (SiGe) BiCMOS HBT (`f_T ~ 300 GHz`).
    SiGe,
    /// Gallium Arsenide (GaAs) RF power amplifier HBT (`V_be,on ~ 1.3 V`).
    GaAs,
    /// Indium Phosphide (InP) THz/mmWave HBT (`f_T > 500 GHz`).
    InP,
}

/// Build a calibrated [`BipolarSpec`] for a given [`HbtTechnology`].
#[must_use]
pub fn hbt_spec(tech: HbtTechnology, polarity: Polarity) -> BipolarSpec {
    match tech {
        HbtTechnology::SiGe => BipolarSpec {
            polarity,
            saturation: ElectricCurrent::from_base(1e-16),
            gain: [
                Dimensionless::from_base(350.0),
                Dimensionless::from_base(4.0),
            ],
            transit: [Time::from_base(0.5e-12), Time::from_base(20e-12)],
            depletion: [
                super::DepletionSpec {
                    zero_bias: Capacitance::from_base(12e-15),
                    built_in: ElectricPotential::from_base(0.85),
                    grading: Dimensionless::from_base(0.35),
                    forward: Dimensionless::from_base(0.5),
                },
                super::DepletionSpec {
                    zero_bias: Capacitance::from_base(8e-15),
                    built_in: ElectricPotential::from_base(0.80),
                    grading: Dimensionless::from_base(0.33),
                    forward: Dimensionless::from_base(0.5),
                },
            ],
            ..Default::default()
        },
        HbtTechnology::GaAs => BipolarSpec {
            polarity,
            saturation: ElectricCurrent::from_base(1e-24),
            gain: [
                Dimensionless::from_base(120.0),
                Dimensionless::from_base(1.5),
            ],
            emission: [
                Dimensionless::from_base(1.15),
                Dimensionless::from_base(1.15),
            ],
            transit: [Time::from_base(2.0e-12), Time::from_base(40e-12)],
            ..Default::default()
        },
        HbtTechnology::InP => BipolarSpec {
            polarity,
            saturation: ElectricCurrent::from_base(1e-18),
            gain: [
                Dimensionless::from_base(80.0),
                Dimensionless::from_base(2.0),
            ],
            transit: [Time::from_base(0.25e-12), Time::from_base(10e-12)],
            ..Default::default()
        },
    }
}

/// Phototransistor model (BJT with illumination-injected base photocurrent).
#[derive(Clone, Copy, Debug)]
pub struct Phototransistor<'a> {
    /// Underlying BJT.
    pub transistor: &'a Bipolar,
    /// Optical base photocurrent responsivity (`A / W`).
    pub responsivity_a_per_w: f64,
}

impl<'a> Phototransistor<'a> {
    /// Stamp the phototransistor between `[collector, emitter]` illuminated by `optical_power_w`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'a>,
        name: &str,
        [collector, emitter]: [&str; 2],
        optical_power_w: f64,
    ) -> Result<(), NonlinearError> {
        let base = format!("{name}_base");
        let i_ph = (self.responsivity_a_per_w * optical_power_w.max(0.0)).max(0.0);
        let expr =
            BehavioralExpr::parse(&format!("{i_ph:.17e}")).map_err(NonlinearError::Source)?;
        let ph_pins = match self.transistor.polarity() {
            Polarity::N => [collector, base.as_str()],
            Polarity::P => [base.as_str(), collector],
        };
        circuit.behavioral_current(&format!("{name}_Bph"), ph_pins, expr)?;
        circuit.bipolar(
            &format!("{name}_Q"),
            [collector, &base, emitter],
            self.transistor,
        )
    }
}

/// Avalanche BJT Miller collector-base multiplication factor `M(V_cb) = 1 / (1 - (V_cb / BV_cbo)^m)`.
#[derive(Clone, Copy, Debug)]
pub struct AvalancheBipolar {
    /// Collector-base breakdown voltage `BV_cbo`.
    pub bv_cbo: ElectricPotential,
    /// Miller empirical exponent `m` (`~3–6` for Si).
    pub miller_exponent: f64,
}

impl AvalancheBipolar {
    /// Evaluate finite-clamped Miller multiplication factor `M(V_cb) >= 1`.
    #[must_use]
    pub fn multiplication_factor(&self, v_cb: ElectricPotential) -> Dimensionless {
        let ratio = (v_cb.into_base() / self.bv_cbo.into_base()).clamp(0.0, 0.995);
        Dimensionless::from_base(1.0 / (1.0 - ratio.powf(self.miller_exponent)).max(1e-4))
    }
}

/// Unijunction Transistor (`UJT`) / Programmable UJT (`PUT`) relaxation switch.
#[derive(Clone, Copy, Debug)]
pub struct Ujt {
    /// Intrinsic standoff ratio `eta in (0, 1)`.
    pub standoff_ratio: Dimensionless,
    /// Inter-base resistance `R_bb`.
    pub r_bb: ElectricalImpedance,
    /// Emitter peak forward diode drop `V_d`.
    pub diode_drop: ElectricPotential,
    /// On-state valley resistance `R_on` (`<< R_bb`).
    pub r_on: ElectricalImpedance,
}

impl Ujt {
    /// Peak firing voltage `V_p = eta * V_bb + V_d`.
    #[must_use]
    pub fn peak_voltage(&self, v_bb: ElectricPotential) -> ElectricPotential {
        ElectricPotential::from_base(
            self.standoff_ratio.into_base() * v_bb.into_base() + self.diode_drop.into_base(),
        )
    }

    /// Stamp a smooth negative-resistance UJT/PUT between `[emitter, b2, b1]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [emitter, b2, b1]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        circuit.add_resistor(&format!("{name}_Rbb"), [b2, b1], self.r_bb)?;
        let v_eb1 = vdiff(emitter, b1);
        let v_bb = vdiff(b2, b1);
        let eta = self.standoff_ratio.into_base();
        let vd = self.diode_drop.into_base();
        let g_on = self.r_on.into_base().recip();
        let dv = format!("({v_eb1} - ({eta:.17e} * ({v_bb}) + {vd:.17e}))");
        let expr_str = format!(
            "{g_on:.17e} * 0.5 * ({dv} + sqrt({dv} * {dv} + 0.0025)) * (0.5 + 0.5 * tanh(15 * {dv}))"
        );
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Bujt"), [emitter, b1], expr)
    }
}

/// Convenience constructor for an HBT [`Bipolar`] at `temperature`.
#[must_use]
pub fn build_hbt(
    tech: HbtTechnology,
    polarity: Polarity,
    temperature: ThermodynamicTemperature,
) -> Option<Bipolar> {
    Bipolar::new(&hbt_spec(tech, polarity), temperature)
}
