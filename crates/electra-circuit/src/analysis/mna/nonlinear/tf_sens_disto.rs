//! Small-signal analysis family: DC transfer function (`.TF`), general DC/AC adjoint
//! sensitivity (`.SENS`), and Volterra-series small-signal harmonic & intermodulation
//! distortion (`.DISTO`) (#180).

use std::f64::consts::TAU;

use electra_ac::{Complex64, Frequency};

use super::ac::{AcExcitation, SmallSignal};
use super::circuit::{NonlinearCircuit, Open, Placed, PlacedBehavioral, PlacedPlugin};
use super::device::Model;
use super::error::NonlinearError;
use super::{MnaError, NewtonOptions};
use crate::analysis::ac_spec::AcSpec;
use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::{Dimensionless, ElectricConductance, ElectricPotential, ElectricalImpedance, Element};

const ZERO: Complex64 = Complex64::new(0.0, 0.0);

/// Output variable selector for `.TF` and `.SENS` analyses.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SmallSignalOutput {
    /// Node voltage `V(positive)` or differential voltage `V(positive, negative)`.
    Voltage {
        /// Positive output node name.
        positive: String,
        /// Optional negative reference node name (`None` means ground `0`).
        negative: Option<String>,
    },
    /// Branch current `I(source_name)` through a voltage-defined branch (`V`, `E`, `H`, `L`).
    Current(String),
}

impl SmallSignalOutput {
    /// Parse a SPICE output variable token such as `V(out)`, `V(a,b)`, or `I(V1)`.
    pub fn parse(token: &str) -> Result<Self, String> {
        let trimmed = token.trim();
        let Some(open) = trimmed.find('(') else {
            return Err(format!(
                "expected V(node[,ref]) or I(source), got '{trimmed}'"
            ));
        };
        let Some(inner) = trimmed[open + 1..].strip_suffix(')') else {
            return Err(format!("missing closing ')' in '{trimmed}'"));
        };
        let head = trimmed[..open].trim();
        if head.eq_ignore_ascii_case("v") {
            let parts: Vec<&str> = inner.split(',').map(str::trim).collect();
            match parts[..] {
                [p] if !p.is_empty() => Ok(Self::Voltage {
                    positive: p.to_owned(),
                    negative: None,
                }),
                [p, n] if !p.is_empty() && !n.is_empty() => Ok(Self::Voltage {
                    positive: p.to_owned(),
                    negative: Some(n.to_owned()),
                }),
                _ => Err(format!("invalid voltage output '{trimmed}'")),
            }
        } else if head.eq_ignore_ascii_case("i") {
            let src = inner.trim();
            if src.is_empty() || src.contains(',') {
                return Err(format!("invalid current output '{trimmed}'"));
            }
            Ok(Self::Current(src.to_owned()))
        } else {
            Err(format!(
                "expected V(...) or I(...) output variable, got '{trimmed}'"
            ))
        }
    }
}

/// Specification for a small-signal DC transfer function analysis (`.TF outvar insrc`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TransferFunctionSpec {
    /// Output variable (`V(out[,ref])` or `I(Vout)`).
    pub output: SmallSignalOutput,
    /// Name of the independent input source (`V...` or `I...`).
    pub input_source: String,
}

/// Small-signal DC transfer ratio of [`TransferFunctionResult`], typed by input/output kind.
///
/// ```compile_fail
/// use electra_circuit::{Dimensionless, ElectricalImpedance};
/// use electra_circuit::nonlinear::TransferFunction;
/// let tf = TransferFunction::VoltageGain(Dimensionless::from_base(2.0));
/// let _: ElectricalImpedance = tf.voltage_gain().unwrap();
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TransferFunction {
    /// Dimensionless voltage-to-voltage gain (`V/V`): voltage output for a voltage source input.
    VoltageGain(Dimensionless),
    /// Dimensionless current-to-current gain (`A/A`): current output for a current source input.
    CurrentGain(Dimensionless),
    /// Transimpedance (`V/A` = `Ω`): voltage output for a current source input.
    Transimpedance(ElectricalImpedance),
    /// Transadmittance (`A/V` = `S`): current output for a voltage source input.
    Transadmittance(ElectricConductance),
}

impl TransferFunction {
    /// Dimensionless voltage gain when output is a voltage and input is a voltage source.
    #[must_use]
    pub fn voltage_gain(self) -> Option<Dimensionless> {
        match self {
            Self::VoltageGain(g) => Some(g),
            _ => None,
        }
    }

    /// Dimensionless current gain when output is a current and input is a current source.
    #[must_use]
    pub fn current_gain(self) -> Option<Dimensionless> {
        match self {
            Self::CurrentGain(g) => Some(g),
            _ => None,
        }
    }

    /// Transimpedance when output is a voltage and input is a current source.
    #[must_use]
    pub fn transimpedance(self) -> Option<ElectricalImpedance> {
        match self {
            Self::Transimpedance(z) => Some(z),
            _ => None,
        }
    }

    /// Transadmittance when output is a current and input is a voltage source.
    #[must_use]
    pub fn transadmittance(self) -> Option<ElectricConductance> {
        match self {
            Self::Transadmittance(y) => Some(y),
            _ => None,
        }
    }
}

/// Result of a small-signal DC transfer function analysis (`.TF`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TransferFunctionResult {
    /// Small-signal DC transfer ratio `d(outvar) / d(insrc)`, typed by input/output kind.
    pub transfer_function: TransferFunction,
    /// Small-signal DC input resistance seen at `insrc` (`∞` for an open-circuit input).
    pub input_resistance: ElectricalImpedance,
    /// Small-signal DC output resistance seen at `outvar` (`∞` for an ideal current output).
    pub output_resistance: ElectricalImpedance,
}

/// Specification for a `.SENS` sensitivity analysis (DC, or AC when `ac` is `Some`).
#[derive(Clone, Debug, PartialEq)]
pub struct SensitivitySpec {
    /// Output variable (`V(out[,ref])` or `I(Vout)`).
    pub output: SmallSignalOutput,
    /// Optional AC frequency sweep (`None` means DC operating-point sensitivity).
    pub ac: Option<AcSpec>,
}

/// One parameter's DC sensitivity entry from `.SENS`.
#[derive(Clone, Debug, PartialEq)]
pub struct DcSensitivityEntry {
    /// Circuit element name (e.g. `"R1"`, `"V1"`, `"M1"`).
    pub part_name: String,
    /// Parameter name (`"R"`, `"V"`, `"I"`, `"BETA"`).
    pub parameter: String,
    /// Nominal parameter value in SI base units.
    pub nominal_value: f64,
    /// Exact derivative `d(output) / d(parameter)`.
    pub sensitivity: f64,
    /// Dimensionless normalized sensitivity `(nominal_value / output_value) * sensitivity`
    /// (`0.0` when `output_value == 0`).
    pub normalized_sensitivity: f64,
}

/// Result of a DC `.SENS` adjoint sensitivity solve.
#[derive(Clone, Debug, PartialEq)]
pub struct DcSensitivityResult {
    /// Nominal DC value of the requested output variable in SI base units (`V` or `A`).
    pub output_value: f64,
    /// Sensitivity entries for every linear resistor, independent source, and active MOSFET.
    pub entries: Vec<DcSensitivityEntry>,
}

/// One parameter's AC sensitivity entry at a single frequency from `.SENS ... AC ...`.
#[derive(Clone, Debug, PartialEq)]
pub struct AcSensitivityEntry {
    /// Circuit element name (e.g. `"R1"`, `"C1"`, `"L1"`).
    pub part_name: String,
    /// Parameter name (`"R"`, `"C"`, `"L"`).
    pub parameter: String,
    /// Complex derivative `d(output_phasor) / d(parameter)`.
    pub sensitivity: Complex64,
    /// Real magnitude derivative `d|output_phasor| / d(parameter)`.
    pub mag_sensitivity: f64,
}

/// AC sensitivity results at one frequency point.
#[derive(Clone, Debug, PartialEq)]
pub struct AcSensitivityPoint {
    /// Analysis frequency.
    pub frequency: Frequency,
    /// Nominal complex output phasor at `frequency`.
    pub output_phasor: Complex64,
    /// Exact adjoint sensitivities for all linear `R`, `C`, `L` elements.
    pub entries: Vec<AcSensitivityEntry>,
}

/// Unified result returned by [`crate::NonlinearDeck::run_sens`].
#[derive(Clone, Debug, PartialEq)]
pub enum SensitivityResult {
    /// DC operating-point sensitivity (`.SENS outvar`).
    Dc(DcSensitivityResult),
    /// AC frequency-sweep sensitivity (`.SENS outvar AC ...`).
    Ac(Vec<AcSensitivityPoint>),
}

/// Specification for a Volterra-series small-signal distortion analysis (`.DISTO`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DistoSpec {
    /// Frequency sweep for the primary tone `f1`.
    pub sweep: AcSpec,
    /// Optional ratio `f2 / f1` for two-tone intermodulation products (`SIM2`, `DIM2`, `DIM3`).
    pub f2_over_f1: Option<f64>,
}

/// Small-signal distortion phasors at one sweep frequency `f1`.
#[derive(Clone, Debug, PartialEq)]
pub struct DistoPoint {
    /// Primary tone frequency `f1`.
    pub frequency: Frequency,
    /// Secondary tone frequency `f2 = f2_over_f1 * f1` when two-tone mode is enabled.
    pub f2: Option<Frequency>,
    /// Linear fundamental (`f1`) node voltage phasors.
    pub fundamental: Vec<(String, ElectricPotential<Complex64>)>,
    /// 2nd-harmonic (`2 * f1`) node voltage phasors (`HD2`).
    pub hd2: Vec<(String, ElectricPotential<Complex64>)>,
    /// 3rd-harmonic (`3 * f1`) node voltage phasors (`HD3`).
    pub hd3: Vec<(String, ElectricPotential<Complex64>)>,
    /// Sum-frequency (`f1 + f2`) 2nd-order intermodulation phasors (`SIM2`), in two-tone mode.
    pub sim2: Option<Vec<(String, ElectricPotential<Complex64>)>>,
    /// Difference-frequency (`f1 - f2`) 2nd-order intermodulation phasors (`DIM2`), in two-tone mode.
    pub dim2: Option<Vec<(String, ElectricPotential<Complex64>)>>,
    /// 3rd-order intermodulation (`2 * f1 - f2`) phasors (`DIM3`), in two-tone mode.
    pub dim3: Option<Vec<(String, ElectricPotential<Complex64>)>>,
}

impl DistoPoint {
    fn find_node(
        list: &[(String, ElectricPotential<Complex64>)],
        name: &str,
    ) -> Option<ElectricPotential<Complex64>> {
        list.iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(name))
            .map(|(_, v)| *v)
    }

    /// Fundamental (`f1`) voltage phasor at `node`.
    #[must_use]
    pub fn fundamental_node(&self, node: &str) -> Option<ElectricPotential<Complex64>> {
        Self::find_node(&self.fundamental, node)
    }

    /// 2nd-harmonic (`2 * f1`) voltage phasor at `node`.
    #[must_use]
    pub fn hd2_node(&self, node: &str) -> Option<ElectricPotential<Complex64>> {
        Self::find_node(&self.hd2, node)
    }

    /// 3rd-harmonic (`3 * f1`) voltage phasor at `node`.
    #[must_use]
    pub fn hd3_node(&self, node: &str) -> Option<ElectricPotential<Complex64>> {
        Self::find_node(&self.hd3, node)
    }

    /// Sum intermodulation (`f1 + f2`) voltage phasor at `node` (two-tone mode only).
    #[must_use]
    pub fn sim2_node(&self, node: &str) -> Option<ElectricPotential<Complex64>> {
        self.sim2
            .as_deref()
            .and_then(|list| Self::find_node(list, node))
    }

    /// Difference intermodulation (`f1 - f2`) voltage phasor at `node` (two-tone mode only).
    #[must_use]
    pub fn dim2_node(&self, node: &str) -> Option<ElectricPotential<Complex64>> {
        self.dim2
            .as_deref()
            .and_then(|list| Self::find_node(list, node))
    }

    /// 3rd-order intermodulation (`2 * f1 - f2`) voltage phasor at `node` (two-tone mode only).
    #[must_use]
    pub fn dim3_node(&self, node: &str) -> Option<ElectricPotential<Complex64>> {
        self.dim3
            .as_deref()
            .and_then(|list| Self::find_node(list, node))
    }
}

#[derive(Clone, Copy)]
enum ResolvedOutput {
    Voltage(usize, usize),
    Current(usize), // physical unknown index `self.nodes + branch`
}

impl<'c, 'm> SmallSignal<'c, 'm> {
    fn find_node_idx(&self, name: &str) -> Result<usize, NonlinearError> {
        if name == "0" || name.eq_ignore_ascii_case("gnd") {
            return Ok(0);
        }
        self.net
            .linear()
            .names
            .iter()
            .position(|n| n.eq_ignore_ascii_case(name))
            .ok_or_else(|| NonlinearError::Source(format!("unknown node '{name}'")))
    }

    fn find_part_idx(&self, name: &str) -> Result<usize, NonlinearError> {
        self.net
            .linear()
            .part_names
            .iter()
            .position(|n| n.eq_ignore_ascii_case(name))
            .ok_or_else(|| NonlinearError::Source(format!("unknown part '{name}'")))
    }

    fn resolve_output(&self, output: &SmallSignalOutput) -> Result<ResolvedOutput, NonlinearError> {
        match output {
            SmallSignalOutput::Voltage { positive, negative } => {
                let p = self.find_node_idx(positive)?;
                let n = match negative {
                    Some(neg) => self.find_node_idx(neg)?,
                    None => 0,
                };
                Ok(ResolvedOutput::Voltage(p, n))
            }
            SmallSignalOutput::Current(name) => {
                let idx = self
                    .find_part_idx(name)
                    .or_else(|_| self.find_part_idx(&format!("{name}#buf")))?;
                let br = self.branches[idx].ok_or_else(|| {
                    NonlinearError::Source(format!(
                        "{name}: output current requires a voltage-defined branch (V, E, H, L, or behavioral V)"
                    ))
                })?;
                Ok(ResolvedOutput::Current(self.nodes + br))
            }
        }
    }

    /// Factor the real DC Jacobian (`omega = 0`), either forward (`transposed = false`) or
    /// transposed (`transposed = true`).
    fn factor_dc(&self, transposed: bool) -> Result<Replay, NonlinearError> {
        if !self.tlines.is_empty() {
            return Err(NonlinearError::Source(
                "small-signal TF/SENS/DISTO analysis does not yet support distributed transmission lines"
                    .into(),
            ));
        }
        if !self.nports.is_empty() {
            return Err(NonlinearError::Source(
                "small-signal TF/SENS/DISTO analysis does not yet support Touchstone n-port elements"
                    .into(),
            ));
        }
        let dim = self.units[0].len() - 1;
        let mut pattern = Pattern::new(dim, |add| {
            for st in &self.stamps {
                if transposed {
                    add(st.column as usize - 1, st.row as usize - 1);
                } else {
                    add(st.row as usize - 1, st.column as usize - 1);
                }
            }
        })?;
        for st in &self.stamps {
            pattern.add(st.steady);
        }
        Ok(Replay::new(&pattern)?)
    }

    /// Solve `J_dc * x_phys = rhs_phys` using an already-factored forward DC LU.
    fn solve_dc_forward(&self, factor: &mut Replay, rhs_phys: &[f64]) -> Vec<f64> {
        let order = self.units[0].len();
        let dim = order - 1;
        let mut rhs_scaled = vec![0.0; dim];
        for r in 1..order {
            rhs_scaled[r - 1] = rhs_phys[r] / self.units[1][r];
        }
        let mut x_scaled = vec![0.0; dim];
        factor.solve(&rhs_scaled, &mut x_scaled);
        let mut x_phys = vec![0.0; order];
        for c in 1..order {
            x_phys[c] = x_scaled[c - 1] * self.units[0][c];
        }
        x_phys
    }

    /// Solve `J_dc^T * lambda_phys = e_phys` using an already-factored transposed DC LU.
    fn solve_dc_adjoint(&self, factor_t: &mut Replay, e_phys: &[f64]) -> Vec<f64> {
        let order = self.units[0].len();
        let dim = order - 1;
        let mut rhs_scaled = vec![0.0; dim];
        for c in 1..order {
            rhs_scaled[c - 1] = e_phys[c] * self.units[0][c];
        }
        let mut w = vec![0.0; dim];
        factor_t.solve(&rhs_scaled, &mut w);
        let mut lambda = vec![0.0; order];
        for r in 1..order {
            lambda[r] = w[r - 1] / self.units[1][r];
        }
        lambda
    }

    /// Factor the complex small-signal matrix `G + j * angular * C` (allowing negative `angular`
    /// for difference-frequency products `f1 - f2`) and solve against arbitrary physical RHS vectors.
    fn factor_complex(&self, angular: f64, transposed: bool) -> Result<Replay, NonlinearError> {
        if !self.tlines.is_empty() {
            return Err(NonlinearError::Source(
                "small-signal AC SENS/DISTO analysis does not yet support distributed transmission lines"
                    .into(),
            ));
        }
        if !self.nports.is_empty() {
            return Err(NonlinearError::Source(
                "small-signal AC SENS/DISTO analysis does not yet support Touchstone n-port elements"
                    .into(),
            ));
        }
        if !angular.is_finite() {
            return Err(MnaError::InvalidOptions.into());
        }
        let dim = 2 * (self.units[0].len() - 1);
        let mut pattern = Pattern::new(dim, |add| {
            for st in &self.stamps {
                let (r, c) = if transposed {
                    (2 * (st.column as usize - 1), 2 * (st.row as usize - 1))
                } else {
                    (2 * (st.row as usize - 1), 2 * (st.column as usize - 1))
                };
                for (i, j) in [(0, 0), (1, 1), (0, 1), (1, 0)] {
                    add(r + i, c + j);
                }
            }
        })?;
        for st in &self.stamps {
            let moving = angular * st.moving;
            for val in [st.steady, st.steady, -moving, moving] {
                pattern.add(val);
            }
        }
        Ok(Replay::new(&pattern)?)
    }

    fn solve_complex_forward(&self, factor: &mut Replay, rhs_phys: &[Complex64]) -> Vec<Complex64> {
        let order = self.units[0].len();
        let dim = 2 * (order - 1);
        let mut rhs_scaled = vec![0.0; dim];
        for r in 1..order {
            let inv = 1.0 / self.units[1][r];
            rhs_scaled[2 * r - 2] = rhs_phys[r].re * inv;
            rhs_scaled[2 * r - 1] = rhs_phys[r].im * inv;
        }
        let mut x_scaled = vec![0.0; dim];
        factor.solve(&rhs_scaled, &mut x_scaled);
        let mut x_phys = vec![ZERO; order];
        for c in 1..order {
            let u = self.units[0][c];
            x_phys[c] = Complex64::new(x_scaled[2 * c - 2] * u, x_scaled[2 * c - 1] * u);
        }
        x_phys
    }

    fn solve_complex_adjoint(&self, factor_t: &mut Replay, e_phys: &[Complex64]) -> Vec<Complex64> {
        let order = self.units[0].len();
        let dim = 2 * (order - 1);
        let mut rhs_scaled = vec![0.0; dim];
        for c in 1..order {
            let u = self.units[0][c];
            rhs_scaled[2 * c - 2] = e_phys[c].re * u;
            rhs_scaled[2 * c - 1] = e_phys[c].im * u;
        }
        let mut w = vec![0.0; dim];
        factor_t.solve(&rhs_scaled, &mut w);
        let mut lambda = vec![ZERO; order];
        for r in 1..order {
            let inv = 1.0 / self.units[1][r];
            lambda[r] = Complex64::new(w[2 * r - 2] * inv, w[2 * r - 1] * inv);
        }
        lambda
    }

    /// Compute the small-signal DC transfer function, input resistance, and output resistance
    /// (`.TF outvar insrc`) around this linearized operating point.
    pub fn transfer_function(
        &self,
        spec: &TransferFunctionSpec,
    ) -> Result<TransferFunctionResult, NonlinearError> {
        let circuit = self.net.linear();
        let order = self.units[0].len();
        let out = self.resolve_output(&spec.output)?;
        let src_idx = self.find_part_idx(&spec.input_source)?;
        let src_part = &circuit.parts[src_idx];

        let mut rhs_in = vec![0.0; order];
        let is_voltage_input = match (src_part.element, self.branches[src_idx]) {
            (Element::Voltage { .. }, Some(br)) => {
                rhs_in[self.nodes + br] = 1.0;
                true
            }
            (Element::Current { .. }, _) => {
                if src_part.positive != 0 {
                    rhs_in[src_part.positive] -= 1.0;
                }
                if src_part.negative != 0 {
                    rhs_in[src_part.negative] += 1.0;
                }
                false
            }
            _ => {
                return Err(NonlinearError::Source(format!(
                    "{}: .TF input source must be an independent V or I source",
                    spec.input_source
                )));
            }
        };

        let mut factor = self.factor_dc(false)?;
        let x_in = self.solve_dc_forward(&mut factor, &rhs_in);

        let transfer_function = match (out, is_voltage_input) {
            (ResolvedOutput::Voltage(p, n), true) => {
                TransferFunction::VoltageGain(Dimensionless::from_base(x_in[p] - x_in[n]))
            }
            (ResolvedOutput::Voltage(p, n), false) => {
                TransferFunction::Transimpedance(ElectricalImpedance::from_base(x_in[p] - x_in[n]))
            }
            (ResolvedOutput::Current(br_unknown), true) => {
                TransferFunction::Transadmittance(ElectricConductance::from_base(x_in[br_unknown]))
            }
            (ResolvedOutput::Current(br_unknown), false) => {
                TransferFunction::CurrentGain(Dimensionless::from_base(x_in[br_unknown]))
            }
        };

        let r_in = if is_voltage_input {
            let br = self.branches[src_idx].expect("voltage source has branch");
            let i_into_network = -x_in[self.nodes + br];
            if i_into_network.abs() > 0.0 {
                1.0 / i_into_network
            } else {
                f64::INFINITY
            }
        } else {
            // Current source pushes +1 A from positive to negative inside the source, so into the
            // network at `negative` and returning at `positive`.
            x_in[src_part.negative] - x_in[src_part.positive]
        };

        let mut rhs_out = vec![0.0; order];
        let r_out = match out {
            ResolvedOutput::Voltage(p, n) => {
                // Inject +1 A into `p`, pull 1 A out of `n` (with all independent sources zeroed).
                if p != 0 {
                    rhs_out[p] += 1.0;
                }
                if n != 0 {
                    rhs_out[n] -= 1.0;
                }
                let x_out = self.solve_dc_forward(&mut factor, &rhs_out);
                x_out[p] - x_out[n]
            }
            ResolvedOutput::Current(br_unknown) => {
                // Apply +1 V test voltage in series with the sensing branch.
                rhs_out[br_unknown] = 1.0;
                let x_out = self.solve_dc_forward(&mut factor, &rhs_out);
                let i_test = -x_out[br_unknown];
                if i_test.abs() > 0.0 {
                    1.0 / i_test
                } else {
                    f64::INFINITY
                }
            }
        };

        Ok(TransferFunctionResult {
            transfer_function,
            input_resistance: ElectricalImpedance::from_base(r_in),
            output_resistance: ElectricalImpedance::from_base(r_out),
        })
    }

    /// Compute exact DC operating-point adjoint sensitivities (`.SENS outvar`) with respect to
    /// every linear resistor, independent source, and active MOSFET `beta` in one transposed LU solve.
    pub fn dc_sensitivity(
        &self,
        output: &SmallSignalOutput,
    ) -> Result<DcSensitivityResult, NonlinearError> {
        let circuit = self.net.linear();
        let order = self.units[0].len();
        let out = self.resolve_output(output)?;

        let mut e_out = vec![0.0; order];
        let v_dc = |node: usize| -> f64 {
            if node == 0 {
                0.0
            } else {
                self.dc
                    .voltage(circuit.names.get(node))
                    .map_or(0.0, |v| v.into_base())
            }
        };
        let output_value = match out {
            ResolvedOutput::Voltage(p, n) => {
                if p != 0 {
                    e_out[p] += 1.0;
                }
                if n != 0 {
                    e_out[n] -= 1.0;
                }
                v_dc(p) - v_dc(n)
            }
            ResolvedOutput::Current(br_unknown) => {
                e_out[br_unknown] = 1.0;
                let part_idx = self
                    .branches
                    .iter()
                    .position(|&b| b.is_some_and(|slot| self.nodes + slot == br_unknown));
                part_idx
                    .and_then(|idx| self.dc.linear.probes.amperes.get(idx))
                    .map_or(0.0, |(_, a)| a.into_base())
            }
        };

        let mut factor_t = self.factor_dc(true)?;
        let lambda = self.solve_dc_adjoint(&mut factor_t, &e_out);

        let norm = |nominal: f64, sens: f64| -> f64 {
            if output_value.abs() > 0.0 {
                sens * nominal / output_value
            } else {
                0.0
            }
        };

        let mut entries = Vec::new();
        for (idx, part) in circuit.parts.iter().enumerate() {
            let name = circuit.part_names.get(idx);
            if name.is_empty() || name.ends_with("#load") || name.contains('#') {
                continue;
            }
            match part.element {
                Element::Resistor { branch } => {
                    let g = circuit.branches[branch].conductance.into_base();
                    let r = 1.0 / g;
                    let v_ab = v_dc(part.positive) - v_dc(part.negative);
                    let lam_ab = lambda[part.positive] - lambda[part.negative];
                    let sens = lam_ab * v_ab * (g * g);
                    entries.push(DcSensitivityEntry {
                        part_name: name.to_owned(),
                        parameter: "R".to_owned(),
                        nominal_value: r,
                        sensitivity: sens,
                        normalized_sensitivity: norm(r, sens),
                    });
                }
                Element::Voltage { volts } => {
                    if let Some(br) = self.branches[idx] {
                        let v0 = volts.into_base();
                        let sens = lambda[self.nodes + br];
                        entries.push(DcSensitivityEntry {
                            part_name: name.to_owned(),
                            parameter: "V".to_owned(),
                            nominal_value: v0,
                            sensitivity: sens,
                            normalized_sensitivity: norm(v0, sens),
                        });
                    }
                }
                Element::Current { amperes } => {
                    let i0 = amperes.into_base();
                    // RHS has -I at positive and +I at negative, so d(out)/dI = lambda[neg] - lambda[pos].
                    let sens = lambda[part.negative] - lambda[part.positive];
                    entries.push(DcSensitivityEntry {
                        part_name: name.to_owned(),
                        parameter: "I".to_owned(),
                        nominal_value: i0,
                        sensitivity: sens,
                        normalized_sensitivity: norm(i0, sens),
                    });
                }
                _ => {}
            }
        }
        for (name, drain, source, id, beta) in self.mosfet_dc_beta_terms() {
            let lam_ds = lambda[drain] - lambda[source];
            let sens = -lam_ds * (id / beta);
            entries.push(DcSensitivityEntry {
                part_name: name,
                parameter: "BETA".to_owned(),
                nominal_value: beta,
                sensitivity: sens,
                normalized_sensitivity: norm(beta, sens),
            });
        }

        Ok(DcSensitivityResult {
            output_value,
            entries,
        })
    }

    /// Compute exact AC frequency-sweep adjoint sensitivities (`.SENS outvar AC ...`) using
    /// the excitations currently configured on `self`.
    pub fn ac_sensitivity(
        &self,
        output: &SmallSignalOutput,
        frequencies: impl IntoIterator<Item = Frequency>,
    ) -> Result<Vec<AcSensitivityPoint>, NonlinearError> {
        let circuit = self.net.linear();
        let order = self.units[0].len();
        let out = self.resolve_output(output)?;

        let mut rhs_src = vec![ZERO; order];
        for ((part, &phasor), branch) in circuit.parts.iter().zip(&self.sources).zip(&self.branches)
        {
            if phasor == ZERO {
                continue;
            }
            match (part.element, branch) {
                (Element::Voltage { .. }, Some(br)) => rhs_src[self.nodes + br] += phasor,
                (Element::Current { .. }, _) => {
                    if part.positive != 0 {
                        rhs_src[part.positive] -= phasor;
                    }
                    if part.negative != 0 {
                        rhs_src[part.negative] += phasor;
                    }
                }
                _ => {}
            }
        }

        let mut e_out = vec![ZERO; order];
        match out {
            ResolvedOutput::Voltage(p, n) => {
                if p != 0 {
                    e_out[p] += Complex64::new(1.0, 0.0);
                }
                if n != 0 {
                    e_out[n] -= Complex64::new(1.0, 0.0);
                }
            }
            ResolvedOutput::Current(br_unknown) => {
                e_out[br_unknown] = Complex64::new(1.0, 0.0);
            }
        }

        let mut out_points = Vec::new();
        for freq in frequencies {
            let f_hz = freq.into_base();
            if !(f_hz.is_finite() && f_hz >= 0.0) {
                return Err(MnaError::InvalidOptions.into());
            }
            let omega = TAU * f_hz;
            let mut factor = self.factor_complex(omega, false)?;
            let sol = self.solve_complex_forward(&mut factor, &rhs_src);
            let mut factor_t = self.factor_complex(omega, true)?;
            let lambda = self.solve_complex_adjoint(&mut factor_t, &e_out);

            let output_phasor = match out {
                ResolvedOutput::Voltage(p, n) => sol[p] - sol[n],
                ResolvedOutput::Current(br_unknown) => sol[br_unknown],
            };
            let out_mag = output_phasor.norm();

            let mut entries = Vec::new();
            for (idx, part) in circuit.parts.iter().enumerate() {
                let name = circuit.part_names.get(idx);
                if name.is_empty() || name.ends_with("#load") || name.contains('#') {
                    continue;
                }
                let v_ab = sol[part.positive] - sol[part.negative];
                let lam_ab = lambda[part.positive] - lambda[part.negative];
                let (param, dv) = match part.element {
                    Element::Resistor { branch } => {
                        let g = circuit.branches[branch].conductance.into_base();
                        ("R", lam_ab * v_ab * (g * g))
                    }
                    Element::Capacitor { .. } => ("C", -Complex64::new(0.0, omega) * lam_ab * v_ab),
                    Element::Inductor { henries } => {
                        if let Some(br) = self.branches[idx] {
                            let i_l = sol[self.nodes + br];
                            let lam_br = lambda[self.nodes + br];
                            let l_val = henries.into_base();
                            let mut term = lam_br * i_l;
                            for c in &self.net.net.couplings {
                                let other = if c.first == idx {
                                    Some(c.second)
                                } else if c.second == idx {
                                    Some(c.first)
                                } else {
                                    None
                                };
                                if let Some(other_idx) = other
                                    && let Some(other_br) = self.branches[other_idx]
                                {
                                    let dm_dl = c.mutual_henries / (2.0 * l_val);
                                    let i_other = sol[self.nodes + other_br];
                                    let lam_other = lambda[self.nodes + other_br];
                                    term += (lam_br * i_other + lam_other * i_l) * dm_dl;
                                }
                            }
                            ("L", Complex64::new(0.0, omega) * term)
                        } else {
                            continue;
                        }
                    }
                    _ => continue,
                };
                let dmag = if out_mag > 0.0 {
                    (output_phasor.conj() * dv).re / out_mag
                } else {
                    dv.norm()
                };
                entries.push(AcSensitivityEntry {
                    part_name: name.to_owned(),
                    parameter: param.to_owned(),
                    sensitivity: dv,
                    mag_sensitivity: dmag,
                });
            }
            for c in &self.net.net.couplings {
                if let (Some(br1), Some(br2)) = (self.branches[c.first], self.branches[c.second])
                    && let (Element::Inductor { henries: l1 }, Element::Inductor { henries: l2 }) = (
                        circuit.parts[c.first].element,
                        circuit.parts[c.second].element,
                    )
                {
                    let dm_dk = (l1.into_base() * l2.into_base()).sqrt();
                    let i1 = sol[self.nodes + br1];
                    let i2 = sol[self.nodes + br2];
                    let lam1 = lambda[self.nodes + br1];
                    let lam2 = lambda[self.nodes + br2];
                    let dv = Complex64::new(0.0, omega) * (lam1 * i2 + lam2 * i1) * dm_dk;
                    let dmag = if out_mag > 0.0 {
                        (output_phasor.conj() * dv).re / out_mag
                    } else {
                        dv.norm()
                    };
                    entries.push(AcSensitivityEntry {
                        part_name: c.name.clone(),
                        parameter: "K".to_owned(),
                        sensitivity: dv,
                        mag_sensitivity: dmag,
                    });
                }
            }
            out_points.push(AcSensitivityPoint {
                frequency: freq,
                output_phasor,
                entries,
            });
        }
        Ok(out_points)
    }

    /// Compute Volterra-series small-signal harmonic and intermodulation distortion (`.DISTO`)
    /// using the `f1` source phasors configured on `self` (and optional separate `f2` phasors;
    /// when `f2_sources` is `None` in two-tone mode, the same excitations are applied at `f2`).
    pub fn disto(
        &self,
        spec: &DistoSpec,
        leakage: ElectricConductance,
        f2_sources: Option<&[(String, AcExcitation)]>,
    ) -> Result<Vec<DistoPoint>, NonlinearError> {
        if let Some(ratio) = spec.f2_over_f1
            && !(ratio.is_finite()
                && ratio > 0.0
                && (ratio - 1.0).abs() > 1e-12
                && (ratio - 2.0).abs() > 1e-12)
        {
            return Err(NonlinearError::Source(
                ".disto f2overf1 must be finite, > 0, != 1, and != 2".into(),
            ));
        }

        let circuit = self.net.linear();
        let order = self.units[0].len();
        let leak = leakage.into_base();

        // Reconstruct full operating-point voltages (including internal device lead nodes).
        let base_volts: Vec<f64> = self
            .dc
            .linear
            .probes
            .volts
            .iter()
            .map(|(_, v)| v.into_base())
            .collect();
        let (open, dc_volts) = self.net.net.open(&base_volts).ok_or(MnaError::Arithmetic)?;

        let build_rhs = |sources: &[Complex64]| -> Vec<Complex64> {
            let mut rhs = vec![ZERO; order];
            for ((part, &phasor), branch) in circuit.parts.iter().zip(sources).zip(&self.branches) {
                if phasor == ZERO {
                    continue;
                }
                match (part.element, branch) {
                    (Element::Voltage { .. }, Some(br)) => rhs[self.nodes + br] += phasor,
                    (Element::Current { .. }, _) => {
                        if part.positive != 0 {
                            rhs[part.positive] -= phasor;
                        }
                        if part.negative != 0 {
                            rhs[part.negative] += phasor;
                        }
                    }
                    _ => {}
                }
            }
            rhs
        };

        let rhs_f1 = build_rhs(&self.sources);
        let rhs_f2 = if spec.f2_over_f1.is_some() {
            if let Some(f2_list) = f2_sources {
                let mut f2_vec = vec![ZERO; self.sources.len()];
                for (name, exc) in f2_list {
                    let idx = self.find_part_idx(name)?;
                    let ph = match (circuit.parts[idx].element, *exc) {
                        (Element::Voltage { .. }, AcExcitation::Voltage(v)) => v.into_base(),
                        (Element::Current { .. }, AcExcitation::Current(i)) => i.into_base(),
                        _ => {
                            return Err(NonlinearError::Source(format!(
                                "{name}: invalid DISTOF2 excitation type"
                            )));
                        }
                    };
                    f2_vec[idx] = ph;
                }
                Some(build_rhs(&f2_vec))
            } else {
                Some(rhs_f1.clone())
            }
        } else {
            None
        };

        let user_node_count = circuit.names.len();
        let extract_nodes = |sol: &[Complex64]| -> Vec<(String, ElectricPotential<Complex64>)> {
            (1..user_node_count)
                .map(|i| {
                    (
                        circuit.names.get(i).to_owned(),
                        ElectricPotential::from_base(sol[i]),
                    )
                })
                .collect()
        };

        let mut results = Vec::new();
        for freq in spec.sweep.frequencies() {
            let f1 = freq.into_base();
            let w1 = TAU * f1;

            // 1. Linear fundamental response at f1.
            let mut fac_1 = self.factor_complex(w1, false)?;
            let v1 = self.solve_complex_forward(&mut fac_1, &rhs_f1);

            // 2. 2nd harmonic at 2*f1:
            //    forcing = -( (1/4) D^2 I[v1, v1] + j*(2*w1) * (1/4) D^2 Q[v1, v1] ).
            let (d2i_11, d2q_11) =
                volterra_d2_complex(&open, &dc_volts, leak, &v1[..self.nodes], &v1[..self.nodes])
                    .ok_or(MnaError::Arithmetic)?;
            let w2 = 2.0 * w1;
            let mut rhs_hd2 = vec![ZERO; order];
            for n in 1..self.nodes {
                let forcing = d2i_11[n] * 0.25 + Complex64::new(0.0, w2) * (d2q_11[n] * 0.25);
                rhs_hd2[n] = -forcing;
            }
            let mut fac_2 = self.factor_complex(w2, false)?;
            let v_hd2 = self.solve_complex_forward(&mut fac_2, &rhs_hd2);

            // 3. 3rd harmonic at 3*f1:
            //    direct cubic: (1/24) D^3[v1, v1, v1]
            //    cascade quadratic: (1/2) D^2[v1, v_hd2]
            let (d3i_111, d3q_111) =
                volterra_d3_complex(&open, &dc_volts, leak, &v1[..self.nodes], &v1[..self.nodes])
                    .ok_or(MnaError::Arithmetic)?;
            let (d2i_12, d2q_12) = volterra_d2_complex(
                &open,
                &dc_volts,
                leak,
                &v1[..self.nodes],
                &v_hd2[..self.nodes],
            )
            .ok_or(MnaError::Arithmetic)?;
            let w3 = 3.0 * w1;
            let mut rhs_hd3 = vec![ZERO; order];
            for n in 1..self.nodes {
                let i3 = d3i_111[n] / 24.0 + d2i_12[n] * 0.5;
                let q3 = d3q_111[n] / 24.0 + d2q_12[n] * 0.5;
                rhs_hd3[n] = -(i3 + Complex64::new(0.0, w3) * q3);
            }
            let mut fac_3 = self.factor_complex(w3, false)?;
            let v_hd3 = self.solve_complex_forward(&mut fac_3, &rhs_hd3);

            // 4. Optional two-tone intermodulation products (SIM2, DIM2, DIM3).
            let (f2_freq, sim2, dim2, dim3) = if let (Some(ratio), Some(rhs2)) =
                (spec.f2_over_f1, rhs_f2.as_ref())
            {
                let f2 = f1 * ratio;
                let wf2 = TAU * f2;
                let mut fac_f2 = self.factor_complex(wf2, false)?;
                let vf2 = self.solve_complex_forward(&mut fac_f2, rhs2);
                let vf2_conj: Vec<Complex64> = vf2[..self.nodes].iter().map(|c| c.conj()).collect();

                // SIM2 at f1 + f2: (1/2) D^2[v1, vf2]
                let (d2i_sum, d2q_sum) = volterra_d2_complex(
                    &open,
                    &dc_volts,
                    leak,
                    &v1[..self.nodes],
                    &vf2[..self.nodes],
                )
                .ok_or(MnaError::Arithmetic)?;
                let w_sum = w1 + wf2;
                let mut rhs_sim2 = vec![ZERO; order];
                for n in 1..self.nodes {
                    rhs_sim2[n] =
                        -(d2i_sum[n] * 0.5 + Complex64::new(0.0, w_sum) * (d2q_sum[n] * 0.5));
                }
                let mut fac_sum = self.factor_complex(w_sum, false)?;
                let v_sim2 = self.solve_complex_forward(&mut fac_sum, &rhs_sim2);

                // DIM2 at f1 - f2: (1/2) D^2[v1, vf2*]
                let (d2i_diff, d2q_diff) =
                    volterra_d2_complex(&open, &dc_volts, leak, &v1[..self.nodes], &vf2_conj)
                        .ok_or(MnaError::Arithmetic)?;
                let w_diff = w1 - wf2;
                let mut rhs_dim2 = vec![ZERO; order];
                for n in 1..self.nodes {
                    rhs_dim2[n] =
                        -(d2i_diff[n] * 0.5 + Complex64::new(0.0, w_diff) * (d2q_diff[n] * 0.5));
                }
                let mut fac_diff = self.factor_complex(w_diff, false)?;
                let v_dim2 = self.solve_complex_forward(&mut fac_diff, &rhs_dim2);

                // DIM3 at 2*f1 - f2:
                //   direct cubic: (1/8) D^3[v1, v1, vf2*]
                //   cascade: (1/2) D^2[v1, v_dim2] + (1/2) D^2[vf2*, v_hd2]
                let (d3i_dim3, d3q_dim3) =
                    volterra_d3_complex(&open, &dc_volts, leak, &v1[..self.nodes], &vf2_conj)
                        .ok_or(MnaError::Arithmetic)?;
                let (d2i_c1, d2q_c1) = volterra_d2_complex(
                    &open,
                    &dc_volts,
                    leak,
                    &v1[..self.nodes],
                    &v_dim2[..self.nodes],
                )
                .ok_or(MnaError::Arithmetic)?;
                let (d2i_c2, d2q_c2) =
                    volterra_d2_complex(&open, &dc_volts, leak, &vf2_conj, &v_hd2[..self.nodes])
                        .ok_or(MnaError::Arithmetic)?;
                let w_dim3 = 2.0 * w1 - wf2;
                let mut rhs_dim3 = vec![ZERO; order];
                for n in 1..self.nodes {
                    let i_t = d3i_dim3[n] * 0.125 + (d2i_c1[n] + d2i_c2[n]) * 0.5;
                    let q_t = d3q_dim3[n] * 0.125 + (d2q_c1[n] + d2q_c2[n]) * 0.5;
                    rhs_dim3[n] = -(i_t + Complex64::new(0.0, w_dim3) * q_t);
                }
                let mut fac_dim3 = self.factor_complex(w_dim3, false)?;
                let v_dim3 = self.solve_complex_forward(&mut fac_dim3, &rhs_dim3);

                let report_nodes = |sol: &[Complex64],
                                    flip_conj: bool|
                 -> Vec<(String, ElectricPotential<Complex64>)> {
                    (1..user_node_count)
                        .map(|i| {
                            let val = if flip_conj { sol[i].conj() } else { sol[i] };
                            (
                                circuit.names.get(i).to_owned(),
                                ElectricPotential::from_base(val),
                            )
                        })
                        .collect()
                };

                (
                    Some(Frequency::from_base(f2)),
                    Some(extract_nodes(&v_sim2)),
                    Some(report_nodes(&v_dim2, w_diff < 0.0)),
                    Some(report_nodes(&v_dim3, w_dim3 < 0.0)),
                )
            } else {
                (None, None, None, None)
            };

            results.push(DistoPoint {
                frequency: freq,
                f2: f2_freq,
                fundamental: extract_nodes(&v1),
                hd2: extract_nodes(&v_hd2),
                hd3: extract_nodes(&v_hd3),
                sim2,
                dim2,
                dim3,
            });
        }

        Ok(results)
    }
}

impl NonlinearCircuit<'_> {
    /// Compute the small-signal DC transfer function (`.TF outvar insrc`) around the DC bias.
    pub fn transfer_function(
        &self,
        spec: &TransferFunctionSpec,
        options: NewtonOptions,
    ) -> Result<TransferFunctionResult, NonlinearError> {
        let ss = self.small_signal(options)?;
        ss.transfer_function(spec)
    }

    /// Compute exact DC operating-point adjoint sensitivities (`.SENS outvar`).
    pub fn dc_sensitivity(
        &self,
        output: &SmallSignalOutput,
        options: NewtonOptions,
    ) -> Result<DcSensitivityResult, NonlinearError> {
        let ss = self.small_signal(options)?;
        ss.dc_sensitivity(output)
    }

    /// Compute exact AC adjoint sensitivities (`.SENS outvar AC ...`).
    pub fn ac_sensitivity(
        &self,
        output: &SmallSignalOutput,
        excitations: &[(String, AcExcitation)],
        frequencies: impl IntoIterator<Item = Frequency>,
        options: NewtonOptions,
    ) -> Result<Vec<AcSensitivityPoint>, NonlinearError> {
        let mut ss = self.small_signal(options)?;
        for (name, exc) in excitations {
            ss.set_source(name, *exc)?;
        }
        ss.ac_sensitivity(output, frequencies)
    }

    /// Compute Volterra-series small-signal distortion (`.DISTO`).
    pub fn disto(
        &self,
        spec: &DistoSpec,
        f1_excitations: &[(String, AcExcitation)],
        f2_excitations: Option<&[(String, AcExcitation)]>,
        options: NewtonOptions,
    ) -> Result<Vec<DistoPoint>, NonlinearError> {
        let mut ss = self.small_signal(options)?;
        for (name, exc) in f1_excitations {
            ss.set_source(name, *exc)?;
        }
        ss.disto(spec, options.leakage, f2_excitations)
    }
}

/// Evaluate exact nonlinear device Jacobian-vector products `(DI(v) * w, DQ(v) * w)` at real
/// node-voltage vector `v`, summed across all nonlinear devices in `open`.
fn eval_jacobian_action(
    open: &Open<'_>,
    v: &[f64],
    w: &[f64],
    leakage: f64,
    out_i: &mut [f64],
    out_q: &mut [f64],
) -> Option<()> {
    fn acc_model<M: Model<N>, const N: usize>(
        devices: &[Placed<M, N>],
        v: &[f64],
        w: &[f64],
        leakage: f64,
        out_i: &mut [f64],
        out_q: &mut [f64],
    ) -> Option<()> {
        for dev in devices {
            let ref_v = v[dev.nodes[N - 1]];
            let ref_w = w[dev.nodes[N - 1]];
            let v_loc = dev.nodes.map(|n| v[n] - ref_v);
            let w_loc = dev.nodes.map(|n| w[n] - ref_w);
            let load = dev.model.shunted(&v_loc, leakage)?;
            let stored = dev.model.stored(&v_loc)?;
            for (r, &row) in dev.nodes.iter().enumerate() {
                if row == 0 {
                    continue;
                }
                let mut di = 0.0;
                let mut dq = 0.0;
                for (c, &wc) in w_loc.iter().enumerate() {
                    di += load.slope[r][c] * wc;
                    dq += stored.slope[r][c] * wc;
                }
                out_i[row] += di;
                out_q[row] += dq;
            }
        }
        Some(())
    }

    fn acc_plugins(
        plugins: &[PlacedPlugin],
        v: &[f64],
        w: &[f64],
        leakage: f64,
        out_i: &mut [f64],
        out_q: &mut [f64],
    ) -> Option<()> {
        for dev in plugins {
            let m = dev.nodes.len();
            let last = dev.nodes[m - 1];
            let ref_v = v[last];
            let ref_w = w[last];
            let v_loc: Vec<f64> = dev.nodes.iter().map(|&n| v[n] - ref_v).collect();
            let w_loc: Vec<f64> = dev.nodes.iter().map(|&n| w[n] - ref_w).collect();
            let mut load = dev.model.load(&v_loc)?;
            if !load.is_valid(m) {
                return None;
            }
            if leakage != 0.0 {
                for &[a, b] in dev.model.junctions() {
                    load.jacobian[a * m + a] += leakage;
                    load.jacobian[a * m + b] -= leakage;
                    load.jacobian[b * m + a] -= leakage;
                    load.jacobian[b * m + b] += leakage;
                }
            }
            let stored = dev.model.stored(&v_loc)?;
            if !stored.is_valid(m, dev.model.stores().len()) {
                return None;
            }
            for (r, &row) in dev.nodes.iter().enumerate() {
                if row == 0 {
                    continue;
                }
                let mut di = 0.0;
                let mut dq = 0.0;
                let g_row = &load.jacobian[r * m..(r + 1) * m];
                let c_row = &stored.capacitance[r * m..(r + 1) * m];
                for ((&g, &c), &wc) in g_row.iter().zip(c_row).zip(&w_loc) {
                    di += g * wc;
                    dq += c * wc;
                }
                out_i[row] += di;
                out_q[row] += dq;
            }
        }
        Some(())
    }

    fn acc_behaviorals(
        devices: &[PlacedBehavioral],
        v: &[f64],
        w: &[f64],
        out_i: &mut [f64],
    ) -> Option<()> {
        for dev in devices {
            let ctrl_v: Vec<f64> = dev.controls.iter().map(|&n| v[n]).collect();
            let (_, grad) = dev.expr.eval_with_grad_controls(&ctrl_v, 0.0)?;
            let mut di = 0.0;
            for (&col, &g) in dev.controls.iter().zip(&grad) {
                di += g * w[col];
            }
            if dev.plus != 0 {
                out_i[dev.plus] += di;
            }
            if dev.minus != 0 {
                out_i[dev.minus] -= di;
            }
        }
        Some(())
    }

    out_i.fill(0.0);
    out_q.fill(0.0);
    acc_model(&open.diodes, v, w, leakage, out_i, out_q)?;
    acc_model(&open.bipolars, v, w, leakage, out_i, out_q)?;
    acc_model(&open.mosfets, v, w, leakage, out_i, out_q)?;
    acc_model(&open.ekv_mosfets, v, w, leakage, out_i, out_q)?;
    acc_model(&open.psp103_mosfets, v, w, leakage, out_i, out_q)?;
    acc_model(&open.power_mosfets, v, w, leakage, out_i, out_q)?;
    acc_plugins(&open.plugins, v, w, leakage, out_i, out_q)?;
    acc_behaviorals(&open.behaviorals, v, w, out_i)?;
    Some(())
}

/// Real symmetric 2nd derivative `D^2 F(v_dc)[u, w]` via central difference of the exact Jacobian `DF`.
fn d2_real(
    open: &Open<'_>,
    v_dc: &[f64],
    leakage: f64,
    u: &[f64],
    w: &[f64],
) -> Option<(Vec<f64>, Vec<f64>)> {
    let n = v_dc.len();
    let u_norm = u.iter().skip(1).fold(0.0_f64, |acc, &x| acc.max(x.abs()));
    let w_norm = w.iter().skip(1).fold(0.0_f64, |acc, &x| acc.max(x.abs()));
    if !u_norm.is_finite() || !w_norm.is_finite() {
        return None;
    }
    if u_norm == 0.0 || w_norm == 0.0 {
        return Some((vec![0.0; n], vec![0.0; n]));
    }
    let mut vp = vec![0.0; n];
    let mut vm = vec![0.0; n];
    let (mut ip, mut qp) = (vec![0.0; n], vec![0.0; n]);
    let (mut im, mut qm) = (vec![0.0; n], vec![0.0; n]);
    for delta in [1.0e-5, 1.0e-6] {
        let h = delta / u_norm;
        for i in 1..n {
            vp[i] = v_dc[i] + h * u[i];
            vm[i] = v_dc[i] - h * u[i];
        }
        if eval_jacobian_action(open, &vp, w, leakage, &mut ip, &mut qp).is_some()
            && eval_jacobian_action(open, &vm, w, leakage, &mut im, &mut qm).is_some()
        {
            let inv = 0.5 / h;
            let mut di = vec![0.0; n];
            let mut dq = vec![0.0; n];
            for i in 1..n {
                di[i] = (ip[i] - im[i]) * inv;
                dq[i] = (qp[i] - qm[i]) * inv;
            }
            return Some((di, dq));
        }
    }
    None
}

/// Real symmetric 3rd derivative `D^3 F(v_dc)[u, u, w]` via 2nd central difference of the exact Jacobian `DF`.
fn d3_sym_real(
    open: &Open<'_>,
    v_dc: &[f64],
    leakage: f64,
    u: &[f64],
    w: &[f64],
) -> Option<(Vec<f64>, Vec<f64>)> {
    let n = v_dc.len();
    let u_norm = u.iter().skip(1).fold(0.0_f64, |acc, &x| acc.max(x.abs()));
    let w_norm = w.iter().skip(1).fold(0.0_f64, |acc, &x| acc.max(x.abs()));
    if !u_norm.is_finite() || !w_norm.is_finite() {
        return None;
    }
    if u_norm == 0.0 || w_norm == 0.0 {
        return Some((vec![0.0; n], vec![0.0; n]));
    }
    let mut vp = vec![0.0; n];
    let mut vm = vec![0.0; n];
    let (mut ip, mut qp) = (vec![0.0; n], vec![0.0; n]);
    let (mut i0, mut q0) = (vec![0.0; n], vec![0.0; n]);
    let (mut im, mut qm) = (vec![0.0; n], vec![0.0; n]);
    eval_jacobian_action(open, v_dc, w, leakage, &mut i0, &mut q0)?;
    for delta in [1.0e-4, 1.0e-5] {
        let h = delta / u_norm;
        for i in 1..n {
            vp[i] = v_dc[i] + h * u[i];
            vm[i] = v_dc[i] - h * u[i];
        }
        if eval_jacobian_action(open, &vp, w, leakage, &mut ip, &mut qp).is_some()
            && eval_jacobian_action(open, &vm, w, leakage, &mut im, &mut qm).is_some()
        {
            let inv = 1.0 / (h * h);
            let mut di = vec![0.0; n];
            let mut dq = vec![0.0; n];
            for i in 1..n {
                di[i] = (ip[i] - 2.0 * i0[i] + im[i]) * inv;
                dq[i] = (qp[i] - 2.0 * q0[i] + qm[i]) * inv;
            }
            return Some((di, dq));
        }
    }
    None
}

/// Complex bilinear 2nd derivative `D^2 F(v_dc)[a, b]` for `(I, Q)`.
fn volterra_d2_complex(
    open: &Open<'_>,
    v_dc: &[f64],
    leakage: f64,
    a: &[Complex64],
    b: &[Complex64],
) -> Option<(Vec<Complex64>, Vec<Complex64>)> {
    let n = v_dc.len();
    let ar: Vec<f64> = a.iter().map(|c| c.re).collect();
    let ai: Vec<f64> = a.iter().map(|c| c.im).collect();
    let br: Vec<f64> = b.iter().map(|c| c.re).collect();
    let bi: Vec<f64> = b.iter().map(|c| c.im).collect();

    let (rr_i, rr_q) = d2_real(open, v_dc, leakage, &ar, &br)?;
    let (ii_i, ii_q) = d2_real(open, v_dc, leakage, &ai, &bi)?;
    let (ri_i, ri_q) = d2_real(open, v_dc, leakage, &ar, &bi)?;
    let (ir_i, ir_q) = d2_real(open, v_dc, leakage, &ai, &br)?;

    let mut out_i = vec![ZERO; n];
    let mut out_q = vec![ZERO; n];
    for k in 1..n {
        out_i[k] = Complex64::new(rr_i[k] - ii_i[k], ri_i[k] + ir_i[k]);
        out_q[k] = Complex64::new(rr_q[k] - ii_q[k], ri_q[k] + ir_q[k]);
    }
    Some((out_i, out_q))
}

/// Complex trilinear 3rd derivative `D^3 F(v_dc)[a, a, c]` for `(I, Q)` (handles both `HD3` with
/// `c = a` and `DIM3` with `c = vf2*`).
fn volterra_d3_complex(
    open: &Open<'_>,
    v_dc: &[f64],
    leakage: f64,
    a: &[Complex64],
    c: &[Complex64],
) -> Option<(Vec<Complex64>, Vec<Complex64>)> {
    let n = v_dc.len();
    let ar: Vec<f64> = a.iter().map(|z| z.re).collect();
    let ai: Vec<f64> = a.iter().map(|z| z.im).collect();
    let cr: Vec<f64> = c.iter().map(|z| z.re).collect();
    let ci: Vec<f64> = c.iter().map(|z| z.im).collect();
    let ap: Vec<f64> = ar.iter().zip(&ai).map(|(r, i)| r + i).collect();
    let am: Vec<f64> = ar.iter().zip(&ai).map(|(r, i)| r - i).collect();

    let eval_c = |u: &[f64]| -> Option<(Vec<Complex64>, Vec<Complex64>)> {
        let (re_i, re_q) = d3_sym_real(open, v_dc, leakage, u, &cr)?;
        let (im_i, im_q) = d3_sym_real(open, v_dc, leakage, u, &ci)?;
        let mut ci_out = vec![ZERO; n];
        let mut cq_out = vec![ZERO; n];
        for k in 1..n {
            ci_out[k] = Complex64::new(re_i[k], im_i[k]);
            cq_out[k] = Complex64::new(re_q[k], im_q[k]);
        }
        Some((ci_out, cq_out))
    };

    let (rr_i, rr_q) = eval_c(&ar)?;
    let (ii_i, ii_q) = eval_c(&ai)?;
    let (pp_i, pp_q) = eval_c(&ap)?;
    let (mm_i, mm_q) = eval_c(&am)?;

    let j = Complex64::new(0.0, 1.0);
    let mut out_i = vec![ZERO; n];
    let mut out_q = vec![ZERO; n];
    for k in 1..n {
        // 2 * D^3[ar, ai, c] = 0.5 * (D^3[ar+ai, ar+ai, c] - D^3[ar-ai, ar-ai, c]).
        out_i[k] = (rr_i[k] - ii_i[k]) + j * 0.5 * (pp_i[k] - mm_i[k]);
        out_q[k] = (rr_q[k] - ii_q[k]) + j * 0.5 * (pp_q[k] - mm_q[k]);
    }
    Some((out_i, out_q))
}
