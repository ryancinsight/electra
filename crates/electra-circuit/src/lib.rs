//! Electrical DC analysis for resistor networks with independent and linear controlled sources.
//! Use [`parse`] to read a deck, [`Circuit::operating_point`] for nominal bias and
//! [`Circuit::dc_sweep`] to stream a DC transfer curve. [`Circuit::operating_point_mna`]
//! and [`Circuit::dc_sweep_mna`] select the full nodal and branch-current system.
mod analysis;
mod constraints;
mod device;
mod netlist;
pub mod semiconductor;
pub mod tolerance;
pub mod transient;
use aequitas::systems::si::dimensions;
pub use aequitas::systems::si::quantities::{
    Capacitance, Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Inductance, Time,
};
pub use analysis::mna::direct;
pub use analysis::mna::{MnaError, MnaOptions, MnaPoint, MnaSample, MnaSweep};
pub use analysis::{
    DcResult, DcSample, DcSweep, LinearSweep, SourceValue, SweepError, SweepRange, TranError,
    TranSample, TranSpec, Transient,
};
use electra_network::Branch;
/// Electrical convergence limits measured in amperes and dimensionless relative error.
/// ```compile_fail
/// use electra_circuit::{ElectricPotential, SolveOptions};
/// let _ = SolveOptions { absolute: ElectricPotential::from_base(1e-9), ..Default::default() };
/// ```
pub type SolveOptions = electra_network::SolveOptions<dimensions::ElectricCurrent>;
/// Electrical solver failure with a current-valued residual on nonconvergence.
pub type SolveError = electra_network::Error<dimensions::ElectricCurrent>;
pub use netlist::ac::{AcDeck, AcSystem, parse_ac};
pub use netlist::{FileError, ParseError, parse, parse_file};

#[derive(Debug)]
enum Element {
    Controlled(usize),
    Resistor { branch: usize },
    Current { amperes: ElectricCurrent },
    Voltage { volts: ElectricPotential },
    Capacitor { farads: Capacitance },
    Inductor { henries: Inductance },
}
#[derive(Debug)]
struct Part {
    name: String,
    positive: usize,
    negative: usize,
    element: Element,
    /// A SIN, PULSE or PWL specification on an independent source, read by
    /// the transient analysis. DC analyses use the element's DC value.
    waveform: Option<netlist::waveform::Waveform>,
}

type Resistor = Branch<dimensions::ElectricConductance>;

/// A checked, named circuit. Node zero is the reference.
#[derive(Debug)]
pub struct Circuit {
    names: Vec<String>,
    constraints: constraints::Constraints,
    sweep: Option<analysis::sweep::SweepPlan>,
    tran: Option<analysis::tran::TranSpec>,
    branches: Vec<Resistor>,
    parts: Vec<Part>,
    controlled: Vec<device::Controlled>,
}

impl Circuit {
    /// Whether DC analysis requires the general modified nodal solver.
    /// Controlled sources need it, and so does any inductor: at DC an
    /// inductor is an ideal short, a voltage constraint the reduced
    /// resistor-network solver cannot represent.
    pub fn requires_mna(&self) -> bool {
        !self.controlled.is_empty()
            || self
                .parts
                .iter()
                .any(|p| matches!(p.element, Element::Inductor { .. }))
    }

    /// The deck's transient analysis request, when it carries one.
    pub fn tran_spec(&self) -> Option<TranSpec> {
        self.tran
    }

    fn voltage_output(&self, part: &Part) -> bool {
        match part.element {
            Element::Voltage { .. } | Element::Inductor { .. } => true,
            Element::Controlled(i) => self.controlled[i].voltage_output(),
            _ => false,
        }
    }
}
