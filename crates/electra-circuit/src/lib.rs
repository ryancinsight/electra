//! Electrical DC analysis for resistor networks with independent and linear controlled sources.
//! Use [`parse`] to read a deck, [`Circuit::operating_point`] for nominal bias and
//! [`Circuit::dc_sweep`] to stream a DC transfer curve. [`Circuit::operating_point_mna`]
//! and [`Circuit::dc_sweep_mna`] select the full nodal and branch-current system.
mod analysis;
pub mod components;
mod constraints;
mod coupling;
pub mod detectors;
mod device;
pub mod mems;
mod names;
mod netlist;
pub mod optimize;
pub mod piezo;
pub mod quantum;
pub mod raw;
pub mod receiver;
pub mod semiconductor;
pub mod tolerance;
pub mod transient;
pub mod ultrasound;
use aequitas::systems::si::dimensions;
pub use aequitas::systems::si::quantities::{
    Capacitance, Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Inductance, Time,
};
pub use analysis::mna::nonlinear::{
    LoopGainPoint, LoopInjectionMethod, LoopMarginLimits, LoopProbeSpec, RfPort, SParameterPoint,
    SParameterResult, StabilityMargins, compute_stability_margins,
};
pub use analysis::mna::{MnaError, MnaOptions, MnaPoint, MnaSample, MnaSweep};
pub use analysis::mna::{direct, nonlinear};
pub use analysis::{
    AcSpec, AcSweepKind, CompareOp, CornerResult, CornerSpec, CrossingEdge, CrossingSpec, DcResult,
    DcSample, DcSweep, DeadTimeMeasurement, DutyCycle, LinearSweep, MeasureDim, MeasureError,
    MeasureKind, MeasureValue, MeasuredValue, MonteCarloResult, MonteCarloSpec, NodeStats,
    PackedSamples, PackedTransient, Pairs, ParamDistribution, PropagationDelay, Readings,
    ReadingsView, RobustnessReport, SampleRows, SensitivityEntry, SettlingMeasurement,
    SetupHoldMeasurement, SignalDim, SourceValue, StlError, StlExpr, StlFormula, StlPredicate,
    StlTrace, StlValue, SweepError, SweepRange, TimeInterval, TranError, TranMeasure, TranSample,
    TranSampleView, TranSignal, TranSpec, TranStats, Transient, TransientRun, corner_analysis,
    dc_sensitivity, monte_carlo, stl,
};
pub use electra_ac::Frequency;
use electra_network::Branch;
pub use horae::time::Instant;
/// Electrical convergence limits measured in amperes and dimensionless relative error.
/// ```compile_fail
/// use electra_circuit::{ElectricPotential, SolveOptions};
/// let _ = SolveOptions { absolute: ElectricPotential::from_base(1e-9), ..Default::default() };
/// ```
pub type SolveOptions = electra_network::SolveOptions<dimensions::ElectricCurrent>;
/// Electrical solver failure with a current-valued residual on nonconvergence.
pub type SolveError = electra_network::Error<dimensions::ElectricCurrent>;
pub use netlist::ac::{AcDeck, AcSystem, parse_ac};
pub use netlist::{
    BehavioralExpr, BehavioralSource, ControlCommand, ControlError, ControlOptions, ControlPrint,
    ControlReport, ControlScript, DcControlPoint, FileError, NonlinearDeck, OwnedAcPoint,
    OwnedNonlinearPoint, ParseError, PrintedData, file_looks_nonlinear, looks_nonlinear, parse,
    parse_file, parse_nonlinear, parse_nonlinear_file, run_control, run_control_with,
};
pub use raw::{DcRawPoint, RawData, RawFile, RawPlotKind, RawVariable};

#[derive(Clone, Copy, Debug)]
enum Element {
    Controlled(usize),
    Resistor { branch: usize },
    Current { amperes: ElectricCurrent },
    Voltage { volts: ElectricPotential },
    Capacitor { farads: Capacitance },
    Inductor { henries: Inductance },
}
#[derive(Clone, Copy, Debug)]
struct Part {
    positive: usize,
    negative: usize,
    element: Element,
    /// Index into `Circuit::waveforms` for a SIN, PULSE or PWL specification on
    /// an independent source. Kept as an index so `Part` stays `Copy`.
    waveform: Option<usize>,
}

type Resistor = Branch<dimensions::ElectricConductance>;

/// A checked, named circuit. Node zero is the reference.
#[derive(Debug)]
pub struct Circuit {
    title: Option<Box<str>>,
    names: names::Names,
    part_names: names::Names,
    constraints: constraints::Constraints,
    sweep: Option<analysis::sweep::SweepPlan>,
    tran: Option<analysis::tran::TranSpec>,
    measures: Vec<analysis::tran::TranMeasure>,
    control: Vec<ControlCommand>,
    branches: Vec<Resistor>,
    parts: Vec<Part>,
    controlled: Vec<device::Controlled>,
    couplings: Vec<coupling::Coupling>,
    /// Name of each coupling card and the end of its pairs among the couplings.
    /// Shared, since a solver copies the circuit several times.
    coupling_cards: std::sync::Arc<[(Box<str>, usize)]>,
    waveforms: Vec<netlist::waveform::Waveform>,
}

impl Circuit {
    /// Title of the deck, which only its first line can hold.
    ///
    /// A first line with a trait of a card is read as a card: a first word that holds a
    /// digit or begins with `X`, `.` or `+`, a number, node `0` or `gnd`, a parameter, an
    /// assignment, or a source with `AC` or `DC`. Any other first line is a title. A card
    /// without a value, such as `Rload out in`, is then a title too, so show the title
    /// to the author of the deck. Begin a title that has a trait of a card with `*`.
    pub fn title(&self) -> Option<&str> {
        self.title.as_deref()
    }

    /// Transient analysis specification from the deck's `.tran` directive or
    /// `.control` `tran` command, if any.
    pub fn tran_spec(&self) -> Option<TranSpec> {
        self.tran
    }

    /// Transient measurement statements (`.meas tran`) parsed from the deck.
    #[must_use]
    pub fn tran_measures(&self) -> &[TranMeasure] {
        &self.measures
    }

    /// Control commands parsed from `.control` / `.endc` blocks in the deck.
    #[must_use]
    pub fn control_commands(&self) -> &[ControlCommand] {
        &self.control
    }

    /// Whether DC analysis requires the general modified nodal solver.
    pub fn requires_mna(&self) -> bool {
        !self.controlled.is_empty()
            || self
                .parts
                .iter()
                .any(|p| matches!(p.element, Element::Inductor { .. }))
    }

    /// The parts with their values and without names, for a solver that changes the values.
    fn values(&self) -> Self {
        Self {
            title: None,
            names: names::Names::default(),
            part_names: names::Names::default(),
            constraints: constraints::Constraints::General,
            sweep: None,
            tran: None,
            measures: Vec::new(),
            control: Vec::new(),
            branches: self.branches.clone(),
            parts: self.parts.clone(),
            controlled: self.controlled.clone(),
            couplings: self.couplings.clone(),
            coupling_cards: self.coupling_cards.clone(),
            waveforms: Vec::new(),
        }
    }

    /// The names and values with other waveforms in the same places.
    fn with_waveforms(&self, waveforms: Vec<netlist::waveform::Waveform>) -> Self {
        Self {
            names: self.names.clone(),
            part_names: self.part_names.clone(),
            waveforms,
            ..self.values()
        }
    }

    fn voltage_output(&self, part: &Part) -> bool {
        match part.element {
            Element::Voltage { .. } | Element::Inductor { .. } => true,
            Element::Controlled(i) => self.controlled[i].voltage_output(),
            _ => false,
        }
    }
}
