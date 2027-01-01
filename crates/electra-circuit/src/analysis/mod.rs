//! Electrical analyses and projection of network results to named probes.
pub(crate) mod ac_spec;
mod dc;
mod excitation;
mod operating_point;
pub mod stats;
pub(crate) mod sweep;
pub(crate) mod tran;
pub use ac_spec::{AcSpec, AcSweepKind};
pub use operating_point::DcResult;
pub use stats::{
    CornerResult, CornerSpec, MonteCarloResult, MonteCarloSpec, NodeStats, ParamDistribution,
    SensitivityEntry, corner_analysis, dc_sensitivity, monte_carlo,
};
pub use sweep::{DcSample, DcSweep, LinearSweep, SourceValue, SweepError, SweepRange};
pub use tran::{
    CompareOp, CrossingEdge, CrossingSpec, DeadTimeMeasurement, DutyCycle, MeasureDim,
    MeasureError, MeasureKind, MeasureValue, MeasuredValue, PackedSamples, PackedTransient, Pairs,
    PropagationDelay, Readings, ReadingsView, RobustnessReport, SampleRows, SettlingMeasurement,
    SetupHoldMeasurement, SignalDim, StlError, StlExpr, StlFormula, StlPredicate, StlTrace,
    StlValue, TimeInterval, TranError, TranMeasure, TranSample, TranSampleView, TranSignal,
    TranSpec, TranStats, Transient, TransientRun, stl,
};

pub(crate) mod mna;
