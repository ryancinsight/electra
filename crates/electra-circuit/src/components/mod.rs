//! Universal electrical & electronic component library for circuit-coupled MNA simulation.
//!
//! Covers all 9 taxonomy families (alongside [`crate::semiconductor`], [`crate::mems`], and
//! [`crate::quantum`]):
//! - [`passive`]: Real resistors (10 technologies), potentiometers/digipots, NTC/PTC thermistors
//!   with self-heating, MOV varistors, environmental sensor resistors, and TiO2/VTEAM memristors.
//! - [`capacitor`]: Exact charge-conserving DC-bias MLCC/varactor and Zubieta–Bonert
//!   supercapacitor MNA stamps.
//! - [`hysteresis`]: Capacitor with rate-independent hysteresis (Prandtl–Ishlinskii plays, Rayleigh
//!   law) for ferroelectric films.
//! - [`magnetics`]: Saturable inductors (exact `tanh` flux-differentiator + Chan hysteresis),
//!   ferrite beads, common-mode chokes, transformers/baluns, and Antoniou active gyrators.
//! - [`diode_thyristor`]: PIN, varactor, TVS, Esaki tunnel & Gunn NDR diodes, LED/laser,
//!   photodiode (PN/PIN/APD), solar cell (analytic MPP + MNA), and SCR/TRIAC/DIAC/GTO/IGCT
//!   thyristors.
//! - [`ic`]: Op-amp/InAmp/comparator/analog-switch macros, LDO, averaged Buck/Boost/Buck-Boost
//!   DC-DC converters, voltage reference, ADC/DAC, PLL/DDS, CMOS/TTL/ECL gates, compute PDN load
//!   profiles, and SRAM/DRAM/Flash/FRAM/MRAM/RRAM/PCM memory cells.
//! - [`vacuum_tube`]: Child–Langmuir thermionic diode, Koren triode (12AX7/300B) & pentode/beam
//!   power tube (EL34/6L6GC), Saleh microwave tubes (TWT/klystron/magnetron/gyrotron), PMT, and
//!   Geiger–Müller tube.
//! - [`electromechanical`]: Mechanical/reed/solid-state relays, DC/BLDC/stepper/induction motors,
//!   voice-coil/solenoid actuators, thermocouple/RTD (IEC 60751)/Hall/pyroelectric/image sensors,
//!   fuses/PPTC/GDT surge arresters, and AT/SC-cut quartz crystals/VCXO/TCXO/OCXO/CSAC.

pub mod capacitor;
pub mod diode_thyristor;
pub mod electromechanical;
pub mod hysteresis;
pub mod ic;
pub mod magnetics;
pub mod passive;
pub mod vacuum_tube;

pub use capacitor::{stamp_real_capacitor, stamp_supercapacitor};
pub use diode_thyristor::{
    GunnDiode, LaserDiode, Led, Photodiode, PhotodiodeError, PhotodiodeKind, PinDiode, SolarCell,
    SolarMpp, Thyristor, ThyristorKind, TunnelDiode, TvsDiode,
};
pub use electromechanical::{
    DcMotor, ElectromechanicalRelay, ForcePerCurrent, FrequencyReferenceKind, FrequencyStability,
    Fuse, GasDischargeTube, HallSensor, ImageSensorPixel, InductionMotor, PptcPolyfuse,
    PyroelectricSensor, QuartzCrystal, RtdSensor, SolidStateRelay, StepperMotor, Thermocouple,
    ThermocoupleType, VoiceCoilActuator,
};
pub use hysteresis::{HystereticCapacitor, Play};
pub use ic::{
    AdcArchitecture, AdcModel, AnalogSwitch, ComparatorMacro, ComputePowerProfile, ConverterKind,
    DacModel, DdsModel, DigitalGate, InAmpMacro, LdoRegulator, LogicFamily, MemoryCell,
    MemoryTechnology, OpAmpMacro, PllModel, SwitchingRegulator, VoltageReference,
};
pub use magnetics::{
    ActiveGyrator, ChanHysteresis, SaturableInductor, TransformerKind, TransformerStamp,
    stamp_common_mode_choke, stamp_ferrite_bead,
};
pub use passive::{
    Memristor, MemristorWindow, Potentiometer, RealResistor, ResistorTechnology, SensorResistor,
    Thermistor, ThermistorKind, Varistor,
};
pub use vacuum_tube::{
    GeigerTube, MicrowaveTube, MicrowaveTubeKind, Pentode, Photomultiplier, ThermionicDiode, Triode,
};

/// Format a differential node voltage `V(a, b)` cleanly for [`crate::BehavioralExpr`].
pub(crate) fn vdiff(a: &str, b: &str) -> String {
    let ag = a == "0" || a.eq_ignore_ascii_case("gnd");
    let bg = b == "0" || b.eq_ignore_ascii_case("gnd");
    match (ag, bg) {
        (true, true) => "0".to_owned(),
        (false, true) => format!("V({a})"),
        (true, false) => format!("(-V({b}))"),
        (false, false) => format!("V({a}, {b})"),
    }
}
