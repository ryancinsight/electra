//! Command-line analysis selection and dimensioned convergence settings.
pub(crate) mod ac_matrix;
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, MnaOptions, SolveOptions,
    nonlinear::TransientAccuracy,
};
use std::{ffi::OsString, path::PathBuf};

const USAGE: &str = "usage: electra {op|dc} FILE [--solver direct|reduced|mna] [--atol-amps A] [--rtol R] [--max-sweeps N (reduced)] [--atol-volts V] [--max-iterations N (mna)] [--raw OUT.raw]
       electra {ac|sp|tran|pz|noise|control} FILE [--atol-amps A] [--atol-volts V] [--rtol R] [--raw OUT.raw]";

/// Show on the error stream which line was taken as the title and not as a part.
pub(super) fn note_title(title: Option<&str>) {
    if let Some(title) = title {
        eprintln!("title: {title}");
    }
}

#[derive(PartialEq, Eq)]
pub(super) enum Mode {
    OperatingPoint,
    Sweep,
    Ac,
    Sp,
    Tran,
    Pz,
    Noise,
    Control,
}

pub(super) enum Solver {
    Reduced(SolveOptions),
    Mna(MnaOptions),
    Direct(MnaOptions),
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Reduced,
    Mna,
    Direct,
}

pub(super) struct Request {
    pub mode: Mode,
    pub path: PathBuf,
    pub raw_out: Option<PathBuf>,
    pub settings: Settings,
}

impl Request {
    pub fn parse(
        mut args: impl Iterator<Item = OsString>,
    ) -> Result<Self, Box<dyn std::error::Error>> {
        let mode = match args.next().as_deref().and_then(|s| s.to_str()) {
            Some("op") => Mode::OperatingPoint,
            Some("dc") => Mode::Sweep,
            Some("ac") => Mode::Ac,
            Some("sp") => Mode::Sp,
            Some("tran") => Mode::Tran,
            Some("pz") => Mode::Pz,
            Some("noise") => Mode::Noise,
            Some("control") => Mode::Control,
            _ => return Err(USAGE.into()),
        };
        let path = args.next().ok_or(USAGE)?.into();
        let (mut absolute, mut relative, mut budget) = (None, None, None);
        let (mut solver, mut volts, mut iterations, mut raw_out) = (None, None, None, None);
        while let Some(flag) = args.next() {
            let value = args.next().ok_or(USAGE)?;
            let value = value.to_str().ok_or(USAGE)?;
            match flag.to_str() {
                Some("--solver") if solver.is_none() => {
                    solver = Some(match value {
                        "reduced" => Kind::Reduced,
                        "mna" => Kind::Mna,
                        "direct" => Kind::Direct,
                        _ => return Err(USAGE.into()),
                    })
                }
                Some("--atol-volts") if volts.is_none() => {
                    volts = Some(ElectricPotential::from_base(value.parse()?))
                }
                Some("--max-iterations") if iterations.is_none() => {
                    iterations = Some(value.parse()?)
                }
                Some("--atol-amps") if absolute.is_none() => {
                    absolute = Some(ElectricCurrent::from_base(value.parse()?))
                }
                Some("--rtol") if relative.is_none() => {
                    relative = Some(Dimensionless::from_base(value.parse()?))
                }
                Some("--max-sweeps") if budget.is_none() => budget = Some(value.parse()?),
                Some("--raw") if raw_out.is_none() => raw_out = Some(PathBuf::from(value)),
                _ => return Err(USAGE.into()),
            }
        }
        Ok(Self {
            mode,
            path,
            raw_out,
            settings: Settings {
                solver,
                absolute,
                relative,
                budget,
                volts,
                iterations,
            },
        })
    }
}

pub(super) struct Settings {
    solver: Option<Kind>,
    absolute: Option<ElectricCurrent>,
    relative: Option<Dimensionless>,
    budget: Option<usize>,
    volts: Option<ElectricPotential>,
    iterations: Option<usize>,
}
impl Settings {
    /// Override `NewtonOptions` with any command-line tolerances supplied by the user.
    pub fn newton_options(
        &self,
        mut base: electra_circuit::nonlinear::NewtonOptions,
    ) -> Result<electra_circuit::nonlinear::NewtonOptions, Box<dyn std::error::Error>> {
        if self.solver.is_some() || self.budget.is_some() {
            return Err("a deck with devices, .temp, .options, .ac or arithmetic takes no --solver and no --max-sweeps".into());
        }
        if let Some(v) = self.absolute {
            base.current_absolute = v;
        }
        if let Some(v) = self.volts {
            base.voltage_absolute = v;
        }
        if let Some(v) = self.relative {
            base.relative = v;
        }
        if let Some(v) = self.iterations {
            base.max_iterations = v;
        }
        Ok(base)
    }

    /// Accuracy of a step, which takes the tolerances of the command line.
    pub fn accuracy(&self) -> Result<TransientAccuracy, Box<dyn std::error::Error>> {
        if self.solver.is_some() || self.budget.is_some() || self.iterations.is_some() {
            return Err("a transient analysis takes no solver and no iteration budget".into());
        }
        let defaults = TransientAccuracy::LINEAR;
        Ok(TransientAccuracy {
            voltage_absolute: self.volts.unwrap_or(defaults.voltage_absolute),
            current_absolute: self.absolute.unwrap_or(defaults.current_absolute),
            relative: self.relative.unwrap_or(defaults.relative),
        })
    }

    /// Control-script options: applies `--max-iterations` to Newton solves while carrying
    /// tolerance overrides into any transient analyses invoked by the script.
    pub fn control_options(
        &self,
    ) -> Result<electra_circuit::ControlOptions, Box<dyn std::error::Error>> {
        let newton = self.newton_options(Default::default())?;
        let defaults = TransientAccuracy::LINEAR;
        let accuracy = TransientAccuracy {
            voltage_absolute: self.volts.unwrap_or(defaults.voltage_absolute),
            current_absolute: self.absolute.unwrap_or(defaults.current_absolute),
            relative: self.relative.unwrap_or(defaults.relative),
        };
        Ok(electra_circuit::ControlOptions { newton, accuracy })
    }

    pub fn select(self, controlled: bool) -> Result<Solver, Box<dyn std::error::Error>> {
        let Self {
            solver,
            absolute,
            relative,
            budget,
            volts,
            iterations,
        } = self;
        let defaults = SolveOptions::default();
        let options = SolveOptions {
            absolute: absolute.unwrap_or(defaults.absolute),
            relative: relative.unwrap_or(defaults.relative),
            max_sweeps: budget.unwrap_or(defaults.max_sweeps),
        };
        // The direct solver is the default. A budget selects the solver that it belongs to.
        let kind = solver.unwrap_or(if iterations.is_some() {
            Kind::Mna
        } else if budget.is_some() {
            Kind::Reduced
        } else {
            Kind::Direct
        });
        if controlled && kind == Kind::Reduced {
            return Err(if solver.is_none() {
                "controlled sources require the direct or MNA solver; --max-sweeps belongs to the reduced solver"
            } else {
                "controlled sources require the direct or MNA solver"
            }
            .into());
        }
        if kind == Kind::Direct && (budget.is_some() || iterations.is_some()) {
            return Err("--solver direct takes no iteration budget".into());
        }
        let solver = if kind != Kind::Reduced {
            if budget.is_some() {
                return Err(
                    "--max-sweeps applies to the reduced solver; use --max-iterations for MNA"
                        .into(),
                );
            }
            let defaults = MnaOptions::default();
            let limits = MnaOptions {
                current_absolute: options.absolute,
                relative: options.relative,
                voltage_absolute: volts.unwrap_or(defaults.voltage_absolute),
                max_iterations: iterations.unwrap_or(defaults.max_iterations),
            };
            if kind == Kind::Direct {
                Solver::Direct(limits)
            } else {
                Solver::Mna(limits)
            }
        } else {
            if volts.is_some() || iterations.is_some() {
                return Err("--atol-volts requires --solver mna or direct; --max-iterations requires --solver mna".into());
            }
            options.validate()?;
            Solver::Reduced(options)
        };
        Ok(solver)
    }
}
