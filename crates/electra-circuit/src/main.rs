//! Command-line DC operating-point, transfer and transient analysis.
mod cli;
use cli::{Mode, Request, Solver};
use electra_circuit::{DcResult, direct::SparseLu};
use std::{
    env,
    io::{self, Write},
    process::ExitCode,
};

fn write_point(out: &mut impl Write, result: &DcResult<'_>) -> io::Result<()> {
    result.write_probes(out)?;
    writeln!(
        out,
        "max KCL residual = {:.6e} A ({} sweeps)",
        result.residual_amperes.into_base(),
        result.sweeps
    )
}

fn write_mna(
    out: &mut impl Write,
    result: &electra_circuit::MnaPoint<'_>,
    work: std::fmt::Arguments<'_>,
) -> io::Result<()> {
    result.probes.write_probes(out)?;
    writeln!(
        out,
        "max KCL residual = {:.6e} A; max source voltage residual = {:.6e} V ({work})",
        result.probes.residual_amperes.into_base(),
        result.residual_volts.into_base(),
    )
}

fn write_krylov(out: &mut impl Write, result: &electra_circuit::MnaPoint<'_>) -> io::Result<()> {
    write_mna(
        out,
        result,
        format_args!("{} GMRES iterations", result.iterations),
    )
}

fn write_direct(out: &mut impl Write, result: &electra_circuit::MnaPoint<'_>) -> io::Result<()> {
    write_mna(out, result, format_args!("sparse LU"))
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args_os().skip(1).peekable();
    if args.peek().is_some_and(|arg| arg == "ac-matrix") {
        args.next();
        let mut out = io::BufWriter::new(io::stdout().lock());
        cli::ac_matrix::run(args, &mut out)?;
        return Ok(out.flush()?);
    }
    let request = Request::parse(args)?;
    let circuit = electra_circuit::parse_file(request.path)?;
    let mut out = io::BufWriter::new(io::stdout().lock());
    if request.mode == Mode::Tran {
        // The transient runs the deck's own .tran request; the DC solver
        // selection does not apply to it.
        let run = circuit.transient()?;
        writeln!(
            out,
            "# transient: {} samples, step {:.9e} s",
            run.samples.len(),
            run.step.into_base()
        )?;
        for sample in &run.samples {
            let t = sample.time.into_base();
            for (name, volts) in &sample.volts {
                writeln!(
                    out,
                    "t = {t:.9e} s; V({name}) = {:.9e} V",
                    volts.into_base()
                )?;
            }
            for (name, amperes) in &sample.amperes {
                writeln!(
                    out,
                    "t = {t:.9e} s; I({name}) = {:.9e} A",
                    amperes.into_base()
                )?;
            }
        }
        out.flush()?;
        return Ok(());
    }
    match (
        request.mode,
        request.settings.select(circuit.requires_mna())?,
    ) {
        // The transient returned above; this arm cannot be reached.
        (Mode::Tran, _) => unreachable!("tran mode returns before solver selection"),
        (Mode::OperatingPoint, Solver::Reduced(options)) => {
            write_point(&mut out, &circuit.operating_point(options)?)?
        }
        (Mode::Sweep, Solver::Reduced(options)) => {
            let mut sweep = circuit.dc_sweep(options)?;
            let name = sweep.source_name();
            while let Some(sample) = sweep.next_point()? {
                writeln!(out, "{name} = {}", sample.excitation)?;
                write_point(&mut out, sample.result)?;
            }
        }
        (Mode::OperatingPoint, Solver::Mna(options)) => {
            write_krylov(&mut out, &circuit.operating_point_mna(options)?)?
        }
        (Mode::Sweep, Solver::Mna(options)) => {
            let mut sweep = circuit.dc_sweep_mna(options)?;
            let name = sweep.source_name();
            while let Some(sample) = sweep.next_point()? {
                writeln!(out, "{name} = {}", sample.excitation)?;
                write_krylov(&mut out, sample.result)?;
            }
        }
        (Mode::OperatingPoint, Solver::Direct(options)) => write_direct(
            &mut out,
            &circuit.operating_point_direct::<SparseLu>(options)?,
        )?,
        (Mode::Sweep, Solver::Direct(options)) => {
            let mut sweep = circuit.dc_sweep_direct::<SparseLu>(options)?;
            let name = sweep.source_name();
            while let Some(sample) = sweep.next_point()? {
                writeln!(out, "{name} = {}", sample.excitation)?;
                write_direct(&mut out, sample.result)?;
            }
        }
    }
    out.flush()?;
    Ok(())
}
fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("electra: {err}");
            ExitCode::FAILURE
        }
    }
}
