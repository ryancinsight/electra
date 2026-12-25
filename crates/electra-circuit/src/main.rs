//! Command-line DC operating-point, transfer and transient analysis.
mod cli;
use cli::{Mode, Request, Solver};
use electra_circuit::{DcResult, Transient, direct::SparseLu};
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

fn write_transient(out: &mut impl Write, run: &Transient) -> io::Result<()> {
    writeln!(
        out,
        "# transient: {} samples, step {:.9e} s",
        run.samples.len(),
        run.step.into_base()
    )?;
    for sample in &run.samples {
        let t = sample.time.into_base();
        for (name, volts) in &sample.volts {
            let volts = volts.into_base();
            writeln!(out, "t = {t:.9e} s; V({name}) = {volts:.9e} V")?;
        }
        for (name, amperes) in &sample.amperes {
            let amperes = amperes.into_base();
            writeln!(out, "t = {t:.9e} s; I({name}) = {amperes:.9e} A")?;
        }
    }
    Ok(())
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
    cli::note_title(circuit.title());
    let mut out = io::BufWriter::new(io::stdout().lock());
    let settings = request.settings;
    match request.mode {
        Mode::Tran => write_transient(&mut out, &circuit.transient_within(settings.accuracy()?)?)?,
        Mode::OperatingPoint => match settings.select(circuit.requires_mna())? {
            Solver::Reduced(options) => write_point(&mut out, &circuit.operating_point(options)?)?,
            Solver::Mna(options) => write_krylov(&mut out, &circuit.operating_point_mna(options)?)?,
            Solver::Direct(options) => write_direct(
                &mut out,
                &circuit.operating_point_direct::<SparseLu>(options)?,
            )?,
        },
        Mode::Sweep => match settings.select(circuit.requires_mna())? {
            Solver::Reduced(options) => {
                let mut sweep = circuit.dc_sweep(options)?;
                let name = sweep.source_name();
                while let Some(sample) = sweep.next_point()? {
                    writeln!(out, "{name} = {}", sample.excitation)?;
                    write_point(&mut out, sample.result)?;
                }
            }
            Solver::Mna(options) => {
                let mut sweep = circuit.dc_sweep_mna(options)?;
                let name = sweep.source_name();
                while let Some(sample) = sweep.next_point()? {
                    writeln!(out, "{name} = {}", sample.excitation)?;
                    write_krylov(&mut out, sample.result)?;
                }
            }
            Solver::Direct(options) => {
                let mut sweep = circuit.dc_sweep_direct::<SparseLu>(options)?;
                let name = sweep.source_name();
                while let Some(sample) = sweep.next_point()? {
                    writeln!(out, "{name} = {}", sample.excitation)?;
                    write_direct(&mut out, sample.result)?;
                }
            }
        },
    }
    Ok(out.flush()?)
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
