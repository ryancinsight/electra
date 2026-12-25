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

fn write_ac_sweep(
    out: &mut impl Write,
    points: &[electra_circuit::OwnedAcPoint],
) -> io::Result<()> {
    writeln!(out, "freq_Hz,node,real_V,imag_V,mag_V,phase_deg")?;
    for pt in points {
        let f = pt.frequency.into_base();
        for (name, volts) in &pt.volts {
            let z = volts.into_base();
            let mag = z.norm();
            let phase = z.im.atan2(z.re).to_degrees();
            writeln!(
                out,
                "{f:.12e},{name},{:.12e},{:.12e},{mag:.12e},{phase:.6}",
                z.re, z.im
            )?;
        }
    }
    Ok(())
}

fn write_nonlinear_point(
    out: &mut impl Write,
    volts: &[(&str, electra_circuit::ElectricPotential)],
    amperes: &[(&str, electra_circuit::ElectricCurrent)],
    residual_i: electra_circuit::ElectricCurrent,
    residual_v: electra_circuit::ElectricPotential,
    iterations: usize,
) -> io::Result<()> {
    for &(name, v) in volts {
        writeln!(out, "V({name}) = {:.12e} V", v.into_base())?;
    }
    for &(name, i) in amperes {
        writeln!(out, "I({name}) = {:.12e} A", i.into_base())?;
    }
    writeln!(
        out,
        "max KCL residual = {:.6e} A; max source voltage residual = {:.6e} V ({iterations} Newton iterations)",
        residual_i.into_base(),
        residual_v.into_base(),
    )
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
    let mut out = io::BufWriter::new(io::stdout().lock());
    let settings = request.settings;
    let raw_text = std::fs::read_to_string(&request.path)?;
    if request.mode == Mode::Ac || electra_circuit::looks_nonlinear(&raw_text) {
        let deck = electra_circuit::parse_nonlinear(&raw_text)?;
        cli::note_title(deck.title());
        let opts = settings.newton_options(deck.options())?;
        match request.mode {
            Mode::Ac => write_ac_sweep(&mut out, &deck.ac_sweep(opts)?)?,
            Mode::OperatingPoint => {
                let pt = deck.operating_point(opts)?;
                let volts: Vec<_> = pt.volts.iter().map(|(k, v)| (k.as_ref(), *v)).collect();
                let amps: Vec<_> = pt.amperes.iter().map(|(k, v)| (k.as_ref(), *v)).collect();
                write_nonlinear_point(
                    &mut out,
                    &volts,
                    &amps,
                    pt.residual_amperes,
                    pt.residual_volts,
                    pt.iterations,
                )?;
            }
            Mode::Sweep => {
                let net = deck.build()?;
                let mut sweep = net.dc_sweep(opts)?;
                let name = sweep.source_name();
                while let Some(sample) = sweep.next_point()? {
                    writeln!(out, "{name} = {}", sample.excitation)?;
                    let pt = sample.result;
                    write_nonlinear_point(
                        &mut out,
                        &pt.linear.probes.volts,
                        &pt.linear.probes.amperes,
                        pt.linear.probes.residual_amperes,
                        pt.linear.residual_volts,
                        pt.linear.iterations,
                    )?;
                }
            }
            Mode::Tran => {
                let accuracy = settings.accuracy()?;
                write_transient(&mut out, &deck.transient(opts, accuracy)?)?;
            }
        }
        return Ok(out.flush()?);
    }
    let circuit = electra_circuit::parse_file(request.path)?;
    cli::note_title(circuit.title());
    match request.mode {
        Mode::Ac => unreachable!(),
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
