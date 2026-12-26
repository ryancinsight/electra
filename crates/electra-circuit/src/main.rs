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

fn write_pz(
    out: &mut impl Write,
    pz: &electra_circuit::nonlinear::PoleZeroResult,
) -> io::Result<()> {
    writeln!(out, "stable = {}", pz.is_stable())?;
    if let Some(gain) = pz.dc_gain {
        writeln!(out, "dc_gain = {gain:.12e}")?;
    }
    for (i, p) in pz.poles_hz().iter().enumerate() {
        writeln!(out, "pole_{i}_Hz = {:.12e} + j{:.12e}", p.re, p.im)?;
    }
    for (i, z) in pz.zeros_hz().iter().enumerate() {
        writeln!(out, "zero_{i}_Hz = {:.12e} + j{:.12e}", z.re, z.im)?;
    }
    Ok(())
}

fn write_noise(
    out: &mut impl Write,
    noise: &electra_circuit::nonlinear::NoiseSummary,
) -> io::Result<()> {
    writeln!(out, "freq_Hz,onoise_V2_Hz,inoise_V2_Hz")?;
    for pt in &noise.points {
        let f = pt.frequency.into_base();
        let inoise = pt
            .input_referred_psd_v2_hz
            .map_or_else(String::new, |v| format!("{v:.12e}"));
        writeln!(out, "{f:.12e},{:.12e},{inoise}", pt.output_psd_v2_hz)?;
    }
    writeln!(
        out,
        "# integrated RMS noise = {:.12e} V",
        noise.integrated_rms.into_base()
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
    let raw_out = request.raw_out;
    if matches!(request.mode, Mode::Ac | Mode::Pz | Mode::Noise)
        || electra_circuit::file_looks_nonlinear(&request.path)?
    {
        let deck = electra_circuit::parse_nonlinear_file(&request.path)?;
        let title = deck.title().unwrap_or("electra");
        cli::note_title(deck.title());
        let opts = settings.newton_options(deck.options())?;
        match request.mode {
            Mode::Ac => {
                let points = deck.ac_sweep(opts)?;
                if let Some(ref p) = raw_out {
                    let mut f = std::io::BufWriter::new(std::fs::File::create(p)?);
                    electra_circuit::RawFile::from_ac_sweep(title, &points).write_binary(&mut f)?;
                    f.flush()?;
                }
                write_ac_sweep(&mut out, &points)?;
            }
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
                let name = sweep.source_name().to_owned();
                let mut raw_pts = Vec::new();
                while let Some(sample) = sweep.next_point()? {
                    writeln!(out, "{name} = {}", sample.excitation)?;
                    let pt = sample.result;
                    if raw_out.is_some() {
                        let x = match sample.excitation {
                            electra_circuit::SourceValue::Voltage(v) => v.into_base(),
                            electra_circuit::SourceValue::Current(i) => i.into_base(),
                        };
                        let vs = pt
                            .linear
                            .probes
                            .volts
                            .iter()
                            .filter(|(k, _)| *k != "0")
                            .map(|&(k, v)| (k.to_owned(), v))
                            .collect();
                        let is = pt
                            .linear
                            .probes
                            .amperes
                            .iter()
                            .map(|&(k, i)| (k.to_owned(), i))
                            .collect();
                        raw_pts.push((x, vs, is));
                    }
                    write_nonlinear_point(
                        &mut out,
                        &pt.linear.probes.volts,
                        &pt.linear.probes.amperes,
                        pt.linear.probes.residual_amperes,
                        pt.linear.residual_volts,
                        pt.linear.iterations,
                    )?;
                }
                if let Some(ref p) = raw_out {
                    let mut f = std::io::BufWriter::new(std::fs::File::create(p)?);
                    electra_circuit::RawFile::from_dc_sweep(title, &name, "sweep", &raw_pts)
                        .write_binary(&mut f)?;
                    f.flush()?;
                }
            }
            Mode::Tran => {
                let accuracy = settings.accuracy()?;
                let tran = deck.transient(opts, accuracy)?;
                if let Some(ref p) = raw_out {
                    let mut f = std::io::BufWriter::new(std::fs::File::create(p)?);
                    electra_circuit::RawFile::from_transient(title, &tran).write_binary(&mut f)?;
                    f.flush()?;
                }
                write_transient(&mut out, &tran)?;
            }
            Mode::Pz => {
                let pz = deck.run_pole_zero(opts)?;
                write_pz(&mut out, &pz)?;
            }
            Mode::Noise => {
                let noise = deck.run_noise(opts)?;
                write_noise(&mut out, &noise)?;
            }
        }
        return Ok(out.flush()?);
    }
    let circuit = electra_circuit::parse_file(request.path)?;
    let title = circuit.title().unwrap_or("electra");
    cli::note_title(circuit.title());
    match request.mode {
        Mode::Ac | Mode::Pz | Mode::Noise => unreachable!(),
        Mode::Tran => {
            let tran = circuit.transient_within(settings.accuracy()?)?;
            if let Some(ref p) = raw_out {
                let mut f = std::io::BufWriter::new(std::fs::File::create(p)?);
                electra_circuit::RawFile::from_transient(title, &tran).write_binary(&mut f)?;
                f.flush()?;
            }
            write_transient(&mut out, &tran)?;
        }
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
                let name = sweep.source_name().to_owned();
                let mut raw_pts = Vec::new();
                while let Some(sample) = sweep.next_point()? {
                    writeln!(out, "{name} = {}", sample.excitation)?;
                    if raw_out.is_some() {
                        let x = match sample.excitation {
                            electra_circuit::SourceValue::Voltage(v) => v.into_base(),
                            electra_circuit::SourceValue::Current(i) => i.into_base(),
                        };
                        let vs = sample
                            .result
                            .volts
                            .iter()
                            .filter(|(k, _)| *k != "0")
                            .map(|&(k, v)| (k.to_owned(), v))
                            .collect();
                        let is = sample
                            .result
                            .amperes
                            .iter()
                            .map(|&(k, i)| (k.to_owned(), i))
                            .collect();
                        raw_pts.push((x, vs, is));
                    }
                    write_point(&mut out, sample.result)?;
                }
                if let Some(ref p) = raw_out {
                    let mut f = std::io::BufWriter::new(std::fs::File::create(p)?);
                    electra_circuit::RawFile::from_dc_sweep(title, &name, "sweep", &raw_pts)
                        .write_binary(&mut f)?;
                    f.flush()?;
                }
            }
            Solver::Mna(options) => {
                let mut sweep = circuit.dc_sweep_mna(options)?;
                let name = sweep.source_name().to_owned();
                while let Some(sample) = sweep.next_point()? {
                    writeln!(out, "{name} = {}", sample.excitation)?;
                    write_krylov(&mut out, sample.result)?;
                }
            }
            Solver::Direct(options) => {
                let mut sweep = circuit.dc_sweep_direct::<SparseLu>(options)?;
                let name = sweep.source_name().to_owned();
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
