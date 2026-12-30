//! Command-line DC operating-point, transfer and transient analysis.
mod cli;
use cli::{Mode, Request, Solver};
use electra_circuit::nonlinear::InputNoise;
use electra_circuit::{
    DcRawPoint, DcResult, ElectricCurrent, ElectricPotential, RawFile, SourceValue, Transient,
    direct::SparseLu,
};
use std::{
    env,
    fs::File,
    io::{self, Write},
    path::PathBuf,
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

fn write_tran_measures(
    out: &mut impl Write,
    measures: &[electra_circuit::MeasuredValue],
) -> io::Result<()> {
    for m in measures {
        match m.value {
            electra_circuit::MeasureValue::Time(v) => {
                writeln!(out, "meas {} = {:.9e} s", m.name, v.into_base())?;
            }
            electra_circuit::MeasureValue::Voltage(v) => {
                writeln!(out, "meas {} = {:.9e} V", m.name, v.into_base())?;
            }
            electra_circuit::MeasureValue::Current(v) => {
                writeln!(out, "meas {} = {:.9e} A", m.name, v.into_base())?;
            }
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

/// The `.raw` file that `--raw` asks for, and the points of a sweep for it.
struct RawOut {
    path: Option<PathBuf>,
    points: Vec<DcRawPoint>,
}

impl RawOut {
    fn add(
        &mut self,
        x: SourceValue,
        volts: &[(&str, ElectricPotential)],
        amperes: &[(&str, ElectricCurrent)],
    ) {
        if self.path.is_none() {
            return;
        }
        let x = match x {
            SourceValue::Voltage(v) => v.into_base(),
            SourceValue::Current(i) => i.into_base(),
        };
        let volts = volts.iter().filter(|(node, _)| *node != "0");
        let volts = volts.map(|&(node, v)| (node.to_owned(), v)).collect();
        let amperes = amperes.iter().map(|&(name, i)| (name.to_owned(), i));
        self.points.push((x, volts, amperes.collect()));
    }

    fn write(&self, plot: impl FnOnce() -> RawFile) -> io::Result<()> {
        let Some(path) = &self.path else {
            return Ok(());
        };
        let mut file = io::BufWriter::new(File::create(path)?);
        plot().write_binary(&mut file)?;
        file.flush()
    }

    /// Write the sweep of `source` with the name and unit that ngspice gives to it.
    fn write_sweep(&self, title: &str, source: &str) -> io::Result<()> {
        let (scale, unit) = if source.starts_with(['I', 'i']) {
            ("i(i-sweep)", "current")
        } else {
            ("v(v-sweep)", "voltage")
        };
        self.write(|| RawFile::from_dc_sweep(title, scale, unit, &self.points))
    }
}

fn write_pz(
    out: &mut impl Write,
    pz: &electra_circuit::nonlinear::PoleZeroResult,
) -> io::Result<()> {
    writeln!(out, "stable = {}", pz.is_stable())?;
    match pz.dc_gain {
        Some(electra_circuit::nonlinear::DcGain::VoltageGain(gain)) => {
            writeln!(out, "dc_gain = {:.12e} V/V", gain.into_base())?;
        }
        Some(electra_circuit::nonlinear::DcGain::Transimpedance(z)) => {
            writeln!(out, "dc_gain = {:.12e} Ohm", z.into_base())?;
        }
        None => {}
    }
    for (i, p) in pz.poles_hz().iter().enumerate() {
        let p = p.into_base();
        writeln!(out, "pole_{i}_Hz = {:.12e} + j{:.12e}", p.re, p.im)?;
    }
    for (i, z) in pz.zeros_hz().iter().enumerate() {
        let z = z.into_base();
        writeln!(out, "zero_{i}_Hz = {:.12e} + j{:.12e}", z.re, z.im)?;
    }
    Ok(())
}

fn write_noise(
    out: &mut impl Write,
    noise: &electra_circuit::nonlinear::NoiseSummary,
) -> io::Result<()> {
    let inoise_header = match noise.points.iter().find_map(|pt| pt.input) {
        Some(InputNoise::Current(_)) => "inoise_A2_Hz",
        _ => "inoise_V2_Hz",
    };
    writeln!(out, "freq_Hz,onoise_V2_Hz,{inoise_header}")?;
    for pt in &noise.points {
        let f = pt.frequency.into_base();
        let inoise = pt
            .input
            .map(|noise| match noise {
                InputNoise::Voltage(density) => density.into_base(),
                InputNoise::Current(density) => density.into_base(),
            })
            .map_or_else(String::new, |v| format!("{v:.12e}"));
        writeln!(out, "{f:.12e},{:.12e},{inoise}", pt.output.into_base())?;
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
    if request.raw_out.is_some()
        && matches!(
            request.mode,
            Mode::Sp | Mode::Pz | Mode::Noise | Mode::Control
        )
    {
        return Err("--raw is only for op, dc, ac and tran".into());
    }
    if request.mode == Mode::Control {
        let script = electra_circuit::ControlScript::parse_file(&request.path)?;
        let opts = electra_circuit::ControlOptions {
            newton: settings.newton_options(Default::default())?,
            accuracy: settings.accuracy()?,
        };
        let report = script.run(opts)?;
        for line in &report.output {
            writeln!(out, "{line}")?;
        }
        return Ok(out.flush()?);
    }
    let mut raw = RawOut {
        path: request.raw_out,
        points: Vec::new(),
    };
    if matches!(request.mode, Mode::Ac | Mode::Sp | Mode::Pz | Mode::Noise)
        || electra_circuit::file_looks_nonlinear(&request.path)?
    {
        let deck = electra_circuit::parse_nonlinear_file(&request.path)?;
        let title = deck.title().unwrap_or("electra");
        cli::note_title(deck.title());
        let opts = settings.newton_options(deck.options())?;
        match request.mode {
            Mode::Ac => {
                let points = deck.ac_sweep(opts)?;
                raw.write(|| RawFile::from_ac_sweep(title, &points))?;
                write_ac_sweep(&mut out, &points)?;
            }
            Mode::Sp => {
                let sp = deck.sp_sweep(opts)?;
                sp.write_touchstone(
                    electra_ac::touchstone::FreqUnit::Hz,
                    electra_ac::touchstone::DataFormat::Ri,
                    &mut out,
                )?;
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
                raw.write(|| RawFile::from_operating_point(title, &volts, &amps))?;
            }
            Mode::Sweep => {
                let net = deck.build()?;
                let mut sweep = net.dc_sweep(opts)?;
                let name = sweep.source_name().to_owned();
                while let Some(sample) = sweep.next_point()? {
                    writeln!(out, "{name} = {}", sample.excitation)?;
                    let pt = sample.result;
                    let probes = &pt.linear.probes;
                    raw.add(sample.excitation, &probes.volts, &probes.amperes);
                    write_nonlinear_point(
                        &mut out,
                        &pt.linear.probes.volts,
                        &pt.linear.probes.amperes,
                        pt.linear.probes.residual_amperes,
                        pt.linear.residual_volts,
                        pt.linear.iterations,
                    )?;
                }
                raw.write_sweep(title, &name)?;
            }
            Mode::Tran => {
                let accuracy = settings.accuracy()?;
                let tran = deck.transient(opts, accuracy)?;
                let measures = tran.measure_all(deck.tran_measures())?;
                raw.write(|| RawFile::from_transient(title, &tran))?;
                write_transient(&mut out, &tran)?;
                write_tran_measures(&mut out, &measures)?;
            }
            Mode::Pz => {
                let pz = deck.run_pole_zero(opts)?;
                write_pz(&mut out, &pz)?;
            }
            Mode::Noise => {
                let noise = deck.run_noise(opts)?;
                write_noise(&mut out, &noise)?;
            }
            Mode::Control => unreachable!(),
        }
        return Ok(out.flush()?);
    }
    let circuit = electra_circuit::parse_file(request.path)?;
    let title = circuit.title().unwrap_or("electra");
    cli::note_title(circuit.title());
    match request.mode {
        Mode::Ac | Mode::Sp | Mode::Pz | Mode::Noise | Mode::Control => unreachable!(),
        Mode::Tran => {
            let tran = circuit.transient_within(settings.accuracy()?)?;
            let measures = tran.measure_all(circuit.tran_measures())?;
            raw.write(|| RawFile::from_transient(title, &tran))?;
            write_transient(&mut out, &tran)?;
            write_tran_measures(&mut out, &measures)?;
        }
        Mode::OperatingPoint => match settings.select(circuit.requires_mna())? {
            Solver::Reduced(options) => {
                let point = circuit.operating_point(options)?;
                write_point(&mut out, &point)?;
                raw.write(|| RawFile::from_operating_point(title, &point.volts, &point.amperes))?;
            }
            Solver::Mna(options) => {
                let point = circuit.operating_point_mna(options)?;
                write_krylov(&mut out, &point)?;
                let probes = &point.probes;
                raw.write(|| RawFile::from_operating_point(title, &probes.volts, &probes.amperes))?;
            }
            Solver::Direct(options) => {
                let point = circuit.operating_point_direct::<SparseLu>(options)?;
                write_direct(&mut out, &point)?;
                let probes = &point.probes;
                raw.write(|| RawFile::from_operating_point(title, &probes.volts, &probes.amperes))?;
            }
        },
        Mode::Sweep => match settings.select(circuit.requires_mna())? {
            Solver::Reduced(options) => {
                let mut sweep = circuit.dc_sweep(options)?;
                let name = sweep.source_name().to_owned();
                while let Some(sample) = sweep.next_point()? {
                    writeln!(out, "{name} = {}", sample.excitation)?;
                    let point = &sample.result;
                    raw.add(sample.excitation, &point.volts, &point.amperes);
                    write_point(&mut out, sample.result)?;
                }
                raw.write_sweep(title, &name)?;
            }
            Solver::Mna(options) => {
                let mut sweep = circuit.dc_sweep_mna(options)?;
                let name = sweep.source_name().to_owned();
                while let Some(sample) = sweep.next_point()? {
                    writeln!(out, "{name} = {}", sample.excitation)?;
                    let probes = &sample.result.probes;
                    raw.add(sample.excitation, &probes.volts, &probes.amperes);
                    write_krylov(&mut out, sample.result)?;
                }
                raw.write_sweep(title, &name)?;
            }
            Solver::Direct(options) => {
                let mut sweep = circuit.dc_sweep_direct::<SparseLu>(options)?;
                let name = sweep.source_name().to_owned();
                while let Some(sample) = sweep.next_point()? {
                    writeln!(out, "{name} = {}", sample.excitation)?;
                    let probes = &sample.result.probes;
                    raw.add(sample.excitation, &probes.volts, &probes.amperes);
                    write_direct(&mut out, sample.result)?;
                }
                raw.write_sweep(title, &name)?;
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
