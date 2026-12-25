//! SPICE3 / ngspice `.raw` waveform file writer and reader (ASCII and little-endian binary).
use crate::{ElectricCurrent, ElectricPotential, OwnedAcPoint, Transient};
use electra_ac::Complex64;
use std::fmt::Write as _;
use std::io::{self, Write};

/// Whether a `.raw` plot stores real or complex values.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RawPlotKind {
    /// Real IEEE-754 `f64` values (DC, OP, transient).
    Real,
    /// Complex `(re, im)` IEEE-754 `f64` pairs (AC).
    Complex,
}

/// Variable column descriptor in a `.raw` file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RawVariable {
    /// Signal name (e.g. `time`, `frequency`, `v(out)`, `i(v1)`).
    pub name: String,
    /// SPICE3 unit label (e.g. `time`, `frequency`, `voltage`, `current`).
    pub unit: String,
}

/// Payload samples of a `.raw` file, indexed as `[point][variable]`.
#[derive(Clone, Debug, PartialEq)]
pub enum RawData {
    /// Real data points.
    Real(Vec<Vec<f64>>),
    /// Complex data points.
    Complex(Vec<Vec<Complex64>>),
}

impl RawData {
    /// Number of sweep/time/frequency points.
    #[must_use]
    pub fn point_count(&self) -> usize {
        match self {
            Self::Real(rows) => rows.len(),
            Self::Complex(rows) => rows.len(),
        }
    }

    /// Plot kind matching this payload.
    #[must_use]
    pub const fn kind(&self) -> RawPlotKind {
        match self {
            Self::Real(_) => RawPlotKind::Real,
            Self::Complex(_) => RawPlotKind::Complex,
        }
    }
}

/// SPICE3 / ngspice `.raw` plot file supporting ASCII and little-endian binary formats.
#[derive(Clone, Debug, PartialEq)]
pub struct RawFile {
    /// Plot title.
    pub title: String,
    /// Date header string.
    pub date: String,
    /// Plot description (e.g. `DC transfer characteristic`, `AC Analysis`, `Transient Analysis`).
    pub plotname: String,
    /// Ordered variable declarations (sweep/time/frequency variable first).
    pub variables: Vec<RawVariable>,
    /// Data rows matching `variables`.
    pub data: RawData,
}

/// One DC sweep point `(sweep_value, node_voltages, branch_currents)` for [`RawFile::from_dc_sweep`].
pub type DcRawPoint = (
    f64,
    Vec<(String, ElectricPotential)>,
    Vec<(String, ElectricCurrent)>,
);

impl RawFile {
    /// Build a real `.raw` plot from a DC sweep.
    #[must_use]
    pub fn from_dc_sweep(
        title: &str,
        sweep_name: &str,
        sweep_unit: &str,
        points: &[DcRawPoint],
    ) -> Self {
        let mut variables = vec![RawVariable {
            name: sweep_name.to_owned(),
            unit: sweep_unit.to_owned(),
        }];
        let mut data = Vec::with_capacity(points.len());
        if let Some((_, volts, amps)) = points.first() {
            for (name, _) in volts {
                variables.push(RawVariable {
                    name: format!("v({name})"),
                    unit: "voltage".to_owned(),
                });
            }
            for (name, _) in amps {
                variables.push(RawVariable {
                    name: format!("i({name})"),
                    unit: "current".to_owned(),
                });
            }
        }
        for (x, volts, amps) in points {
            let mut row = Vec::with_capacity(variables.len());
            row.push(*x);
            for (_, v) in volts {
                row.push(v.into_base());
            }
            for (_, i) in amps {
                row.push(i.into_base());
            }
            data.push(row);
        }
        Self {
            title: title.to_owned(),
            date: "2026-01-01".to_owned(),
            plotname: "DC transfer characteristic".to_owned(),
            variables,
            data: RawData::Real(data),
        }
    }

    /// Build a complex `.raw` plot from an AC sweep.
    #[must_use]
    pub fn from_ac_sweep(title: &str, points: &[OwnedAcPoint]) -> Self {
        let mut variables = vec![RawVariable {
            name: "frequency".to_owned(),
            unit: "frequency".to_owned(),
        }];
        if let Some(first) = points.first() {
            for (name, _) in &first.volts {
                if name.as_ref() != "0" {
                    variables.push(RawVariable {
                        name: format!("v({name})"),
                        unit: "voltage".to_owned(),
                    });
                }
            }
        }
        let mut rows = Vec::with_capacity(points.len());
        for pt in points {
            let mut row = Vec::with_capacity(variables.len());
            row.push(Complex64::new(pt.frequency.into_base(), 0.));
            for (name, v) in &pt.volts {
                if name.as_ref() != "0" {
                    row.push(v.into_base());
                }
            }
            rows.push(row);
        }
        Self {
            title: title.to_owned(),
            date: "2026-01-01".to_owned(),
            plotname: "AC Analysis".to_owned(),
            variables,
            data: RawData::Complex(rows),
        }
    }

    /// Build a real `.raw` plot from a converged [`Transient`] run.
    #[must_use]
    pub fn from_transient(title: &str, tran: &Transient) -> Self {
        let mut variables = vec![RawVariable {
            name: "time".to_owned(),
            unit: "time".to_owned(),
        }];
        if let Some(first) = tran.samples.first() {
            for (name, _) in &first.volts {
                if name.as_ref() != "0" {
                    variables.push(RawVariable {
                        name: format!("v({name})"),
                        unit: "voltage".to_owned(),
                    });
                }
            }
            for (name, _) in &first.amperes {
                variables.push(RawVariable {
                    name: format!("i({name})"),
                    unit: "current".to_owned(),
                });
            }
        }
        let mut rows = Vec::with_capacity(tran.samples.len());
        for s in &tran.samples {
            let mut row = Vec::with_capacity(variables.len());
            row.push(s.time.into_base());
            for (name, v) in &s.volts {
                if name.as_ref() != "0" {
                    row.push(v.into_base());
                }
            }
            for (_, i) in &s.amperes {
                row.push(i.into_base());
            }
            rows.push(row);
        }
        Self {
            title: title.to_owned(),
            date: "2026-01-01".to_owned(),
            plotname: "Transient Analysis".to_owned(),
            variables,
            data: RawData::Real(rows),
        }
    }

    fn write_header(&self, out: &mut impl Write) -> io::Result<()> {
        let flags = match self.data.kind() {
            RawPlotKind::Real => "real",
            RawPlotKind::Complex => "complex",
        };
        writeln!(out, "Title: {}", self.title)?;
        writeln!(out, "Date: {}", self.date)?;
        writeln!(out, "Plotname: {}", self.plotname)?;
        writeln!(out, "Flags: {flags}")?;
        writeln!(out, "No. Variables: {}", self.variables.len())?;
        writeln!(out, "No. Points: {}", self.data.point_count())?;
        writeln!(out, "Variables:")?;
        for (i, v) in self.variables.iter().enumerate() {
            writeln!(out, "\t{i}\t{}\t{}", v.name, v.unit)?;
        }
        Ok(())
    }

    /// Write this plot in SPICE3 ASCII `.raw` format (`Values:`).
    pub fn write_ascii(&self, out: &mut impl Write) -> io::Result<()> {
        self.write_header(out)?;
        writeln!(out, "Values:")?;
        match &self.data {
            RawData::Real(rows) => {
                for (p, row) in rows.iter().enumerate() {
                    let mut buf = String::new();
                    for (j, &val) in row.iter().enumerate() {
                        if j == 0 {
                            let _ = writeln!(buf, " {p}\t{val:.15e}");
                        } else {
                            let _ = writeln!(buf, "\t{val:.15e}");
                        }
                    }
                    out.write_all(buf.as_bytes())?;
                }
            }
            RawData::Complex(rows) => {
                for (p, row) in rows.iter().enumerate() {
                    let mut buf = String::new();
                    for (j, &val) in row.iter().enumerate() {
                        if j == 0 {
                            let _ = writeln!(buf, " {p}\t{:.15e},{:.15e}", val.re, val.im);
                        } else {
                            let _ = writeln!(buf, "\t{:.15e},{:.15e}", val.re, val.im);
                        }
                    }
                    out.write_all(buf.as_bytes())?;
                }
            }
        }
        Ok(())
    }

    /// Write this plot in SPICE3 little-endian IEEE-754 `f64` binary `.raw` format (`Binary:`).
    pub fn write_binary(&self, out: &mut impl Write) -> io::Result<()> {
        self.write_header(out)?;
        writeln!(out, "Binary:")?;
        match &self.data {
            RawData::Real(rows) => {
                for row in rows {
                    for &val in row {
                        out.write_all(&val.to_le_bytes())?;
                    }
                }
            }
            RawData::Complex(rows) => {
                for row in rows {
                    for &val in row {
                        out.write_all(&val.re.to_le_bytes())?;
                        out.write_all(&val.im.to_le_bytes())?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Parse a SPICE3 / ngspice ASCII or little-endian binary `.raw` file.
    pub fn parse(bytes: &[u8]) -> Result<Self, String> {
        let (header_end, is_binary) = find_data_marker(bytes)?;
        let header = std::str::from_utf8(&bytes[..header_end])
            .map_err(|_| "invalid UTF-8 in .raw header".to_owned())?;
        let mut title = String::new();
        let mut date = String::new();
        let mut plotname = String::new();
        let mut is_complex = false;
        let mut nvars: Option<usize> = None;
        let mut npts: Option<usize> = None;
        let mut variables = Vec::new();
        let mut in_vars = false;

        for line in header.lines() {
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if trimmed.eq_ignore_ascii_case("Variables:") {
                in_vars = true;
                continue;
            }
            if trimmed.eq_ignore_ascii_case("Values:") || trimmed.eq_ignore_ascii_case("Binary:") {
                break;
            }
            if in_vars {
                let mut parts = trimmed.split_whitespace();
                let _idx = parts
                    .next()
                    .ok_or_else(|| "missing variable index".to_owned())?;
                let name = parts
                    .next()
                    .ok_or_else(|| "missing variable name".to_owned())?
                    .to_owned();
                let unit = parts.next().unwrap_or("").to_owned();
                variables.push(RawVariable { name, unit });
                continue;
            }
            if let Some((k, v)) = trimmed.split_once(':') {
                let val = v.trim();
                match k.trim().to_ascii_lowercase().as_str() {
                    "title" => title = val.to_owned(),
                    "date" => date = val.to_owned(),
                    "plotname" => plotname = val.to_owned(),
                    "flags" => {
                        is_complex = val
                            .split_whitespace()
                            .any(|f| f.eq_ignore_ascii_case("complex"));
                    }
                    "no. variables" => {
                        nvars = Some(
                            val.parse::<usize>()
                                .map_err(|_| "invalid No. Variables".to_owned())?,
                        );
                    }
                    "no. points" => {
                        npts = Some(
                            val.parse::<usize>()
                                .map_err(|_| "invalid No. Points".to_owned())?,
                        );
                    }
                    _ => {}
                }
            }
        }

        let nvars = nvars.ok_or_else(|| "missing No. Variables header".to_owned())?;
        let npts = npts.ok_or_else(|| "missing No. Points header".to_owned())?;
        if variables.len() != nvars {
            return Err(format!(
                "variable count mismatch: header {nvars}, parsed {}",
                variables.len()
            ));
        }

        let payload = &bytes[header_end..];
        let data = if is_binary {
            parse_binary(payload, nvars, npts, is_complex)?
        } else {
            let text = std::str::from_utf8(payload)
                .map_err(|_| "invalid UTF-8 in ASCII .raw values".to_owned())?;
            parse_ascii(text, nvars, npts, is_complex)?
        };

        Ok(Self {
            title,
            date,
            plotname,
            variables,
            data,
        })
    }
}

fn find_data_marker(bytes: &[u8]) -> Result<(usize, bool), String> {
    let mut pos = 0usize;
    while pos < bytes.len() {
        let line_end = bytes[pos..]
            .iter()
            .position(|&b| b == b'\n')
            .map_or(bytes.len(), |off| pos + off);
        let line = bytes[pos..line_end]
            .strip_suffix(b"\r")
            .unwrap_or(&bytes[pos..line_end]);
        let trimmed = line.trim_ascii();
        let next = (line_end + 1).min(bytes.len());
        if trimmed.eq_ignore_ascii_case(b"Binary:") {
            return Ok((next, true));
        }
        if trimmed.eq_ignore_ascii_case(b"Values:") {
            return Ok((next, false));
        }
        pos = next;
    }
    Err("missing Values: or Binary: section in .raw file".into())
}

fn parse_binary(
    payload: &[u8],
    nvars: usize,
    npts: usize,
    is_complex: bool,
) -> Result<RawData, String> {
    let stride = if is_complex { 16 } else { 8 };
    let need = nvars
        .checked_mul(npts)
        .and_then(|c| c.checked_mul(stride))
        .ok_or_else(|| ".raw binary size overflow".to_owned())?;
    if payload.len() < need {
        return Err(format!(
            "truncated .raw binary payload: need {need} bytes, got {}",
            payload.len()
        ));
    }
    let mut off = 0usize;
    let read_f64 = |off: &mut usize| -> f64 {
        let mut buf = [0u8; 8];
        buf.copy_from_slice(&payload[*off..*off + 8]);
        *off += 8;
        f64::from_le_bytes(buf)
    };
    if is_complex {
        let mut rows = Vec::with_capacity(npts);
        for _ in 0..npts {
            let mut row = Vec::with_capacity(nvars);
            for _ in 0..nvars {
                let re = read_f64(&mut off);
                let im = read_f64(&mut off);
                row.push(Complex64::new(re, im));
            }
            rows.push(row);
        }
        Ok(RawData::Complex(rows))
    } else {
        let mut rows = Vec::with_capacity(npts);
        for _ in 0..npts {
            let mut row = Vec::with_capacity(nvars);
            for _ in 0..nvars {
                row.push(read_f64(&mut off));
            }
            rows.push(row);
        }
        Ok(RawData::Real(rows))
    }
}

fn parse_ascii(text: &str, nvars: usize, npts: usize, is_complex: bool) -> Result<RawData, String> {
    let mut tokens = text.split_whitespace();
    if is_complex {
        let mut rows = Vec::with_capacity(npts);
        for p in 0..npts {
            let _idx = tokens
                .next()
                .ok_or_else(|| format!("missing point index at row {p}"))?;
            let mut row = Vec::with_capacity(nvars);
            for v in 0..nvars {
                let tok = tokens
                    .next()
                    .ok_or_else(|| format!("missing complex value at point {p}, var {v}"))?;
                let (re_s, im_s) = tok
                    .split_once(',')
                    .ok_or_else(|| format!("expected 're,im' complex value, got '{tok}'"))?;
                let re = re_s
                    .parse::<f64>()
                    .map_err(|_| format!("invalid real part '{re_s}'"))?;
                let im = im_s
                    .parse::<f64>()
                    .map_err(|_| format!("invalid imag part '{im_s}'"))?;
                row.push(Complex64::new(re, im));
            }
            rows.push(row);
        }
        Ok(RawData::Complex(rows))
    } else {
        let mut rows = Vec::with_capacity(npts);
        for p in 0..npts {
            let _idx = tokens
                .next()
                .ok_or_else(|| format!("missing point index at row {p}"))?;
            let mut row = Vec::with_capacity(nvars);
            for v in 0..nvars {
                let tok = tokens
                    .next()
                    .ok_or_else(|| format!("missing real value at point {p}, var {v}"))?;
                let val = tok
                    .parse::<f64>()
                    .map_err(|_| format!("invalid float '{tok}'"))?;
                row.push(val);
            }
            rows.push(row);
        }
        Ok(RawData::Real(rows))
    }
}
