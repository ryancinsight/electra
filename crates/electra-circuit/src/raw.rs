//! SPICE3 / ngspice `.raw` waveform file writer and reader (ASCII and little-endian binary).
//!
//! Numbers keep all their digits in both formats.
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
    /// Date header string, which the constructors leave empty.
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
            date: String::new(),
            plotname: "DC transfer characteristic".to_owned(),
            variables,
            data: RawData::Real(data),
        }
    }

    /// Build a real `.raw` plot with one point from an operating point.
    #[must_use]
    pub fn from_operating_point(
        title: &str,
        volts: &[(&str, ElectricPotential)],
        amperes: &[(&str, ElectricCurrent)],
    ) -> Self {
        let column = |kind: &str, name: &str, unit: &str| RawVariable {
            name: format!("{kind}({name})"),
            unit: unit.to_owned(),
        };
        let volts = volts.iter().filter(|(node, _)| *node != "0");
        let volts = volts.map(|(node, v)| (column("v", node, "voltage"), v.into_base()));
        let amperes = amperes.iter();
        let amperes = amperes.map(|(name, i)| (column("i", name, "current"), i.into_base()));
        let (variables, row) = volts.chain(amperes).unzip();
        Self {
            title: title.to_owned(),
            date: String::new(),
            plotname: "Operating Point".to_owned(),
            variables,
            data: RawData::Real(vec![row]),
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
            date: String::new(),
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
            date: String::new(),
            plotname: "Transient Analysis".to_owned(),
            variables,
            data: RawData::Real(rows),
        }
    }

    fn write_header(&self, out: &mut impl Write) -> io::Result<()> {
        let width = self.variables.len();
        let whole = match &self.data {
            RawData::Real(rows) => rows.iter().all(|row| row.len() == width),
            RawData::Complex(rows) => rows.iter().all(|row| row.len() == width),
        };
        if !whole {
            let message = "a row of the .raw data lacks variables or has more than declared";
            return Err(io::Error::new(io::ErrorKind::InvalidInput, message));
        }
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
                            let _ = writeln!(buf, " {p}\t{val:.16e}");
                        } else {
                            let _ = writeln!(buf, "\t{val:.16e}");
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
                            let _ = writeln!(buf, " {p}\t{:.16e},{:.16e}", val.re, val.im);
                        } else {
                            let _ = writeln!(buf, "\t{:.16e},{:.16e}", val.re, val.im);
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

    /// Parse a SPICE3 / ngspice ASCII or little-endian binary `.raw` file with one plot.
    ///
    /// # Errors
    /// Anything after the plot, for which [`Self::parse_all`] may help, and layouts other than
    /// one full row of 64-bit numbers per point.
    pub fn parse(bytes: &[u8]) -> Result<Self, String> {
        let mut plots = Self::parse_all(bytes)?;
        match (plots.pop(), plots.len()) {
            (Some(plot), 0) => Ok(plot),
            (_, others) => Err(format!("the .raw file has {} plots", others + 1)),
        }
    }

    /// Parse all plots of a `.raw` file, which has at least one.
    pub fn parse_all(bytes: &[u8]) -> Result<Vec<Self>, String> {
        let mut plots = Vec::new();
        let mut rest = bytes;
        loop {
            let (plot, after) = Self::parse_first(rest)?;
            plots.push(plot);
            rest = after.trim_ascii_start();
            if rest.is_empty() {
                return Ok(plots);
            }
        }
    }

    /// Parse a plot. Gives what follows it.
    fn parse_first(bytes: &[u8]) -> Result<(Self, &[u8]), String> {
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
                        // Points of LTspice by variable, and vectors of unequal length.
                        for layout in ["fastaccess", "unpadded"] {
                            if val
                                .split_whitespace()
                                .any(|f| f.eq_ignore_ascii_case(layout))
                            {
                                return Err(format!("the .raw layout '{layout}' is not read"));
                            }
                        }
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
        if nvars == 0 {
            return Err("the .raw plot has no variables".into());
        }
        if variables.len() != nvars {
            return Err(format!(
                "variable count mismatch: header {nvars}, parsed {}",
                variables.len()
            ));
        }

        let payload = &bytes[header_end..];
        let (data, after) = if is_binary {
            parse_binary(payload, nvars, npts, is_complex)?
        } else {
            parse_ascii(payload, nvars, npts, is_complex)?
        };
        let plot = Self {
            title,
            date,
            plotname,
            variables,
            data,
        };
        Ok((plot, after))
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

/// A number of a `.raw` file.
trait Sample: Sized {
    /// Bytes of the binary format.
    const BYTES: usize;
    fn from_bytes(bytes: &[u8]) -> Self;
    fn from_text(token: &str) -> Option<Self>;
}

impl Sample for f64 {
    const BYTES: usize = 8;
    fn from_bytes(bytes: &[u8]) -> Self {
        let mut own = [0; 8];
        own.copy_from_slice(bytes);
        Self::from_le_bytes(own)
    }
    fn from_text(token: &str) -> Option<Self> {
        token.parse().ok()
    }
}

impl Sample for Complex64 {
    const BYTES: usize = 16;
    fn from_bytes(bytes: &[u8]) -> Self {
        let (re, im) = bytes.split_at(8);
        Self::new(f64::from_bytes(re), f64::from_bytes(im))
    }
    fn from_text(token: &str) -> Option<Self> {
        let (re, im) = token.split_once(',')?;
        Some(Self::new(re.parse().ok()?, im.parse().ok()?))
    }
}

fn parse_binary(
    payload: &[u8],
    nvars: usize,
    npts: usize,
    is_complex: bool,
) -> Result<(RawData, &[u8]), String> {
    fn rows<S: Sample>(payload: &[u8], nvars: usize) -> Vec<Vec<S>> {
        let rows = payload.chunks_exact(nvars * S::BYTES);
        let row = |row: &[u8]| row.chunks_exact(S::BYTES).map(S::from_bytes).collect();
        rows.map(row).collect()
    }
    let stride = if is_complex {
        Complex64::BYTES
    } else {
        f64::BYTES
    };
    let need = nvars
        .checked_mul(npts)
        .and_then(|c| c.checked_mul(stride))
        .ok_or_else(|| ".raw binary size overflow".to_owned())?;
    let Some((own, after)) = payload.split_at_checked(need) else {
        return Err(format!(
            "truncated .raw binary payload: need {need} bytes, got {}",
            payload.len()
        ));
    };
    let data = if is_complex {
        RawData::Complex(rows(own, nvars))
    } else {
        RawData::Real(rows(own, nvars))
    };
    Ok((data, after))
}

fn parse_ascii(
    payload: &[u8],
    nvars: usize,
    npts: usize,
    is_complex: bool,
) -> Result<(RawData, &[u8]), String> {
    /// Take the next word.
    fn word<'t>(rest: &mut &'t [u8]) -> Result<&'t str, String> {
        let text = rest.trim_ascii_start();
        let end = text.iter().position(u8::is_ascii_whitespace);
        let (word, after) = text.split_at(end.unwrap_or(text.len()));
        *rest = after;
        if word.is_empty() {
            return Err("the .raw file stops before its last value".into());
        }
        std::str::from_utf8(word).map_err(|_| "invalid UTF-8 in ASCII .raw values".to_owned())
    }
    fn rows<S: Sample>(rest: &mut &[u8], nvars: usize, npts: usize) -> Result<Vec<Vec<S>>, String> {
        let mut rows = Vec::new();
        for point in 0..npts {
            let index = word(rest)?;
            if index.parse() != Ok(point) {
                return Err(format!(
                    "expected point {point} of the .raw file, got '{index}'"
                ));
            }
            let value = |_| {
                let token = word(rest)?;
                S::from_text(token)
                    .ok_or_else(|| format!("invalid value '{token}' at point {point}"))
            };
            rows.push((0..nvars).map(value).collect::<Result<_, _>>()?);
        }
        Ok(rows)
    }
    let mut rest = payload;
    let data = if is_complex {
        RawData::Complex(rows(&mut rest, nvars, npts)?)
    } else {
        RawData::Real(rows(&mut rest, nvars, npts)?)
    };
    Ok((data, rest))
}
