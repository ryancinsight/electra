use super::codec::places;
use super::{
    Complex64, DataFormat, ElectricalImpedance, FreqUnit, Frequency, MatrixFormat, TouchstoneNP,
    TwoPortOrder, check_table,
};
use std::io::{self, Write};
/// Write a frequency so that the frequency reader gives the same number.
fn format_frequency(frequency: Frequency, unit: FreqUnit) -> String {
    let text = format!("{:e}", frequency.into_base());
    let (digits, exponent) = text.split_once('e').unwrap_or((&text, "0"));
    let exponent = exponent.parse::<i32>().unwrap_or(0) - unit.exponent();
    if exponent == 0 {
        digits.into()
    } else {
        format!("{digits}e{exponent}")
    }
}

pub(super) fn write_options(
    out: &mut impl Write,
    unit: FreqUnit,
    format: DataFormat,
    reference: ElectricalImpedance,
) -> io::Result<()> {
    let (unit, format) = (unit.as_str(), format.as_str());
    writeln!(out, "# {unit} S {format} R {}", reference.into_base())
}

/// Write one record of a frequency and its matrix elements.
pub(super) fn write_record<'a>(
    out: &mut impl Write,
    frequency: Frequency,
    unit: FreqUnit,
    format: DataFormat,
    elements: impl IntoIterator<Item = &'a Complex64>,
) -> io::Result<()> {
    write!(out, "{}", format_frequency(frequency, unit))?;
    for &z in elements {
        let (a, b) = format.encode(z);
        write!(out, " {a} {b}")?;
    }
    writeln!(out)
}

impl TouchstoneNP {
    /// Write a Touchstone v2.0 `.sNp` document.
    pub fn write_v2(
        &self,
        freq_unit: FreqUnit,
        format: DataFormat,
        matrix_format: MatrixFormat,
        out: &mut impl Write,
    ) -> io::Result<()> {
        let n = self.ports;
        let points = self.points.iter();
        check_table(
            self.references.iter().copied(),
            n,
            points.map(|(f, z)| (*f, z.as_slice())),
            format,
        )?;
        let mirrored = |matrix: &[Complex64]| {
            (0..n).all(|row| (0..row).all(|col| matrix[row * n + col] == matrix[col * n + row]))
        };
        if matrix_format != MatrixFormat::Full && !self.points.iter().all(|(_, z)| mirrored(z)) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "half of a matrix cannot hold a network that is not reciprocal",
            ));
        }
        writeln!(out, "[Version] 2.0")?;
        write_options(out, freq_unit, format, self.references[0])?;
        writeln!(out, "[Number of Ports] {n}")?;
        if n == 2 {
            writeln!(out, "[Two-Port Data Order] 21_12")?;
        }
        writeln!(out, "[Number of Frequencies] {}", self.points.len())?;
        write!(out, "[Reference]")?;
        for r in &self.references {
            write!(out, " {}", r.into_base())?;
        }
        writeln!(out)?;
        if n > 1 && matrix_format != MatrixFormat::Full {
            writeln!(out, "[Matrix Format] {}", matrix_format.as_str())?;
        }
        writeln!(out, "[Network Data]")?;
        let places = places(n, matrix_format, TwoPortOrder::S21S12);
        for (freq, matrix) in &self.points {
            let element = |&(row, column): &(usize, usize)| &matrix[row * n + column];
            write_record(out, *freq, freq_unit, format, places.iter().map(element))?;
        }
        writeln!(out, "[End]")
    }
}
