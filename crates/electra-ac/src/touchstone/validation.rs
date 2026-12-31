use super::{Complex64, DataFormat, ElectricalImpedance, Frequency, TouchstoneError};

use std::io;
/// Refuse to write what [`TouchstoneNP::parse`] would not read.
pub(super) fn check_table<'a>(
    references: impl IntoIterator<Item = ElectricalImpedance>,
    ports: usize,
    points: impl IntoIterator<Item = (Frequency, &'a [Complex64])>,
    format: DataFormat,
) -> io::Result<()> {
    let check = || {
        let mut count = 0;
        for reference in references {
            check_reference(reference)?;
            count += 1;
        }
        if count != ports || ports == 0 {
            return Err(TouchstoneError::InvalidReference);
        }
        let mut before = None;
        for (frequency, matrix) in points {
            check_freq(frequency.into_base(), before)?;
            before = Some(frequency.into_base());
            // The magnitude of a finite value can leave the range of numbers.
            let readable = |z: &Complex64| {
                let (a, b) = format.encode(*z);
                format.decode(a, b).is_some()
            };
            if matrix.len() != ports * ports || !matrix.iter().all(readable) {
                return Err(TouchstoneError::MalformedData);
            }
        }
        before.map(|_| ()).ok_or(TouchstoneError::Empty)
    };
    check().map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))
}

pub(super) fn finite(matrix: &[Complex64]) -> bool {
    matrix.iter().all(|z| z.re.is_finite() && z.im.is_finite())
}

pub(super) fn check_reference(reference: ElectricalImpedance) -> Result<f64, TouchstoneError> {
    let z0 = reference.into_base();
    (z0.is_finite() && z0 > 0.)
        .then_some(z0)
        .ok_or(TouchstoneError::InvalidReference)
}

pub(super) fn check_freq(f_hz: f64, prev: Option<f64>) -> Result<Frequency, TouchstoneError> {
    if !f_hz.is_finite() || f_hz < 0. {
        return Err(TouchstoneError::NegativeFrequency);
    }
    if prev.is_some_and(|p| f_hz <= p) {
        return Err(TouchstoneError::NonIncreasingFrequency);
    }
    Ok(Frequency::from_base(f_hz))
}
