use super::{Complex64, DataFormat, ElectricalImpedance, Frequency, TouchstoneError};

use super::{Touchstone1P, Touchstone2P, TouchstoneNP};
use std::io;

pub(super) fn invalid_input(error: TouchstoneError) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, error)
}

impl Touchstone1P {
    pub(super) fn validate(&self, format: DataFormat) -> Result<(), TouchstoneError> {
        let points = self
            .points
            .iter()
            .map(|(f, z)| (*f, std::slice::from_ref(z)));
        check_table([self.reference], 1, points, format)
    }
}

impl Touchstone2P {
    pub(super) fn validate(&self, format: DataFormat) -> Result<(), TouchstoneError> {
        let points = self.points.iter().map(|(f, z)| (*f, z.as_flattened()));
        check_table([self.reference; 2], 2, points, format)
    }
}

impl TouchstoneNP {
    pub(super) fn validate(&self, format: DataFormat) -> Result<(), TouchstoneError> {
        let points = self.points.iter().map(|(f, z)| (*f, z.as_slice()));
        check_table(self.references.iter().copied(), self.ports, points, format)
    }
}

/// Public fields allow callers to construct tables without parsing. Numeric
/// consumers use RI, which preserves every finite component. Writers also
/// check whether the requested polar representation is representable.
fn check_table<'a>(
    references: impl IntoIterator<Item = ElectricalImpedance>,
    ports: usize,
    points: impl IntoIterator<Item = (Frequency, &'a [Complex64])>,
    format: DataFormat,
) -> Result<(), TouchstoneError> {
    let size = ports
        .checked_mul(ports)
        .ok_or(TouchstoneError::MalformedData)?;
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
        if matrix.len() != size
            || !finite(matrix)
            || (format != DataFormat::Ri && !matrix.iter().all(readable))
        {
            return Err(TouchstoneError::MalformedData);
        }
    }
    before.map(|_| ()).ok_or(TouchstoneError::Empty)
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
