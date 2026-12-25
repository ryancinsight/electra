//! Prescribed phasors for ground-referenced sources.
use super::ParseError;
use crate::netlist::{device::Source, value::Unit};
use electra_ac::{Complex64, ElectricPotential};
use std::str::SplitWhitespace;

pub(super) fn prescribe(
    a: usize,
    b: usize,
    fields: SplitWhitespace<'_>,
    line: usize,
    boundary: &mut [Option<ElectricPotential<Complex64>>],
) -> Result<(), ParseError> {
    let error = |s| ParseError::new(line, s);
    let source = Source::read("V", fields, Unit::Volt).map_err(|e| ParseError::new(line, e))?;
    if source.waveform.is_some() {
        return Err(error("AC deck sources do not take transient waveforms"));
    }
    let Some((amplitude, phase)) = source.phasor else {
        return Err(error("expected AC magnitude [phase_degrees]"));
    };
    // The constant part has no effect at a nonzero frequency, but it must be a number.
    if let Some(level) = source.level {
        Unit::Volt
            .number(level)
            .map_err(|e| ParseError::new(line, e))?;
    }
    let (target, sign) = match (a, b) {
        (0, n) if n != 0 => (n, -1.),
        (n, 0) if n != 0 => (n, 1.),
        _ => return Err(error("voltage source requires exactly one ground endpoint")),
    };
    if boundary[target].is_some() {
        return Err(error("duplicate prescribed node voltage"));
    }
    let (sin, cos) = match phase % 360. {
        0. => (0., 1.),
        90. | -270. => (1., 0.),
        -90. | 270. => (-1., 0.),
        180. | -180. => (0., -1.),
        degrees => degrees.to_radians().sin_cos(),
    };
    boundary[target] = Some(ElectricPotential::from_base(Complex64::new(
        sign * amplitude * cos,
        sign * amplitude * sin,
    )));
    Ok(())
}
