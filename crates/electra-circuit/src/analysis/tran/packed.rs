//! Run-wide, row-major storage. Separate buffers keep dimensions static and need no casts.
use super::{
    Probes, ReadingsView, SampleRows, Seconds, TranSample, TranSampleView, Transient, TransientRun,
};
use crate::{ElectricCurrent, ElectricPotential, MnaError, Time};
use std::sync::Arc;

/// A transient with one contiguous buffer per physical dimension.
pub type PackedTransient = TransientRun<PackedSamples>;

/// Samples in report order. Each time has one row in each of the two value buffers,
/// including zero-width rows when no signals of that dimension are requested.
#[derive(Debug)]
pub struct PackedSamples {
    times: Vec<Time>,
    volts: Channels<ElectricPotential>,
    amperes: Channels<ElectricCurrent>,
}

#[derive(Debug)]
struct Channels<Q> {
    names: Arc<[Arc<str>]>,
    values: Vec<Q>,
}

fn capacity() -> MnaError {
    MnaError::Backend("too many samples for the memory")
}

fn buffer<T>(rows: usize, width: usize) -> Result<Vec<T>, MnaError> {
    let mut data = Vec::new();
    let count = rows.checked_mul(width).ok_or_else(capacity)?;
    data.try_reserve_exact(count).map_err(|_| capacity())?;
    Ok(data)
}

impl<Q> Channels<Q> {
    fn new(names: &Arc<[Arc<str>]>, rows: usize) -> Result<Self, MnaError> {
        Ok(Self {
            values: buffer(rows, names.len())?,
            names: names.clone(),
        })
    }

    fn row(&self, i: usize) -> ReadingsView<'_, Q> {
        let width = self.names.len();
        let start = i * width;
        ReadingsView {
            names: &self.names,
            values: &self.values[start..start + width],
        }
    }

    fn append(&mut self, values: impl Iterator<Item = Q>) -> Result<(), MnaError> {
        let width = self.names.len();
        self.values.try_reserve(width).map_err(|_| capacity())?;
        let end = self.values.len() + width;
        self.values.extend(values.take(width));
        if self.values.len() != end {
            return Err(MnaError::Backend("incomplete transient output row"));
        }
        Ok(())
    }
}

impl PackedSamples {
    /// Number of reported times.
    #[must_use]
    pub fn len(&self) -> usize {
        self.times.len()
    }

    /// Whether the run reported no samples.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.times.is_empty()
    }

    /// All report times.
    #[must_use]
    pub fn times(&self) -> &[Time] {
        &self.times
    }

    /// Voltage columns and their flat, row-major values.
    #[must_use]
    pub fn voltages(&self) -> (&[Arc<str>], &[ElectricPotential]) {
        (&self.volts.names, &self.volts.values)
    }

    /// Branch columns and their flat, row-major values.
    #[must_use]
    pub fn currents(&self) -> (&[Arc<str>], &[ElectricCurrent]) {
        (&self.amperes.names, &self.amperes.values)
    }

    fn row(&self, i: usize) -> TranSampleView<'_> {
        TranSampleView {
            time: self.times[i],
            volts: self.volts.row(i),
            amperes: self.amperes.row(i),
        }
    }

    /// Borrow an instant by its zero-based output index.
    #[must_use]
    pub fn get(&self, i: usize) -> Option<TranSampleView<'_>> {
        (i < self.len()).then(|| self.row(i))
    }

    /// First reported instant.
    #[must_use]
    pub fn first(&self) -> Option<TranSampleView<'_>> {
        self.get(0)
    }

    /// Last reported instant.
    #[must_use]
    pub fn last(&self) -> Option<TranSampleView<'_>> {
        self.get(self.len().checked_sub(1)?)
    }

    /// Borrow instants without allocating or acquiring reference counts.
    pub fn iter(&self) -> impl DoubleEndedIterator<Item = TranSampleView<'_>> + ExactSizeIterator {
        (0..self.len()).map(|i| self.row(i))
    }
}

impl SampleRows for PackedSamples {
    fn rows(&self) -> impl ExactSizeIterator<Item = TranSampleView<'_>> + DoubleEndedIterator {
        self.iter()
    }
}

impl PackedTransient {
    /// Copy all rows into independently owned samples. Prefer a view for read-only consumers.
    #[must_use]
    pub fn into_owned(self) -> Transient {
        Transient {
            samples: self
                .samples
                .iter()
                .map(TranSampleView::into_owned)
                .collect(),
            step: self.step,
            residual_amperes: self.residual_amperes,
            residual_volts: self.residual_volts,
            stats: self.stats,
        }
    }
}

/// The only choice made by the integrators is where to write an output.
pub(crate) trait Record: Sized {
    fn prepare(probes: &Probes, spec: Seconds) -> Result<Self, MnaError> {
        // At most one extra output for a fractional last interval. Growth
        // remains fallible if rounding admits an additional boundary sample.
        let expected = ((spec.stop - spec.start) / spec.step).ceil() + 1.;
        if !expected.is_finite() || expected < 0. || expected >= usize::MAX as f64 {
            return Err(capacity());
        }
        Self::reserve(probes, expected as usize)
    }

    fn reserve(probes: &Probes, rows: usize) -> Result<Self, MnaError>;
    fn record(
        &mut self,
        probes: &Probes,
        t: f64,
        volts: impl Iterator<Item = f64>,
        amperes: impl Iterator<Item = f64>,
    ) -> Result<(), MnaError>;
}

impl Record for Vec<TranSample> {
    fn reserve(_: &Probes, rows: usize) -> Result<Self, MnaError> {
        buffer(rows, 1)
    }
    fn record(
        &mut self,
        probes: &Probes,
        t: f64,
        volts: impl Iterator<Item = f64>,
        amperes: impl Iterator<Item = f64>,
    ) -> Result<(), MnaError> {
        self.try_reserve(1).map_err(|_| capacity())?;
        self.push(probes.sample(t, volts, amperes));
        Ok(())
    }
}

impl Record for PackedSamples {
    fn reserve(probes: &Probes, rows: usize) -> Result<Self, MnaError> {
        Ok(Self {
            times: buffer(rows, 1)?,
            volts: Channels::new(&probes.nodes.1, rows)?,
            amperes: Channels::new(&probes.branches.1, rows)?,
        })
    }
    fn record(
        &mut self,
        probes: &Probes,
        t: f64,
        volts: impl Iterator<Item = f64>,
        amperes: impl Iterator<Item = f64>,
    ) -> Result<(), MnaError> {
        self.times.try_reserve(1).map_err(|_| capacity())?;
        // append bounds each iterator by the number of named channels,
        // excluding internal nodes even on the unfiltered path.
        if self.volts.names.len() == probes.nodes.0.len() {
            self.volts.append(volts.map(ElectricPotential::from_base))?;
        } else {
            self.volts.append(probes.selected_volts(volts))?;
        }
        if self.amperes.names.len() == probes.branches.0.len() {
            self.amperes
                .append(amperes.map(ElectricCurrent::from_base))?;
        } else {
            self.amperes.append(probes.selected_amperes(amperes))?;
        }
        self.times.push(Time::from_base(t));
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn refuses_both_count_and_byte_overflow() {
        assert!(buffer::<Time>(usize::MAX, 2).is_err());
        assert!(buffer::<ElectricCurrent>(usize::MAX, 1).is_err());
    }
}
