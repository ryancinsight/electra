//! Borrowed access to transient outputs, independent of their storage.
use super::{
    Readings, TranSample,
    readings::{Iter, pair},
};
use crate::{ElectricCurrent, ElectricPotential, Time};
use std::{ops::Index, sync::Arc};

/// Named quantities borrowed for one instant. Copying this view does not clone any names.
#[derive(Clone, Copy, Debug)]
pub struct ReadingsView<'a, Q> {
    pub(super) names: &'a Arc<[Arc<str>]>,
    pub(super) values: &'a [Q],
}

impl<'a, Q: Copy> ReadingsView<'a, Q> {
    /// Number of selected channels.
    #[must_use]
    pub fn len(self) -> usize {
        self.values.len()
    }

    /// True if no channels of this dimension were selected.
    #[must_use]
    pub fn is_empty(self) -> bool {
        self.values.is_empty()
    }

    /// First matching name, ignoring ASCII case.
    #[must_use]
    pub fn get(self, name: &str) -> Option<Q> {
        let i = self
            .names
            .iter()
            .position(|n| n.eq_ignore_ascii_case(name))?;
        self.values.get(i).copied()
    }

    /// Names in output order.
    #[must_use]
    pub fn names(self) -> &'a [Arc<str>] {
        self.names
    }

    /// Contiguous values in output order.
    #[must_use]
    pub fn values(self) -> &'a [Q] {
        self.values
    }

    /// Pairs in output order.
    pub fn iter(self) -> Iter<'a, Q> {
        self.names.iter().zip(self.values).map(pair)
    }

    /// Copy this row's values, sharing its names.
    #[must_use]
    pub fn into_owned(self) -> Readings<Q> {
        Readings::new(self.names.clone(), self.values.into())
    }
}

impl<Q> Index<usize> for ReadingsView<'_, Q> {
    type Output = Q;
    fn index(&self, i: usize) -> &Q {
        &self.values[i]
    }
}

impl<'a, Q: Copy> IntoIterator for ReadingsView<'a, Q> {
    type Item = (&'a str, Q);
    type IntoIter = Iter<'a, Q>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<'a, Q: Copy> IntoIterator for &ReadingsView<'a, Q> {
    type Item = (&'a str, Q);
    type IntoIter = Iter<'a, Q>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

/// A reported instant borrowed from a transient.
#[derive(Clone, Copy, Debug)]
pub struct TranSampleView<'a> {
    /// Time since the beginning of the run.
    pub time: Time,
    /// Selected node potentials.
    pub volts: ReadingsView<'a, ElectricPotential>,
    /// Selected currents in branch order.
    pub amperes: ReadingsView<'a, ElectricCurrent>,
}

impl TranSampleView<'_> {
    /// Materialize just this sample for callers requiring ownership.
    #[must_use]
    pub fn into_owned(self) -> TranSample {
        TranSample {
            time: self.time,
            volts: self.volts.into_owned(),
            amperes: self.amperes.into_owned(),
        }
    }
}

impl TranSample {
    /// Borrow this instant without copying the values.
    #[must_use]
    pub fn view(&self) -> TranSampleView<'_> {
        TranSampleView {
            time: self.time,
            volts: self.volts.view(),
            amperes: self.amperes.view(),
        }
    }
}

/// Read-only sample traversal used by measurement, raw export and temporal logic.
pub trait SampleRows {
    /// Visit samples in report order, retaining each row's own names.
    fn rows(&self) -> impl ExactSizeIterator<Item = TranSampleView<'_>> + DoubleEndedIterator;
}

impl SampleRows for Vec<TranSample> {
    fn rows(&self) -> impl ExactSizeIterator<Item = TranSampleView<'_>> + DoubleEndedIterator {
        self.iter().map(TranSample::view)
    }
}
