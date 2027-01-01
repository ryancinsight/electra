//! Values with the names that all samples of a run share.
use std::{ops::Index, sync::Arc};

/// Voltages or currents of one instant.
///
/// The names are there once for the whole run. Each instant takes the memory of its values alone.
///
/// ```
/// use electra_circuit::{ElectricPotential, Readings};
/// let volt = ElectricPotential::from_base;
/// let readings = Readings::from(vec![("0", volt(0.)), ("out", volt(5.))]);
/// assert_eq!(readings.get("OUT"), Some(volt(5.)));
/// assert_eq!(readings[1], volt(5.));
/// for (name, value) in &readings {
///     println!("{name}: {} V", value.into_base());
/// }
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Readings<Q> {
    names: Arc<[Arc<str>]>,
    values: Box<[Q]>,
}

impl<Q: Copy> Readings<Q> {
    pub(super) fn new(names: Arc<[Arc<str>]>, values: Box<[Q]>) -> Self {
        debug_assert_eq!(names.len(), values.len());
        Self { names, values }
    }

    /// Borrow the names and values for this instant.
    #[must_use]
    pub fn view(&self) -> super::ReadingsView<'_, Q> {
        super::ReadingsView {
            names: &self.names,
            values: &self.values,
        }
    }

    /// Number of values.
    #[must_use]
    pub fn len(&self) -> usize {
        self.values.len()
    }

    /// Whether there are no values.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    /// Value with this name in any case of its letters.
    #[must_use]
    pub fn get(&self, name: &str) -> Option<Q> {
        self.view().get(name)
    }

    /// Names in the order of the values.
    #[must_use]
    pub fn names(&self) -> &[Arc<str>] {
        &self.names
    }

    /// Values in their order.
    #[must_use]
    pub fn values(&self) -> &[Q] {
        &self.values
    }

    pub(crate) fn values_mut(&mut self) -> &mut [Q] {
        &mut self.values
    }

    /// Names with their values.
    pub fn iter(&self) -> Iter<'_, Q> {
        self.view().iter()
    }
}

/// Names and values of [`Readings`].
pub type Iter<'a, Q> = std::iter::Map<
    std::iter::Zip<std::slice::Iter<'a, Arc<str>>, std::slice::Iter<'a, Q>>,
    fn((&'a Arc<str>, &'a Q)) -> (&'a str, Q),
>;

pub(super) fn pair<'a, Q: Copy>((name, value): (&'a Arc<str>, &'a Q)) -> (&'a str, Q) {
    (name, *value)
}

impl<'a, Q: Copy> IntoIterator for &'a Readings<Q> {
    type Item = (&'a str, Q);
    type IntoIter = Iter<'a, Q>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<Q> Index<usize> for Readings<Q> {
    type Output = Q;

    fn index(&self, at: usize) -> &Q {
        &self.values[at]
    }
}

impl<N: Into<Arc<str>>, Q> From<Vec<(N, Q)>> for Readings<Q> {
    fn from(pairs: Vec<(N, Q)>) -> Self {
        pairs.into_iter().collect()
    }
}

impl<N: Into<Arc<str>>, Q> FromIterator<(N, Q)> for Readings<Q> {
    fn from_iter<I: IntoIterator<Item = (N, Q)>>(pairs: I) -> Self {
        let pairs = pairs.into_iter().map(|(name, value)| (name.into(), value));
        let (names, values): (Vec<Arc<str>>, Vec<Q>) = pairs.unzip();
        Self {
            names: names.into(),
            values: values.into(),
        }
    }
}

impl<Q> Default for Readings<Q> {
    fn default() -> Self {
        Self {
            names: Arc::default(),
            values: Box::default(),
        }
    }
}

/// Shared names with their values.
impl<Q> IntoIterator for Readings<Q> {
    type Item = (Arc<str>, Q);
    type IntoIter = Pairs<Q>;

    fn into_iter(self) -> Pairs<Q> {
        Pairs {
            names: self.names,
            values: self.values.into_vec().into_iter().enumerate(),
        }
    }
}

/// Names and values of a [`Readings`] that has been taken apart.
#[derive(Clone, Debug)]
pub struct Pairs<Q> {
    names: Arc<[Arc<str>]>,
    values: std::iter::Enumerate<std::vec::IntoIter<Q>>,
}

impl<Q> Iterator for Pairs<Q> {
    type Item = (Arc<str>, Q);

    fn next(&mut self) -> Option<Self::Item> {
        let (at, value) = self.values.next()?;
        Some((self.names[at].clone(), value))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.values.size_hint()
    }
}

impl<Q> ExactSizeIterator for Pairs<Q> {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn readings_give_back_what_they_were_made_of() {
        let pairs = vec![("a", 1.), ("B", 2.), ("a", 3.)];
        let readings = Readings::from(pairs.clone());
        assert_eq!(readings.iter().collect::<Vec<_>>(), pairs);
        assert_eq!((readings.len(), readings[1]), (3, 2.));
        assert_eq!((readings.get("A"), readings.get("b")), (Some(1.), Some(2.)));
        assert_eq!(readings.get("c"), None);
        let taken = readings.clone().into_iter();
        assert_eq!(taken.len(), 3);
        assert_eq!(taken.collect::<Readings<f64>>(), readings);
        assert!(Readings::<f64>::default().is_empty());
    }
}
