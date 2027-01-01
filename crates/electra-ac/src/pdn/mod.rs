//! Driving-point impedance of a parallel capacitor bank.
mod branch;
mod parallel;

pub use crate::PortImpedance;
use crate::{Complex64, ElectricalImpedance, Frequency};
pub use branch::{CapacitorBranch, DissipativeCapacitor, SeriesCapacitor};

/// Invalid physical input or unrepresentable arithmetic in a bank evaluation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BankError {
    /// Capacitance must be finite and strictly positive.
    Capacitance,
    /// Equivalent series resistance must be finite and nonnegative.
    Resistance,
    /// Equivalent series inductance must be finite and nonnegative.
    Inductance,
    /// Frequency must be finite and nonnegative.
    Frequency,
    /// A branch reactance, admittance or result exceeds the scalar range.
    DynamicRange,
}

impl std::fmt::Display for BankError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Capacitance => "capacitance must be finite and positive",
            Self::Resistance => "ESR must be finite and nonnegative",
            Self::Inductance => "ESL must be finite and nonnegative",
            Self::Frequency => "frequency must be finite and nonnegative",
            Self::DynamicRange => "bank impedance calculation exceeded the numeric range",
        })
    }
}
impl std::error::Error for BankError {}

/// Parallel connection of borrowed, prevalidated series branches of one type.
#[derive(Clone, Copy, Debug)]
pub struct CapacitorBank<'a, B = SeriesCapacitor>(&'a [B]);

impl<'a> CapacitorBank<'a> {
    /// Borrow the branches in their input order. An empty bank is an open port.
    pub fn new(branches: &'a [SeriesCapacitor]) -> Self {
        Self(branches)
    }
}

impl<'a, B: CapacitorBranch> CapacitorBank<'a, B> {
    /// Borrow branches of any one type, such as [`DissipativeCapacitor`].
    pub fn of(branches: &'a [B]) -> Self {
        Self(branches)
    }

    /// Evaluate one frequency in O(branches) time and constant auxiliary storage.
    pub fn at(self, frequency: Frequency) -> Result<PortImpedance, BankError> {
        parallel_impedance(self.0.iter().map(|&branch| Ok(branch)), frequency)
    }
}

fn check(frequency: Frequency) -> Result<(), BankError> {
    if !frequency.as_base().is_finite() || frequency.into_base() < 0.0 {
        return Err(BankError::Frequency);
    }
    Ok(())
}

/// Impedance of parallel prevalidated branches supplied by any iterator, in constant auxiliary
/// storage.
pub fn parallel_impedance_of<B: CapacitorBranch>(
    branches: impl IntoIterator<Item = B>,
    frequency: Frequency,
) -> Result<PortImpedance, BankError> {
    parallel_impedance(branches.into_iter().map(Ok), frequency)
}

/// Impedance of parallel series branches in constant auxiliary storage.
pub(crate) fn parallel_impedance(
    branches: impl Iterator<Item = Result<impl CapacitorBranch, BankError>>,
    frequency: Frequency,
) -> Result<PortImpedance, BankError> {
    check(frequency)?;
    if frequency.into_base() == 0.0 {
        return Ok(PortImpedance::Open);
    }
    let mut parallel = parallel::Parallel::default();
    let mut unresolved = false;
    let mut only = None;
    for (count, branch) in branches.enumerate() {
        let z = branch?
            .impedance(frequency)
            .map(ElectricalImpedance::into_base);
        only = (count == 0).then_some(z);
        match z {
            Ok(z) if z.re == 0.0 && z.im == 0.0 => {
                return Ok(PortImpedance::Finite(ElectricalImpedance::default()));
            }
            Ok(z) => unresolved |= parallel.add(z).is_err(),
            Err(_) => unresolved = true,
        }
    }
    // One branch needs no inversion, so its full range is kept.
    if let Some(z) = only {
        return z.and_then(|z| {
            if z.re.is_finite() && z.im.is_finite() {
                Ok(PortImpedance::Finite(ElectricalImpedance::from_base(z)))
            } else {
                Err(BankError::DynamicRange)
            }
        });
    }
    if unresolved {
        return Err(BankError::DynamicRange);
    }
    parallel.impedance()
}

/// Admittance of one series branch, zero at DC.
pub(crate) fn series_admittance(
    branch: SeriesCapacitor,
    frequency: Frequency,
) -> Result<Complex64, BankError> {
    check(frequency)?;
    if frequency.into_base() == 0.0 {
        return Ok(Complex64::new(0., 0.));
    }
    parallel::reciprocal(branch.impedance(frequency)?.into_base())
}
