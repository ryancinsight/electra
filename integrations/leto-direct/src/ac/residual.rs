//! A componentwise backward-error check on the original complex equations.
use super::SETTLED;
use electra_ac::{Complex64, ElectricCurrent, ElectricPotential, Frequency, PhasorSum};
use electra_circuit::{AcDeck, AcSystem};
use std::error::Error;

type Volts = [ElectricPotential<Complex64>];

pub(super) fn check(
    system: &AcSystem,
    currents: &[Complex64],
    v: &Volts,
) -> Result<(), Box<dyn Error>> {
    let mut sums = vec![PhasorSum::default(); v.len()];
    let mut scales = vec![0.; v.len()];
    for (i, &b) in currents.iter().enumerate() {
        sums[i].add(-b);
        scales[i] = b.re.hypot(b.im);
    }
    for (i, j, y) in system.coefficients() {
        let term = (y * v[j]).into_base();
        sums[i].add(term);
        scales[i] += term.re.hypot(term.im);
    }

    for (sum, scale) in sums.into_iter().zip(scales) {
        let r = sum.total();
        let err = r.re.hypot(r.im);
        if !err.is_finite() || !scale.is_finite() || err > 1e-10 * scale {
            return Err("AC solution failed unscaled KCL check".into());
        }
    }
    Ok(())
}

/// Branch currents of voltages held as two numbers. The branches are linear, so the drops of
/// both parts give their share of the current, each free of cancellation with the other.
pub(super) fn currents(
    deck: &AcDeck,
    frequency: Frequency,
    high: &Volts,
    low: &Volts,
    mut visit: impl FnMut(usize, [usize; 2], ElectricCurrent<Complex64>),
) -> Result<(), Box<dyn Error>> {
    if low.is_empty() {
        return Ok(deck.branch_currents(frequency, high, visit)?);
    }
    let mut small = Vec::new();
    deck.branch_currents(frequency, low, |_, _, amps| small.push(amps))?;
    let mut small = small.into_iter();
    deck.branch_currents(frequency, high, |line, ends, amps| {
        let rest = small.next().expect("both visits see every branch");
        visit(line, ends, amps + rest);
    })?;
    Ok(())
}

/// Current balance of the original branches at the free nodes.
pub(super) struct Balance {
    /// Injection that each free node still lacks. Zero at prescribed nodes.
    pub(super) missing: Vec<Complex64>,
    /// Whether each node needs no correction.
    pub(super) settled: Vec<bool>,
    /// Largest imbalance in amperes.
    pub(super) worst: f64,
    /// Largest imbalance relative to the tolerance of its node.
    pub(super) error: f64,
    /// First node beyond the tolerance, with its imbalance.
    pub(super) failed: Option<(usize, f64)>,
}

pub(super) fn physical(
    deck: &AcDeck,
    frequency: Frequency,
    high: &Volts,
    low: &Volts,
) -> Result<Balance, Box<dyn Error>> {
    let mut rows = vec![(PhasorSum::default(), 0.); high.len()];
    currents(deck, frequency, high, low, |_, [from, to], amps| {
        let z = amps.into_base();
        let magnitude = z.re.hypot(z.im);
        for (i, signed) in [(from, z), (to, -z)] {
            if deck.boundary()[i].is_none() {
                rows[i].0.add(signed);
                rows[i].1 += magnitude;
            }
        }
    })?;
    let (mut worst, mut error, mut failed) = (0_f64, 0_f64, None);
    let mut settled = Vec::with_capacity(rows.len());
    let missing = rows
        .into_iter()
        .enumerate()
        .map(|(i, (sum, scale))| {
            let outflow = sum.total();
            let imbalance = outflow.re.hypot(outflow.im);
            let tolerance = 1e-12 + 1e-10 * scale;
            let passes = scale.is_finite() && imbalance <= tolerance;
            if !passes && failed.is_none() {
                failed = Some((i, imbalance));
            }
            settled.push(imbalance <= SETTLED * tolerance);
            worst = worst.max(imbalance);
            error = error.max(imbalance / tolerance);
            -outflow
        })
        .collect();
    Ok(Balance {
        missing,
        settled,
        worst,
        error,
        failed,
    })
}
