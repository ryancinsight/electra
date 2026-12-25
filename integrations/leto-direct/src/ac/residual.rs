//! A componentwise backward-error check on the original complex equations.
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
    small: &mut Vec<ElectricCurrent<Complex64>>,
    mut visit: impl FnMut(usize, [usize; 2], ElectricCurrent<Complex64>),
) -> Result<(), Box<dyn Error>> {
    if low.is_empty() {
        return Ok(deck.branch_currents(frequency, high, visit)?);
    }
    small.clear();
    deck.branch_currents(frequency, low, |_, _, amps| small.push(amps))?;
    let mut index = 0;
    deck.branch_currents(frequency, high, |line, ends, amps| {
        let rest = small[index];
        index += 1;
        visit(line, ends, amps + rest);
    })?;
    Ok(())
}

pub(super) struct ResidualScratch {
    pub(super) rows: Vec<(PhasorSum, f64)>,
    pub(super) settled: Vec<bool>,
    pub(super) small: Vec<ElectricCurrent<Complex64>>,
}

impl ResidualScratch {
    pub(super) fn new(node_count: usize) -> Self {
        Self {
            rows: vec![(PhasorSum::default(), 0.); node_count],
            settled: vec![false; node_count],
            small: Vec::new(),
        }
    }
}

/// Summary of the current balance of the original branches at the free nodes.
pub(super) struct Balance {
    /// Largest imbalance in amperes.
    pub(super) worst: f64,
    /// Largest imbalance relative to the tolerance of its node.
    pub(super) error: f64,
    /// First node beyond the tolerance, with its imbalance.
    pub(super) failed: Option<(usize, f64)>,
    /// Number of branches visited.
    pub(super) branches: usize,
}

pub(super) fn physical_into(
    deck: &AcDeck,
    frequency: Frequency,
    high: &Volts,
    low: &Volts,
    scratch: &mut ResidualScratch,
    missing_out: &mut [Complex64],
) -> Result<Balance, Box<dyn Error>> {
    if scratch.rows.len() != high.len() {
        scratch.rows.resize(high.len(), (PhasorSum::default(), 0.));
        scratch.settled.resize(high.len(), false);
    }
    scratch.rows.fill((PhasorSum::default(), 0.));
    scratch.settled.fill(false);
    let mut branches = 0;
    currents(
        deck,
        frequency,
        high,
        low,
        &mut scratch.small,
        |_, [from, to], amps| {
            branches += 1;
            let z = amps.into_base();
            let magnitude = z.re.hypot(z.im);
            for (i, signed) in [(from, z), (to, -z)] {
                if deck.boundary()[i].is_none() {
                    scratch.rows[i].0.add(signed);
                    scratch.rows[i].1 += magnitude;
                }
            }
        },
    )?;
    let (mut worst, mut error, mut failed) = (0_f64, 0_f64, None);
    for (i, ((sum, scale), dst)) in scratch.rows.iter().zip(missing_out.iter_mut()).enumerate() {
        let outflow = sum.total();
        let imbalance = outflow.re.hypot(outflow.im);
        let tolerance = 1e-12 + 1e-10 * *scale;
        let passes = scale.is_finite() && imbalance <= tolerance;
        if !passes && failed.is_none() {
            failed = Some((i, imbalance));
        }
        scratch.settled[i] = scale.is_finite() && imbalance <= super::SETTLED * tolerance;
        worst = worst.max(imbalance);
        error = error.max(imbalance / tolerance);
        *dst = -outflow;
    }
    Ok(Balance {
        worst,
        error,
        failed,
        branches,
    })
}
