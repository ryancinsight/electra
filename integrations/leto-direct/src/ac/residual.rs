//! A componentwise backward-error check on the original complex equations.
use electra_ac::{Complex64, ElectricCurrent, ElectricPotential, Frequency, PhasorSum};
use electra_circuit::{AcDeck, AcSystem};
use std::error::Error;

type Volts = [ElectricPotential<Complex64>];

/// Check the assembled equations. `rows` is scratch storage with one entry for each node.
pub(super) fn check(
    system: &AcSystem,
    v: &Volts,
    rows: &mut [(PhasorSum, f64)],
) -> Result<(), Box<dyn Error>> {
    for (row, current) in rows.iter_mut().zip(system.currents()) {
        let b = current.into_base();
        *row = (PhasorSum::default(), b.re.hypot(b.im));
        row.0.add(-b);
    }
    for (i, j, y) in system.coefficients() {
        let term = (y * v[j]).into_base();
        rows[i].0.add(term);
        rows[i].1 += term.re.hypot(term.im);
    }

    for &(sum, scale) in rows.iter() {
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

/// Cheap magnitude of a complex number, at most √2 times its absolute value.
pub(super) fn size(z: Complex64) -> f64 {
    z.re.abs() + z.im.abs()
}

/// Whether rounded voltages can take a node out of balance, from the sum of the products of its
/// admittances with the voltages and the sum of its branch currents.
pub(super) fn loses_digits(products: f64, flow: f64) -> bool {
    0.5 * f64::EPSILON * products > super::SETTLED * tolerance(flow)
}

/// Whether that holds for one of the nodes, with the currents of the assembled rows.
pub(super) fn in_doubt(
    system: &AcSystem,
    mut nodes: impl Iterator<Item = usize>,
    volts: &Volts,
) -> bool {
    nodes.any(|i| {
        let own = volts[i].into_base();
        let (mut products, mut flow) = (0., 0.);
        for (j, y) in system.row(i) {
            let (y, other) = (y.into_base(), volts[j].into_base());
            products += size(y) * size(other);
            flow += size(y * (own - other));
        }
        loses_digits(products, flow)
    })
}

fn tolerance(flow: f64) -> f64 {
    1e-12 + 1e-10 * flow
}

pub(super) struct ResidualScratch {
    /// Sum of the currents out of each free node, and of their magnitudes.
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
    for (i, (sum, scale)) in scratch.rows.iter().enumerate() {
        let outflow = sum.total();
        let imbalance = outflow.re.hypot(outflow.im);
        let tolerance = tolerance(*scale);
        let passes = scale.is_finite() && imbalance <= tolerance;
        if !passes && failed.is_none() {
            failed = Some((i, imbalance));
        }
        scratch.settled[i] = scale.is_finite() && imbalance <= super::SETTLED * tolerance;
        worst = worst.max(imbalance);
        error = error.max(imbalance / tolerance);
    }
    Ok(Balance {
        worst,
        error,
        failed,
        branches,
    })
}
