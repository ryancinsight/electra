//! Bounded complex AC operating points using the shared pivoted LU provider.
mod block;
mod components;
mod pivot;
mod reduction;
mod residual;
mod scaling;
mod tree;
use super::PivotedLu;
use electra_ac::{Complex64, ElectricCurrent, ElectricPotential, Frequency};
use electra_circuit::{AcDeck, AcSystem, direct::DirectFactor};
use std::error::Error;

/// Corrections for one frequency. Each one gains several digits, so two are usually enough.
const MOST_CORRECTIONS: usize = 4;

/// Part of the current tolerance that needs no further correction.
const SETTLED: f64 = 1e-3;

/// Original-node phasor voltages and worst unscaled nodal current imbalance.
pub struct AcPoint {
    /// Complex voltages in deck node order, including prescribed voltages.
    pub volts: Vec<ElectricPotential<Complex64>>,
    /// Largest absolute free-node KCL residual in amperes.
    pub residual: ElectricCurrent,
    /// What rounding `volts` left out. Empty if the rounded voltages balance the currents.
    low: Vec<ElectricPotential<Complex64>>,
}

impl AcPoint {
    /// Visit the branch currents of the deck that gave this point, in deck order, as
    /// [`AcDeck::branch_currents`] does.
    ///
    /// The drop across a very large admittance can lie below the rounding of the two voltages.
    /// This method keeps it. A difference of two entries of `volts` does not.
    pub fn branch_currents(
        &self,
        deck: &AcDeck,
        frequency: Frequency,
        visit: impl FnMut(usize, [usize; 2], ElectricCurrent<Complex64>),
    ) -> Result<(), Box<dyn Error>> {
        residual::currents(deck, frequency, &self.volts, &self.low, visit)
    }
}

/// Solve a parsed passive deck at one frequency. The dense factor is bounded
/// to 128 free voltages per component. Larger tree components use guarded leaf
/// elimination with pivoted fallback. An unanchored component is rejected even
/// with zero excitation. Each free equation is checked in original SI units.
/// While the currents of a node miss their balance by more than a thousandth of
/// the tolerance, the solver corrects the voltages with the missing currents and
/// holds each voltage as the sum of two numbers.
pub fn solve(deck: &AcDeck, frequency: Frequency) -> Result<AcPoint, Box<dyn Error>> {
    let system = deck.assemble(frequency)?;
    let mut volts: Vec<_> = deck
        .boundary()
        .iter()
        .map(|v| v.unwrap_or_default())
        .collect();
    let injected: Vec<_> = system.currents().map(|i| i.into_base()).collect();
    solve_components(deck, &system, &injected, &mut volts)?;
    residual::check(&system, &injected, &volts)?;
    let mut low = Vec::new();
    let mut balance = residual::physical(deck, frequency, &volts, &low)?;
    for _ in 0..MOST_CORRECTIONS {
        if balance.error <= SETTLED {
            break;
        }
        let mut correction = vec![ElectricPotential::default(); volts.len()];
        solve_components(deck, &system, &balance.missing, &mut correction)?;
        low.resize(volts.len(), ElectricPotential::default());
        let (mut better, mut rest) = (volts.clone(), low.clone());
        for ((high, low), step) in better.iter_mut().zip(&mut rest).zip(correction) {
            (*high, *low) = two_sum(*high, *low + step);
        }
        let next = residual::physical(deck, frequency, &better, &rest)?;
        if next.error >= balance.error {
            break;
        }
        (volts, low, balance) = (better, rest, next);
    }
    if let Some((node, imbalance)) = balance.failed {
        return Err(format!(
            "physical AC KCL failed at {} ({imbalance} A)",
            deck.nodes()[node]
        )
        .into());
    }
    Ok(AcPoint {
        volts,
        residual: ElectricCurrent::from_base(balance.worst),
        low,
    })
}

/// The rounded sum and its rounding error, for both quadratures.
fn two_sum(
    a: ElectricPotential<Complex64>,
    b: ElectricPotential<Complex64>,
) -> (ElectricPotential<Complex64>, ElectricPotential<Complex64>) {
    let part = |a: f64, b: f64| {
        let sum = a + b;
        let kept = sum - a;
        (sum, (a - (sum - kept)) + (b - kept))
    };
    let (a, b) = (a.into_base(), b.into_base());
    let ((re, re_low), (im, im_low)) = (part(a.re, b.re), part(a.im, b.im));
    (
        ElectricPotential::from_base(Complex64::new(re, im)),
        ElectricPotential::from_base(Complex64::new(re_low, im_low)),
    )
}

/// Solve every free voltage for the given nodal currents. Prescribed entries stay as they are.
fn solve_components(
    deck: &AcDeck,
    system: &AcSystem,
    currents: &[Complex64],
    volts: &mut [ElectricPotential<Complex64>],
) -> Result<(), Box<dyn Error>> {
    let dense_limit = PivotedLu::MAX_ORDER / 2;
    components::visit(deck, system, dense_limit, |free, slots| {
        if free.len() > dense_limit {
            if !tree::try_solve(system, currents, free, slots, volts)? {
                reduction::solve(system, currents, free, slots, volts, dense_limit)?;
            }
            return Ok(());
        }

        let block::Block { matrix, rhs } = block::Block::new(system, currents, free, slots)?;
        let order = 2 * free.len();
        let factor = PivotedLu::from_values(order, matrix)?;
        let mut x = vec![0.; order];
        factor.solve(&rhs, &mut x)?;
        for (pair, &node) in x.chunks_exact(2).zip(free) {
            if !pair[0].is_finite() || !pair[1].is_finite() {
                return Err("nonfinite AC voltage".into());
            }
            volts[node] = ElectricPotential::from_base(Complex64::new(pair[0], pair[1]));
        }
        Ok(())
    })
}
