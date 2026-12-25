//! Bounded complex AC operating points using the shared pivoted LU provider.
mod block;
mod components;
mod pivot;
mod reduction;
mod residual;
mod scaling;
mod tree;
use super::PivotedLu;
use components::Components;
use electra_ac::{Complex64, ElectricCurrent, ElectricPotential, Frequency};
use electra_circuit::{AcDeck, AcSystem, direct::DirectFactor};
use std::error::Error;

/// Corrections for one frequency. Each one gains several digits, so two are usually enough.
const MOST_CORRECTIONS: usize = 4;

/// Largest component with a dense factor. Each voltage has two real unknowns.
const DENSE_LIMIT: usize = PivotedLu::MAX_ORDER / 2;

/// Numbers in dense and band factors that stay in memory for a correction, 32 MiB. A component
/// beyond that is factored again.
const MOST_KEPT: usize = 1 << 22;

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
    let components = Components::new(deck, &system, DENSE_LIMIT)?;
    let mut kept = 0;
    let mut factors = Vec::new();
    for free in components.iter() {
        let slots = &components.slots;
        factors.push(factor(
            &system, &injected, free, slots, &mut volts, &mut kept,
        )?);
    }
    let mut low = Vec::new();
    let mut balance = residual::physical(deck, frequency, &volts, &low)?;
    for _ in 0..MOST_CORRECTIONS {
        if balance.error <= SETTLED {
            break;
        }
        let (mut better, mut rest) = (volts.clone(), low.clone());
        rest.resize(volts.len(), ElectricPotential::default());
        // A correction outside the number range is no better than none.
        let Ok(next) = correct(
            &system,
            &components,
            &factors,
            &balance,
            &mut better,
            &mut rest,
        )
        .and_then(|()| residual::physical(deck, frequency, &better, &rest)) else {
            break;
        };
        if next.error >= balance.error {
            break;
        }
        (volts, low, balance) = (better, rest, next);
    }
    residual::check(&system, &injected, &volts)?;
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

/// Matrix of one component after elimination, for any number of currents.
enum Factor {
    Dense(block::Factor),
    Tree(tree::Factor),
    Reduced(reduction::Factor),
}

/// Factor one component and solve its voltages. `kept` counts the numbers of the dense and band
/// factors in memory. Returns `None` once they reach their bound.
fn factor(
    system: &AcSystem,
    currents: &[Complex64],
    free: &[usize],
    slots: &[usize],
    volts: &mut [ElectricPotential<Complex64>],
    kept: &mut usize,
) -> Result<Option<Factor>, Box<dyn Error>> {
    if free.len() <= DENSE_LIMIT {
        let factor = block::Factor::new(system, free, slots)?;
        factor.solve(currents, free, volts)?;
        return Ok((*kept < MOST_KEPT).then(|| {
            *kept += (2 * free.len()).pow(2);
            Factor::Dense(factor)
        }));
    }
    if let Some(factor) = tree::Factor::new(system, free, slots)?
        && factor.solve(currents, free, volts).is_ok()
    {
        return Ok(Some(Factor::Tree(factor)));
    }
    let factor = reduction::solve(system, currents, free, slots, volts, DENSE_LIMIT, kept)?;
    Ok(factor.map(Factor::Reduced))
}

/// Add the voltages that the missing currents cause to `high` and `low`.
fn correct(
    system: &AcSystem,
    components: &Components,
    factors: &[Option<Factor>],
    balance: &residual::Balance,
    high: &mut [ElectricPotential<Complex64>],
    low: &mut [ElectricPotential<Complex64>],
) -> Result<(), Box<dyn Error>> {
    let mut step = vec![ElectricPotential::default(); high.len()];
    let missing = &balance.missing;
    // Keep no factor that is made again.
    let mut full = MOST_KEPT;
    for (free, known) in components.iter().zip(factors) {
        if free.iter().all(|&node| balance.settled[node]) {
            continue;
        }
        match known {
            Some(Factor::Dense(factor)) => factor.solve(missing, free, &mut step)?,
            Some(Factor::Tree(factor)) => factor.solve(missing, free, &mut step)?,
            Some(Factor::Reduced(factor)) => factor.solve(missing, free, &mut step)?,
            None => {
                let slots = &components.slots;
                factor(system, missing, free, slots, &mut step, &mut full)?;
            }
        }
        for &node in free {
            (high[node], low[node]) = two_sum(high[node], low[node] + step[node]);
        }
    }
    Ok(())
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::fmt::Write;

    /// A component beyond the memory bound is factored again, with the same digits.
    #[test]
    fn a_kept_factor_corrects_like_a_new_one() {
        let ladder = |nodes: usize| {
            (1..nodes).fold(String::new(), |mut deck, i| {
                writeln!(deck, "R{i} n{} n{i} {}\nC{i} n{i} 0 1u", i - 1, 1 + i % 3).unwrap();
                deck
            })
        };
        let mut mesh = String::new();
        for (x, y) in (0..30).flat_map(|x| (0..6).map(move |y| (x, y))) {
            let r = [1e-3, 0.1, 2.][(x + 2 * y) % 3];
            writeln!(mesh, "Ra{x}_{y} n{x}_{y} n{}_{y} {r}", x + 1).unwrap();
            writeln!(
                mesh,
                "Lb{x}_{y} n{x}_{y} n{x}_{} 1u\nC{x}_{y} n{x}_{y} 0 1n",
                y + 1
            )
            .unwrap();
        }
        for (kind, deck, drive) in [
            ("dense", ladder(100), "n0"),
            ("tree", ladder(300), "n0"),
            ("ring", format!("{}Rc n299 n0 2\n", ladder(300)), "n0"),
            ("mesh", mesh, "n0_0"),
        ] {
            let deck = format!("Vin in 0 AC 1\nRin in {drive} 1m\n{deck}");
            let deck = electra_circuit::parse_ac(&deck).unwrap();
            let frequency = Frequency::from_base(1e4);
            let system = deck.assemble(frequency).unwrap();
            let components = Components::new(&deck, &system, DENSE_LIMIT).unwrap();
            let currents: Vec<_> = system.currents().map(|i| i.into_base()).collect();
            let start: Vec<_> = deck
                .boundary()
                .iter()
                .map(|v| v.unwrap_or_default())
                .collect();
            let run = |mut kept: usize| {
                let mut volts = start.clone();
                let slots = &components.slots;
                let factors: Vec<_> = components
                    .iter()
                    .map(|free| {
                        factor(&system, &currents, free, slots, &mut volts, &mut kept).unwrap()
                    })
                    .collect();
                let mut low = vec![ElectricPotential::default(); volts.len()];
                let mut balance = residual::physical(&deck, frequency, &volts, &low).unwrap();
                balance.settled.fill(false);
                correct(
                    &system,
                    &components,
                    &factors,
                    &balance,
                    &mut volts,
                    &mut low,
                )
                .unwrap();
                (factors[0].is_some(), volts, low)
            };
            let (reused, again) = (run(0), run(MOST_KEPT));
            assert!(reused.0, "{kind}");
            assert_eq!(again.0, kind == "tree", "{kind}");
            assert_eq!((reused.1, reused.2), (again.1, again.2), "{kind}");
        }
    }
}
