//! Bounded complex AC operating points using the shared pivoted LU provider.
mod block;
mod components;
mod pivot;
mod reduction;
mod residual;
mod scaling;
mod tree;

use super::PivotedLu;
use block::DenseBlock;
use electra_ac::{Complex64, ElectricCurrent, ElectricPotential, Frequency, PhasorSum};
use electra_circuit::{AcDeck, AcSystem, direct::DirectFactor};
use reduction::ReductionFactor;
use residual::ResidualScratch;
use std::error::Error;
use tree::TreeFactor;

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
        let mut small = Vec::new();
        residual::currents(deck, frequency, &self.volts, &self.low, &mut small, visit)
    }
}

enum ComponentFactor {
    Dense(DenseBlock),
    Tree(TreeFactor),
    Reduction(ReductionFactor),
}

impl ComponentFactor {
    fn free(&self) -> &[usize] {
        match self {
            Self::Dense(b) => b.free(),
            Self::Tree(t) => t.free(),
            Self::Reduction(r) => r.free(),
        }
    }
}

struct SolverScratch {
    phasor_rhs: Vec<PhasorSum>,
    dense_rhs: Vec<f64>,
    dense_x: Vec<f64>,
    band_rhs: Vec<Complex64>,
}

impl SolverScratch {
    fn new(factors: &[ComponentFactor]) -> Self {
        let mut max_phasor = 0;
        let mut max_dense = 0;
        let mut max_band = 0;
        for factor in factors {
            match factor {
                ComponentFactor::Dense(b) => max_dense = max_dense.max(b.order()),
                ComponentFactor::Tree(t) => max_phasor = max_phasor.max(t.len()),
                ComponentFactor::Reduction(r) => {
                    max_phasor = max_phasor.max(r.free_len());
                    max_dense = max_dense.max(r.max_dense_order());
                    max_band = max_band.max(r.max_band_order());
                }
            }
        }
        Self {
            phasor_rhs: vec![PhasorSum::default(); max_phasor],
            dense_rhs: vec![0.; max_dense],
            dense_x: vec![0.; max_dense],
            band_rhs: vec![Complex64::default(); max_band],
        }
    }

    fn ensure(&mut self, phasor: usize, dense: usize, band: usize) {
        if self.phasor_rhs.len() < phasor {
            self.phasor_rhs.resize(phasor, PhasorSum::default());
        }
        if self.dense_rhs.len() < dense {
            self.dense_rhs.resize(dense, 0.);
        }
        if self.dense_x.len() < dense {
            self.dense_x.resize(dense, 0.);
        }
        if self.band_rhs.len() < band {
            self.band_rhs.resize(band, Complex64::default());
        }
    }
}

/// Cached component decomposition and matrix factors for one deck at one frequency.
///
/// Allows solving additional right-hand sides (such as iterative refinement corrections)
/// with zero matrix re-factorizations and zero per-solve heap allocations.
pub struct Prepared {
    factors: Vec<ComponentFactor>,
    scratch: SolverScratch,
}

impl Prepared {
    /// Assemble and factor the admittance system of `deck` at `frequency`.
    pub fn new(deck: &AcDeck, frequency: Frequency) -> Result<Self, Box<dyn Error>> {
        let system = deck.assemble(frequency)?;
        let dense_limit = PivotedLu::MAX_ORDER / 2;
        let mut factors = Vec::new();
        components::visit(deck, &system, dense_limit, |free, slots| {
            if free.len() > dense_limit {
                if let Some(tree) = TreeFactor::try_prepare(&system, free, slots)? {
                    factors.push(ComponentFactor::Tree(tree));
                } else {
                    factors.push(ComponentFactor::Reduction(ReductionFactor::prepare(
                        &system,
                        free,
                        slots,
                        dense_limit,
                    )?));
                }
                return Ok(());
            }
            factors.push(ComponentFactor::Dense(DenseBlock::prepare(
                &system,
                free.to_vec(),
                slots,
            )?));
            Ok(())
        })?;
        let scratch = SolverScratch::new(&factors);
        Ok(Self { factors, scratch })
    }

    /// Solve for free-node voltages given `currents`, reusing cached factors and scratch buffers.
    /// Prescribed entries in `volts` are left untouched.
    pub fn solve_currents(
        &mut self,
        currents: &[Complex64],
        volts: &mut [ElectricPotential<Complex64>],
    ) -> Result<(), Box<dyn Error>> {
        self.solve_selected(currents, volts, None)
    }

    fn solve_selected(
        &mut self,
        currents: &[Complex64],
        volts: &mut [ElectricPotential<Complex64>],
        settled: Option<&[bool]>,
    ) -> Result<(), Box<dyn Error>> {
        for factor in &self.factors {
            if let Some(settled) = settled
                && factor.free().iter().all(|&node| settled[node])
            {
                continue;
            }
            match factor {
                ComponentFactor::Dense(b) => b.solve_into(
                    currents,
                    volts,
                    &mut self.scratch.dense_rhs,
                    &mut self.scratch.dense_x,
                )?,
                ComponentFactor::Tree(t) => {
                    if !t.solve_into(currents, volts, &mut self.scratch.phasor_rhs)? {
                        return Err("AC tree back-substitution exceeded numeric range".into());
                    }
                }
                ComponentFactor::Reduction(r) => r.solve_into(
                    currents,
                    volts,
                    &mut self.scratch.phasor_rhs,
                    &mut self.scratch.dense_rhs,
                    &mut self.scratch.dense_x,
                    &mut self.scratch.band_rhs,
                )?,
            }
        }
        Ok(())
    }

    fn prepare_and_solve(
        deck: &AcDeck,
        system: &AcSystem,
        currents: &[Complex64],
        volts: &mut [ElectricPotential<Complex64>],
    ) -> Result<Self, Box<dyn Error>> {
        let dense_limit = PivotedLu::MAX_ORDER / 2;
        let mut factors = Vec::new();
        let mut scratch = SolverScratch {
            phasor_rhs: Vec::new(),
            dense_rhs: Vec::new(),
            dense_x: Vec::new(),
            band_rhs: Vec::new(),
        };
        components::visit(deck, system, dense_limit, |free, slots| {
            if free.len() > dense_limit {
                if let Some(tree) = TreeFactor::try_prepare(system, free, slots)? {
                    scratch.ensure(tree.len(), 0, 0);
                    if tree.solve_into(currents, volts, &mut scratch.phasor_rhs)? {
                        factors.push(ComponentFactor::Tree(tree));
                        return Ok(());
                    }
                }
                let red = ReductionFactor::prepare(system, free, slots, dense_limit)?;
                scratch.ensure(red.free_len(), red.max_dense_order(), red.max_band_order());
                red.solve_into(
                    currents,
                    volts,
                    &mut scratch.phasor_rhs,
                    &mut scratch.dense_rhs,
                    &mut scratch.dense_x,
                    &mut scratch.band_rhs,
                )?;
                factors.push(ComponentFactor::Reduction(red));
                return Ok(());
            }
            let block = DenseBlock::prepare(system, free.to_vec(), slots)?;
            scratch.ensure(0, block.order(), 0);
            block.solve_into(
                currents,
                volts,
                &mut scratch.dense_rhs,
                &mut scratch.dense_x,
            )?;
            factors.push(ComponentFactor::Dense(block));
            Ok(())
        })?;
        Ok(Self { factors, scratch })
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
    let n = deck.nodes().len();
    let mut volts: Vec<_> = deck
        .boundary()
        .iter()
        .map(|v| v.unwrap_or_default())
        .collect();
    let injected: Vec<_> = system.currents().map(|i| i.into_base()).collect();
    let mut prepared = Prepared::prepare_and_solve(deck, &system, &injected, &mut volts)?;
    let mut low = Vec::new();
    let mut res_scratch = ResidualScratch::new(n);
    let mut missing = vec![Complex64::default(); n];
    let mut balance = residual::physical_into(
        deck,
        frequency,
        &volts,
        &low,
        &mut res_scratch,
        &mut missing,
    )?;
    if balance.error > SETTLED {
        let mut correction = vec![ElectricPotential::default(); n];
        low.resize(n, ElectricPotential::default());
        let mut better = vec![ElectricPotential::default(); n];
        let mut rest = vec![ElectricPotential::default(); n];
        let mut next_missing = vec![Complex64::default(); n];
        res_scratch.small.reserve(balance.branches);
        for _ in 0..MOST_CORRECTIONS {
            if balance.error <= SETTLED {
                break;
            }
            correction.fill(ElectricPotential::default());
            if prepared
                .solve_selected(&missing, &mut correction, Some(&res_scratch.settled))
                .is_err()
            {
                break;
            }
            better.copy_from_slice(&volts);
            rest.copy_from_slice(&low);
            for ((high, low_part), &step) in better.iter_mut().zip(&mut rest).zip(&correction) {
                (*high, *low_part) = two_sum(*high, *low_part + step);
            }
            let Ok(next) = residual::physical_into(
                deck,
                frequency,
                &better,
                &rest,
                &mut res_scratch,
                &mut next_missing,
            ) else {
                break;
            };
            if next.error >= balance.error {
                break;
            }
            std::mem::swap(&mut volts, &mut better);
            std::mem::swap(&mut low, &mut rest);
            std::mem::swap(&mut missing, &mut next_missing);
            balance = next;
        }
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
