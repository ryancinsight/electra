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

/// Largest component with a dense factor. Each voltage has two real unknowns.
const DENSE_LIMIT: usize = PivotedLu::MAX_ORDER / 2;

/// A smaller dense block takes so little time that its factor is not worth its memory.
const LEAST_KEPT: usize = 32;

/// Real numbers in the kept factors, 128 MiB. A component beyond that is factored again.
const MOST_KEPT: usize = 1 << 24;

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

    /// Size in real numbers.
    fn size(&self) -> usize {
        match self {
            Self::Dense(b) => b.order().pow(2),
            Self::Tree(t) => t.size(),
            Self::Reduction(r) => r.size(),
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
    nodes: usize,
}

impl Prepared {
    /// Assemble and factor the admittance system of `deck` at `frequency`.
    pub fn new(deck: &AcDeck, frequency: Frequency) -> Result<Self, Box<dyn Error>> {
        let system = deck.assemble(frequency)?;
        let mut factors = Vec::new();
        components::visit(deck, &system, DENSE_LIMIT, |free, slots| {
            if free.len() > DENSE_LIMIT {
                if let Some(tree) = TreeFactor::try_prepare(&system, free, slots)? {
                    factors.push(ComponentFactor::Tree(tree));
                } else {
                    factors.push(ComponentFactor::Reduction(ReductionFactor::prepare(
                        &system,
                        free,
                        slots,
                        DENSE_LIMIT,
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
        Ok(Self {
            factors,
            scratch,
            nodes: deck.nodes().len(),
        })
    }

    /// Solve for free-node voltages given `currents`, reusing cached factors and scratch buffers.
    /// Both slices have one entry for each node of the deck. Prescribed entries in `volts` are
    /// left untouched.
    pub fn solve_currents(
        &mut self,
        currents: &[ElectricCurrent<Complex64>],
        volts: &mut [ElectricPotential<Complex64>],
    ) -> Result<(), Box<dyn Error>> {
        if [currents.len(), volts.len()] != [self.nodes; 2] {
            return Err("AC solve needs one current and one voltage for each node".into());
        }
        self.solve_selected(|i| currents[i].into_base(), volts, None)
    }

    fn solve_selected(
        &mut self,
        currents: impl Fn(usize) -> Complex64 + Copy,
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

    /// Factor and solve each component, and keep the factors that a correction is likely to
    /// need. A deck that balances at once then has only one factor in memory at a time.
    fn prepare_and_solve(
        deck: &AcDeck,
        system: &AcSystem,
        currents: impl Fn(usize) -> Complex64 + Copy,
        volts: &mut [ElectricPotential<Complex64>],
    ) -> Result<Self, Box<dyn Error>> {
        let mut prepared = Self {
            factors: Vec::new(),
            scratch: SolverScratch::new(&[]),
            nodes: deck.nodes().len(),
        };
        let unknown = deck.boundary().iter().filter(|v| v.is_none()).count();
        components::visit(deck, system, DENSE_LIMIT, |free, slots| {
            let factor = prepared.solve_component(system, currents, free, slots, volts)?;
            let keep = match &factor {
                ComponentFactor::Tree(tree) => tree.in_doubt(volts),
                ComponentFactor::Dense(_) if free.len() < LEAST_KEPT => false,
                ComponentFactor::Dense(_) => {
                    residual::in_doubt(system, free.iter().copied(), volts)
                }
                // The rows that a single component replaces took more memory than its factor.
                ComponentFactor::Reduction(reduced) => {
                    free.len() == unknown || reduced.in_doubt(system, volts)
                }
            };
            if keep {
                prepared.keep(factor);
            }
            Ok(())
        })?;
        Ok(prepared)
    }

    fn keep(&mut self, factor: ComponentFactor) {
        let kept: usize = self.factors.iter().map(ComponentFactor::size).sum();
        if kept < MOST_KEPT {
            self.factors.push(factor);
        }
    }

    /// Solve each component with an unsettled node. A component that was not kept is factored
    /// again, and kept if there is room.
    fn correct(
        &mut self,
        deck: &AcDeck,
        system: &AcSystem,
        currents: impl Fn(usize) -> Complex64 + Copy,
        volts: &mut [ElectricPotential<Complex64>],
        settled: &[bool],
    ) -> Result<(), Box<dyn Error>> {
        self.solve_selected(currents, volts, Some(settled))?;
        let mut open: Vec<_> = settled.iter().map(|settled| !settled).collect();
        for &node in self.factors.iter().flat_map(ComponentFactor::free) {
            open[node] = false;
        }
        if !open.contains(&true) {
            return Ok(());
        }
        components::visit(deck, system, DENSE_LIMIT, |free, slots| {
            if free.iter().any(|&node| open[node]) {
                let factor = self.solve_component(system, currents, free, slots, volts)?;
                self.keep(factor);
            }
            Ok(())
        })
    }

    fn solve_component(
        &mut self,
        system: &AcSystem,
        currents: impl Fn(usize) -> Complex64 + Copy,
        free: &[usize],
        slots: &[usize],
        volts: &mut [ElectricPotential<Complex64>],
    ) -> Result<ComponentFactor, Box<dyn Error>> {
        let scratch = &mut self.scratch;
        if free.len() <= DENSE_LIMIT {
            let block = DenseBlock::prepare(system, free.to_vec(), slots)?;
            scratch.ensure(0, block.order(), 0);
            let (rhs, x) = (&mut scratch.dense_rhs, &mut scratch.dense_x);
            block.solve_into(currents, volts, rhs, x)?;
            return Ok(ComponentFactor::Dense(block));
        }
        if let Some(tree) = TreeFactor::try_prepare(system, free, slots)? {
            scratch.ensure(tree.len(), 0, 0);
            if tree.solve_into(currents, volts, &mut scratch.phasor_rhs)? {
                return Ok(ComponentFactor::Tree(tree));
            }
        }
        let reduced = ReductionFactor::prepare(system, free, slots, DENSE_LIMIT)?;
        scratch.ensure(
            reduced.free_len(),
            reduced.max_dense_order(),
            reduced.max_band_order(),
        );
        reduced.solve_into(
            currents,
            volts,
            &mut scratch.phasor_rhs,
            &mut scratch.dense_rhs,
            &mut scratch.dense_x,
            &mut scratch.band_rhs,
        )?;
        Ok(ComponentFactor::Reduction(reduced))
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
    let injected = |i| {
        let current = system.currents().nth(i);
        current.expect("valid node").into_base()
    };
    let mut prepared = Prepared::prepare_and_solve(deck, &system, injected, &mut volts)?;
    let mut low = Vec::new();
    let mut res_scratch = ResidualScratch::new(n);
    let mut balance = residual::physical_into(deck, frequency, &volts, &low, &mut res_scratch)?;
    if balance.error > SETTLED {
        let mut missing = vec![Complex64::default(); n];
        let mut correction = vec![ElectricPotential::default(); n];
        low.resize(n, ElectricPotential::default());
        let mut better = vec![ElectricPotential::default(); n];
        let mut rest = vec![ElectricPotential::default(); n];
        res_scratch.small.reserve(balance.branches);
        for _ in 0..MOST_CORRECTIONS {
            if balance.error <= SETTLED {
                break;
            }
            for (missing, (outflow, _)) in missing.iter_mut().zip(&res_scratch.rows) {
                *missing = -outflow.total();
            }
            let currents = |i: usize| missing[i];
            let settled = &res_scratch.settled;
            correction.fill(ElectricPotential::default());
            // A correction outside the number range is no better than none.
            if prepared
                .correct(deck, &system, currents, &mut correction, settled)
                .is_err()
            {
                break;
            }
            better.copy_from_slice(&volts);
            rest.copy_from_slice(&low);
            for ((high, low_part), &step) in better.iter_mut().zip(&mut rest).zip(&correction) {
                (*high, *low_part) = two_sum(*high, *low_part + step);
            }
            let Ok(next) =
                residual::physical_into(deck, frequency, &better, &rest, &mut res_scratch)
            else {
                break;
            };
            if next.error >= balance.error {
                break;
            }
            std::mem::swap(&mut volts, &mut better);
            std::mem::swap(&mut low, &mut rest);
            balance = next;
        }
    }
    residual::check(&system, &volts, &mut res_scratch.rows)?;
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::fmt::Write;

    /// Two ladders on one supply through `link`, closed to rings or not.
    fn deck(nodes: usize, ring: bool, link: &str) -> AcDeck {
        let mut text = String::from("V in 0 AC 1\n");
        for p in ["a", "b"] {
            writeln!(text, "R{p}in in {p}0 {link}").unwrap();
            for i in 1..nodes {
                let r = 1 + i % 3;
                writeln!(text, "R{p}{i} {p}{} {p}{i} {r}\nG{p}{i} {p}{i} 0 1u", i - 1).unwrap();
            }
            if ring {
                writeln!(text, "R{p}x {p}{} {p}0 2", nodes - 1).unwrap();
            }
        }
        electra_circuit::parse_ac(&text.replace('G', "C")).unwrap()
    }

    #[test]
    fn only_likely_corrections_keep_a_factor_and_a_new_one_gives_the_same_digits() {
        let frequency = Frequency::from_base(1e4);
        for (nodes, ring) in [(20, false), (100, false), (300, false), (300, true)] {
            let start = |deck: &AcDeck| -> Vec<_> {
                let volts = deck.boundary().iter();
                volts.map(|v| v.unwrap_or_default()).collect()
            };
            let run = |deck: &AcDeck| {
                let (system, mut volts) = (deck.assemble(frequency).unwrap(), start(deck));
                let currents = |i| system.currents().nth(i).unwrap().into_base();
                Prepared::prepare_and_solve(deck, &system, currents, &mut volts).unwrap()
            };
            assert!(run(&deck(nodes, ring, "1")).factors.is_empty(), "{nodes}");

            let stiff = deck(nodes, ring, "1u");
            let (mut kept, system) = (run(&stiff), stiff.assemble(frequency).unwrap());
            assert_eq!(kept.factors.len(), if nodes < 32 { 0 } else { 2 });
            let currents: Vec<_> = system.currents().collect();
            let settled = vec![false; currents.len()];
            let mut solved = [(); 2].map(|()| start(&stiff));
            for volts in &mut solved {
                let at = |i: usize| currents[i].into_base();
                let result = kept.correct(&stiff, &system, at, volts, &settled);
                result.unwrap();
                assert_eq!(kept.factors.len(), 2, "{nodes}");
                kept.factors.clear();
            }
            assert_eq!(solved[0], solved[1], "{nodes}");
            assert!(kept.solve_currents(&currents[1..], &mut solved[0]).is_err());
        }
    }
}
