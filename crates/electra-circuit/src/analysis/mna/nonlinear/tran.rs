//! Transient analysis with devices.
//!
//! The charges of capacitors and devices and the fluxes of inductors follow TR-BDF2, a step
//! of the trapezoidal rule to 0.586 of the way and one of the second backward formula to its
//! end. The pair is of second order and damps stiff parts completely, where the trapezoidal
//! rule alone rings after a diode turns off. Each stage is a DC problem in which every charge
//! is a conductance with a current source, so Newton's method, the limits of the devices and
//! the checks are those of the operating point.
use super::ac::two_sum;
use super::circuit::{Open, strip_tline_dc_placeholders};
use super::control::{Control, Pilot, Place, SLACK};
use super::device::Model;
use super::nport::NPortCompanion;
use super::solve::{Iterate, Motion, Session, Slopes};
use super::tline::{LineCompanion, PlacedLine};
use super::{MnaError, NewtonOptions, NonlinearCircuit, NonlinearError, TransientAccuracy};
use crate::analysis::excitation::CurrentSum;
use crate::analysis::mna::system::two_product;
use crate::analysis::tran::{
    Intervals, Probes, Record, Seconds, TranError, TranSample, TranSpec, TranStats, Transient,
    TransientRun,
};
use crate::constraints::Groups;
use crate::device::Controlled;
use crate::names::{Folded, Names};
use crate::netlist::waveform::{Defaults, Waveform};
use crate::semiconductor::{Channel, DiodeModel};
use crate::{
    Capacitance, Circuit, Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential,
    Element, Inductance, Part, Resistor, Time, TranSignal,
};
use std::collections::HashMap;
use std::f64::consts::SQRT_2;

pub(super) mod pss;
pub use pss::{ShootingResult, ShootingSpec};

/// End of the trapezoidal stage over the step. With this one both stages have one matrix.
pub(super) const MIDDLE: f64 = 2. - SQRT_2;
/// Rate of both stages times the length of the step.
const RATE: f64 = 2. + SQRT_2;
/// Weight of the middle charge in the backward stage.
const AHEAD: f64 = 0.5 + 0.5 * SQRT_2;
/// Weights of the three flows in the error of a charge, times the rate: `2 k (2 + √2)` times
/// the second divided difference, with the error constant k of the method.
const ERROR: [f64; 3] = {
    let k = (MIDDLE * (4. - 3. * MIDDLE) - 2.) / (12. * (2. - MIDDLE));
    let all = 2. * k * RATE;
    [
        all / MIDDLE,
        -all / (MIDDLE * (1. - MIDDLE)),
        all / (1. - MIDDLE),
    ]
};
/// Rounding of a charge over the numbers that it comes from.
const ROUNDING: f64 = 4. * f64::EPSILON;
/// Weights of the flows in the error of an Euler step, which is half their change.
const EULER: [f64; 3] = [0.5, 0., -0.5];
/// Least and largest length of a first try of a step that finds the flows after a corner of a source, over
/// the next interval. Between them it is the relative accuracy.
const RESTART: [f64; 2] = [1e-7, 1e-4];
/// Error of a line through the last two Euler steps, back at the corner, over that of one step:
/// its own three and the three of the way there.
const BACK: f64 = 6.;
/// First step after a corner over the longest one that Euler's method could take there.
const FIRST: f64 = 10.;
/// Least step over the longest one. Times closer than that are the same.
const LEAST: f64 = 1e-9;
/// Conductance from which on a resistor without a tie to the reference gets a current of its own.
const SMALL: f64 = 1e2;
/// Conductance that ties a node to another one well enough.
const TIE: f64 = 1e-6;
/// The same over the largest conductance, beside which a smaller one is mostly rounding.
const WEAK: f64 = 1e-14;

impl Default for TransientAccuracy {
    /// 1e-4, 1 µV and 1 nA.
    fn default() -> Self {
        Self {
            relative: Dimensionless::from_base(1e-4),
            voltage_absolute: ElectricPotential::from_base(1e-6),
            current_absolute: ElectricCurrent::from_base(1e-9),
        }
    }
}

impl TransientAccuracy {
    /// 1e-7, 1 nV and 1 pA, for circuits without devices.
    pub const LINEAR: Self = Self {
        relative: Dimensionless::from_base(1e-7),
        voltage_absolute: ElectricPotential::from_base(1e-9),
        current_absolute: ElectricCurrent::from_base(1e-12),
    };

    /// 1e-10, 1 pV and 1 fA, the least that a run accepts. What Newton's method leaves over is
    /// not far below it.
    pub const FINEST: Self = Self {
        relative: Dimensionless::from_base(1e-10),
        voltage_absolute: ElectricPotential::from_base(1e-12),
        current_absolute: ElectricCurrent::from_base(1e-15),
    };

    fn sizes(self) -> [f64; 3] {
        [
            self.relative.into_base(),
            self.voltage_absolute.into_base(),
            self.current_absolute.into_base(),
        ]
    }

    pub(in crate::analysis) fn validate(self) -> Result<[f64; 3], TranError> {
        let sizes = self.sizes();
        let mut pairs = sizes.iter().zip(Self::FINEST.sizes());
        let valid = pairs.all(|(size, least)| size.is_finite() && *size >= least);
        valid.then_some(sizes).ok_or(TranError::Accuracy)
    }
}

/// Size of a linear part that stores charge or flux.
#[derive(Clone, Copy)]
enum Size {
    Capacitor(Capacitance),
    Inductor(Inductance),
}

/// Linear part that stores charge or flux, as a conductance beside a current source.
struct Store {
    part: usize,
    nodes: [usize; 2],
    size: Size,
    branch: usize,
    source: usize,
    /// Coupled inductors, this one among them. Empty without couplings.
    links: Vec<Link>,
}

/// Share of one inductor in the flux and the current of a coupled one.
#[derive(Clone, Copy)]
struct Link {
    /// Place among the stores.
    store: usize,
    /// Inductance in henry between the two.
    henries: f64,
    /// Dimensionless entry `(K^{-1})_{i,j}` of the inverted coupling matrix.
    factor: f64,
    /// Square roots `[sqrt(L_i), sqrt(L_j)]` of this and the coupled winding.
    roots: [f64; 2],
    /// Current for each unit of flux, in 1/H.
    share: f64,
    /// Law that adds the current from the voltage of the other inductor.
    law: Option<usize>,
}

impl Link {
    /// Companion conductance `(K^{-1})_{i,j} / (rate * sqrt(L_i) * sqrt(L_j))`, taking the
    /// direct floating-point fast path whenever every intermediate is normal and falling back to
    /// exact base-2 exponent scaling on extreme/asymmetric scales to avoid spurious overflow or
    /// silent underflow to zero.
    #[inline]
    fn conductance(&self, rate: f64) -> f64 {
        if self.factor == 0.0 && rate.is_finite() && rate != 0.0 {
            return 0.0;
        }
        let [ri, rj] = self.roots;
        let denom = rate * ri;
        if denom.is_normal() {
            let q = self.factor / denom;
            if q.is_normal() {
                let scaled = q / rj;
                if scaled.is_normal() {
                    return scaled;
                }
            }
        }
        crate::coupling::scale_product_over(&[self.factor], &[rate, ri, rj])
    }

    /// Flux-to-current share `(K^{-1})_{i,j} * flux_j / (sqrt(L_i) * sqrt(L_j))`, taking the
    /// direct fast path when all intermediates are normal and falling back to exact base-2
    /// exponent scaling across extreme inductance scales.
    #[inline]
    fn through_share(&self, flux: f64) -> f64 {
        let whole = self.share * flux;
        if self.share.is_normal() && whole.is_normal() {
            return whole;
        }
        if flux == 0.0 || self.factor == 0.0 {
            return 0.0;
        }
        let [ri, rj] = self.roots;
        let first = flux / rj;
        if first.is_normal() {
            let mid = first * self.factor;
            if mid.is_normal() {
                let scaled = mid / ri;
                if scaled.is_normal() {
                    return scaled;
                }
            }
        }
        crate::coupling::scale_product_over(&[flux, self.factor], &[ri, rj])
    }
}

impl Store {
    /// Conductance at a rate.
    fn conductance(&self, rate: f64) -> ElectricConductance {
        ElectricConductance::from_base(match self.size {
            Size::Capacitor(c) => rate * c.into_base(),
            Size::Inductor(l) => match self.links.iter().find(|link| link.law.is_none()) {
                Some(own) => own.conductance(rate),
                None => (rate * l.into_base()).recip(),
            },
        })
    }
    /// Current that the past adds to the one through the conductance, and what its rounding
    /// leaves out. The past of each store is a large number and a small one.
    #[inline]
    fn current(&self, k: usize, rate: f64, past: impl Fn(usize) -> [f64; 2]) -> [f64; 2] {
        let (mut sum, mut rest) = (0., 0.);
        let mut share = |k: usize, by: f64| {
            let [large, small] = past(k);
            let (product, missing) = two_product(by, large);
            let (next, error) = two_sum(sum, product);
            sum = next;
            rest += error + (missing + by * small);
        };
        match self.size {
            Size::Capacitor(_) => {
                let [large, small] = past(k);
                return [-rate * (large + small), 0.];
            }
            Size::Inductor(l) if self.links.is_empty() => share(k, l.into_base().recip()),
            Size::Inductor(_) => {
                for link in &self.links {
                    share(link.store, link.share);
                }
            }
        }
        let (current, rest) = two_sum(sum, rest);
        if rest.is_finite() {
            return [current, rest];
        }
        // A share or a product can be out of the range of numbers where the current is not.
        let whole = |k: usize| {
            let [large, small] = past(k);
            rate * (large + small)
        };
        let current = match self.size {
            Size::Inductor(l) if self.links.is_empty() => whole(k) / (rate * l.into_base()),
            _ => {
                let links = self.links.iter();
                links
                    .map(|link| whole(link.store) * link.conductance(rate))
                    .sum()
            }
        };
        [current, 0.]
    }
    /// Sum over the coupled inductors by the inverse of the inductances.
    fn linked(&self, flux: impl Fn(usize) -> f64) -> f64 {
        if let [a, b] = self.links.as_slice() {
            return a.through_share(flux(a.store)) + b.through_share(flux(b.store));
        }
        let shares = self
            .links
            .iter()
            .map(|link| link.through_share(flux(link.store)));
        shares.sum()
    }
    fn is_inductor(&self) -> bool {
        matches!(self.size, Size::Inductor(_))
    }
    /// Current of inductor `k` with inductance `l` for the flux of each store.
    fn through(&self, k: usize, l: Inductance, flux: impl Fn(usize) -> f64) -> f64 {
        if self.links.is_empty() {
            flux(k) / l.into_base()
        } else {
            self.linked(flux)
        }
    }
    /// Flux of inductor `k` with inductance `l` for the current of each store.
    fn flux(&self, k: usize, l: Inductance, amperes: impl Fn(usize) -> f64) -> f64 {
        if self.links.is_empty() {
            return l.into_base() * amperes(k);
        }
        let shares = self
            .links
            .iter()
            .map(|link| link.henries * amperes(link.store));
        shares.sum()
    }
}

/// Give small resistances beside inductors a current of their own as an unknown.
///
/// The conductance of an inductor in a short step is lost in a sum with that of a small
/// resistance. Where nothing else ties their nodes to the reference, that sum leaves no solution.
/// An equation of its own for the resistance, `v = R i`, needs no such sum.
///
/// Nodes of devices keep the sums: the conductance of a charge can exceed every other one there,
/// and such an equation does not help against that.
pub(super) fn give_currents(open: &mut Open<'_>) {
    let inductor = |part: &Part| matches!(part.element, Element::Inductor { .. });
    let small = |circuit: &Circuit, part: &Part| match part.element {
        Element::Resistor { branch } => {
            let value = circuit.branches[branch].conductance;
            (value.into_base() >= SMALL).then_some(branch)
        }
        _ => None,
    };
    // Most circuits need none of the memory below.
    let mut parts = open.circuit.parts.iter();
    if !parts.any(|part| small(&open.circuit, part).is_some())
        || !open.circuit.parts.iter().any(inductor)
    {
        return;
    }
    let devices = open.paths().into_iter().chain(open.stores());
    let devices: Vec<usize> = devices.flatten().collect();
    let circuit = &mut open.circuit;
    let branches = circuit.branches.iter();
    let largest = branches.map(|branch| branch.conductance.into_base());
    let tie = TIE.max(WEAK * largest.fold(0., f64::max));
    let mut groups = Groups::new(circuit, |element| match *element {
        Element::Resistor { branch } => circuit.branches[branch].conductance.into_base() >= tie,
        Element::Controlled(law) => circuit.controlled[law].voltage_output(),
        Element::Voltage { .. } | Element::Capacitor { .. } => true,
        Element::Inductor { .. } | Element::Current { .. } => false,
    });
    for node in devices {
        groups.join(0, node);
    }
    // Places of the currents that sources sense, and those of the new ones between them.
    let (mut moved, mut own, mut next) = (Vec::new(), Vec::new(), 0);
    for (at, part) in circuit.parts.iter().enumerate() {
        if let Some(branch) = small(circuit, part) {
            if groups.of(part.positive) != groups.of(0) {
                own.push((at, branch, next));
                next += 1;
            }
        } else if circuit.voltage_output(part) {
            moved.push(next);
            next += 1;
        }
    }
    if own.is_empty() {
        return;
    }
    for law in &mut circuit.controlled {
        if let Controlled::CurrentGain(sense, _) | Controlled::Transresistance(sense, _) = law {
            *sense = moved[*sense];
        }
    }
    for (at, branch, current) in own {
        let conductance = &mut circuit.branches[branch].conductance;
        let law = Controlled::Transresistance(current, conductance.reciprocal());
        *conductance = ElectricConductance::default();
        circuit.parts[at].element = Element::Controlled(circuit.controlled.len());
        circuit.controlled.push(law);
    }
    circuit.constraints = crate::constraints::Constraints::General;
}

/// Whether the voltage-defined part `part` with the current `at` is a resistance from
/// [`give_currents`], which senses itself.
pub(super) fn has_own_current(circuit: &Circuit, part: usize, at: usize) -> bool {
    let Element::Controlled(law) = circuit.parts[part].element else {
        return false;
    };
    matches!(circuit.controlled[law], Controlled::Transresistance(sense, _) if sense == at)
}

/// Replace every capacitor and inductor by its conductance and source.
fn store(circuit: &mut Circuit, rate: f64) -> Result<Vec<Store>, NonlinearError> {
    let groups = circuit.coupled().map_err(|part| {
        NonlinearError::Source(format!(
            "{}: perfectly coupled inductors need some leakage here; lower the coupling factor",
            circuit.part_names.get(part)
        ))
    })?;
    circuit.couplings.clear();
    // An inductor is no longer a voltage-defined branch, which moves the ones after it.
    let mut moved: Vec<Option<usize>> = Vec::new();
    let mut kept = 0;
    let mut count = 0usize;
    for part in &circuit.parts {
        if matches!(
            part.element,
            Element::Capacitor { .. } | Element::Inductor { .. }
        ) {
            count += 1;
        }
        if !circuit.controlled.is_empty() && circuit.voltage_output(part) {
            if matches!(part.element, Element::Inductor { .. }) {
                moved.push(None);
            } else {
                moved.push(Some(kept));
                kept += 1;
            }
        }
    }
    for law in &mut circuit.controlled {
        if let Controlled::CurrentGain(sense, _) | Controlled::Transresistance(sense, _) = law {
            *sense = moved.get(*sense).copied().flatten().ok_or_else(|| {
                NonlinearError::Source(
                    "current-controlled source cannot sense an inductor branch in transient".into(),
                )
            })?;
        }
    }
    // Each linear store adds one conductance and one history source.
    // Coupled groups also stamp one controlled source per off-diagonal.
    let overflow = || MnaError::Backend("too many history sources");
    let laws = groups
        .iter()
        .try_fold(0usize, |total, group| {
            let n = group.parts.len();
            total.checked_add(n.checked_mul(n.saturating_sub(1))?)
        })
        .ok_or_else(overflow)?;
    let extra = count.checked_add(laws).ok_or_else(overflow)?;
    circuit
        .branches
        .try_reserve_exact(count)
        .map_err(|_| overflow())?;
    circuit
        .controlled
        .try_reserve_exact(laws)
        .map_err(|_| overflow())?;
    circuit
        .parts
        .try_reserve_exact(extra)
        .map_err(|_| overflow())?;
    circuit
        .part_names
        .try_reserve_exact(extra)
        .map_err(|_| overflow())?;
    let mut stores = Vec::with_capacity(count);
    for at in 0..circuit.parts.len() {
        let part = &mut circuit.parts[at];
        let size = match part.element {
            Element::Capacitor { farads } => Size::Capacitor(farads),
            Element::Inductor { henries } => Size::Inductor(henries),
            _ => continue,
        };
        let branch = circuit.branches.len();
        part.element = Element::Resistor { branch };
        let nodes = [part.positive, part.negative];
        let source = Part {
            element: Element::Current {
                amperes: ElectricCurrent::default(),
            },
            ..*part
        };
        let store = Store {
            part: at,
            nodes,
            size,
            branch,
            source: circuit.parts.len(),
            links: Vec::new(),
        };
        circuit.branches.push(Resistor {
            from: nodes[0],
            to: nodes[1],
            conductance: store.conductance(rate),
        });
        circuit.parts.push(source);
        circuit.part_names.push("", "");
        stores.push(store);
    }
    for group in groups {
        let places: Vec<usize> = group
            .parts
            .iter()
            .map(|part| stores.partition_point(|store| store.part < *part))
            .collect();
        for (row, &own) in places.iter().enumerate() {
            stores[own].links.reserve_exact(places.len());
            let [positive, negative] = stores[own].nodes;
            for (column, &other) in places.iter().enumerate() {
                let mut link = Link {
                    share: 0.,
                    store: other,
                    henries: group.henries[row][column],
                    factor: group.inverse_factors[row][column],
                    roots: [group.roots[row], group.roots[column]],
                    law: None,
                };
                link.share = link.through_share(1.);
                let g = link.conductance(rate);
                if !g.is_finite() {
                    return Err(MnaError::Backend(
                        "coupled inductor companion conductance is not finite",
                    )
                    .into());
                }
                let law = (own != other).then(|| {
                    circuit.controlled.push(Controlled::Transconductance(
                        stores[other].nodes,
                        ElectricConductance::from_base(g),
                    ));
                    circuit.parts.push(Part {
                        positive,
                        negative,
                        element: Element::Controlled(circuit.controlled.len() - 1),
                        waveform: None,
                    });
                    circuit.part_names.push("", "");
                    circuit.controlled.len() - 1
                });
                stores[own].links.push(Link { law, ..link });
            }
            let own = &stores[own];
            let g_own = own.conductance(rate);
            if !g_own.into_base().is_finite() {
                return Err(MnaError::Backend(
                    "coupled inductor companion conductance is not finite",
                )
                .into());
            }
            circuit.branches[own.branch].conductance = g_own;
        }
        circuit.constraints = crate::constraints::Constraints::General;
    }
    Ok(stores)
}

/// Attach transient companion conductances and history current sources for every placed
/// transmission line in `tlines` onto `circuit` (after DC placeholders have been stripped).
fn attach_tlines(
    circuit: &mut Circuit,
    tlines: &[PlacedLine],
    dc_volts: &[f64],
    dc_amperes: &[f64],
    rate: f64,
    t_step: f64,
    t_stop: f64,
) -> Result<Vec<LineCompanion>, NonlinearError> {
    let mut companions = Vec::with_capacity(tlines.len());
    for placed in tlines {
        let [p1, m1, p2, m2] = placed.nodes;
        let g_init =
            ElectricConductance::from_base(1.0 / placed.spec.reference_impedance().into_base());
        let b1 = circuit.branches.len();
        circuit.branches.push(Resistor {
            from: p1,
            to: m1,
            conductance: g_init,
        });
        circuit.part_names.push("", "");
        circuit.parts.push(Part {
            positive: p1,
            negative: m1,
            element: Element::Resistor { branch: b1 },
            waveform: None,
        });
        let s1 = circuit.parts.len();
        circuit.part_names.push("", "");
        circuit.parts.push(Part {
            positive: p1,
            negative: m1,
            element: Element::Current {
                amperes: ElectricCurrent::default(),
            },
            waveform: None,
        });

        let b2 = circuit.branches.len();
        circuit.branches.push(Resistor {
            from: p2,
            to: m2,
            conductance: g_init,
        });
        circuit.part_names.push("", "");
        circuit.parts.push(Part {
            positive: p2,
            negative: m2,
            element: Element::Resistor { branch: b2 },
            waveform: None,
        });
        let s2 = circuit.parts.len();
        circuit.part_names.push("", "");
        circuit.parts.push(Part {
            positive: p2,
            negative: m2,
            element: Element::Current {
                amperes: ElectricCurrent::default(),
            },
            waveform: None,
        });

        let comp = LineCompanion::new(
            placed,
            [b1, b2],
            [s1, s2],
            dc_volts,
            dc_amperes,
            t_step,
            t_stop,
        )?;
        let g0 = ElectricConductance::from_base(comp.conductance(rate));
        circuit.branches[b1].conductance = g0;
        circuit.branches[b2].conductance = g0;
        companions.push(comp);
    }
    Ok(companions)
}

/// Independent source that changes with time.
struct Wave<'w> {
    part: usize,
    shape: &'w Waveform,
    /// Largest size so far.
    peak: f64,
}

impl Wave<'_> {
    fn of(circuit: &Circuit) -> Vec<Wave<'_>> {
        let parts = circuit.parts.iter().enumerate();
        let driven = parts.filter_map(|(part, p)| Some((part, &circuit.waveforms[p.waveform?])));
        let waves = driven.map(|(part, shape)| Wave {
            part,
            shape,
            peak: 0.,
        });
        waves.collect()
    }

    fn apply(&mut self, circuit: &mut Circuit, t: f64, defaults: Defaults) {
        let mut value = self.shape.at(t, defaults);
        self.peak = self.peak.max(value.abs());
        if value.abs() <= 4. * f64::EPSILON * self.peak {
            // Rounding of the zero of a sine.
            value = 0.;
        }
        match &mut circuit.parts[self.part].element {
            Element::Voltage { volts } => *volts = ElectricPotential::from_base(value),
            Element::Current { amperes } => *amperes = ElectricCurrent::from_base(value),
            _ => (),
        }
    }
}

/// Relation of the charge at the end of a stage to those before.
#[derive(Clone, Copy)]
enum Formula {
    Euler,
    Trapezoid,
    Backward,
}

/// Charges, or their derivatives over time, at the start, the middle and the end of a step.
/// The linear stores come first and the charges of the devices after them.
type Track = [Vec<f64>; 3];

struct Integrator<'n, 'm, 'w> {
    session: Session<'n, 'm, DiodeModel, Channel>,
    /// The last accepted solution, and the one before a [`restart`](Self::restart).
    kept: [Iterate; 2],
    stores: Vec<Store>,
    lines: Vec<LineCompanion>,
    nports: Vec<NPortCompanion>,
    waves: Vec<Wave<'w>>,
    /// Controller of some sources.
    pilot: Option<Pilot<'w>>,
    /// Length of the next step, if it is to end where a comparator changes.
    cut: Option<f64>,
    /// Longest first step after a corner, for the same reason.
    brief: f64,
    defaults: Defaults,
    /// What the currents of voltage sources may be off at least, each in its unit. Infinite for
    /// the currents that [`give_currents`] adds.
    small: Vec<f64>,
    /// Nodes at both ends of each charge.
    ends: Vec<[usize; 2]>,
    charge: Track,
    /// What the rounding of each flux leaves out. Empty without inductors.
    lost: Vec<[f64; 3]>,
    flow: Track,
    /// Rounding of each charge, the largest one so far. That of a flux does not matter,
    /// because the flow of an inductor is its voltage.
    grain: Vec<f64>,
    /// Rounding of the flows at the three places of a step over that of their charges, in 1/s.
    rough: [f64; 3],
    /// Part of the change of each charge in a stage that the past gives. The rest times the
    /// rate is the flow.
    known: Vec<f64>,
    /// Unknowns at the start and in the middle, and the time between middle and end of the
    /// last step, unless a corner of a source came after it.
    volts: [Vec<f64>; 2],
    tail: Option<f64>,
    /// Unknowns and part currents after the second step of the last restart, and whether lines
    /// through its steps lead back to the start. They do not where shorter ones had no solution.
    second: [Vec<f64>; 2],
    resolved: bool,
    /// Whether the start is a jump, whose first output is the one after it.
    fresh: bool,
    /// Largest size so far of each unknown and of the current of each inductor.
    peaks: [Vec<f64>; 2],
    /// Rate of the matrix.
    rate: f64,
    accuracy: [f64; 3],
    /// Next, longest and least step.
    size: f64,
    longest: f64,
    least: f64,
    worst: (ElectricCurrent, ElectricPotential),
    /// Step and Newton-iteration statistics accumulated across this run.
    pub(super) stats: TranStats,
    /// Accepted steps, if they are to be taken again.
    log: Option<Vec<pss::Act>>,
    /// Derivatives of the charges by those at the start, if they are wanted.
    tangent: Option<pss::Tangent>,
}

impl<'n, 'm, 'w> Integrator<'n, 'm, 'w> {
    /// Start from the potentials `volts` and inductor currents `amperes` of an operating point.
    #[allow(clippy::too_many_arguments)]
    fn new(
        net: &'n Open<'m>,
        stores: Vec<Store>,
        lines: Vec<LineCompanion>,
        nports: Vec<NPortCompanion>,
        waves: Vec<Wave<'w>>,
        [volts, amperes]: [&[f64]; 2],
        spec: Seconds,
        options: NewtonOptions,
        accuracy: [f64; 3],
    ) -> Result<Self, NonlinearError> {
        let mut longest = longest(spec);
        for line in &lines {
            if line.delay > 0.0 {
                longest = longest.min(0.5 * line.delay);
            }
        }
        let mut session = Session::new(net, options, None)?;
        let sums = vec![CurrentSum::default(); net.circuit.names.len()];
        session.values = Some((net.circuit.values(), sums));
        let mut ends: Vec<[usize; 2]> = stores.iter().map(|store| store.nodes).collect();
        ends.extend(net.stores());
        let rate = RATE / longest;
        let inductors = stores.iter().any(Store::is_inductor);
        let lost = vec![[0.; 3]; if inductors { stores.len() } else { 0 }];
        session.motion = Some(Motion {
            ends: ends[stores.len()..].to_vec(),
            rate,
            past: vec![0.; ends.len() - stores.len()],
            size: 0.,
            brevity: 1.,
            fine: !lost.is_empty(),
        });
        session.place(volts).ok_or(MnaError::Arithmetic)?;
        // The current that give_currents() adds for a small resistance follows from its voltage, which
        // would have to be far better than the accuracy asks if that current were judged too.
        let small = session.system.sources.iter().enumerate();
        let small = small.map(|(at, source)| {
            let own = has_own_current(&net.circuit, source.part, at);
            match own {
                true => f64::INFINITY,
                false => accuracy[2] / source.current_unit.into_base(),
            }
        });
        let small = small.collect();
        let head = session.now.x.head.clone();
        let linear = stores.iter().enumerate().map(|(k, store)| {
            let [a, b] = store.nodes;
            match store.size {
                Size::Capacitor(c) => c.into_base() * (volts[a] - volts[b]),
                Size::Inductor(l) => store.flux(k, l, |k| amperes[stores[k].part]),
            }
        });
        let mut start = Vec::with_capacity(ends.len());
        start.extend(linear);
        session.stored(|[charge, _]| start.push(charge));
        let rest = vec![0.; start.len()];
        let peaks = [
            head.iter().map(|v| v.abs()).collect(),
            stores.iter().map(|s| amperes[s.part].abs()).collect(),
        ];
        Ok(Self {
            kept: [session.now.clone(), session.now.clone()],
            session,
            stores,
            lines,
            nports,
            waves,
            pilot: None,
            cut: None,
            brief: f64::INFINITY,
            defaults: Defaults {
                edge: spec.step,
                span: spec.stop,
            },
            ends,
            grain: rest.clone(),
            rough: [0.; 3],
            flow: [rest.clone(), rest.clone(), rest.clone()],
            charge: [start, rest.clone(), rest.clone()],
            lost,
            known: rest,
            volts: [head.clone(), head.clone()],
            tail: None,
            second: [head, vec![0.; amperes.len()]],
            resolved: false,
            fresh: false,
            peaks,
            small,
            rate,
            accuracy,
            size: longest,
            longest,
            least: (LEAST * longest).max(16. * f64::EPSILON * spec.stop),
            worst: Default::default(),
            stats: TranStats::default(),
            log: None,
            tangent: None,
        })
    }

    /// Solve a stage that ends at time `t`, and find its charges and flows.
    fn stage(
        &mut self,
        formula: Formula,
        t: f64,
        rate: f64,
        detour: bool,
    ) -> Result<(), NonlinearError> {
        let session = &mut self.session;
        let [first, middle, last] = &mut self.charge;
        let [flow, middle_flow, last_flow] = &mut self.flow;
        for (k, known) in self.known.iter_mut().enumerate() {
            *known = match formula {
                Formula::Euler => 0.,
                Formula::Trapezoid => flow[k] / rate,
                Formula::Backward => AHEAD * (middle[k] - first[k]),
            };
        }
        if let Formula::Backward = formula {
            for (known, [start, middle, _]) in self.known.iter_mut().zip(&self.lost) {
                *known += AHEAD * (middle - start);
            }
        }
        let past = |k: usize| rate * (first[k] + self.known[k]);
        let mut changed = std::mem::replace(&mut self.rate, rate) != rate;
        let stage_kind = match formula {
            Formula::Euler => 0u8,
            Formula::Trapezoid => 1u8,
            Formula::Backward => 2u8,
        };
        let mut size = 0.;
        if let Some((circuit, _)) = &mut session.values {
            for (k, store) in self.stores.iter().enumerate() {
                if changed {
                    let g_own = store.conductance(rate);
                    if !g_own.into_base().is_finite() {
                        return Err(MnaError::Backend(
                            "coupled inductor companion conductance is not finite",
                        )
                        .into());
                    }
                    circuit.branches[store.branch].conductance = g_own;
                    for link in &store.links {
                        if let Some(law) = link.law {
                            let g = link.conductance(rate);
                            if !g.is_finite() {
                                return Err(MnaError::Backend(
                                    "coupled inductor companion conductance is not finite",
                                )
                                .into());
                            }
                            circuit.controlled[law] = Controlled::Transconductance(
                                self.stores[link.store].nodes,
                                ElectricConductance::from_base(g),
                            );
                        }
                    }
                }
                let lost = |k: usize| self.lost.get(k).map_or(0., |lost| lost[0]);
                let past = |k: usize| [first[k], self.known[k] + lost(k)];
                let [amperes, rest] = store.current(k, rate, past);
                if !amperes.is_finite() {
                    return Err(MnaError::Backend(
                        "coupled inductor history current is not finite",
                    )
                    .into());
                }
                size += amperes.abs();
                let amperes = ElectricCurrent::from_base(amperes);
                circuit.parts[store.source].element = Element::Current { amperes };
                // The end of the stage takes this place when the sources have got the rest.
                if let Some([.., end]) = self.lost.get_mut(k) {
                    *end = rest;
                }
            }
            for line in &mut self.lines {
                let (g_eq, [ih1, ih2]) = line.stage_companion(t, rate, stage_kind, AHEAD);
                let g_new = ElectricConductance::from_base(g_eq);
                if circuit.branches[line.branches[0]].conductance != g_new {
                    circuit.branches[line.branches[0]].conductance = g_new;
                    circuit.branches[line.branches[1]].conductance = g_new;
                    changed = true;
                }
                circuit.parts[line.sources[0]].element = Element::Current {
                    amperes: ElectricCurrent::from_base(ih1),
                };
                circuit.parts[line.sources[1]].element = Element::Current {
                    amperes: ElectricCurrent::from_base(ih2),
                };
                size += ih1.abs() + ih2.abs();
            }
            for np in &self.nports {
                let (np_changed, np_hist) = np.apply_stage(circuit, rate, stage_kind, AHEAD);
                changed |= np_changed;
                size += np_hist;
            }
            for wave in &mut self.waves {
                wave.apply(circuit, t, self.defaults);
            }
            if let Some(pilot) = &self.pilot {
                pilot.apply(circuit, t);
            }
        }
        if changed {
            session.refresh_matrix()?;
        }
        session.refresh_sources()?;
        if let Some((circuit, sums)) = &mut session.values
            && !self.lost.is_empty()
        {
            for (store, [.., rest]) in self.stores.iter().zip(&self.lost) {
                if store.is_inductor() {
                    let source = &circuit.parts[store.source];
                    sums[source.positive].add(ElectricCurrent::from_base(-rest));
                    sums[source.negative].add(ElectricCurrent::from_base(*rest));
                }
            }
            session.keep_rest();
        }
        session.time = t;
        let linear = self.stores.len();
        if let Some(motion) = &mut session.motion {
            motion.rate = rate;
            for (j, to) in motion.past.iter_mut().enumerate() {
                *to = past(linear + j);
                size += to.abs();
            }
            motion.size = size;
            motion.brevity = (rate * self.longest / RATE).max(1.);
        }
        let result = session.advance(detour);
        self.stats.newton_iterations += session.used;
        result?;

        for line in &mut self.lines {
            let [p1, m1, p2, m2] = line.nodes;
            let v1 = session.now.x.difference(p1, m1);
            let v2 = session.now.x.difference(p2, m2);
            line.finish_stage(t, rate, stage_kind, AHEAD, v1, v2);
        }
        for np in &mut self.nports {
            np.finish_stage(rate, stage_kind, AHEAD, |a, b| {
                session.now.x.difference(a, b)
            });
        }

        let (charge, change) = match formula {
            Formula::Trapezoid => (middle, middle_flow),
            _ => (last, last_flow),
        };
        for (k, store) in self.stores.iter().enumerate() {
            let [a, b] = store.nodes;
            let across = session.now.x.difference(a, b);
            (charge[k], change[k]) = match store.size {
                Size::Capacitor(c) => {
                    let q = c.into_base() * across;
                    self.grain[k] = self.grain[k].max(ROUNDING * q.abs());
                    (q, rate * ((q - first[k]) - self.known[k]))
                }
                Size::Inductor(_) => {
                    let [start, middle, end] = &mut self.lost[k];
                    let (flux, error) = two_sum(first[k], self.known[k] + across / rate);
                    let (flux, rest) = two_sum(flux, error + *start);
                    match formula {
                        Formula::Trapezoid => *middle = rest,
                        _ => *end = rest,
                    }
                    (flux, across)
                }
            };
        }
        let mut k = linear;
        session.stored(|[q, grain]| {
            charge[k] = q;
            change[k] = rate * ((q - first[k]) - self.known[k]);
            self.grain[k] = self.grain[k].max(ROUNDING * grain);
            k += 1;
        });
        // Each charge in the formula brings its rounding, and the first flow its own.
        let [start, middle, end] = &mut self.rough;
        match formula {
            Formula::Euler => *end = 2. * rate,
            Formula::Trapezoid => *middle = 2. * rate + *start,
            Formula::Backward => *end = 2. * (1. + AHEAD) * rate,
        }
        self.derive(formula)?;
        Ok(())
    }

    /// Try a step of length `h` from `t`, whose sources end with their values at `end`.
    /// Returns the size of its error over the accuracy.
    fn step(&mut self, t: f64, h: f64, end: f64) -> Result<f64, NonlinearError> {
        let rate = RATE / h;
        // Newton's method starts on the line through the last two solutions.
        let [start, middle] = &mut self.volts;
        let line = |x: &mut Iterate, from: &[f64], to: &[f64], beyond: f64| {
            for ((x, from), to) in x.x.head.iter_mut().zip(from).zip(to) {
                *x = (to - from).mul_add(beyond, *to);
            }
            x.x.restart();
        };
        if let Some(tail) = self.tail.take() {
            line(&mut self.session.now, middle, start, MIDDLE * h / tail);
        }
        self.stage(Formula::Trapezoid, t + MIDDLE * h, rate, false)?;
        let [start, middle] = &mut self.volts;
        let now = &mut self.session.now;
        middle.copy_from_slice(&now.x.head);
        line(now, start, middle, (1. - MIDDLE) / MIDDLE);
        self.stage(Formula::Backward, end, rate, false)?;
        let unseen = self
            .lines
            .iter()
            .map(|line| line.unseen(t, end - t, self.accuracy));
        let unseen = unseen.fold(0., f64::max);
        Ok(self.error(ERROR).max(unseen))
    }

    /// Largest error of a potential or branch current over its allowance.
    ///
    /// The flows with these weights give the error of every charge, times the rate. The
    /// circuit turns the currents that would correct them into changes of the voltages, which
    /// takes the stiff parts out. A flow is a small difference of charges times the rate, so
    /// what their rounding can make in a short step is no error.
    fn error(&mut self, weights: [f64; 3]) -> f64 {
        let [start, middle, end] = &self.flow;
        let sizes = weights.iter().zip(self.rough);
        let rough: f64 = sizes.map(|(weight, rough)| weight.abs() * rough).sum();
        let error = |k: usize| {
            let error = weights[0] * start[k] + weights[1] * middle[k] + weights[2] * end[k];
            let left = error.abs() - rough * self.grain[k];
            // This keeps what is not a number.
            if left < 0. { 0. } else { left.copysign(error) }
        };
        let rate = self.rate;
        let through = |k: usize| match self.stores.get(k) {
            Some(store) => match store.size {
                Size::Inductor(l) => -store.through(k, l, error) / rate,
                Size::Capacitor(_) => error(k),
            },
            None => error(k),
        };
        // stage() overwrites every history entry before it can be read again.
        // Reuse those slots for the current corrections needed after respond().
        let corrections = &mut self.known;
        let lines = &self.lines;
        let nports = &self.nports;
        self.session.respond(|mut leave| {
            for (k, &[from, to]) in self.ends.iter().enumerate() {
                let current = through(k);
                corrections[k] = current;
                leave(from, current);
                leave(to, -current);
            }
            for line in lines {
                line.lte_respond(rate, weights, rough, &mut leave);
            }
            for np in nports {
                np.lte_respond(rate, weights, rough, &mut leave);
            }
        });
        let change = &self.session.step;
        let [relative, volt, ampere] = self.accuracy;
        let mut worst = 0_f64;
        let mut meet = |error: f64, absolute: f64, peak: f64| {
            let ratio = error.abs() / relative.mul_add(peak, absolute);
            // Not a number counts as an error without bound.
            worst = if ratio <= worst { worst } else { ratio };
        };
        let nodes = self.session.system.node_count();
        // The currents of voltage sources come after the potentials.
        let allowed = std::iter::repeat_n(volt, nodes).chain(self.small.iter().copied());
        let head = &self.session.now.x.head;
        let peaks = self.peaks[0].iter().zip(head).map(|(p, x)| p.max(x.abs()));
        for ((change, peak), allowed) in change.iter().zip(peaks).zip(allowed).skip(1) {
            meet(*change, allowed, peak);
        }
        for (k, (store, peak)) in self.stores.iter().zip(&self.peaks[1]).enumerate() {
            if let Size::Inductor(l) = store.size {
                let drop = |k: usize| {
                    let [a, b] = self.stores[k].nodes;
                    change[a] - change[b]
                };
                let by_drop = store.through(k, l, drop) / rate;
                let present = store.through(k, l, |k| self.charge[2][k]).abs();
                meet(by_drop + corrections[k], ampere, peak.max(present));
            }
        }
        worst
    }

    /// Make the end of a step the start of the next one.
    fn accept(&mut self) {
        if let Some(tangent) = &mut self.tangent {
            tangent.accept();
        }
        let t_end = self.session.time;
        for line in &mut self.lines {
            line.accept(t_end);
        }
        for np in &mut self.nports {
            np.accept();
        }
        self.charge.swap(0, 2);
        for lost in &mut self.lost {
            lost.swap(0, 2);
        }
        self.flow.swap(0, 2);
        self.rough.swap(0, 2);
        self.kept[0].clone_from(&self.session.now);
        self.volts[0].copy_from_slice(&self.session.now.x.head);
    }

    /// Take the sizes and what is left over at the last accepted solution into the largest
    /// ones so far.
    fn record(&mut self) {
        let head = &self.session.now.x.head;
        for (peak, v) in self.peaks[0].iter_mut().zip(head) {
            *peak = peak.max(v.abs());
        }
        for (k, store) in self.stores.iter().enumerate() {
            if let Size::Inductor(l) = store.size {
                let peak = &mut self.peaks[1][k];
                *peak = peak.max(store.through(k, l, |k| self.charge[0][k]).abs());
            }
        }
        let point = &self.session.point.linear;
        self.worst.0 = self.worst.0.max(point.probes.residual_amperes);
        self.worst.1 = self.worst.1.max(point.residual_volts);
    }

    /// Find the flows after a corner or jump of a source at `t`, before the interval `rest`.
    /// Returns the time that this has taken the solution to.
    ///
    /// The first of three short implicit steps settles the voltages that jump, where a
    /// current can have an impulse. The second one starts from their new values, so its flows
    /// are those after the jump. Their change over the third one gives its error, and with too
    /// large an error, as of a ring that is faster than the steps, shorter ones start again.
    /// With an output at `t` that has the values after a jump, the line back to it has to be
    /// good enough too, and to lead to the same values as that of the shortest steps. Otherwise
    /// the first step went past a fast change without a trace.
    fn restart(&mut self, t: f64, rest: f64, output: bool) -> Result<f64, NonlinearError> {
        // Keep the start in the places of the middle, which these steps do not have.
        self.tail = None;
        self.keep_start(true);
        let mut shortest: Option<Vec<f64>> = None;
        if output {
            if self.settle(t, self.least).is_ok() {
                shortest = Some((0..self.volts[0].len()).map(|k| self.back(k)).collect());
            }
            self.keep_start(false);
        }
        let part = self.accuracy[0].clamp(RESTART[0], RESTART[1]);
        let mut h = (part * rest.min(self.longest))
            .min(self.brief)
            .max(self.least)
            .min(0.25 * rest);
        // Last length whose steps had a solution, and whether that one has to do because
        // shorter ones had none.
        let (mut solved, mut settled) = (None, false);
        // Where inductors and a small resistance or the large charge of a diode meet, the
        // conductance of a short step can be lost beside the other, which leaves no solution or
        // one that is mostly rounding. Then only longer steps are left, if one is good enough.
        // They cannot tell the values just after a jump.
        //
        // The error of a real fast change, as of a ring, rises with the length until a step damps
        // it. That of rounding falls, and only then may a longer step go past it.
        let mut shorter_error = f64::INFINITY;
        let first = h;
        let mut longer: Option<Option<NonlinearError>> = None;
        let least = self.least;
        let strict = if output { BACK } else { 1. };
        let ratio = loop {
            let shorter = |factor: f64| (factor * h).max(least);
            let found = self.settle(t, h);
            if let Some(reason) = &mut longer {
                let error = found.as_ref().map_or(f64::INFINITY, |ratio| *ratio);
                if error > 2. * shorter_error {
                    (longer, settled, h) = (None, true, least.min(first));
                    self.keep_start(false);
                    continue;
                }
                shorter_error = error;
                if let Ok(ratio) = found
                    && strict * ratio <= 1.
                    && !output
                {
                    break ratio;
                }
                if h <= 0.025 * rest {
                    h *= 10.;
                } else if let Some(error) = reason.take() {
                    return Err(error);
                } else {
                    // No length is better than the least one.
                    (longer, settled, h) = (None, true, least.min(first));
                }
                self.keep_start(false);
                continue;
            }
            h = match (found, solved) {
                (Ok(ratio), _) if h <= least && ratio > 1. && !(output || settled) => {
                    longer = Some(None);
                    shorter_error = ratio;
                    (10. * first).min(0.25 * rest)
                }
                (Ok(ratio), _) if h <= least || settled => break ratio,
                (Ok(ratio), _) if strict * ratio <= 1. => match &shortest {
                    Some(volts) if !self.leads_to(volts) => shorter(0.01),
                    _ => break ratio,
                },
                (Ok(ratio), _) => {
                    solved = Some(h);
                    shorter((0.9 / (strict * ratio).sqrt()).max(0.05))
                }
                (Err(error), _) if settled => return Err(error),
                (Err(_), Some(longer)) => {
                    settled = true;
                    longer
                }
                (Err(error), None) if h <= least => {
                    longer = Some(Some(error));
                    (10. * first).min(0.25 * rest)
                }
                (Err(_), None) => shorter(0.05),
            };
            self.keep_start(false);
        };
        // The line back is also closer than the end of the shortest steps.
        self.resolved = strict * ratio <= 1. || !settled;
        self.record();
        if let Some(log) = &mut self.log {
            let resolved = self.resolved;
            log.push(pss::Act::Restart { t, h, resolved });
        }
        // A longer step may not see the same ring any more, because it damps it at once.
        let next = FIRST * h * (0.9 / ratio.sqrt());
        self.size = self.size.min(next).max(h);
        Ok(h.mul_add(3., t))
    }

    /// Potential, or current of a source, on the line through the last two Euler steps back at
    /// the start of the three.
    fn back(&self, k: usize) -> f64 {
        line_back(self.second[0][k], self.volts[0][k])
    }

    /// Whether the line back to the last jump leads to these unknowns, but for twice the
    /// allowance.
    fn leads_to(&self, volts: &[f64]) -> bool {
        let [relative, volt, _] = self.accuracy;
        // The currents of sources follow from the potentials.
        let nodes = self.session.system.node_count();
        let mut nodes = volts.iter().zip(&self.peaks[0]).take(nodes).enumerate();
        nodes.all(|(k, (v, peak))| {
            let peak = peak.max(v.abs());
            (self.back(k) - v).abs() <= 2. * relative.mul_add(peak, volt)
        })
    }

    /// Three Euler steps of length `h` from `t`. Returns the error of the last one over the
    /// accuracy.
    fn settle(&mut self, t: f64, h: f64) -> Result<f64, NonlinearError> {
        for k in [1., 2.] {
            self.stage(Formula::Euler, h.mul_add(k, t), h.recip(), true)?;
            self.accept();
        }
        self.second[0].copy_from_slice(&self.volts[0]);
        for (out, (_, current)) in self.second[1]
            .iter_mut()
            .zip(&self.session.point.linear.probes.amperes)
        {
            *out = current.into_base();
        }
        for (k, store) in self.stores.iter().enumerate() {
            if let Size::Inductor(l) = store.size
                && let Some(out) = self.second[1].get_mut(store.part)
            {
                *out = store.through(k, l, |i| self.charge[0][i]);
            }
        }
        self.stage(Formula::Euler, h.mul_add(3., t), h.recip(), true)?;
        let ratio = self.error(EULER);
        self.accept();
        Ok(ratio)
    }

    /// Keep the start of a step in the places of its middle, or go back to it.
    fn keep_start(&mut self, keep: bool) {
        fn copy<T: Clone>(pair: &mut [T], keep: bool) {
            if let [start, spare, ..] = pair {
                if keep {
                    spare.clone_from(start);
                } else {
                    start.clone_from(spare);
                }
            }
        }
        for track in [&mut self.charge[..], &mut self.flow, &mut self.volts] {
            copy(track, keep);
        }
        for lost in &mut self.lost {
            copy(lost, keep);
        }
        copy(&mut self.rough, keep);
        copy(&mut self.kept, keep);
        for line in &mut self.lines {
            line.keep_start(keep);
        }
        for np in &mut self.nports {
            np.keep_start(keep);
        }
        if !keep {
            self.session.now.clone_from(&self.kept[0]);
        }
    }

    /// Both branch probes and stores follow deck order. Advance a single
    /// cursor through the stores instead of searching for every reading.
    fn currents(&self) -> impl FnMut(usize) -> f64 + '_ {
        let mut k = 0;
        move |part| {
            while k < self.stores.len() && self.stores[k].part < part {
                k += 1;
            }
            if let Some(store) = self.stores.get(k)
                && store.part == part
                && let Size::Inductor(l) = store.size
            {
                return store.through(k, l, |i| self.charge[0][i]);
            }
            self.session.point.linear.probes.amperes[part].1.into_base()
        }
    }

    /// Values of the last accepted solution, or those just after the jump at `t` that the last
    /// restart began with.
    fn sample(
        &self,
        probes: &Probes,
        t: f64,
        jump: bool,
        samples: &mut impl Record,
    ) -> Result<(), MnaError> {
        // The first step can hold an impulse, so the line goes through the other two.
        let back = jump && self.resolved;
        let line = |second: f64, last: f64| {
            if back { line_back(second, last) } else { last }
        };
        let [volts, amperes] = &self.second;
        let volts = volts.iter().zip(&self.volts[0]).map(|(a, b)| line(*a, *b));
        let mut current = self.currents();
        let amperes = probes
            .parts
            .iter()
            .map(|&part| line(amperes[part], current(part)));
        samples.record(probes, t, volts, amperes)
    }

    /// Value of a signal at the start, in the middle, and at the end of the present step.
    fn signal(&self, place: Place) -> [f64; 3] {
        let heads = [&self.volts[0], &self.volts[1], &self.session.now.x.head];
        match place {
            Place::Nodes(a, b) => heads.map(|x| x[a] - x[b]),
            Place::Part(part) => {
                let store = self.stores.binary_search_by_key(&part, |store| store.part);
                if let Ok(k) = store
                    && let Size::Inductor(l) = self.stores[k].size
                {
                    return [0, 1, 2]
                        .map(|at| self.stores[k].through(k, l, |k| self.charge[at][k]));
                }
                let system = &self.session.system;
                let mut sources = system.sources.iter();
                sources.position(|s| s.part == part).map_or([0.; 3], |at| {
                    let unit = system.sources[at].current_unit.into_base();
                    heads.map(|x| unit * x[system.node_count() + at])
                })
            }
        }
    }

    /// Largest voltage so far that a signal comes from, and its absolute allowance.
    fn scale(&self, place: Place) -> (f64, f64) {
        let [_, volt, ampere] = self.accuracy;
        match place {
            Place::Nodes(a, b) => (self.peaks[0][a].max(self.peaks[0][b]), volt),
            Place::Part(_) => (0., ampere),
        }
    }

    /// Allowed error of a signal.
    fn allowance(&self, place: Place, values: [f64; 3]) -> f64 {
        let (peak, absolute) = self.scale(place);
        let [relative, ..] = self.accuracy;
        let peak = values.iter().fold(peak, |peak, v| peak.max(v.abs()));
        relative.mul_add(peak, absolute)
    }

    /// Part of the present step after which the first comparator changes, if the step goes past
    /// that by more than the accuracy. A signal that comes back within the step counts too.
    fn overshoot(&self) -> Option<f64> {
        let pilot = self.pilot.as_ref()?;
        let mut first: Option<f64> = None;
        for (watch, above) in pilot.watches.iter().zip(&pilot.above) {
            let values = self.signal(watch.place);
            let allowed = self.allowance(watch.place, values);
            for over in watch.open(*above) {
                if let Some(part) = passing(values.map(over), allowed) {
                    first = Some(first.map_or(part, |first| first.min(part)));
                }
            }
        }
        first
    }

    /// Restart at a corner. If a comparator changes within the short steps and goes past its level by
    /// more than the accuracy, take shorter ones.
    ///
    /// Lines take note of the corner, which arrives at their other ends.
    fn restart_seen(&mut self, t: f64, rest: f64, output: bool) -> Result<f64, NonlinearError> {
        let end = self.restart_compared(t, rest, output)?;
        for line in &mut self.lines {
            line.corner(t, (end - t) / 3., self.longest, self.accuracy);
        }
        Ok(end)
    }

    fn restart_compared(&mut self, t: f64, rest: f64, output: bool) -> Result<f64, NonlinearError> {
        let mut end = self.restart(t, rest, output)?;
        while self.pilot.is_some() {
            let h = (end - t) / 3.;
            let Some(part) = self.leap().filter(|_| h > 2. * self.least) else {
                break;
            };
            let stats = self.stats;
            self.keep_start(false);
            self.brief = (part.clamp(1e-3, 0.3) * h).max(self.least);
            let again = self.restart(t, rest, output);
            self.brief = f64::INFINITY;
            match again {
                Ok(next) if next - t < end - t => end = next,
                // Short steps have no solution here, as beside a tiny resistance.
                _ => {
                    self.stats = stats;
                    self.keep_start(false);
                    return self.restart(t, rest, output);
                }
            }
        }
        Ok(end)
    }

    /// Part of the steps of a restart after which the first comparator changes, if they go past
    /// that by more than the accuracy. The start is in the places of the middle.
    fn leap(&self) -> Option<f64> {
        let pilot = self.pilot.as_ref()?;
        let parts = pilot.watches.iter().zip(&pilot.above);
        let parts = parts.flat_map(|(watch, above)| {
            let [end, start, _] = self.signal(watch.place);
            let allowed = self.allowance(watch.place, [start, end, end]);
            let heights = watch.open(*above).map(move |over| [over(start), over(end)]);
            let past = heights.filter(move |[_, end]| *end > allowed);
            past.map(|[start, end]| ((-start).max(0.) / (end - start)).clamp(0., 1.))
        });
        parts.min_by(f64::total_cmp)
    }

    /// Let the comparators see the last accepted solution. Returns whether one has changed.
    fn compare(&mut self) -> bool {
        let Some(mut pilot) = self.pilot.take() else {
            return false;
        };
        let mut changed = false;
        for (watch, above) in pilot.watches.iter().zip(&mut pilot.above) {
            let [now, ..] = self.signal(watch.place);
            let (peak, absolute) = self.scale(watch.place);
            let rounding = SLACK[0] * peak.max(now.abs()) + SLACK[1] * absolute;
            if let Some(state) = watch.state(*above, now, rounding) {
                changed |= above.replace(state) != Some(state);
            }
        }
        self.pilot = Some(pilot);
        changed
    }

    /// Call the controller. Returns whether a source begins to move.
    fn act(&mut self, t: f64) -> Result<bool, NonlinearError> {
        let least = self.least;
        self.pilot
            .as_mut()
            .map_or(Ok(false), |pilot| pilot.act(t, least))
    }

    /// Integrate from `t` to `to`. If a source jumps there, stop with its value before. Stop
    /// earlier where a comparator changes, and return whether one has.
    fn advance(&mut self, t: &mut f64, to: f64, jump: bool) -> Result<bool, NonlinearError> {
        while *t < to {
            let rest = to - *t;
            // Steps of equal length that end at `to`.
            let count = (rest / self.size * (1. - 1e-12)).ceil().max(1.);
            let (h, last) = match self.cut.take() {
                Some(h) if h < rest * (1. - 1e-12) => (h, false),
                _ => (rest / count, count == 1.),
            };
            let next = if last { to } else { *t + h };
            let end = if last && jump {
                to - self.least.min(0.5 * h)
            } else {
                next
            };
            let factor = match self.step(*t, h, end) {
                Ok(ratio) if ratio <= 1. => {
                    if h > 2. * self.least
                        && let Some(part) = self.overshoot()
                    {
                        self.cut = Some((part.min(0.95) * h).max(self.least));
                        self.session.now.clone_from(&self.kept[0]);
                        continue;
                    }
                    self.stats.accepted += 1;
                    if let Some(log) = &mut self.log {
                        log.push(pss::Act::Step { t: *t, h, end });
                    }
                    self.accept();
                    self.record();
                    self.tail = Some((1. - MIDDLE) * h);
                    *t = next;
                    let growth = (0.9 / ratio.cbrt()).min(4.);
                    let size = if growth > 1. {
                        self.size.max(growth * h)
                    } else {
                        growth * h
                    };
                    self.size = size.min(self.longest);
                    if self.compare() {
                        return Ok(true);
                    }
                    continue;
                }
                Ok(ratio) if ratio.is_finite() => {
                    self.stats.rejected_lte += 1;
                    (0.9 / ratio.cbrt()).max(0.1)
                }
                Ok(_) => {
                    self.stats.rejected_lte += 1;
                    0.1
                }
                Err(_) => {
                    self.stats.rejected_newton += 1;
                    0.1
                }
            };
            self.tail = None;
            self.session.now.clone_from(&self.kept[0]);
            self.size = factor * h;
            if self.size < self.least {
                // The state jumps by itself, as that of a trigger does at its threshold.
                self.size = self.longest;
                *t = self.restart_seen(*t, rest, false)?;
                if self.compare() {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

impl Integrator<'_, '_, '_> {
    /// Integrate from zero to the end, and give each output to `take`, with
    /// whether a source jumps there. Returns the time of the
    /// last one if a source jumps there, which `take` has not seen then.
    fn follow(
        &mut self,
        circuit: &Circuit,
        spec: Seconds,
        defaults: Defaults,
        take: &mut dyn FnMut(f64, bool, &mut Self) -> Result<(), NonlinearError>,
    ) -> Result<Option<f64>, NonlinearError> {
        let mut t = 0.;
        // The flows at the start are not known either.
        let mut corner = true;
        let mut owed = self.fresh.then_some(0.);
        self.compare();
        self.act(0.)?;
        for mut target in Targets::new(circuit, spec, defaults, self.least)? {
            let mut go = || {
                loop {
                    while let Some(pilot) = &self.pilot
                        && pilot.is_due(t + self.least)
                    {
                        corner |= self.act(t)?;
                    }
                    // A ramp can end, the controller have an event, or a corner arrive at the end
                    // of a line before the target.
                    let now = t + self.least;
                    let due = self.pilot.as_ref().map_or(f64::INFINITY, |p| p.due(now));
                    let arrivals = self.lines.iter_mut().filter_map(|line| line.arrival(now));
                    let arrivals: Vec<(f64, bool)> = arrivals.collect();
                    let times = arrivals.iter().map(|arrival| arrival.0);
                    let due = times.fold(due, f64::min);
                    let early = due < target.at - self.least;
                    let to = if early { due } else { target.at };
                    let here = arrivals.iter().filter(|(at, _)| *at <= to + self.least);
                    let arrives = here.clone().count() > 0;
                    let jumps = here.clone().any(|arrival| arrival.1);
                    if !early {
                        target.corner |= arrives;
                        target.jump |= jumps;
                    }
                    let mut event = false;
                    if std::mem::take(&mut corner) {
                        // A period can begin with a jump, and then its first output is one after it.
                        let output = owed.is_some() || t == 0. && self.log.is_some();
                        t = self.restart_seen(t, to - t, output)?;
                        event = self.compare();
                    }
                    // The value of a source that jumps is the one after the jump.
                    if let Some(at) = owed.take() {
                        take(at, true, self)?;
                    }
                    event = event || self.advance(&mut t, to, jumps || target.jump && !early)?;
                    if let Some(pilot) = self.pilot.as_mut().filter(|_| event) {
                        pilot.count(t, self.longest)?;
                        corner |= self.act(t)?;
                    }
                    // The flows have a corner where a ramp ends.
                    let ends = |pilot: &Pilot| pilot.ends_near(t, self.least);
                    corner |= self.pilot.as_ref().is_some_and(ends);
                    corner |= arrives && t >= to;
                    if t >= target.at {
                        corner |= target.corner;
                        return Ok(());
                    }
                }
            };
            go().map_err(|e| NonlinearError::Instant(Time::from_base(t), Box::new(e)))?;
            if target.output && target.jump {
                owed = Some(target.at);
            } else if target.output {
                take(target.at, false, self)?;
            }
        }
        // An event of the controller at the end is still part of the run.
        let end = t * (1. + 4. * f64::EPSILON);
        if self.pilot.as_ref().is_some_and(|pilot| pilot.is_due(end)) {
            let wrong = |e| NonlinearError::Instant(Time::from_base(t), Box::new(e));
            self.act(t).map_err(wrong)?;
        }
        Ok(owed)
    }
}

/// Part of a step at whose end a value has passed zero by half of what is allowed, if it goes past
/// more than that within the step. The value is that of the parabola through the start, the middle
/// and the end.
fn passing([start, middle, end]: [f64; 3], allowed: f64) -> Option<f64> {
    let square = ((end - start) - (middle - start) / MIDDLE) / (1. - MIDDLE);
    let slope = (end - start) - square;
    let summit = -slope / (2. * square);
    let summit = if square < 0. && summit > 0. && summit < 1. {
        (0.5 * slope).mul_add(summit, start)
    } else {
        end
    };
    if middle.max(end).max(summit) <= allowed {
        return None;
    }
    let below = (0.5 * allowed - start).max(0.);
    let root = slope.mul_add(slope, 4. * square * below).max(0.).sqrt();
    let part = 2. * below / (slope + root);
    Some(if part.is_finite() {
        part.clamp(0., 1.)
    } else {
        0.
    })
}

/// Value at the start of three equal steps on the line through the ends of the last two.
fn line_back(second: f64, last: f64) -> f64 {
    (second - last).mul_add(3., last)
}

/// Longest step: a whole fraction of the time between two outputs.
fn longest(spec: Seconds) -> f64 {
    let ratio = spec.step / spec.internal_step();
    spec.step / (ratio * (1. - 1e-12)).ceil().max(1.)
}

/// Time at which a step has to end.
struct Target {
    at: f64,
    output: bool,
    /// Corner of a source, and whether its value jumps there.
    corner: bool,
    jump: bool,
}

/// Outputs and corners in their order, with those that are closer than the tolerance of the
/// corners as one.
struct Targets<'c> {
    corners: Intervals<'c>,
    step: f64,
    stop: f64,
    /// Number of the next output and of the last one, which is at `stop`.
    next: u64,
    last: u64,
}

impl<'c> Targets<'c> {
    fn new(
        circuit: &'c Circuit,
        spec: Seconds,
        defaults: Defaults,
        close: f64,
    ) -> Result<Self, TranError> {
        let mut corners = Intervals::new(circuit, defaults, close)?;
        corners.enter();
        Ok(Self {
            corners,
            step: spec.step,
            stop: spec.stop,
            next: 1,
            last: ((spec.stop - close) / spec.step).ceil().max(1.) as u64,
        })
    }
}

impl Iterator for Targets<'_> {
    type Item = Target;

    fn next(&mut self) -> Option<Target> {
        if self.next > self.last {
            return None;
        }
        let output = if self.next == self.last {
            self.stop
        } else {
            self.next as f64 * self.step
        };
        let (end, close) = (self.corners.end, self.corners.tolerance);
        let earliest = output.min(end);
        let reached = output <= earliest + close;
        let corner = end <= earliest + close;
        self.next += u64::from(reached);
        let jump = corner && self.corners.enter();
        Some(Target {
            at: if reached { output } else { earliest },
            output: reached,
            corner,
            jump,
        })
    }
}

/// Initial values for a transient run: those of `.ic`, and with `uic` the charges and currents that
/// it starts from.
///
/// Node voltages and inductor currents alone are held while the run looks for its operating point.
/// With [`without_operating_point`](Self::without_operating_point) there is no such point.
/// Every capacitor and device then has the charge of its given voltage, or of that between the given
/// node voltages, and every inductor its given current. All others are zero. Values that
/// contradict each other or a source share their charge or flux at the start, as the circuit would.
#[derive(Clone, Debug, Default)]
pub struct InitialConditions {
    /// Prescribed node voltages `(node_name, voltage)` at `t = 0`.
    pub node_voltages: Vec<(String, ElectricPotential)>,
    /// Prescribed inductor currents `(inductor_name, current)` at `t = 0`.
    pub inductor_currents: Vec<(String, ElectricCurrent)>,
    /// Voltages `(capacitor_name, voltage)` whose charge a capacitor has at `t = 0`. They need
    /// [`no_operating_point`](Self::no_operating_point).
    pub capacitor_voltages: Vec<(String, ElectricPotential)>,
    /// Whether the run starts from these values alone, as with `uic`.
    pub no_operating_point: bool,
}

impl InitialConditions {
    /// True if nothing is prescribed, so that a run starts from the operating point.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.node_voltages.is_empty()
            && self.inductor_currents.is_empty()
            && self.capacitor_voltages.is_empty()
            && !self.no_operating_point
    }

    /// Start from the given values and zero for all others (`uic`).
    #[must_use]
    pub const fn without_operating_point(mut self) -> Self {
        self.no_operating_point = true;
        self
    }

    /// Give a capacitor the charge of `voltage` from its first to its second node at `t = 0`.
    #[must_use]
    pub fn with_capacitor_voltage(
        mut self,
        name: impl Into<String>,
        voltage: ElectricPotential,
    ) -> Self {
        self.capacitor_voltages.push((name.into(), voltage));
        self
    }

    /// Add a prescribed initial node voltage `V(name) = voltage` at `t = 0`.
    #[must_use]
    pub fn with_node_voltage(
        mut self,
        name: impl Into<String>,
        voltage: ElectricPotential,
    ) -> Self {
        self.node_voltages.push((name.into(), voltage));
        self
    }

    /// Add a prescribed initial inductor current `I(name) = current` at `t = 0`.
    #[must_use]
    pub fn with_inductor_current(
        mut self,
        name: impl Into<String>,
        current: ElectricCurrent,
    ) -> Self {
        self.inductor_currents.push((name.into(), current));
        self
    }
}

/// State in which a transient run ended, from which
/// [`NonlinearCircuit::transient_from`](super::NonlinearCircuit::transient_from) goes on.
#[derive(Clone, Debug)]
pub struct TranState {
    /// Names of the nodes of the circuit, the reference first.
    nodes: Vec<Box<str>>,
    /// Their voltages, and behind them those of the nodes inside devices, such as the one behind a
    /// series resistance.
    volts: Vec<f64>,
    /// Name of every part, and the current through it if it is an inductor or a voltage source.
    parts: Vec<Box<str>>,
    amperes: Vec<f64>,
}

impl TranState {
    fn node(&self, name: &str) -> Option<usize> {
        self.nodes.iter().position(|n| n.eq_ignore_ascii_case(name))
    }

    /// Voltage of a node.
    #[must_use]
    pub fn node_voltage(&self, name: &str) -> Option<ElectricPotential> {
        let node = self.node(name)?;
        Some(ElectricPotential::from_base(self.volts[node]))
    }

    /// Put a node at another voltage, for example the integrator of a measurement back to zero.
    /// Returns `false` if there is no such node or the voltage is not finite.
    ///
    /// The capacitors at the node take the charge of the new voltage. A node that a source holds goes
    /// to the voltage of the source at once.
    pub fn set_node_voltage(&mut self, name: &str, voltage: ElectricPotential) -> bool {
        let volts = voltage.into_base();
        let Some(node) = self.node(name).filter(|&n| n > 0 && volts.is_finite()) else {
            return false;
        };
        self.volts[node] = volts;
        true
    }
}

/// Go on from a state, or start at the operating point, and give the state at the end too.
pub(super) fn run_on(
    net: &NonlinearCircuit<'_>,
    spec: TranSpec,
    state: Option<&TranState>,
    options: NewtonOptions,
    accuracy: TransientAccuracy,
) -> Result<(Transient, TranState), NonlinearError> {
    let network = &net.net;
    let circuit = &network.circuit;
    if !network.tlines.is_empty() || !network.nports.is_empty() {
        return Err(NonlinearError::Source(
            "a state does not hold the history of lines and measured networks".into(),
        ));
    }
    let mut end = [Vec::new(), Vec::new()];
    let run = match state {
        None => start(net, spec, options, accuracy, None, None, Some(&mut end))?,
        Some(state) => {
            let spec = checked(spec)?;
            let accuracy = accuracy.validate()?;
            let other =
                || NonlinearError::Source("the state belongs to a circuit with other parts".into());
            let nodes = circuit.names.iter().eq(state.nodes.iter().map(|n| &**n));
            let parts = circuit
                .part_names
                .iter()
                .eq(state.parts.iter().map(|n| &**n));
            if !(nodes && parts) {
                return Err(other());
            }
            let named = &state.volts[..circuit.names.len()];
            let (open, inside) = network.open(named).ok_or(MnaError::Arithmetic)?;
            if inside.len() != state.volts.len() {
                return Err(other());
            }
            // The charges and fluxes are those of the state, whatever the sources do now. The first
            // steps lead from them to the new values, as after a step of a source within a run.
            run_from_open_state(
                circuit,
                open,
                &state.volts,
                &state.amperes,
                0,
                None,
                spec,
                options,
                accuracy,
                None,
                None,
                Some(&mut end),
            )?
        }
    };
    let [volts, amperes] = end;
    let state = TranState {
        nodes: circuit.names.iter().map(Into::into).collect(),
        volts,
        parts: circuit.part_names.iter().map(Into::into).collect(),
        amperes,
    };
    Ok((run, state))
}

/// Times of a request in seconds, if a run can meet them.
fn checked(spec: TranSpec) -> Result<Seconds, MnaError> {
    let spec = spec.seconds();
    let sizes = [spec.step, spec.stop, spec.internal_step()];
    let good =
        sizes.iter().all(|s| s.is_finite() && *s > 0.) && (0. ..spec.stop).contains(&spec.start);
    good.then_some(spec).ok_or(MnaError::InvalidOptions)
}

/// Integrate from the operating point with the sources at their values for time zero.
pub(super) fn run<S: Record>(
    net: &NonlinearCircuit<'_>,
    spec: TranSpec,
    options: NewtonOptions,
    accuracy: TransientAccuracy,
) -> Result<TransientRun<S>, NonlinearError> {
    start(net, spec, options, accuracy, None, None, None)
}

/// A run that reports only the signals.
pub(super) fn run_watching<S: Record>(
    net: &NonlinearCircuit<'_>,
    spec: TranSpec,
    options: NewtonOptions,
    accuracy: TransientAccuracy,
    signals: &[&TranSignal],
) -> Result<TransientRun<S>, NonlinearError> {
    start(net, spec, options, accuracy, Some(signals), None, None)
}

fn start<S: Record>(
    net: &NonlinearCircuit<'_>,
    spec: TranSpec,
    options: NewtonOptions,
    accuracy: TransientAccuracy,
    signals: Option<&[&TranSignal]>,
    pilot: Option<Pilot<'_>>,
    end: Option<&mut [Vec<f64>; 2]>,
) -> Result<TransientRun<S>, NonlinearError> {
    let spec = checked(spec)?;
    let accuracy_arr = accuracy.validate()?;
    let circuit = &net.net.circuit;
    let defaults = Defaults {
        edge: spec.step,
        span: spec.stop,
    };
    let Rest {
        volts,
        amperes,
        iterations,
    } = rest(net, circuit, &[], defaults, options)?;
    let (open, open_volts) = net.net.open(&volts).ok_or(MnaError::Arithmetic)?;
    run_from_open_state(
        circuit,
        open,
        &open_volts,
        &amperes,
        iterations,
        None,
        spec,
        options,
        accuracy_arr,
        signals,
        pilot,
        end,
    )
}

/// Voltages of the nodes, currents of the parts, and the linear solutions that they took.
pub(super) struct Rest {
    pub volts: Vec<f64>,
    pub amperes: Vec<f64>,
    pub iterations: usize,
}

/// Steady state with the sources of `circuit` at time zero. Its parts are those of the network.
///
/// Inductors that close loops with voltage sources or with each other leave a current open. No
/// conduction acts on the flux of such a loop, which therefore is still zero after the sources
/// have risen from zero. Inductors have the currents in `given`, if they are there.
pub(super) fn rest(
    net: &NonlinearCircuit<'_>,
    circuit: &Circuit,
    given: &[(usize, f64)],
    defaults: Defaults,
    options: NewtonOptions,
) -> Result<Rest, NonlinearError> {
    let solve = |opened: Option<(Circuit, Vec<Closing>)>| {
        let (opened, closing) = opened.unzip();
        let closing = closing.unwrap_or_default();
        let opened = opened.map(|circuit| net.net.with_circuit(circuit));
        let first = opened.as_ref().unwrap_or(&net.net);
        let mut start = Session::new(first, options, None)?;
        let mut values = first.circuit.values();
        for wave in &mut Wave::of(circuit) {
            wave.apply(&mut values, 0., defaults);
        }
        let sums = vec![CurrentSum::default(); first.circuit.names.len()];
        start.values = Some((values, sums));
        start.refresh_sources()?;
        start.run(None)?;
        let mut iterations = start.point.linear.iterations;
        let volts = |start: &Session<'_, '_, _, _>| -> Vec<f64> {
            let probes = &start.point.linear.probes;
            probes.volts.iter().map(|(_, v)| v.into_base()).collect()
        };
        if closing.iter().any(|closing| closing.given.is_none()) {
            iterations += close(circuit, &mut start, &closing, given)?;
        }
        let probes = &start.point.linear.probes;
        let amperes = probes.amperes.iter().map(|(_, i)| i.into_base());
        let amperes = amperes.take(circuit.parts.len()).collect();
        let mut volts = volts(&start);
        volts.truncate(circuit.names.len());
        Ok(Rest {
            volts,
            amperes,
            iterations,
        })
    };
    // Independent sources and inductors alone leave the current open. With controlled sources
    // the equations mostly fix it, as the voltage can depend on it.
    let first = unlooped(circuit, given, false).and_then(|_| unlooped(circuit, given, true));
    let opened = first.is_some();
    solve(first).or_else(|error: NonlinearError| {
        let all = unlooped(circuit, given, true).filter(|_| !opened);
        let mut reason = match all.map(|all| solve(Some(all))) {
            Some(Ok(rest)) => return Ok(rest),
            Some(Err(NonlinearError::Source(text))) => NonlinearError::Source(text),
            _ => error,
        };
        // A voltage that is held needs no other opening.
        let senses = circuit.controlled.iter().any(|law| law.senses());
        if !senses || matches!(reason, NonlinearError::Source(_)) {
            return Err(reason);
        }
        // Without devices the linear solver goes to the same state in steps from zero.
        if net.net.is_linear()
            && given.is_empty()
            && let Ok([volts, amperes]) = crate::analysis::tran::steady(circuit, defaults)
        {
            return Ok(Rest {
                volts,
                amperes,
                iterations: 1,
            });
        }
        // A source that senses an inductor can take back the current of its node. Then it counts
        // which inductors of a loop are opened, and the equations themselves have to say it.
        if let Some(open) = undetermined(net, circuit, given, options) {
            match solve(Some(open)) {
                Ok(rest) => return Ok(rest),
                Err(NonlinearError::Source(text)) => reason = NonlinearError::Source(text),
                Err(_) => {}
            }
        }
        Err(reason)
    })
}

/// Inductor that closes a loop.
struct Closing {
    part: usize,
    given: Option<f64>,
    /// Place of the current source that stands for it.
    source: usize,
    /// Nodes of that source.
    nodes: [usize; 2],
}

impl Closing {
    /// Put a current source in place of an inductor. A source of no voltage in front keeps its
    /// branch, which other sources can sense.
    fn open(
        circuit: &mut Circuit,
        part: usize,
        label: &str,
        given: Option<f64>,
        amperes: ElectricCurrent,
    ) -> Self {
        let node = circuit.names.push(label, "#loop");
        circuit.part_names.push(label, "#loop");
        let source = circuit.parts.len();
        let front = &mut circuit.parts[part];
        let nodes = [node, std::mem::replace(&mut front.negative, node)];
        front.element = Element::Voltage {
            volts: ElectricPotential::default(),
        };
        circuit.parts.push(Part {
            positive: nodes[0],
            negative: nodes[1],
            element: Element::Current { amperes },
            waveform: None,
        });
        Self {
            part,
            given,
            source,
            nodes,
        }
    }
}

/// The circuit with a current source in place of each inductor that closes a loop, if there are
/// any. Loops lead through inductors and independent voltage sources, and with `controlled`
/// through controlled ones, too.
fn unlooped(
    circuit: &Circuit,
    given: &[(usize, f64)],
    controlled: bool,
) -> Option<(Circuit, Vec<Closing>)> {
    let inductor = |part: &Part| matches!(part.element, Element::Inductor { .. });
    let mut groups = Groups::new(circuit, |element| match element {
        Element::Voltage { .. } => true,
        Element::Controlled(law) => controlled && circuit.controlled[*law].voltage_output(),
        _ => false,
    });
    let current = |at: usize| given.iter().any(|known| known.0 == at);
    let inductors = circuit
        .parts
        .iter()
        .enumerate()
        .filter(|(_, part)| inductor(part));
    let (known, free): (Vec<_>, Vec<_>) = inductors.partition(|(at, _)| current(*at));
    let mut closing = free
        .into_iter()
        .chain(known)
        .filter(|(_, part)| !groups.join(part.positive, part.negative))
        .map(|(at, _)| at)
        .peekable();
    closing.peek()?;
    Some(open_at(circuit, given, closing))
}

/// The circuit with current sources in place of these inductors.
fn open_at(
    circuit: &Circuit,
    given: &[(usize, f64)],
    closing: impl Iterator<Item = usize>,
) -> (Circuit, Vec<Closing>) {
    let mut opened = Circuit {
        names: circuit.names.clone(),
        part_names: circuit.part_names.clone(),
        waveforms: circuit.waveforms.clone(),
        ..circuit.values()
    };
    opened.constraints = crate::constraints::Constraints::General;
    // What stands still has no use for mutual inductances.
    opened.couplings.clear();
    let closing = closing.map(|at| {
        let known = given.iter().find(|known| known.0 == at);
        let given = known.map(|known| known.1);
        let amperes = ElectricCurrent::from_base(given.unwrap_or(0.));
        Closing::open(&mut opened, at, circuit.part_names.get(at), given, amperes)
    });
    let closing = closing.collect();
    (opened, closing)
}

/// The circuit opened at inductors without which its equations at rest have one solution. `None` if
/// something else is open too.
///
/// A combination of currents that the equations leave open belongs to each column too many, and a
/// loop whose voltages are zero anyway to each row too many. To open an inductor takes its current
/// and its voltage out. So the opened ones together have to be independent in both. By the formula
/// of Cauchy and Binet, the determinant of the product of both sets of combinations over some
/// inductors, with any weights in between, is a sum over all choices of them that would do.
/// Inductors leave one by one as long as it is not zero. Those with a given current are open from
/// the beginning.
fn undetermined(
    net: &NonlinearCircuit<'_>,
    circuit: &Circuit,
    given: &[(usize, f64)],
    options: NewtonOptions,
) -> Option<(Circuit, Vec<Closing>)> {
    /// The elimination fills a whole matrix.
    const ORDER: usize = 500;
    /// Share of the determinant that has to be left without an inductor.
    const LEFT: f64 = 1e-9;
    let mut start = Session::new(&net.net, options, None).ok()?;
    // This ends with an error, as the equations are singular, but it has written them down.
    let _ = start.tangent();
    let rows = start.equations().ok()?;
    let order = rows.len();
    if order > ORDER {
        return None;
    }
    // Unknowns are the nodes without the reference and then the branches, each of which has the
    // row of the same number.
    let nodes = start.system.node_count() - 1;
    let sources = start.system.sources.iter().enumerate();
    let (known, free): (Vec<_>, Vec<_>) = sources
        .map(|(at, source)| (nodes + at, source.part))
        .filter(|(_, part)| {
            let element = circuit.parts.get(*part).map(|part| &part.element);
            matches!(element, Some(Element::Inductor { .. }))
        })
        .partition(|(_, part)| given.iter().any(|known| known.0 == *part));
    let kept: Vec<usize> = (0..order)
        .filter(|at| known.iter().all(|known| known.0 != *at))
        .collect();
    let mut places = vec![None; order];
    for (place, at) in kept.iter().enumerate() {
        places[*at] = Some(place);
    }
    let mut matrix = vec![vec![0.; kept.len()]; kept.len()];
    for (row, entries) in rows.iter().enumerate() {
        for entry in entries {
            if let (Some(row), Some(column)) = (places[row], places[entry.index() as usize]) {
                matrix[row][column] += entry.value();
            }
        }
    }
    let turned = (0..kept.len()).map(|at| matrix.iter().map(|row| row[at]).collect());
    let turned: Vec<Vec<f64>> = turned.collect();
    let (currents, loops) = (nullspace(matrix), nullspace(turned));
    let count = currents.len();
    if loops.len() != count {
        return None;
    }
    // Entries of each free inductor in the combinations, the first ones with a weight.
    let of = |set: &[Vec<f64>], at: usize| -> Vec<f64> {
        places[at].map_or_else(Vec::new, |at| set.iter().map(|row| row[at]).collect())
    };
    let weight = |at: usize| ((at as f64 + 1.) * 0.754_877_666).fract() + 0.5;
    let entries: Vec<[Vec<f64>; 2]> = free
        .iter()
        .map(|(at, _)| {
            let first = of(&currents, *at).iter().map(|x| x * weight(*at)).collect();
            [first, of(&loops, *at)]
        })
        .collect();
    let mut product = vec![vec![0.; count]; count];
    for [a, b] in &entries {
        for (row, a) in product.iter_mut().zip(a) {
            row.iter_mut().zip(b).for_each(|(x, b)| *x += a * b);
        }
    }
    let mut inverse = inverse(product)?;
    let mut open: Vec<usize> = known.iter().map(|(_, part)| *part).collect();
    for ((_, part), [a, b]) in free.iter().zip(&entries) {
        let dot = |x: &[f64], y: &[f64]| -> f64 { x.iter().zip(y).map(|(x, y)| x * y).sum() };
        let column: Vec<f64> = inverse.iter().map(|row| dot(row, a)).collect();
        // The determinant without this inductor over the one with it.
        let left = 1. - dot(b, &column);
        if left.abs() <= LEFT {
            open.push(*part);
            continue;
        }
        let mut row = vec![0.; count];
        for (b, from) in b.iter().zip(&inverse) {
            row.iter_mut()
                .zip(from)
                .for_each(|(x, from)| *x += b * from);
        }
        for (to, x) in inverse.iter_mut().zip(&column) {
            let factor = x / left;
            to.iter_mut()
                .zip(&row)
                .for_each(|(to, row)| *to += factor * row);
        }
    }
    open.sort_unstable();
    Some(open_at(circuit, given, open.into_iter()))
}

/// Inverse of a small matrix whose numbers are of one kind. `None` if it has none.
fn inverse(mut matrix: Vec<Vec<f64>>) -> Option<Vec<Vec<f64>>> {
    /// Pivot over the largest entry that counts as none.
    const NONE: f64 = 1e-12;
    let order = matrix.len();
    let entries = matrix.iter().flatten();
    let largest = entries.fold(0_f64, |most, x| most.max(x.abs()));
    for (at, row) in matrix.iter_mut().enumerate() {
        row.extend((0..order).map(|other| f64::from(u8::from(other == at))));
    }
    for column in 0..order {
        let size = |row: &usize| matrix[*row][column].abs();
        let pivot = (column..order).max_by(|a, b| size(a).total_cmp(&size(b)))?;
        if size(&pivot) <= NONE * largest {
            return None;
        }
        matrix.swap(pivot, column);
        clear_column(&mut matrix, column, column);
    }
    matrix.iter_mut().for_each(|row| drop(row.drain(..order)));
    Some(matrix)
}

/// Make the pivot of a row one and all others in its column zero.
fn clear_column(matrix: &mut [Vec<f64>], pivot: usize, column: usize) {
    let mut row = std::mem::take(&mut matrix[pivot]);
    let value = row[column];
    row.iter_mut().for_each(|x| *x /= value);
    for other in matrix.iter_mut().filter(|other| !other.is_empty()) {
        let factor = other[column];
        if factor != 0. {
            let pairs = other.iter_mut().zip(&row);
            pairs.for_each(|(x, y)| *x -= factor * y);
        }
    }
    matrix[pivot] = row;
}

/// Combinations of the columns of a square matrix that are zero, with one as their largest entry.
/// The rows and columns may have different units.
fn nullspace(mut matrix: Vec<Vec<f64>>) -> Vec<Vec<f64>> {
    /// Pivot over the largest entry that counts as none.
    const NONE: f64 = 1e-9;
    let order = matrix.len();
    let largest = |values: &mut dyn Iterator<Item = f64>| {
        let most = values.fold(0_f64, |most, x| most.max(x.abs()));
        if most > 0. { most } else { 1. }
    };
    let mut scales = vec![1.; order];
    for _ in 0..3 {
        for row in &mut matrix {
            let most = largest(&mut row.iter().copied());
            row.iter_mut().for_each(|x| *x /= most);
        }
        for (column, scale) in scales.iter_mut().enumerate() {
            let most = largest(&mut matrix.iter().map(|row| row[column]));
            matrix.iter_mut().for_each(|row| row[column] /= most);
            *scale *= most;
        }
    }
    // Column of each row that has been used, by elimination above and below it.
    let mut pivots = Vec::new();
    let mut free = Vec::new();
    for column in 0..order {
        let done = pivots.len();
        let size = |row: &usize| matrix[*row][column].abs();
        let pivot = (done..order).max_by(|a, b| size(a).total_cmp(&size(b)));
        let Some(pivot) = pivot.filter(|row| size(row) > NONE) else {
            free.push(column);
            continue;
        };
        matrix.swap(pivot, done);
        clear_column(&mut matrix, done, column);
        pivots.push(column);
    }
    let vector = |column: usize| {
        let mut vector = vec![0.; order];
        vector[column] = 1. / scales[column];
        for (row, pivot) in matrix.iter().zip(&pivots) {
            vector[*pivot] = -row[column] / scales[*pivot];
        }
        let most = largest(&mut vector.iter().copied());
        vector.iter_mut().for_each(|x| *x /= most);
        vector
    };
    free.into_iter().map(vector).collect()
}

/// Terms of the series of [`close`]. More than two are for chains of controlled sources.
const ORDERS: usize = 6;

/// Set the currents of the inductors that close loops. Returns the number of linear solutions.
///
/// In a linear circuit, the steady state after the sources have risen from zero in any way, and
/// otherwise in a way near this state, is the limit of the
/// transform `x(p)` for `p = 0`, where a change is a factor `p`. For currents that the opened
/// circuit gets, its unknowns are a series in `p`: each term is the response to the voltages of
/// the inductors and to the currents of the capacitors by the term before. The voltage across
/// each inductor that closes a loop, less the change of its flux, is such a series as well, and
/// has to be zero. Where no current changes the first terms of a combination, as in a loop of
/// ideal sources, the next terms count: these are the fluxes.
fn close<D: Model<2>, P: Model<3>>(
    circuit: &Circuit,
    start: &mut Session<'_, '_, D, P>,
    closing: &[Closing],
    given: &[(usize, f64)],
) -> Result<usize, NonlinearError> {
    /// Solutions after which the currents have to be right. Linear circuits need two.
    const ATTEMPTS: usize = 30;
    /// Last change of the currents over the largest of them, and the least one in ampere.
    const SMALL: [f64; 2] = [1e-10, 1e-15];
    let branches: Vec<Option<usize>> = circuit
        .parts
        .iter()
        .scan(0, |next, part| {
            let branch = circuit.voltage_output(part).then_some(*next);
            *next += usize::from(branch.is_some());
            Some(branch)
        })
        .collect();
    let mutuals: Vec<_> = circuit.mutuals().collect();
    let free: Vec<&Closing> = closing
        .iter()
        .filter(|closing| closing.given.is_none())
        .collect();
    let nodes = start.system.node_count();
    // Voltages and currents of the parts in the last response.
    let response = |start: &Session<'_, '_, D, P>| -> [Vec<f64>; 2] {
        let current = |branch: &Option<usize>| {
            branch.map_or(0., |branch| {
                let unit = start.system.sources[branch].current_unit.into_base();
                start.step[nodes + branch] * unit
            })
        };
        [
            start.step[..nodes].to_vec(),
            branches.iter().map(current).collect(),
        ]
    };
    // The series of each free inductor for the first term of the unknowns, and the size of the
    // voltages and fluxes of each order, whose rounding is in the terms.
    let series = |start: &mut Session<'_, '_, D, P>, [volts, amperes]: [Vec<f64>; 2]| {
        let mut state = [volts, amperes];
        let mut own = vec![0.; circuit.parts.len()];
        let mut terms: Vec<[f64; ORDERS]> = vec![[0.; ORDERS]; free.len()];
        let mut sizes = [0.; ORDERS];
        for order in 0..ORDERS {
            sizes[order] = state[0]
                .iter()
                .chain(&own)
                .fold(0_f64, |most, x| most.max(x.abs()));
            for (terms, closing) in terms.iter_mut().zip(&free) {
                let part = &circuit.parts[closing.part];
                let volts = state[0][part.positive] - state[0][part.negative];
                terms[order] = volts - own[closing.part];
            }
            own.fill(0.);
            for (at, part) in circuit.parts.iter().enumerate() {
                if let Element::Inductor { henries } = part.element {
                    own[at] = henries.into_base() * state[1][at];
                }
            }
            for ([a, b], henries) in &mutuals {
                own[*a] += henries * state[1][*b];
                own[*b] += henries * state[1][*a];
            }
            start.respond_all(
                |leave| {
                    for part in &circuit.parts {
                        if let Element::Capacitor { farads } = part.element {
                            let volts = state[0][part.positive] - state[0][part.negative];
                            let charge = farads.into_base() * volts;
                            leave(part.positive, charge);
                            leave(part.negative, -charge);
                        }
                    }
                },
                |add| {
                    for (at, branch) in branches.iter().enumerate() {
                        let closes = closing.iter().any(|closing| closing.part == at);
                        if let (Some(branch), false) = (branch, closes) {
                            add(*branch, own[at]);
                        }
                    }
                },
            );
            state = response(start);
            for &(at, _) in given {
                state[1][at] = 0.;
            }
        }
        (terms, sizes)
    };
    let mut used = 0;
    for _ in 0..ATTEMPTS {
        start.tangent()?;
        // For each order the changes for one ampere in each free inductor, and the value.
        let mut rows: Vec<Vec<Vec<f64>>> = vec![vec![Vec::new(); ORDERS]; free.len()];
        let mut push = |terms: Vec<[f64; ORDERS]>| {
            for (row, terms) in rows.iter_mut().zip(terms) {
                row.iter_mut().zip(terms).for_each(|(row, x)| row.push(x));
            }
        };
        // Responses without any voltage leave the rounding of 0.1 ohm.
        let mut sizes = [0_f64; ORDERS];
        sizes[0] = 0.1;
        for closing in &free {
            let [from, to] = closing.nodes;
            start.respond(|leave| {
                leave(from, 1.);
                leave(to, -1.);
            });
            let mut state = response(start);
            for &(at, _) in given {
                state[1][at] = 0.;
            }
            let (terms, parts) = series(start, state);
            push(terms);
            for (most, size) in sizes.iter_mut().zip(parts) {
                *most = most.max(size);
            }
        }
        let probes = &start.point.linear.probes;
        let volts: Vec<f64> = probes.volts.iter().map(|(_, v)| v.into_base()).collect();
        let mut amperes: Vec<f64> = probes.amperes.iter().map(|(_, i)| i.into_base()).collect();
        for &(at, value) in given {
            amperes[at] = value;
        }
        let largest = volts.iter().fold(1_f64, |most, v| most.max(v.abs()));
        let (terms, parts) = series(start, [volts, amperes]);
        push(terms);
        let mut limits = parts.map(|size| 1e-9 * size);
        limits[0] = 1e-9 * largest;
        let changes = match leading(rows, &sizes, &limits) {
            Ok(changes) => changes,
            Err((row, held)) => {
                let name = circuit.part_names.get(free[row].part);
                let reason = match held {
                    Some(volts) => format!(
                        "a source holds {volts:e} V across this inductor at the start, so its \
                         current has no steady value"
                    ),
                    None => "the sources leave its current at the start open".into(),
                };
                return Err(NonlinearError::Source(format!(
                    "{name}: {reason}; give one with .ic I({name})=..."
                )));
            }
        };
        let values = start.values.as_mut().expect("values for time zero");
        let mut most = SMALL[1];
        for (closing, change) in free.iter().zip(&changes) {
            if let Element::Current { amperes } = &mut values.0.parts[closing.source].element {
                *amperes -= ElectricCurrent::from_base(*change);
                most = most.max(SMALL[0] * amperes.into_base().abs());
            }
        }
        let settled = changes.iter().all(|change| change.abs() <= most);
        start.refresh_sources()?;
        start.run(None)?;
        used += start.point.linear.iterations;
        if settled {
            return Ok(used);
        }
    }
    Err(NonlinearError::Convergence { iterations: used })
}

/// The unknowns `x` for which the sum over `k` of `p^k (A_k x - b_k)` is zero in the limit of
/// `p = 0`. Each row holds the coefficients and the value of each order, in which everything went up to `sizes`.
///
/// A combination of rows whose first terms cancel says nothing at this order, and gives its
/// place to its next terms. Returns a row whose combination has a value beyond its limit without
/// coefficients, with that value if it is a voltage, or one that leaves the unknowns open.
fn leading(
    mut rows: Vec<Vec<Vec<f64>>>,
    sizes: &[f64; ORDERS],
    limits: &[f64; ORDERS],
) -> Result<Vec<f64>, (usize, Option<f64>)> {
    /// Size of a coefficient that is the rounding of larger ones.
    const ROUNDING: f64 = 1e-11;
    let count = rows.len();
    let mut orders = vec![0; count];
    // Largest coefficient that went into the first terms of a row.
    let mut before: Vec<f64> = vec![sizes[0]; count];
    // Places of the rows whose first terms are independent, with the column that each one owns.
    let mut owned: Vec<Option<usize>> = vec![None; count];
    for at in 0..count {
        loop {
            // Take the columns of the other rows out of this one.
            for other in 0..count {
                let Some(column) = owned[other].filter(|_| other != at) else {
                    continue;
                };
                let factor = rows[at][0][column] / rows[other][0][column];
                if factor == 0. {
                    continue;
                }
                let own = rows[other].clone();
                before[at] = before[at].max(factor.abs() * before[other]);
                let length = rows[at].len().min(own.len());
                rows[at].truncate(length);
                for (terms, own) in rows[at].iter_mut().zip(&own) {
                    terms
                        .iter_mut()
                        .zip(own)
                        .for_each(|(x, own)| *x -= factor * own);
                }
                rows[at][0][column] = 0.;
            }
            let first = &rows[at][0];
            let places = first[..count].iter().map(|x| x.abs()).enumerate();
            let best = places.max_by(|a, b| a.1.total_cmp(&b.1));
            if let Some((column, _)) = best.filter(|best| best.1 > ROUNDING * before[at]) {
                owned[at] = Some(column);
                break;
            }
            let value = first[count];
            if value.is_nan() || value.abs() > limits[orders[at]] {
                return Err((at, (orders[at] == 0).then_some(value)));
            }
            orders[at] += 1;
            if rows[at].len() == 1 {
                return Err((at, None));
            }
            rows[at].remove(0);
            before[at] = sizes[orders[at]];
        }
        // Keep the column of the new row out of those before.
        let Some(column) = owned[at] else { continue };
        for other in 0..at {
            let factor = rows[other][0][column] / rows[at][0][column];
            if factor != 0. {
                let own = rows[at].clone();
                before[other] = before[other].max(factor.abs() * before[at]);
                let length = rows[other].len().min(own.len());
                rows[other].truncate(length);
                for (terms, own) in rows[other].iter_mut().zip(&own) {
                    terms
                        .iter_mut()
                        .zip(own)
                        .for_each(|(x, own)| *x -= factor * own);
                }
                rows[other][0][column] = 0.;
            }
        }
    }
    let first = rows.into_iter().map(|row| row.into_iter().next());
    eliminate(first.collect::<Option<_>>().ok_or((0, None))?).ok_or((0, None))
}

/// Solution of a few equations whose right-hand sides end the rows.
fn eliminate(mut rows: Vec<Vec<f64>>) -> Option<Vec<f64>> {
    let count = rows.len();
    for row in &mut rows {
        let size = row[..count].iter().fold(0_f64, |most, x| most.max(x.abs()));
        if !size.is_finite() || size == 0. {
            return None;
        }
        row.iter_mut().for_each(|x| *x /= size);
    }
    for pivot in 0..count {
        let size = |row: &usize| rows[*row][pivot].abs();
        let best = (pivot..count).max_by(|a, b| size(a).total_cmp(&size(b)))?;
        if rows[best][pivot].abs() < 1e-11 {
            return None;
        }
        rows.swap(pivot, best);
        let own = rows[pivot].clone();
        for (at, row) in rows.iter_mut().enumerate() {
            if at != pivot {
                let factor = row[pivot] / own[pivot];
                row.iter_mut()
                    .zip(&own)
                    .for_each(|(x, own)| *x -= factor * own);
            }
        }
    }
    let solved = rows.iter().enumerate();
    Some(solved.map(|(at, row)| row[count] / row[at]).collect())
}

/// Inductors with a current of their own in `ic`.
fn inductor_currents(
    circuit: &Circuit,
    ic: &InitialConditions,
) -> Result<Vec<(usize, f64)>, NonlinearError> {
    let given = ic.inductor_currents.iter();
    let given = given.map(|(name, current)| (name, current.into_base()));
    given_parts(circuit, given, ["an", "inductor"], |element| {
        matches!(element, Element::Inductor { .. })
    })
}

/// Places and values of the parts in `given`, which have to be of the kind `is`.
fn given_parts<'a>(
    circuit: &Circuit,
    given: impl Iterator<Item = (&'a String, f64)>,
    [article, kind]: [&str; 2],
    is: impl Fn(&Element) -> bool,
) -> Result<Vec<(usize, f64)>, NonlinearError> {
    let mut given = given.peekable();
    if given.peek().is_none() {
        return Ok(Vec::new());
    }
    // The first of two parts with one name, as where it is looked up alone.
    let parts = (0..circuit.parts.len()).rev();
    let places = parts.map(|part| (Folded(circuit.part_names.get(part)), part));
    let places: HashMap<_, _> = places.collect();
    let place = |(name, value): (&String, f64)| {
        let Some(&part) = places.get(&Folded(name)) else {
            let message = format!("{name}: no such {kind} for .ic");
            return Err(NonlinearError::Source(message));
        };
        if !is(&circuit.parts[part].element) {
            let message = format!("{name}: element is not {article} {kind} for .ic");
            return Err(NonlinearError::Source(message));
        }
        if !value.is_finite() {
            return Err(MnaError::InvalidOptions.into());
        }
        Ok((part, value))
    };
    given.map(place).collect()
}

/// A run that starts from the charges and currents in `ic` and from zero for all others.
fn run_uncharged<S: Record>(
    net: &NonlinearCircuit<'_>,
    spec: TranSpec,
    ic: &InitialConditions,
    options: NewtonOptions,
    accuracy: TransientAccuracy,
    signals: Option<&[&TranSignal]>,
    pilot: Option<Pilot<'_>>,
) -> Result<TransientRun<S>, NonlinearError> {
    let spec = checked(spec)?;
    let accuracy = accuracy.validate()?;
    let circuit = &net.net.circuit;
    let mut volts = vec![0.; circuit.names.len()];
    let mut known = vec![false; volts.len()];
    for (name, voltage) in &ic.node_voltages {
        let node = ic_node(&circuit.names, name)?;
        volts[node] = voltage.into_base();
        known[node] = true;
        if !volts[node].is_finite() {
            return Err(MnaError::InvalidOptions.into());
        }
    }
    let mut amperes = vec![0.; circuit.parts.len()];
    for (part, value) in inductor_currents(circuit, ic)? {
        amperes[part] = value;
    }
    let given = ic.capacitor_voltages.iter();
    let given = given.map(|(name, voltage)| (name, voltage.into_base()));
    let charged = given_parts(circuit, given, ["a", "capacitor"], |element| {
        matches!(element, Element::Capacitor { .. })
    })?;
    let (open, _) = net
        .net
        .open(&vec![0.; volts.len()])
        .ok_or(MnaError::Arithmetic)?;
    // The charges behind the series resistances of a device belong to the voltages at its leads.
    volts.resize(open.circuit.names.len(), 0.);
    known.resize(volts.len(), false);
    let mut leads = open.inner.clone();
    for plugin in &open.plugins {
        leads.extend(plugin.inner().ok_or(MnaError::Arithmetic)?);
    }
    for [inner, outer] in leads {
        if !known[inner] {
            volts[inner] = volts[outer];
        }
    }
    run_from_open_state(
        circuit,
        open,
        &volts,
        &amperes,
        0,
        Some(&charged),
        spec,
        options,
        accuracy,
        signals,
        pilot,
        None,
    )
}

/// Place of a node with a voltage in `.ic`.
fn ic_node(names: &Names, name: &str) -> Result<usize, NonlinearError> {
    if name == "0" || name.eq_ignore_ascii_case("gnd") {
        let message = "cannot specify .ic voltage on ground node";
        return Err(NonlinearError::Source(message.into()));
    }
    let node = names.iter().position(|n| n.eq_ignore_ascii_case(name));
    node.ok_or_else(|| NonlinearError::Source(format!("{name}: no such node for .ic")))
}

/// A run with a controller, from the operating point or from initial conditions.
pub(super) fn run_controlled(
    net: &NonlinearCircuit<'_>,
    spec: TranSpec,
    ic: &InitialConditions,
    options: NewtonOptions,
    accuracy: TransientAccuracy,
    control: Control<'_>,
) -> Result<Transient, NonlinearError> {
    let signals: Option<Vec<_>> = control.signals.map(|signals| signals.iter().collect());
    let pilot = Pilot::new(&net.net.circuit, control)?;
    run_with_ic(
        net,
        spec,
        ic,
        options,
        accuracy,
        signals.as_deref(),
        Some(pilot),
    )
}

/// Run a transient analysis starting from explicit `.ic` node voltages and inductor currents.
pub(super) fn run_with_ic<S: Record>(
    net: &NonlinearCircuit<'_>,
    spec: TranSpec,
    ic: &InitialConditions,
    options: NewtonOptions,
    accuracy: TransientAccuracy,
    signals: Option<&[&TranSignal]>,
    pilot: Option<Pilot<'_>>,
) -> Result<TransientRun<S>, NonlinearError> {
    if ic.is_empty() {
        return start(net, spec, options, accuracy, signals, pilot, None);
    }
    if ic.no_operating_point {
        return run_uncharged(net, spec, ic, options, accuracy, signals, pilot);
    }
    if let Some((name, _)) = ic.capacitor_voltages.first() {
        let message = format!("{name}: its initial voltage needs a run without operating point");
        return Err(NonlinearError::Source(message));
    }
    let spec = checked(spec)?;
    let accuracy_arr = accuracy.validate()?;
    let circuit = &net.net.circuit;
    let defaults = Defaults {
        edge: spec.step,
        span: spec.stop,
    };

    let inductor_overrides = inductor_currents(circuit, ic)?;
    // First compute a baseline DC operating point to obtain the opened network topology.
    let base = rest(net, circuit, &inductor_overrides, defaults, options)?;
    let kept = inductor_overrides.iter().all(|&(at, value)| {
        let error = (base.amperes[at] - value).abs();
        error <= 1e-9 * value.abs() + 1e-15
    });
    let mut base_amps = base.amperes;
    for &(at, value) in &inductor_overrides {
        base_amps[at] = value;
    }
    let (open, open_volts) = net.net.open(&base.volts).ok_or(MnaError::Arithmetic)?;

    // Resolve `.ic` node voltage clamps, avoiding conflicts with ideal voltage sources.
    let n_nodes = open.circuit.names.len();
    let mut uf: Vec<usize> = (0..n_nodes).collect();
    fn uf_find(uf: &mut [usize], mut x: usize) -> usize {
        while uf[x] != x {
            uf[x] = uf[uf[x]];
            x = uf[x];
        }
        x
    }
    let uf_union = |uf: &mut [usize], a: usize, b: usize| {
        let ra = uf_find(uf, a);
        let rb = uf_find(uf, b);
        if ra != rb {
            if ra == 0 {
                uf[rb] = 0;
            } else {
                uf[ra] = rb;
            }
        }
    };
    for part in &open.circuit.parts {
        let constrains_voltage = match part.element {
            Element::Voltage { .. } => true,
            Element::Controlled(idx) => matches!(
                open.circuit.controlled[idx],
                Controlled::VoltageGain(..) | Controlled::Transresistance(..)
            ),
            _ => false,
        };
        if constrains_voltage {
            uf_union(&mut uf, part.positive, part.negative);
        }
    }
    let mut clamps = Vec::new();
    let mut clamped_targets = Vec::new();
    for (name, voltage) in &ic.node_voltages {
        let node_idx = ic_node(&open.circuit.names, name)?;
        let val = voltage.into_base();
        if !val.is_finite() {
            return Err(MnaError::InvalidOptions.into());
        }
        let root = uf_find(&mut uf, node_idx);
        if root != 0 {
            uf_union(&mut uf, 0, node_idx);
            clamps.push((node_idx, val));
        }
        clamped_targets.push((node_idx, val, name.clone()));
    }

    let clamped = solve_clamped_open_state(
        circuit,
        &open,
        &clamps,
        &inductor_overrides,
        defaults,
        options,
        &open_volts,
        &base_amps,
    );
    let (init_volts, init_amps, ic_iters) = match clamped {
        // A loop with a source that senses it can already have been opened at these currents.
        Err(_) if clamps.is_empty() && kept => (open_volts.clone(), base_amps.clone(), 0),
        result => result?,
    };

    for (node_idx, target_v, name) in clamped_targets {
        if (init_volts[node_idx] - target_v).abs() > 1e-5 {
            return Err(NonlinearError::Source(format!(
                "{name}: initial condition could not be enforced"
            )));
        }
    }

    run_from_open_state(
        circuit,
        open,
        &init_volts,
        &init_amps,
        base.iterations + ic_iters,
        None,
        spec,
        options,
        accuracy_arr,
        signals,
        pilot,
        None,
    )
}

/// A number for each edge, which two edges share if a loop without repeated nodes leads through
/// both: the biconnected parts of the graph.
fn blocks(nodes: usize, edges: &[[usize; 2]]) -> Vec<usize> {
    let mut beside: Vec<Vec<usize>> = vec![Vec::new(); nodes];
    for (edge, ends) in edges.iter().enumerate() {
        ends.iter().for_each(|end| beside[*end].push(edge));
    }
    let mut blocks = vec![usize::MAX; edges.len()];
    let mut count = 0;
    // Order in which a walk reaches the nodes, from one, and the least order that the part of
    // the walk behind a node comes back to.
    let (mut order, mut least) = (vec![0; nodes], vec![0; nodes]);
    let mut reached = 0;
    let mut open: Vec<usize> = Vec::new();
    for root in 0..nodes {
        if order[root] != 0 {
            continue;
        }
        reached += 1;
        (order[root], least[root]) = (reached, reached);
        // Nodes of the walk with the edge that led there and the next edge to follow.
        let mut walk = vec![(root, usize::MAX, 0)];
        while let Some((node, from, next)) = walk.last_mut() {
            let (node, from) = (*node, *from);
            if let Some(&edge) = beside[node].get(*next) {
                *next += 1;
                let other = edges[edge][0] + edges[edge][1] - node;
                if edge == from || other == node {
                    continue;
                }
                if order[other] == 0 {
                    reached += 1;
                    (order[other], least[other]) = (reached, reached);
                    open.push(edge);
                    walk.push((other, edge, 0));
                } else if order[other] < order[node] {
                    open.push(edge);
                    least[node] = least[node].min(order[other]);
                }
                continue;
            }
            walk.pop();
            if let Some((before, ..)) = walk.last() {
                least[*before] = least[*before].min(least[node]);
                if least[node] >= order[*before] {
                    while let Some(edge) = open.pop() {
                        blocks[edge] = count;
                        if edge == from {
                            break;
                        }
                    }
                    count += 1;
                }
            }
        }
    }
    blocks
}

/// Solve a KCL/KVL-consistent `t = 0` state on `open` with prescribed voltage clamps
/// (added as temporary ideal voltage sources) and prescribed inductor currents (temporarily
/// replacing each inductor with an independent current source).
#[allow(clippy::too_many_arguments)]
fn solve_clamped_open_state(
    orig_circuit: &Circuit,
    open: &super::circuit::Open<'_>,
    clamps: &[(usize, f64)],
    inductor_currents: &[(usize, f64)],
    defaults: Defaults,
    options: NewtonOptions,
    open_volts: &[f64],
    base_amps: &[f64],
) -> Result<(Vec<f64>, Vec<f64>, usize), NonlinearError> {
    let orig_nodes = open.circuit.names.len();
    let orig_parts = open.circuit.parts.len();
    let mut clamped_circuit = Circuit {
        names: open.circuit.names.clone(),
        part_names: open.circuit.part_names.clone(),
        ..open.circuit.values()
    };
    // Apply t = 0 waveforms from the original circuit (open.circuit.values() clears waveforms).
    for wave in &mut Wave::of(orig_circuit) {
        wave.apply(&mut clamped_circuit, 0., defaults);
    }
    // Replace only inductors that have an explicit `.ic I(L)` or would close a voltage-source
    // loop with existing voltage sources / `.ic` node clamps. Keeping non-loop un-overridden
    // inductors as DC shorts avoids making internal nodes of series inductors singular.
    let mut ind_map = vec![None; orig_parts];
    for &(part_idx, val) in inductor_currents {
        if part_idx < orig_parts {
            ind_map[part_idx] = Some(val);
        }
    }
    let mut uf: Vec<usize> = (0..orig_nodes).collect();
    fn uf_find(uf: &mut [usize], mut x: usize) -> usize {
        while uf[x] != x {
            uf[x] = uf[uf[x]];
            x = uf[x];
        }
        x
    }
    let uf_union = |uf: &mut [usize], a: usize, b: usize| {
        let ra = uf_find(uf, a);
        let rb = uf_find(uf, b);
        if ra != rb {
            if ra == 0 {
                uf[rb] = 0;
            } else {
                uf[ra] = rb;
            }
        }
    };
    for part in &clamped_circuit.parts {
        let constrains_voltage = match part.element {
            Element::Voltage { .. } => true,
            Element::Controlled(idx) => matches!(
                clamped_circuit.controlled[idx],
                Controlled::VoltageGain(..) | Controlled::Transresistance(..)
            ),
            _ => false,
        };
        if constrains_voltage {
            uf_union(&mut uf, part.positive, part.negative);
        }
    }
    for &(node, _) in clamps {
        if node != 0 && node < orig_nodes {
            uf_union(&mut uf, 0, node);
        }
    }

    let mut replaced = vec![false; orig_parts];
    for (idx, part) in clamped_circuit.parts.iter().enumerate() {
        if matches!(part.element, Element::Inductor { .. }) && ind_map[idx].is_some() {
            replaced[idx] = true;
        }
    }
    for (idx, part) in clamped_circuit.parts.iter().enumerate() {
        if matches!(part.element, Element::Inductor { .. }) && !replaced[idx] {
            if uf_find(&mut uf, part.positive) == uf_find(&mut uf, part.negative) {
                replaced[idx] = true;
            } else {
                uf_union(&mut uf, part.positive, part.negative);
            }
        }
    }

    for (idx, part) in clamped_circuit.parts.iter_mut().enumerate() {
        if replaced[idx] {
            let i_val = ind_map[idx].unwrap_or_else(|| base_amps.get(idx).copied().unwrap_or(0.));
            part.element = Element::Current {
                amperes: ElectricCurrent::from_base(i_val),
            };
        }
    }

    // Detect DC-floating connected components (single nodes or multi-node islands) created by
    // replacing series inductors with current sources (e.g., two series inductors with `.ic I(L)`
    // directly joined or separated by resistors/nonlinear devices).
    let mut dc_uf: Vec<usize> = (0..orig_nodes).collect();
    for part in &clamped_circuit.parts {
        let gives_path = match part.element {
            Element::Resistor { .. } | Element::Voltage { .. } | Element::Inductor { .. } => true,
            Element::Controlled(idx) => matches!(
                clamped_circuit.controlled[idx],
                Controlled::VoltageGain(..) | Controlled::Transresistance(..)
            ),
            _ => false,
        };
        if gives_path {
            uf_union(&mut dc_uf, part.positive, part.negative);
        }
    }
    for &(node, _) in clamps {
        if node < orig_nodes {
            uf_union(&mut dc_uf, 0, node);
        }
    }
    for [a, b] in open.paths() {
        if a < orig_nodes && b < orig_nodes {
            uf_union(&mut dc_uf, a, b);
        }
    }

    let mut touched_by_replaced = vec![false; orig_nodes];
    for (idx, part) in clamped_circuit.parts.iter().enumerate() {
        if replaced[idx] {
            touched_by_replaced[part.positive] = true;
            touched_by_replaced[part.negative] = true;
        }
    }

    let mut comp_root = vec![0usize; orig_nodes];
    let mut floating_comps: std::collections::BTreeMap<usize, Vec<usize>> =
        std::collections::BTreeMap::new();
    for (node, slot) in comp_root.iter_mut().enumerate().skip(1) {
        let r = uf_find(&mut dc_uf, node);
        *slot = r;
        if r != 0 {
            floating_comps.entry(r).or_default().push(node);
        }
    }

    let mut pin_floating = Vec::new();
    for (root, comp_nodes) in floating_comps {
        if !comp_nodes.iter().any(|&n| touched_by_replaced[n]) {
            continue;
        }
        let in_comp = |n: usize| n < orig_nodes && comp_root[n] == root;
        let has_boundary_cap_or_active = clamped_circuit.parts.iter().any(|part| {
            let crosses = in_comp(part.positive) != in_comp(part.negative);
            if !crosses {
                return false;
            }
            match part.element {
                Element::Capacitor { .. } => true,
                Element::Controlled(idx) => matches!(
                    clamped_circuit.controlled[idx],
                    Controlled::CurrentGain(..) | Controlled::Transconductance(..)
                ),
                _ => false,
            }
        }) || open.stores().any(|[a, b]| in_comp(a) != in_comp(b));

        if !has_boundary_cap_or_active {
            let mut net_out = 0.0_f64;
            let mut max_abs = 0.0_f64;
            for part in &clamped_circuit.parts {
                if let Element::Current { amperes } = part.element {
                    let pos_in = in_comp(part.positive);
                    let neg_in = in_comp(part.negative);
                    if pos_in != neg_in {
                        let i = amperes.into_base();
                        if pos_in {
                            net_out += i;
                        } else {
                            net_out -= i;
                        }
                        max_abs = max_abs.max(i.abs());
                    }
                }
            }
            if net_out.abs() > 1e-9 * max_abs.max(1.0) {
                return Err(NonlinearError::Source(format!(
                    "{}: conflicting .ic inductor currents violate KCL",
                    open.circuit.names.get(comp_nodes[0])
                )));
            }
        }
        // Pin one anchor node per balanced/capacitor-backed floating island to its base DC
        // potential so the island has a ground reference without over-constraining internal drops.
        let anchor = comp_nodes[0];
        pin_floating.push((anchor, open_volts.get(anchor).copied().unwrap_or(0.0)));
    }

    // Add ideal voltage clamps from each clamped (or balanced floating) node to ground (0).
    for &(node, volts) in clamps.iter().chain(&pin_floating) {
        if node != 0 && node < orig_nodes {
            clamped_circuit.part_names.push("", "#ic");
            clamped_circuit.parts.push(Part {
                positive: node,
                negative: 0,
                element: Element::Voltage {
                    volts: ElectricPotential::from_base(volts),
                },
                waveform: None,
            });
        }
    }
    // The loops of which no clamp is a part keep their fluxes at zero, whatever the clamps do to
    // the current that they share. An inductor in a loop with a clamp keeps its current.
    let mut edges: Vec<[usize; 2]> = Vec::new();
    let mut places = vec![None; orig_parts];
    for (idx, part) in open.circuit.parts.iter().enumerate() {
        if open.circuit.voltage_output(part) && ind_map[idx].is_none() {
            places[idx] = Some(edges.len());
            edges.push([part.positive, part.negative]);
        }
    }
    let wires = edges.len();
    edges.extend(clamps.iter().map(|(node, _)| [*node, 0]));
    let blocks = blocks(orig_nodes, &edges);
    let clamped = |idx: usize| {
        places[idx].is_some_and(|place: usize| blocks[wires..].contains(&blocks[place]))
    };
    let mut closing = Vec::new();
    for idx in (0..orig_parts).filter(|idx| replaced[*idx]) {
        let part = clamped_circuit.parts[idx];
        let Element::Current { amperes } = part.element else {
            unreachable!("replaced by a current source")
        };
        let fixed = ind_map[idx].is_some() || clamped(idx);
        let label = open.circuit.part_names.get(idx);
        let given = fixed.then_some(amperes.into_base());
        closing.push(Closing::open(
            &mut clamped_circuit,
            idx,
            label,
            given,
            amperes,
        ));
    }
    let given: Vec<(usize, f64)> = closing
        .iter()
        .filter_map(|closing| Some((closing.part, closing.given?)))
        .collect();
    let clamped_open = open.with_circuit(clamped_circuit);
    let mut session = Session::new(&clamped_open, options, None)?;
    let sums = vec![CurrentSum::default(); clamped_open.circuit.names.len()];
    session.values = Some((clamped_open.circuit.values(), sums));
    session.refresh_sources()?;
    session.run(None)?;
    let mut iterations = session.point.linear.iterations;
    if closing.iter().any(|closing| closing.given.is_none()) {
        iterations += close(&open.circuit, &mut session, &closing, &given)?;
    }
    let probes = &session.point.linear.probes;
    let volts = probes.volts.iter().take(orig_nodes);
    let amps = probes.amperes.iter().take(orig_parts);
    Ok((
        volts.map(|(_, v)| v.into_base()).collect(),
        amps.map(|(_, i)| i.into_base()).collect(),
        iterations,
    ))
}

/// Integrate an already-opened network from explicit initial node potentials and part currents.
///
/// With `charged` these are not a solution of the circuit but only give the charges, those of the
/// capacitors in `charged` apart, and the fluxes. Lines and n-ports are then without waves.
#[allow(clippy::too_many_arguments)]
fn run_from_open_state<S: Record>(
    orig_circuit: &Circuit,
    mut open: super::circuit::Open<'_>,
    init_volts: &[f64],
    init_amperes: &[f64],
    init_newton_iterations: usize,
    charged: Option<&[(usize, f64)]>,
    spec: Seconds,
    options: NewtonOptions,
    accuracy: [f64; 3],
    signals: Option<&[&TranSignal]>,
    pilot: Option<Pilot<'_>>,
    end: Option<&mut [Vec<f64>; 2]>,
) -> Result<TransientRun<S>, NonlinearError> {
    let defaults = Defaults {
        edge: spec.step,
        span: spec.stop,
    };
    let waves = Wave::of(orig_circuit);
    let mut longest = longest(spec);
    for line in &open.tlines {
        let td = line.spec.flight_time().into_base();
        if td > 0.0 {
            longest = longest.min(0.5 * td);
        }
    }
    strip_tline_dc_placeholders(&mut open.circuit, &open.tlines);
    let rate0 = RATE / longest;
    let still = charged.map(|_| [vec![0.; init_volts.len()], vec![0.; init_amperes.len()]]);
    let [past_volts, past_amperes] = match &still {
        Some([volts, amperes]) => [&volts[..], &amperes[..]],
        None => [init_volts, init_amperes],
    };
    let lines = attach_tlines(
        &mut open.circuit,
        &open.tlines,
        past_volts,
        past_amperes,
        rate0,
        spec.step,
        spec.stop,
    )?;
    let mut nports = Vec::with_capacity(open.nports.len());
    for placed in &open.nports {
        let comp = NPortCompanion::new(placed, past_volts)?;
        comp.apply_stage(&mut open.circuit, rate0, 2, 0.0);
        nports.push(comp);
    }
    give_currents(&mut open);
    let stores = store(&mut open.circuit, rate0)?;
    let state = [init_volts, init_amperes];
    let mut course = Integrator::new(
        &open, stores, lines, nports, waves, state, spec, options, accuracy,
    )?;
    course.stats.newton_iterations += init_newton_iterations;
    course.fresh = charged.is_some();
    for &(part, volts) in charged.unwrap_or_default() {
        let store = course.stores.iter().position(|store| store.part == part);
        if let Some(k) = store
            && let Size::Capacitor(farads) = course.stores[k].size
        {
            course.charge[0][k] = farads.into_base() * volts;
        }
    }
    if pilot.is_some() {
        // The comparators see the currents of sources at the start too.
        let nodes = course.session.system.node_count();
        for (at, source) in course.session.system.sources.iter().enumerate() {
            let unit = source.current_unit.into_base();
            course.volts[0][nodes + at] = init_amperes[source.part] / unit;
        }
    }
    course.pilot = pilot.map(Pilot::shorter);

    let probes = Probes::watching(orig_circuit, signals);
    // First-step factorization needs temporary space. Defer reserving the run
    // until the first report after zero. The original state is immutable and
    // still gives the pre-jump values, even after the integrator advances.
    let begin = || -> Result<S, MnaError> {
        let mut rows = S::prepare(&probes, spec)?;
        if spec.start == 0. && charged.is_none() {
            let currents = probes.parts.iter().map(|&part| init_amperes[part]);
            rows.record(&probes, 0., init_volts.iter().copied(), currents)?;
        }
        Ok(rows)
    };
    let mut samples = None;
    let mut take = |at: f64, jump: bool, course: &mut Integrator| {
        if at >= spec.start - LEAST * longest {
            let rows = match &mut samples {
                Some(rows) => rows,
                None => samples.insert(begin()?),
            };
            course.sample(&probes, at, jump, rows)?;
        }
        Ok(())
    };
    let owed = course.follow(orig_circuit, spec, defaults, &mut take)?;
    let back = if let Some(at) = owed {
        course
            .restart(at, longest, true)
            .map_err(|e| NonlinearError::Instant(Time::from_base(at), Box::new(e)))?;
        take(at, true, &mut course)?;
        course.resolved
    } else {
        false
    };
    // Only resumable runs need terminal values for the internal nodes.
    if let Some([volts, amperes]) = end {
        let line = |second: f64, last: f64| {
            if back { line_back(second, last) } else { last }
        };
        volts.extend(
            course.second[0]
                .iter()
                .zip(&course.volts[0])
                .take(init_volts.len())
                .map(|(&second, &last)| line(second, last)),
        );
        amperes.resize(init_amperes.len(), 0.);
        let mut current = course.currents();
        for &part in &probes.parts {
            amperes[part] = line(course.second[1][part], current(part));
        }
    }
    let samples = match samples {
        Some(rows) => rows,
        None => begin()?,
    };
    let run = TransientRun {
        step: Time::from_base(longest),
        samples,
        residual_amperes: course.worst.0,
        residual_volts: course.worst.1,
        stats: course.stats,
    };
    Ok(run)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two loops that share a node are two blocks, parallel edges are one.
    #[test]
    fn blocks_are_the_sets_of_loops() {
        let edges = [
            [0, 1],
            [1, 2],
            [2, 0],
            [2, 3],
            [3, 4],
            [3, 4],
            [5, 5],
            [4, 3],
            [6, 0],
            [7, 0],
            [0, 7],
        ];
        let found = blocks(8, &edges);
        let same = |a: usize, b: usize| found[a] == found[b];
        assert!(same(0, 1) && same(1, 2) && same(4, 5) && same(5, 7) && same(9, 10));
        for (a, b) in [(2, 3), (3, 4), (0, 8), (8, 9), (6, 0), (0, 9)] {
            assert!(!same(a, b), "{a} {b}");
        }
    }

    /// Every edge of a long pulse train is a target, up to one at the last output.
    #[test]
    fn no_corner_is_left_out() {
        let deck = "V1 a 0 PULSE(0 1 0 100n 100n 400n 1u)\nR1 a 0 1\n.tran 1m 60m";
        let circuit = crate::parse(deck).unwrap();
        let spec = circuit.tran.unwrap().seconds();
        let defaults = Defaults {
            edge: spec.step,
            span: spec.stop,
        };
        let (mut corners, mut outputs, mut before) = (0, 0, 0.);
        for target in Targets::new(&circuit, spec, defaults, 1e-12).unwrap() {
            assert!(target.at > before && !target.jump);
            before = target.at;
            corners += usize::from(target.corner);
            outputs += usize::from(target.output);
        }
        assert_eq!((corners, outputs), (4 * 60_000, 60));
        assert_eq!(before, 60e-3);
    }

    #[test]
    fn r18k_2_asymmetric_link_conductance_and_through_share_avoid_spurious_overflow_and_underflow()
    {
        // 1. ri = 1e-155, rj = 1e100, rate = 1e-200 -> true G = 1.0 / 1e-255 = 1e255 (finite!)
        let link_lo_hi = Link {
            store: 1,
            henries: 0.0,
            factor: 1.0,
            roots: [1e-155, 1e100],
            share: 0.,
            law: Some(0),
        };
        let g1 = link_lo_hi.conductance(1e-200);
        assert!(
            g1.is_finite() && (g1 - 1e255).abs() / 1e255 < 1e-12,
            "spurious overflow in Link::conductance: got {g1:e}, expected 1e255"
        );

        // 2. ri = 1e100, rj = 1e-155, rate = 1e250 -> true G = 1.0 / 1e195 = 1e-195 (non-zero!)
        let link_hi_lo = Link {
            store: 0,
            henries: 0.0,
            factor: 1.0,
            roots: [1e100, 1e-155],
            share: 0.,
            law: Some(0),
        };
        let g2 = link_hi_lo.conductance(1e250);
        assert!(
            g2 > 0.0 && (g2 - 1e-195).abs() / 1e-195 < 1e-12,
            "silent underflow in Link::conductance: got {g2:e}, expected 1e-195"
        );

        // 3. through_share: flux = 1e-200, ri = 1e-155, rj = 1e150 -> true share = 1e-195 (non-zero!)
        let link_share = Link {
            store: 1,
            henries: 0.0,
            factor: 1.0,
            roots: [1e-155, 1e150],
            share: 0.,
            law: Some(0),
        };
        let share = link_share.through_share(1e-200);
        assert!(
            share > 0.0 && (share - 1e-195).abs() / 1e-195 < 1e-12,
            "silent underflow in Link::through_share: got {share:e}, expected 1e-195"
        );
    }
}
