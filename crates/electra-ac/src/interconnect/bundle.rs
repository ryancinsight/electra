//! Parallel round wires in a round shield, with every mutual inductance and capacitance.
use crate::{Capacitance, ElectricalImpedance, Inductance};
use aequitas::systems::si::constants::{VACUUM_PERMEABILITY, VACUUM_PERMITTIVITY};
use aequitas::systems::si::quantities::{Dimensionless, Length, Time};
use std::fmt::Write;

/// Line charges that stand for the charge around one wire.
const CHARGES: usize = 40;
/// Radius of the circle of those charges over that of the wire.
const DEPTH: f64 = 0.7;
/// Most that the potential may differ on the surface of a wire between the fitted points.
const EVEN: f64 = 1e-4;
/// Share of a capacitance or coupling factor that is the error of the solution. Wires between
/// two others screen them from each other down to less than that.
const SCREENED: f64 = 1e-9;

/// Round wire at a place in the cross-section.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wire {
    /// Place of the center, from the center of the shield.
    pub center: [Length; 2],
    /// Radius of the conductor.
    pub radius: Length,
}

/// Values per metre by row and column.
type Values = Vec<Vec<f64>>;

/// Two wires that change places along a cable.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Twist {
    /// The wires.
    pub wires: [usize; 2],
    /// Sections between two changes. Pairs with the same number turn together, and then keep
    /// their coupling to each other. Give neighbors numbers that differ by a factor of two.
    pub sections: usize,
}

/// Reason for which a bundle or its netlist cannot be made.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum BundleError {
    /// A size, a permittivity or a resistance is not finite or not positive.
    Value,
    /// Two conductors, by their places, touch. The shield comes after the last wire.
    Touch(usize, usize),
    /// This wire is so close to another conductor that its charge cannot be resolved.
    Close(usize),
    /// A netlist needs at least one section.
    Sections,
    /// A pair of wires that change places names no wire, one wire twice, or a used one, or has
    /// no section between the changes.
    Pair(usize, usize),
    /// A name of a subcircuit is empty or has a character that a deck cannot hold.
    Name,
}

impl std::fmt::Display for BundleError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Value => {
                f.write_str("sizes, permittivity and resistances must be finite and positive")
            }
            Self::Touch(a, b) => write!(f, "conductors {a} and {b} touch"),
            Self::Close(a) => write!(
                f,
                "wire {a} is too close to another conductor to resolve its charge"
            ),
            Self::Sections => f.write_str("a netlist needs at least one section"),
            Self::Pair(a, b) => write!(f, "wires {a} and {b} cannot change places"),
            Self::Name => f.write_str(
                "the name of a subcircuit must be one word of letters, digits or underscores",
            ),
        }
    }
}

impl std::error::Error for BundleError {}

/// Wires in one insulator inside a round shield, which is the reference.
///
/// The charge moves to the sides of the wires that face each other. Line charges below the
/// surface of each wire, with their images in the shield, give it: their sizes follow from the
/// same potential at points all around each wire, and the potential between these points is
/// checked. The insulator has the same permittivity everywhere, so all waves have one speed,
/// and the currents, at frequencies with a thin skin, flow where the charge is.
#[derive(Clone, Debug)]
pub struct WireBundle {
    wires: Vec<Wire>,
    shield: Length,
    permittivity: Dimensionless,
    /// Inductances in henry per metre, by row and column.
    inductance: Vec<Vec<f64>>,
    /// Entries of the capacitance matrix in farad per metre, negative between two wires.
    capacitance: Vec<Vec<f64>>,
    /// Product of permeability and permittivity.
    slowness: f64,
}

impl WireBundle {
    /// Place the wires in a shield with this inner radius and insulator.
    pub fn new(
        wires: &[Wire],
        shield: Length,
        permittivity: Dimensionless,
    ) -> Result<Self, BundleError> {
        let (inner, given) = (shield, permittivity);
        let (shield, relative) = (shield.into_base(), permittivity.into_base());
        let places: Vec<[f64; 3]> = wires
            .iter()
            .map(|wire| {
                let [x, y] = wire.center.map(Length::into_base);
                [x, y, wire.radius.into_base()]
            })
            .collect();
        let sizes = places.iter().map(|[.., radius]| *radius);
        let positive = sizes
            .chain([shield, relative])
            .all(|x| x.is_finite() && x > 0.);
        let finite = places.iter().flatten().all(|x| x.is_finite());
        if wires.is_empty() || !positive || !finite || relative < 1. {
            return Err(BundleError::Value);
        }
        let count = places.len();
        for (a, [xa, ya, ra]) in places.iter().enumerate() {
            if shield - xa.hypot(*ya) - ra <= 0. {
                return Err(BundleError::Touch(a, count));
            }
            for (b, [xb, yb, rb]) in places.iter().enumerate().take(a) {
                if (xa - xb).hypot(ya - yb) - ra - rb <= 0. {
                    return Err(BundleError::Touch(b, a));
                }
            }
        }
        let around = |depth: f64, shift: f64| {
            let places = &places;
            (0..count * CHARGES).map(move |at| {
                let [x, y, radius] = places[at / CHARGES];
                let part = ((at % CHARGES) as f64 + shift) / CHARGES as f64;
                let (sin, cos) = (std::f64::consts::TAU * part).sin_cos();
                [x + depth * radius * cos, y + depth * radius * sin]
            })
        };
        let charges: Vec<[f64; 2]> = around(DEPTH, 0.).collect();
        let s2 = shield * shield;
        // Potential of a line charge and its image, times 2 pi and the permittivity.
        let potential = |[xa, ya]: [f64; 2], [xb, yb]: [f64; 2]| {
            let (da, db) = (xa * xa + ya * ya, xb * xb + yb * yb);
            let apart = (xa - xb).powi(2) + (ya - yb).powi(2);
            let image = (da * db + s2 * s2 - 2. * s2 * (xa * xb + ya * yb)) / s2;
            0.5 * (image / apart).ln()
        };
        let rows = around(1., 0.).enumerate().map(|(at, point)| {
            let charges = charges.iter().map(|charge| potential(point, *charge));
            // One volt at each wire in turn.
            let volts = (0..count).map(|wire| f64::from(u8::from(wire == at / CHARGES)));
            charges.chain(volts).collect()
        });
        let solved = solve(rows.collect()).ok_or(BundleError::Value)?;
        for (at, point) in around(1., 0.5).enumerate() {
            let fields: Vec<f64> = charges.iter().map(|c| potential(point, *c)).collect();
            for wire in 0..count {
                let volts: f64 = fields.iter().zip(&solved).map(|(f, q)| f * q[wire]).sum();
                let want = f64::from(u8::from(wire == at / CHARGES));
                // Not a number fails, too.
                if (volts - want).abs().partial_cmp(&EVEN) != Some(std::cmp::Ordering::Less) {
                    return Err(BundleError::Close(at / CHARGES));
                }
            }
        }
        let charge = |a: usize, b: usize| {
            let own = &solved[a * CHARGES..(a + 1) * CHARGES];
            own.iter().map(|q| q[b]).sum::<f64>()
        };
        // Both triangles get the same values.
        let even: Vec<Vec<f64>> = (0..count)
            .map(|a| {
                (0..count)
                    .map(|b| 0.5 * (charge(a, b) + charge(b, a)))
                    .collect()
            })
            .collect();
        let with_identity = even.iter().enumerate().map(|(at, row)| {
            let identity = (0..count).map(|column| f64::from(u8::from(at == column)));
            row.iter().copied().chain(identity).collect()
        });
        let inverse = solve(with_identity.collect()).ok_or(BundleError::Value)?;
        let permeability = VACUUM_PERMEABILITY.into_base();
        let permittivity = VACUUM_PERMITTIVITY.into_base() * relative;
        let scale = |rows: Vec<Vec<f64>>, factor: f64| -> Vec<Vec<f64>> {
            let row = |row: Vec<f64>| row.into_iter().map(|x| x * factor).collect();
            rows.into_iter().map(row).collect()
        };
        let inductance = scale(inverse, permeability / std::f64::consts::TAU);
        let capacitance = scale(even, std::f64::consts::TAU * permittivity);
        let slowness = permeability * permittivity;
        Ok(Self {
            wires: wires.to_vec(),
            shield: inner,
            permittivity: given,
            inductance,
            capacitance,
            slowness,
        })
    }

    /// Number of wires.
    #[must_use]
    pub fn wires(&self) -> usize {
        self.inductance.len()
    }

    /// Inductance of a length between two wires, or of one wire and the shield.
    #[must_use]
    pub fn inductance(&self, a: usize, b: usize, length: Length) -> Option<Inductance> {
        let per_metre = self.inductance.get(a)?.get(b)?;
        Some(Inductance::from_base(per_metre * length.into_base()))
    }

    /// Capacitance of a length between two wires, or from one wire to the shield.
    #[must_use]
    pub fn capacitance(&self, a: usize, b: usize, length: Length) -> Option<Capacitance> {
        let row = self.capacitance.get(a)?;
        let per_metre = if a == b {
            row.iter().sum::<f64>()
        } else {
            -row.get(b)?
        };
        Some(Capacitance::from_base(per_metre * length.into_base()))
    }

    /// Impedance of a wire while the others are at rest at the shield.
    #[must_use]
    pub fn impedance(&self, wire: usize) -> Option<ElectricalImpedance> {
        let own = self.capacitance.get(wire)?[wire];
        Some(ElectricalImpedance::from_base(self.slowness.sqrt() / own))
    }

    /// Impedance of two wires that carry opposite signals while the others are at rest.
    #[must_use]
    pub fn pair_impedance(&self, a: usize, b: usize) -> Option<ElectricalImpedance> {
        let c = &self.capacitance;
        let (own, other, shared) = (c.get(a)?[a], c.get(b)?[b], *c[a].get(b)?);
        // With +1/2 and -1/2 volt and the charges of the two wires.
        let charge = 0.25 * (own + other - 2. * shared);
        (a != b).then(|| ElectricalImpedance::from_base(self.slowness.sqrt() / charge))
    }

    /// Time that a wave takes for a length.
    #[must_use]
    pub fn delay(&self, length: Length) -> Time {
        Time::from_base(self.slowness.sqrt() * length.into_base())
    }

    /// Sections for [`Self::to_spice_subckt`] with ten of them in the length that a wave
    /// travels during the quickest edge.
    pub fn sections(&self, length: Length, edge: Time) -> Result<usize, BundleError> {
        let count = (10. * self.delay(length).into_base() / edge.into_base()).ceil();
        let fine = (0. ..=f64::from(u32::MAX)).contains(&count) && edge.into_base() > 0.;
        // At least one.
        fine.then_some(count.max(1.) as usize)
            .ok_or(BundleError::Value)
    }

    /// Inductances and capacitances by wire with each of these pairs in exchanged places.
    fn exchanged(&self, pairs: &[[usize; 2]]) -> Result<[Values; 2], BundleError> {
        let mut wires = self.wires.clone();
        let mut places: Vec<usize> = (0..wires.len()).collect();
        for &[a, b] in pairs {
            let centers = [wires[a].center, wires[b].center];
            (wires[b].center, wires[a].center) = (centers[0], centers[1]);
            places.swap(a, b);
        }
        // Wires of the same size take over the values with the place.
        let alike = |pair: &[usize; 2]| self.wires[pair[0]].radius == self.wires[pair[1]].radius;
        if pairs.iter().all(alike) {
            let moved = |values: &[Vec<f64>]| -> Vec<Vec<f64>> {
                let row = |a: &usize| places.iter().map(|b| values[*a][*b]).collect();
                places.iter().map(row).collect()
            };
            return Ok([moved(&self.inductance), moved(&self.capacitance)]);
        }
        let other = Self::new(&wires, self.shield, self.permittivity)?;
        Ok([other.inductance, other.capacitance])
    }

    /// Netlist of a length with its ports `a1 ... an b1 ... bn ref`, for decks with `K` cards.
    ///
    /// Each section has the resistances, inductances and capacitances of its length. The wires
    /// of each pair in `twisted` change places along the cable, so use enough sections for the
    /// pitch. The resistances hold for the whole length and do not depend on frequency.
    /// Couplings that other wires screen to less than a billionth are left out.
    pub fn to_spice_subckt(
        &self,
        name: &str,
        length: Length,
        sections: usize,
        resistances: &[ElectricalImpedance],
        twisted: &[Twist],
    ) -> Result<String, BundleError> {
        let count = self.wires();
        let word = |c: char| c.is_ascii_alphanumeric() || c == '_';
        if name.is_empty() || !name.chars().all(word) {
            return Err(BundleError::Name);
        }
        if sections == 0 {
            return Err(BundleError::Sections);
        }
        let length = length.into_base();
        let ohms: Vec<f64> = resistances.iter().map(|r| r.into_base()).collect();
        let positive = |x: &f64| x.is_finite() && *x > 0.;
        if ohms.len() != count || !ohms.iter().chain([&length]).all(positive) {
            return Err(BundleError::Value);
        }
        let mut used = vec![false; count];
        for twist in twisted {
            let [a, b] = twist.wires;
            let free = |wire: usize| used.get(wire) == Some(&false);
            if a == b || twist.sections == 0 || !free(a) || !free(b) {
                return Err(BundleError::Pair(a, b));
            }
            (used[a], used[b]) = (true, true);
        }
        let step = length / sections as f64;
        let node = |wire: usize, at: usize| match at {
            0 => format!("a{}", wire + 1),
            at if at == sections => format!("b{}", wire + 1),
            at => format!("n{}_{at}", wire + 1),
        };
        let ends = |end: char| (1..=count).map(move |wire| format!(" {end}{wire}"));
        let mut out = format!(".subckt {name}");
        out.extend(ends('a').chain(ends('b')));
        out.push_str(" ref\n");
        // Few orders of the pairs come up, and each one again and again.
        let mut known: Vec<(Vec<[usize; 2]>, [Values; 2])> = Vec::new();
        let mut order = |at: usize| -> Result<usize, BundleError> {
            let turned: Vec<[usize; 2]> = twisted
                .iter()
                .filter(|twist| at / twist.sections % 2 == 1)
                .map(|twist| twist.wires)
                .collect();
            if let Some(place) = known.iter().position(|(pairs, _)| *pairs == turned) {
                return Ok(place);
            }
            let values = self.exchanged(&turned)?;
            known.push((turned, values));
            Ok(known.len() - 1)
        };
        let orders: Vec<usize> = (0..sections).map(&mut order).collect::<Result<_, _>>()?;
        for (at, place) in orders.iter().enumerate() {
            let inductance = &known[*place].1[0];
            let tag = |wire: usize| format!("{}_{}", wire + 1, at + 1);
            for (a, r) in ohms.iter().enumerate() {
                let (own, from, to) = (tag(a), node(a, at), node(a, at + 1));
                let l = inductance[a][a];
                let _ = writeln!(out, "R{own} {from} m{own} {:e}", r / sections as f64);
                let _ = writeln!(out, "L{own} m{own} {to} {:e}", l * step);
                for (b, other) in inductance.iter().enumerate().take(a) {
                    let factor = other[a] / (l * other[b]).sqrt();
                    if factor.abs() > SCREENED {
                        let _ = writeln!(out, "K{own}_{} L{} L{own} {factor:e}", b + 1, tag(b));
                    }
                }
            }
        }
        // Half of the capacitance of each section lies at each of its ends.
        for at in 0..=sections {
            let beside = [at.checked_sub(1), (at < sections).then_some(at)];
            let farads = |a: usize, b: usize| -> f64 {
                let sections = beside.iter().flatten();
                let values = sections.map(|section| known[orders[*section]].1[1][a][b]);
                0.5 * step * values.sum::<f64>()
            };
            for a in 0..count {
                let least = |b: usize| SCREENED * (farads(a, a) * farads(b, b)).sqrt();
                let shield: f64 = (0..count).map(|b| farads(a, b)).sum();
                let (own, from) = (format!("{}_{at}", a + 1), node(a, at));
                if shield > least(a) {
                    let _ = writeln!(out, "C{own} {from} ref {shield:e}");
                }
                for b in 0..a {
                    let shared = -farads(a, b);
                    if shared > least(b) {
                        let to = node(b, at);
                        let _ = writeln!(out, "C{own}_{} {to} {from} {shared:e}", b + 1);
                    }
                }
            }
        }
        out.push_str(".ends\n");
        Ok(out)
    }
}

/// Columns behind the square part of these rows after its elimination.
fn solve(mut rows: Vec<Vec<f64>>) -> Option<Vec<Vec<f64>>> {
    let count = rows.len();
    for pivot in 0..count {
        let size = |row: usize| rows[row][pivot].abs();
        let best = (pivot..count).max_by(|a, b| size(*a).total_cmp(&size(*b)))?;
        rows.swap(pivot, best);
        let mut own = std::mem::take(&mut rows[pivot]);
        let size = own[pivot];
        if !size.is_finite() || size == 0. {
            return None;
        }
        own.iter_mut().for_each(|x| *x /= size);
        for row in rows.iter_mut().filter(|row| !row.is_empty()) {
            let factor = row[pivot];
            for (x, own) in row[pivot..].iter_mut().zip(&own[pivot..]) {
                *x -= factor * own;
            }
        }
        rows[pivot] = own;
    }
    rows.iter_mut().for_each(|row| drop(row.drain(..count)));
    Some(rows)
}
