//! Two parts where one does.
use super::{Grade, Rule, Subject, shown, some};
use crate::design::{NetId, Nominal, Part, PartId, Passive};
use crate::finding::{Aim, Basis, Finding, Level, Verdict};
use crate::measure::Measure;
use crate::series::Series;

/// Two resistors, capacitors or inductors that one part can replace.
pub static REDUNDANT: Rule = Rule {
    id: "redundant-parts",
    title: "Two parts in series or in parallel do what one standard part does, without a new order line.",
    aim: Aim::Consolidation,
    keep: &[
        "The parts share heat, voltage or pulse energy.",
        "One of them is there to trim the value, or the circuit must survive a short of the other.",
        "They are far apart on the board, as the two ends of a line.",
    ],
    risks: &["One part takes the whole voltage and power."],
    sources: &[],
    check,
};

#[derive(Clone, Copy, PartialEq)]
enum Joint {
    Series,
    Parallel,
}

/// Pairs with the same values, joint and footprints, such as those of repeated channels.
struct Pairs<'a> {
    kind: Passive,
    joint: Joint,
    like: [&'a Part; 2],
    all: Vec<([PartId; 2], [NetId; 2])>,
}

fn check(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    let mut found: Vec<Pairs<'_>> = Vec::new();
    for (id, part) in subject.design.numbered() {
        let Some(((kind, value), ends)) = part.passive().zip(part.ends()) else {
            continue;
        };
        if value.base() > 0. {
            pairs(subject, id, kind, ends, &mut |joint, other, nets| {
                let mut ids = [id, other];
                let base = |id: PartId| subject.design.part(id).spec.nominal.map(Nominal::base);
                if base(ids[1]) > base(ids[0]) {
                    ids.swap(0, 1);
                }
                let like = ids.map(|id| subject.design.part(id));
                let same = |known: &&mut Pairs<'_>| {
                    known.kind == kind
                        && known.joint == joint
                        && (0..2).all(|k| {
                            known.like[k].spec.nominal == like[k].spec.nominal
                                && Grade::of(known.like[k]) == Grade::of(like[k])
                        })
                };
                match found.iter_mut().find(same) {
                    Some(known) => known.all.push((ids, nets)),
                    None => found.push(Pairs {
                        kind,
                        joint,
                        like,
                        all: vec![(ids, nets)],
                    }),
                }
            });
        }
    }
    out.extend(found.iter().filter_map(|pairs| finding(subject, pairs)));
}

/// Report the later parts that a part is alone in parallel or alone in series with.
fn pairs(
    subject: &Subject<'_>,
    id: PartId,
    kind: Passive,
    [a, b]: [NetId; 2],
    each: &mut impl FnMut(Joint, PartId, [NetId; 2]),
) {
    let design = subject.design;
    let same_kind = |skip: PartId, other: PartId, like: &Part| {
        let same = |(k, value): (Passive, Nominal)| k == kind && value.base() > 0.;
        other != skip && like.passive().is_some_and(same)
    };
    // Look from the net with fewer pins. Ground can have thousands.
    let near = design.net(a).pins.len() <= design.net(b).pins.len();
    let beside: Vec<PartId> = design
        .on(if near { a } else { b })
        .filter(|(other, like, _)| same_kind(id, *other, like))
        .filter(|(_, like, _)| {
            like.ends()
                .is_some_and(|ends| ends == [a, b] || ends == [b, a])
        })
        .map(|(other, ..)| other)
        .collect();
    let rail = |net| subject.is_ground(net) || subject.is_supply(net);
    if let [other] = beside[..]
        && id < other
    {
        // Capacitors to ground are there for their places and resonances.
        if kind != Passive::Capacitor || !(rail(a) || rail(b)) {
            each(Joint::Parallel, other, [a, b]);
        }
    }
    // Whether a net continues a series chain of the same passive kind beyond `skip`.
    let continues = |net: NetId, skip: PartId| {
        !rail(net)
            && design.net(net).pins.len() == 2
            && design
                .on(net)
                .any(|(other, like, _)| same_kind(skip, other, like))
    };
    for (middle, outer) in [(a, b), (b, a)] {
        if rail(middle) || design.net(middle).pins.len() != 2 {
            continue;
        }
        let next = design
            .on(middle)
            .find(|(other, like, _)| *other > id && same_kind(id, *other, like));
        if let Some((other, like, _)) = next
            && let Some([c, d]) = like.ends()
        {
            let far = if c == middle { d } else { c };
            if far != outer && !continues(outer, id) && !continues(far, other) {
                each(Joint::Series, other, [outer, far]);
            }
        }
    }
}

fn finding(subject: &Subject<'_>, pairs: &Pairs<'_>) -> Option<Finding> {
    let Pairs {
        kind, joint, like, ..
    } = *pairs;
    // A word such as `fusible` or `NTC` tells why a part is there, and a single one loses it.
    let marked = like.iter().any(|part| part.marks().next().is_some());
    // Parts with different footprints, packages, constructions, dielectrics, or voltage/power
    // ratings cannot be silently collapsed into a single part of only one rating.
    let compatible = like[0].footprint == like[1].footprint
        && like[0].spec.chip == like[1].spec.chip
        && like[0].spec.construction == like[1].spec.construction
        && like[0].spec.dielectric == like[1].spec.dielectric
        && like[0].spec.voltage == like[1].spec.voltage
        && like[0].spec.power == like[1].spec.power;
    if marked || like[0].remarks != like[1].remarks || !compatible {
        return None;
    }
    let (_, large) = like[0].passive()?;
    let (_, small) = like[1].passive()?;
    let [x, y] = [large.base(), small.base()];
    let adds = (kind == Passive::Capacitor) == (joint == Joint::Parallel);
    let sum = if adds { x + y } else { x / (1. + x / y) };
    // Below an ohm the pair is a current sensor or a link that shares its heat.
    if kind == Passive::Resistor && sum < 1. {
        return None;
    }
    let blocks = kind == Passive::Capacitor && joint == Joint::Series && x == y;
    // Equal parts share a load. That is the reason for them unless the load is known.
    let known = kind == Passive::Resistor
        && pairs
            .all
            .iter()
            .all(|(_, nets)| load_fits(subject, sum, like[0], *nets) == Some(true));
    if x == y && !blocks && !known {
        return None;
    }
    if kind == Passive::Resistor
        && pairs
            .all
            .iter()
            .any(|(_, nets)| load_fits(subject, sum, like[0], *nets) == Some(false))
    {
        return None;
    }
    let (tolerance, basis) = match like.map(|part| part.spec.tolerance) {
        // The looser of the two bounds what the circuit can rely on.
        [Some(a), Some(b)] => (a.max(b).into_base(), Basis::Schematic),
        _ => (
            0.01,
            Basis::Assumed("1 % where the schematic states no tolerance"),
        ),
    };
    // One part of the pair can stay alone if the other one changes less than the tolerance. A
    // small resistor in series is there to inject a test signal or to damp, so it counts.
    let alone = [x, y]
        .into_iter()
        .find(|value| (value / sum - 1.).abs() <= tolerance);
    if alone.is_some() && kind == Passive::Resistor && joint == Joint::Series {
        return None;
    }
    let series = if kind == Passive::Resistor && tolerance < 0.05 {
        Series::E96
    } else {
        Series::E24
    };
    let nearest = || {
        [Series::E24, series]
            .into_iter()
            .filter_map(|series| series.nearest(sum))
            .min_by(|a, b| (a - sum).abs().total_cmp(&(b - sum).abs()))
    };
    let one = if blocks { x } else { alone.or_else(nearest)? };
    let error = (one / sum - 1.).abs();
    if !blocks && error > tolerance {
        return None;
    }
    let [before, after] = lines(subject, pairs, one);
    if after > before {
        return None;
    }
    let first = |k: usize| -> Vec<PartId> { pairs.all.iter().map(|(ids, _)| ids[k]).collect() };
    let how = match joint {
        Joint::Series => "in series",
        Joint::Parallel => "in parallel",
    };
    let each = if pairs.all.len() > 1 {
        format!("{} times, ", pairs.all.len())
    } else {
        String::new()
    };
    let message = format!(
        "{each}{} ({}) is {how} with {} ({}). Together they are {}.",
        some(subject.design, &first(0)),
        shown(large),
        some(subject.design, &first(1)),
        shown(small),
        shown(large.with_base(sum)),
    );
    let one = large.with_base(one);
    let advice = if blocks {
        format!(
            "If they only block a steady voltage, one of {} is enough.",
            shown(one)
        )
    } else {
        format!("Use one part of {}.", shown(one))
    };
    let parts: Vec<PartId> = pairs.all.iter().flat_map(|(ids, _)| *ids).collect();
    let nets = if pairs.all.len() == 1 {
        pairs.all[0].1.to_vec()
    } else {
        Vec::new()
    };
    let mut finding = subject.finding(
        &REDUNDANT,
        (Level::Note, Verdict::Review),
        &parts,
        &nets,
        message,
        advice,
    );
    finding = finding.assuming(
        if blocks {
            "both only block a steady voltage"
        } else {
            "the pair shares no load and trims no value"
        },
        "the schematic does not say why there are two",
    );
    if !blocks {
        finding = finding
            .because(
                "difference of the single value",
                Measure::share(error),
                Basis::Calculated,
            )
            .because("allowed difference", Measure::share(tolerance), basis);
    }
    Some(
        finding
            .gain(
                "parts",
                Measure::count(2 * pairs.all.len()),
                Measure::count(pairs.all.len()),
                Basis::Schematic,
            )
            .gain(
                "order lines",
                Measure::count(before),
                Measure::count(after),
                Basis::Schematic,
            ),
    )
}

/// Order lines of the pair's values and of the single value, before and after the change.
fn lines(subject: &Subject<'_>, pairs: &Pairs<'_>, one: f64) -> [usize; 2] {
    let single_grade = Grade::of(pairs.like[0]).map(|mut grade| {
        grade.spec.tolerance = match [pairs.like[0].spec.tolerance, pairs.like[1].spec.tolerance] {
            [Some(a), Some(b)] => Some(a.max(b)),
            [a, b] => a.or(b),
        };
        grade
    });
    let single = (one, single_grade);
    let of = |part: &Part| part.spec.nominal.map_or(0., Nominal::base);
    let mut lines = vec![single];
    for part in pairs.like {
        let line = (of(part), Grade::of(part));
        if !lines.contains(&line) {
            lines.push(line);
        }
    }
    let held = |line: &(f64, Option<Grade<'_>>), outside: bool| {
        subject.design.numbered().any(|(id, part)| {
            part.ordered
                && (of(part), Grade::of(part)) == *line
                && !(outside && pairs.all.iter().any(|(ids, _)| ids.contains(&id)))
        })
    };
    let before = lines.iter().filter(|line| held(line, false)).count();
    let after = lines
        .iter()
        .filter(|line| **line == single || held(line, true))
        .count();
    [before, after]
}

/// Whether one resistor of `ohms` built as `like` carries the load between two nets within half
/// of its rated power. `None` if the voltage or the rating is not known.
fn load_fits(subject: &Subject<'_>, ohms: f64, like: &Part, nets: [NetId; 2]) -> Option<bool> {
    let volts = subject.across(nets)?.0.into_base();
    let rated = like
        .spec
        .power
        .or(like.spec.chip.map(|chip| chip.power()))?;
    let working = like.spec.chip.map(|chip| chip.voltage().into_base());
    Some(
        volts * volts / ohms <= 0.5 * rated.into_base()
            && working.is_none_or(|working| volts <= working),
    )
}
