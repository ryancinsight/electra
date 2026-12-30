//! Values that differ without a need, and values that nobody makes.
use super::lines::rated;
use super::{Grade, Groups, Rule, Source, Subject, active, shown, some};
use crate::design::{Kind, NetId, Nominal, Part, PartId, Passive, Pin};
use crate::finding::{Aim, Basis, Finding, Level, Verdict};
use crate::measure::Measure;
use crate::series::Series;
use aequitas::systems::si::quantities::ElectricPotential;
use electra_schematic::kicad::PinType;

/// Uncritical parts whose values can be brought together.
pub static NEAR: Rule = Rule {
    id: "near-values",
    title: "Pull resistors or bypass capacitors of close values take several order lines where fewer would do.",
    aim: Aim::Consolidation,
    keep: &[
        "A data sheet asks for this very value.",
        "The value sets a time, a threshold, an address or an analog level.",
    ],
    risks: &[
        "A lower pull resistor raises the current at a low level, and a higher one slows the edge.",
    ],
    sources: &[],
    check: near,
};

/// Value outside the preferred numbers.
pub static ODD: Rule = Rule {
    id: "odd-value",
    title: "The value of a resistor or capacitor is no preferred number, so the part may not exist or be a special order.",
    aim: Aim::Consolidation,
    keep: &["The part number names a part with this value."],
    risks: &["The nearest preferred value differs a little."],
    sources: &[Source {
        title: "IEC 60063, Preferred number series for resistors and capacitors",
        url: "https://webstore.iec.ch/en/publication/22012",
    }],
    check: odd,
};

/// Factor by which the value of a pull resistor or bypass capacitor may change unasked.
const FREEDOM: f64 = 2.;

/// Place whose value may move within a range.
struct Place {
    part: PartId,
    value: f64,
    range: [f64; 2],
}

/// Voltage equivalence class for an unrated capacitor (`None` for resistors, inductors, and
/// voltage-rated capacitors).
type CapPlace = Option<(Option<ElectricPotential>, Option<[NetId; 2]>)>;

/// Voltage equivalence class for an unrated capacitor.
///
/// An unrated capacitor suits the voltage of its own place, and no more is known. Two supplies
/// of unknown voltage can differ.
fn cap_place(subject: &Subject<'_>, part: &Part) -> CapPlace {
    match part.spec.voltage {
        None if part.kind == Kind::Passive(Passive::Capacitor) => part.ends().map(|mut ends| {
            ends.sort_unstable();
            let volts = subject.across(ends).map(|(volts, _)| volts);
            (volts, volts.is_none().then_some(ends))
        }),
        _ => None,
    }
}

fn near(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    // Only parts that differ in nothing but their value can take each other's.
    let mut groups = Groups::new();
    for (id, part) in subject.design.numbered() {
        let Some((_, nominal)) = part.passive().filter(|_| part.ordered) else {
            continue;
        };
        if freedom(subject, part, nominal).is_some() {
            let place = cap_place(subject, part);
            groups.add((Grade::of(part), place), id);
        }
    }
    for ((grade, cap_group), parts) in &groups.0 {
        if let Some(grade) = grade {
            let place = |id: &PartId| {
                let part = subject.design.part(*id);
                let (_, nominal) = part.passive()?;
                Some(Place {
                    part: *id,
                    value: nominal.base(),
                    range: freedom(subject, part, nominal)?,
                })
            };
            let places: Vec<Place> = parts.iter().filter_map(place).collect();
            out.extend(merge(subject, grade, *cap_group, &places));
        }
    }
}

/// Range in which a part can move: what its field `Electra.Range` states, or a factor of two for
/// a pull resistor at a digital pin and for a bypass capacitor.
fn freedom(subject: &Subject<'_>, part: &Part, nominal: Nominal) -> Option<[f64; 2]> {
    let value = nominal.base();
    if value <= 0. {
        return None;
    }
    if let Some(text) = part.field("Electra.Range") {
        let (low, high) = text.split_once("..")?;
        let read = |text: &str| -> Option<f64> {
            let (kind, _) = part.passive()?;
            let spec = crate::design::Spec::read(kind, text, &Default::default(), "");
            spec.0.nominal.map(Nominal::base)
        };
        let range = [read(low)?, read(high)?];
        return (range[0] <= value && value <= range[1]).then_some(range);
    }
    let ends = part.ends()?;
    let free = match nominal {
        // A tight part was chosen for its value.
        _ if part.spec.tolerance.is_some_and(|t| t.into_base() < 0.01) => false,
        Nominal::Resistance(_) => {
            (1e3..=1e6).contains(&value)
                && subject
                    .signal_and_rail(ends)
                    .is_some_and(|[net, _]| pull(subject, net))
        }
        Nominal::Capacitance(_) => value <= 1.01e-6 && subject.decouples(ends),
        Nominal::Inductance(_) => false,
    };
    free.then_some([value / FREEDOM, value * FREEDOM])
}

/// Words in the name of a pin or net at which a resistor sets something.
const SETS: [&str; 46] = [
    "SET", "FB", "ADJ", "PROG", "REF", "BIAS", "LIM", "RT", "FREQ", "COMP", "SENSE", "SENS", "SNS",
    "MON", "TH", "NTC", "TS", "REXT", "RSET", "CC1", "CC2", "TRIM", "ADDR", "CFG", "ZQ", "RBIAS",
    "AIN", "ADC", "SS", "TEMP", "VSENSE", "SDA", "SCL", "THERM", "OSC", "ILIMIT", "UVLO", "FSW",
    "RS", "CTL", "VREF", "MODE", "MOD", "CLS", "CLSA", "CLSB",
];

/// Whether a resistor on this net is a plain digital pull: the net joins only pins of circuits,
/// connectors and switches, and none of them reads or sets an analog value there.
fn pull(subject: &Subject<'_>, net: NetId) -> bool {
    let sets = |name: &str| {
        let upper = name.to_ascii_uppercase();
        upper
            .split(|c: char| !c.is_ascii_alphanumeric())
            .any(|word| {
                SETS.iter().any(|set| {
                    word == *set
                        || word.len() > 3 && word.ends_with(set)
                        || word.trim_end_matches(|c: char| c.is_ascii_digit()) == *set
                })
            })
    };
    let mut circuits = 0;
    let mut named = false;
    let mut resistors = 0;
    for (_, part, pin) in subject.design.on(net) {
        if active(part.kind) || part.kind == Kind::Switch {
            circuits += 1;
            named |= pin.name.chars().any(|c| c.is_ascii_alphabetic());
            if !digital(part, pin) || sets(&pin.name) {
                return false;
            }
        } else if matches!(part.passive(), Some((Passive::Resistor, _))) {
            resistors += 1;
        } else if part.kind != Kind::Point {
            return false;
        }
    }
    // One pin alone can be one that a resistor programs, unless its name says otherwise.
    resistors == 1
        && !sets(&subject.design.net(net).name)
        && (circuits > 1 || circuits == 1 && named)
}

/// Whether a pin takes or drives a digital level, as far as the library says. A library that gives
/// all pins of a circuit one type says nothing.
fn digital(part: &Part, pin: &Pin) -> bool {
    part.pins.iter().all(|other| other.kind == pin.kind)
        || matches!(
            pin.kind,
            PinType::Input
                | PinType::Output
                | PinType::Bidirectional
                | PinType::TriState
                | PinType::OpenCollector
                | PinType::OpenEmitter
        )
}

/// Smallest set of the present values that has one in the range of every place.
///
/// Values that a fixed part keeps on the order list anyway cost nothing. Among equal sets the
/// one that changes the fewest places wins. The search over the values in rising order is exact:
/// a set fails if and only if some range lies between two neighbors of it.
fn fewest(places: &[Place], values: &[f64], fixed: &[bool]) -> Vec<f64> {
    let gap = |low: Option<f64>, high: Option<f64>| {
        places.iter().any(|place| {
            low.is_none_or(|low| place.range[0] > low * (1. + 1e-9))
                && high.is_none_or(|high| place.range[1] < high * (1. - 1e-9))
        })
    };
    let kept = |value: f64| places.iter().filter(|place| place.value == value).count();
    /// New lines and kept places of the best set that ends with a value, and the value before it.
    type Best = ((usize, usize), Option<usize>);
    let mut best: Vec<Option<Best>> = Vec::with_capacity(values.len());
    let better = |a: (usize, usize), b: (usize, usize)| a.0 < b.0 || a.0 == b.0 && a.1 > b.1;
    for (at, value) in values.iter().enumerate() {
        let own = (usize::from(!fixed[at]), kept(*value));
        let mut found = (!gap(None, Some(*value))).then_some((own, None));
        for (before, entry) in best.iter().enumerate() {
            let Some((cost, _)) = entry else { continue };
            if gap(Some(values[before]), Some(*value)) {
                continue;
            }
            let cost = (cost.0 + own.0, cost.1 + own.1);
            if found.is_none_or(|(known, _)| better(cost, known)) {
                found = Some((cost, Some(before)));
            }
        }
        best.push(found);
    }
    let mut end: Option<usize> = None;
    for (at, value) in values.iter().enumerate() {
        if gap(Some(*value), None) {
            continue;
        }
        if let Some((cost, _)) = best[at]
            && end.is_none_or(|e| best[e].is_some_and(|(known, _)| better(cost, known)))
        {
            end = Some(at);
        }
    }
    let mut chosen = Vec::new();
    while let Some(at) = end {
        chosen.push(values[at]);
        end = best[at].and_then(|(_, before)| before);
    }
    chosen
}

fn merge(
    subject: &Subject<'_>,
    group: &Grade<'_>,
    cap_group: CapPlace,
    places: &[Place],
) -> Option<Finding> {
    let mut values: Vec<f64> = places.iter().map(|place| place.value).collect();
    values.sort_unstable_by(f64::total_cmp);
    values.dedup();
    if values.len() < 2 {
        return None;
    }
    // A value that another part of this size and voltage class needs stays on the order list.
    let fixed: Vec<bool> = values
        .iter()
        .map(|value| {
            subject.design.numbered().any(|(id, part)| {
                part.passive()
                    .is_some_and(|(kind, v)| kind == group.kind && v.base() == *value)
                    && part.ordered
                    && Grade::of(part) == Some(*group)
                    && cap_place(subject, part) == cap_group
                    && !places.iter().any(|place| place.part == id)
            })
        })
        .collect();
    let chosen = fewest(places, &values, &fixed);
    let count = |keep: &dyn Fn(&f64) -> bool| {
        let lines = values.iter().zip(&fixed);
        lines
            .filter(|(value, fixed)| **fixed || keep(value))
            .count()
    };
    let [before, after] = [count(&|_| true), count(&|value| chosen.contains(value))];
    if after >= before || chosen.is_empty() {
        return None;
    }
    let mut moves: Vec<(f64, f64, Vec<PartId>)> = Vec::new();
    for place in places.iter().filter(|place| !chosen.contains(&place.value)) {
        let ratio = |value: &f64| (value / place.value).ln().abs();
        let within = chosen.iter().filter(|value| {
            **value >= place.range[0] * (1. - 1e-9) && **value <= place.range[1] * (1. + 1e-9)
        });
        let to = *within.min_by(|a, b| ratio(a).total_cmp(&ratio(b)))?;
        match moves
            .iter_mut()
            .find(|(from, t, _)| *from == place.value && *t == to)
        {
            Some((.., parts)) => parts.push(place.part),
            None => moves.push((place.value, to, vec![place.part])),
        }
    }
    let first = subject.design.part(places[0].part);
    let (_, like) = first.passive()?;
    let list = |values: &mut dyn Iterator<Item = f64>| -> String {
        values
            .map(|v| shown(like.with_base(v)).to_string())
            .collect::<Vec<_>>()
            .join(", ")
    };
    let what = match group.kind {
        Passive::Resistor => "pull resistors",
        Passive::Capacitor => "bypass capacitors",
        Passive::Inductor => "inductors",
    };
    let message = format!(
        "The {what} in {} with the same {} have {} values: {}.",
        if group.footprint.is_empty() {
            "an unnamed footprint"
        } else {
            group.footprint
        },
        if group.kind == Passive::Capacitor && group.spec.voltage.is_none() {
            "voltage"
        } else {
            "ratings"
        },
        values.len(),
        list(&mut values.iter().copied()),
    );
    let moved: Vec<String> = moves
        .iter()
        .map(|(from, to, parts)| {
            format!(
                "{} from {} to {}",
                some(subject.design, parts),
                shown(like.with_base(*from)),
                shown(like.with_base(*to))
            )
        })
        .collect();
    let parts: Vec<PartId> = moves
        .iter()
        .flat_map(|(.., parts)| parts.iter().copied())
        .collect();
    let stated = parts
        .iter()
        .all(|id| subject.design.part(*id).field("Electra.Range").is_some());
    let (verdict, basis) = if stated {
        (Verdict::Found, Basis::Schematic)
    } else {
        (
            Verdict::Review,
            Basis::Assumed("a pull resistor or bypass capacitor can change by this factor"),
        )
    };
    let advice = format!("Move {}.", moved.join("; "));
    let mut finding = subject.finding(&NEAR, (Level::Note, verdict), &parts, &[], message, advice);
    if !stated {
        finding = finding.because("allowed factor", Measure::count(FREEDOM as usize), basis);
    }
    let numbered = |id: &PartId| {
        let part = subject.design.part(*id);
        part.number.is_some() && !rated(part)
    };
    if !stated && parts.iter().any(numbered) {
        finding = finding.assuming(
            "the part numbers stand for nothing else that these places need",
            "not all of their ratings are in the schematic",
        );
    }
    Some(finding.gain(
        "order lines",
        Measure::count(before),
        Measure::count(after),
        Basis::Calculated,
    ))
}

fn odd(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    let mut found = Groups::new();
    for (id, part) in subject.design.numbered() {
        let Some((kind, nominal)) = part.passive() else {
            continue;
        };
        let value = nominal.base();
        // Precision parts below 0.5 % exist in round values that no series has.
        let special = part.spec.tolerance.is_some_and(|t| t.into_base() < 0.005);
        // Capacitors of a few picofarads come in steps of a tenth, and shunts in round numbers.
        let (known, small) = match kind {
            Passive::Resistor => (Series::of(value).is_some(), value < 1.),
            Passive::Capacitor => (Series::of(value).is_some(), value < 10e-12),
            // Power inductors have values of their own.
            Passive::Inductor => continue,
        };
        if known || special || small || part.varies() {
            continue;
        }
        found.add(nominal, id);
    }
    for (nominal, parts) in found.0 {
        let series = match nominal {
            Nominal::Resistance(_) => Series::E96,
            Nominal::Capacitance(_) | Nominal::Inductance(_) => Series::E12,
        };
        let Some(near) = series.nearest(nominal.base()) else {
            continue;
        };
        let near = nominal.with_base(near);
        let message = format!(
            "{} {} {}, which is in no series of preferred numbers.",
            some(subject.design, &parts),
            if parts.len() == 1 { "has" } else { "have" },
            shown(nominal)
        );
        let advice = format!("Check the value. The nearest usual one is {}.", shown(near));
        out.push(
            subject
                .finding(
                    &ODD,
                    (Level::Note, Verdict::Found),
                    &parts,
                    &[],
                    message,
                    advice,
                )
                .because("value", shown(nominal), Basis::Schematic),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn place(value: f64, range: [f64; 2]) -> Place {
        Place {
            part: PartId(0),
            value,
            range,
        }
    }

    /// The best set by trying all of them.
    fn best(places: &[Place], values: &[f64], fixed: &[bool]) -> (usize, usize) {
        let sets = 1_u32..1 << values.len();
        let cost = |set: u32| {
            let has = |k: usize| set >> k & 1 == 1;
            let inside =
                |v: f64, p: &Place| v >= p.range[0] * (1. - 1e-9) && v <= p.range[1] * (1. + 1e-9);
            let ok = places.iter().all(|p| {
                values
                    .iter()
                    .enumerate()
                    .any(|(k, v)| has(k) && inside(*v, p))
            });
            let lines = (0..values.len()).filter(|k| has(*k) && !fixed[*k]).count();
            let moved = places
                .iter()
                .filter(|p| {
                    !values
                        .iter()
                        .enumerate()
                        .any(|(k, v)| has(k) && *v == p.value)
                })
                .count();
            ok.then_some((lines, moved))
        };
        sets.filter_map(cost).min().unwrap()
    }

    #[test]
    fn the_smallest_set_is_exact() {
        // Deterministic mix of values, ranges and fixed lines.
        let mut state = 7_u64;
        let mut next = |n: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % n
        };
        let all = [
            1000., 1500., 2200., 3300., 4700., 5100., 6800., 10_000., 15_000., 22_000.,
        ];
        for _ in 0..400 {
            let count = 2 + next(9) as usize;
            let places: Vec<Place> = (0..count)
                .map(|_| {
                    let value = all[next(10) as usize];
                    let [down, up] = [1. + next(30) as f64 / 10., 1. + next(30) as f64 / 10.];
                    place(value, [value / down, value * up])
                })
                .collect();
            let mut values: Vec<f64> = places.iter().map(|p| p.value).collect();
            values.sort_unstable_by(f64::total_cmp);
            values.dedup();
            let fixed: Vec<bool> = values.iter().map(|_| next(4) == 0).collect();
            let chosen = fewest(&places, &values, &fixed);
            let lines = values
                .iter()
                .zip(&fixed)
                .filter(|(v, f)| chosen.contains(v) && !**f)
                .count();
            let moved = places.iter().filter(|p| !chosen.contains(&p.value)).count();
            assert_eq!((lines, moved), best(&places, &values, &fixed));
        }
    }
}
