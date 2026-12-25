//! One value bought as several different parts.
use super::{Groups, Rule, Subject, shown, some};
use crate::design::{Nominal, Part, PartId, Passive};
use crate::finding::{Aim, Basis, Finding, Level, Verdict};
use crate::measure::Measure;
use aequitas::systems::si::quantities::Power;

/// Same value on several order lines.
pub static SAME_VALUE: Rule = Rule {
    id: "same-value-lines",
    title: "Parts of one value are on several order lines, and one of these parts is at least as good as the others in all that the schematic states.",
    aim: Aim::Consolidation,
    keep: &[
        "The better part costs clearly more or is hard to get.",
        "The larger size is there for heat, hand assembly or a rework option.",
    ],
    risks: &["Check the footprint and the placement after a change of the size."],
    sources: &[],
    check,
};

/// Parts that are bought as one.
struct Line<'a> {
    like: &'a Part,
    parts: Vec<PartId>,
}

impl Line<'_> {
    fn holds(&self, part: &Part) -> bool {
        self.like.spec == part.spec
            && self.like.remarks == part.remarks
            && self.like.footprint == part.footprint
            && self.like.number == part.number
            && self.like.value == part.value
    }
    /// Short text of what is ordered.
    fn text(&self) -> String {
        let number = self
            .like
            .number
            .as_ref()
            .filter(|number| **number != self.like.value);
        match number {
            Some(number) => format!("'{}' [{number}]", self.like.value),
            None => format!("'{}'", self.like.value),
        }
    }
}

/// Order lines of the passive parts, by kind and value.
fn lines<'a>(subject: &Subject<'a>) -> Vec<Vec<Line<'a>>> {
    let mut values = Groups::new();
    for (id, part) in subject.design.numbered() {
        if part.ordered
            && let Some((kind, nominal)) = part.passive()
        {
            values.add((kind, nominal), id);
        }
    }
    let split = |parts: Vec<PartId>| {
        let mut lines: Vec<Line<'a>> = Vec::new();
        for id in parts {
            let part = subject.design.part(id);
            match lines.iter_mut().find(|line| line.holds(part)) {
                Some(line) => line.parts.push(id),
                None => lines.push(Line {
                    like: part,
                    parts: vec![id],
                }),
            }
        }
        lines
    };
    values
        .0
        .into_iter()
        .map(|(_, parts)| split(parts))
        .collect()
}

fn check(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    for mut open in lines(subject) {
        // One finding for each part that replaces others.
        while open.len() > 1 {
            let covered = |at: usize| -> Vec<usize> {
                let other = |k: &usize| *k == at || covers(subject, &open[at], &open[*k]);
                (0..open.len()).filter(other).collect()
            };
            let size = |k: &usize| open[*k].parts.len();
            let best = (0..open.len())
                .map(|at| (covered(at), at))
                .max_by_key(|(set, at)| (set.len(), size(at), std::cmp::Reverse(*at)));
            let Some((set, target)) = best.filter(|(set, _)| set.len() > 1) else {
                break;
            };
            out.push(finding(subject, &open, &set, target));
            let mut at = 0;
            open.retain(|_| {
                at += 1;
                !set.contains(&(at - 1))
            });
        }
    }
}

/// Whether the part of one line can take the places of the other, as far as the schematic says.
fn covers(subject: &Subject<'_>, own: &Line<'_>, other: &Line<'_>) -> bool {
    let (a, b) = (own.like, other.like);
    // A word that was not read, such as `3A`, `X2` or `NTC`, can be the very need of a place.
    if a.remarks != b.remarks {
        return false;
    }
    // What a part number stands for is only known if the ratings are.
    if b.number.is_some() && a.number != b.number && !(rated(a) && rated(b)) {
        return false;
    }
    if a.footprint == b.footprint {
        return !a.footprint.is_empty() && a.spec.covers(&b.spec);
    }
    // Another size: only if the design shows that the part can take the load. Two footprints for
    // the same size, such as one for hand soldering, do not matter here.
    let (Some(new), Some(old)) = (a.spec.chip, b.spec.chip) else {
        return false;
    };
    if new == old {
        return a.spec.covers(&b.spec);
    }
    // A smaller ceramic loses more value at the same voltage, and a larger one takes room, so
    // only resistors change their size.
    let mut needed = b.spec;
    needed.power = None;
    needed.voltage = None;
    matches!(a.passive(), Some((Passive::Resistor, _)))
        && own.parts.len() > other.parts.len()
        && a.spec.covers(&needed)
        && carries(subject, a)
}

/// Whether two parts differ in nothing but the way to write their value.
fn alike(a: &Part, b: &Part) -> bool {
    // These describe the drawing, or are compared on their own.
    let aside = |name: &str| {
        let name = name.to_ascii_lowercase();
        [
            "reference",
            "value",
            "val",
            "footprint",
            "datasheet",
            "description",
        ]
        .contains(&name.as_str())
            || ["ki_", "sim.", "electra."]
                .iter()
                .any(|front| name.starts_with(front))
    };
    // A field that only one of them has can name another part.
    let within = |a: &Part, b: &Part| {
        a.fields.iter().all(|(name, text)| {
            let blank = !text.contains(|c: char| c.is_ascii_alphanumeric());
            blank || aside(name) || b.fields.get(name) == Some(text)
        })
    };
    a.spec == b.spec
        && a.footprint == b.footprint
        && a.number == b.number
        // One number is one part. Without it the drawings have to be the same as well.
        && (a.number.is_some() || a.symbol == b.symbol && within(a, b) && within(b, a))
}

/// Whether the schematic or the part number states what sets one part of a value apart from
/// another.
pub(super) fn rated(part: &Part) -> bool {
    let spec = &part.spec;
    match part.passive() {
        Some((Passive::Resistor, _)) => spec.tolerance.is_some() && spec.power.is_some(),
        Some((Passive::Capacitor, _)) => spec.voltage.is_some() && spec.dielectric.is_some(),
        // Current, resistance and shielding are never stated.
        _ => false,
    }
}

/// Whether a resistor stays within half of its rating wherever it is in this design.
fn carries(subject: &Subject<'_>, part: &Part) -> bool {
    let Some(((_, nominal), (span, _))) = part.passive().zip(subject.span()) else {
        return false;
    };
    let volts = span.into_base();
    let rated = part.spec.power.or(part.spec.chip.map(|chip| chip.power()));
    let working = part.spec.chip.map(|chip| chip.voltage().into_base());
    nominal.base() > 0.
        && rated.is_some_and(|rated| volts * volts / nominal.base() <= 0.5 * rated.into_base())
        && working.is_some_and(|working| volts <= working)
}

fn finding(subject: &Subject<'_>, open: &[Line<'_>], set: &[usize], target: usize) -> Finding {
    let keep = &open[target];
    let moved: Vec<&Line<'_>> = set
        .iter()
        .filter(|k| **k != target)
        .map(|k| &open[*k])
        .collect();
    let texts: Vec<String> = moved
        .iter()
        .map(|line| format!("{} as {}", some(subject.design, &line.parts), line.text()))
        .collect();
    let (kind, nominal) = keep.like.passive().expect("a line holds passive parts");
    let kind = match kind {
        Passive::Resistor => "resistor",
        Passive::Capacitor => "capacitor",
        Passive::Inductor => "inductor",
    };
    let sizes = moved
        .iter()
        .any(|line| line.like.spec.chip != keep.like.spec.chip);
    // Anything but another way to write the same part is a better part.
    let same = moved.iter().all(|line| alike(line.like, keep.like));
    let parts: Vec<PartId> = set
        .iter()
        .flat_map(|k| open[*k].parts.iter().copied())
        .collect();
    let message = format!(
        "The {} {kind} is on {} order lines: {} as {}; {}.",
        shown(nominal),
        set.len(),
        some(subject.design, &keep.parts),
        keep.text(),
        texts.join("; "),
    );
    let advice = format!("Use {} for all of them.", keep.text());
    let verdict = if same {
        Verdict::Found
    } else {
        Verdict::Review
    };
    let mut finding = subject
        .finding(
            &SAME_VALUE,
            (Level::Note, verdict),
            &parts,
            &[],
            message,
            advice,
        )
        .gain(
            "order lines",
            Measure::count(set.len()),
            Measure::count(1),
            Basis::Schematic,
        );
    if sizes
        && let Some((span, basis)) = subject.span()
        && let Some(rated) = keep
            .like
            .spec
            .power
            .or(keep.like.spec.chip.map(|chip| chip.power()))
        && let Nominal::Resistance(ohms) = nominal
    {
        let most: Power = span * span / ohms;
        let usual = Basis::Assumed("usual for a thick film chip of this size");
        let rating = if keep.like.spec.power.is_some() {
            Basis::Schematic
        } else {
            usual
        };
        finding = finding
            .because("largest voltage between two known supplies", span, basis)
            .because("largest possible power", most, Basis::Calculated)
            .because("rated power of the kept part", rated, rating);
    }
    if !same {
        finding = finding.assuming(
            "the kept part is no harder to get and costs little more",
            "the schematic states no price",
        );
    }
    finding
}
