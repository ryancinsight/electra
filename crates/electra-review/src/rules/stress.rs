//! Parts against their ratings.
use super::{Groups, Rule, Source, Subject, shown, some};
use crate::conditions::Profile;
use crate::design::{Construction, NetId, Nominal, Passive, Spec};
use crate::finding::{Aim, Basis, Finding, Level, Verdict};
use crate::measure::Measure;
use aequitas::systems::si::quantities::{Dimensionless, ElectricPotential, Power};

const NASA: Source = Source {
    title: "NASA EEE-INST-002 with addendum 1, table 4 of sections C1 and R2",
    url: "https://nepp.nasa.gov/docuploads/FFB52B88-36AE-4378-A05B2C084B5EE2CC/EEE-INST-002_add1.pdf",
};
const ECSS: Source = Source {
    title: "ECSS-Q-ST-30-11C Rev. 2, table 6-30",
    url: "https://ecss.nl/wp-content/uploads/2022/07/ECSS-Q-ST-30-11C-Rev.2(23June2021).pdf",
};

/// Capacitor near or above its rated voltage.
pub static CAPACITOR: Rule = Rule {
    id: "capacitor-voltage",
    title: "The steady voltage across a capacitor passes its rating or the chosen share of it.",
    aim: Aim::Stress,
    keep: &[
        "The maker states a higher share for this series.",
        "The supply is lower than its name says.",
    ],
    risks: &["A higher rating in the same size can hold less capacitance."],
    sources: &[NASA],
    check: capacitor,
};

/// Resistor near or above its rated power or voltage.
pub static RESISTOR: Rule = Rule {
    id: "resistor-load",
    title: "The steady power or voltage of a resistor passes its rating or the chosen share of it.",
    aim: Aim::Stress,
    keep: &["The voltage is there for much less time than the part takes to heat up."],
    risks: &["A larger part has more capacitance to its neighbors."],
    sources: &[NASA, ECSS],
    check: resistor,
};

/// Class 2 ceramic that loses value at its working voltage.
pub static BIAS: Rule = Rule {
    id: "capacitor-bias",
    title: "A class 2 ceramic capacitor works at half its rated voltage or more, where it holds much less than its nominal value.",
    aim: Aim::Stress,
    keep: &["The curve of the maker shows enough capacitance at this voltage and temperature."],
    risks: &["More capacitance raises the inrush current and can slow or upset a regulator."],
    sources: &[
        Source {
            title: "Murata GRM188R61E475KE15: 4.7 µF 25 V X5R 0603 holds about 1.3 µF at 10 V, in StarFish Medical, DC bias on capacitance",
            url: "https://starfishmedical.com/resource/dc-bias-on-capacitance/",
        },
        Source {
            title: "Diagnosing class II MLCC effective capacitance and aging under DC bias, Microwaves & RF",
            url: "https://www.mwrf.com/technologies/components/article/21135736/diagnosing-class-ii-mlcc-effective-capacitance-and-aging-under-dc-bias",
        },
    ],
    check: bias,
};

/// Largest share of the rated voltage of a capacitor.
fn voltage_share(profile: Profile, construction: Option<Construction>) -> Option<(f64, Basis)> {
    use Construction::{Aluminium, Ceramic, Film, Molded, Polymer, Tantalum};
    let own = "industrial profile of Electra, which is no standard";
    let nasa = "NASA EEE-INST-002, up to 70 °C";
    let share = match (profile, construction) {
        (Profile::Industrial, Some(Tantalum | Molded)) => (0.5, own),
        (Profile::Industrial, Some(Aluminium)) => (0.9, own),
        (Profile::Industrial, Some(Ceramic | Film | Polymer) | None) => (0.8, own),
        (Profile::Nasa, Some(Ceramic | Film)) => (0.6, nasa),
        (Profile::Nasa, Some(Tantalum | Molded)) => (0.5, nasa),
        // The standards have no share for the others, or it is not in the text that was read.
        (Profile::Nasa | Profile::Ecss, _) => return None,
    };
    Some((share.0, Basis::Limit(share.1)))
}

/// Largest shares of the rated power and working voltage of a resistor.
fn resistor_shares(profile: Profile) -> ([f64; 2], Basis) {
    let (shares, origin) = match profile {
        Profile::Industrial => (
            [0.8, 1.],
            "industrial profile of Electra, which is no standard",
        ),
        Profile::Nasa => ([0.6, 0.8], "NASA EEE-INST-002 for film chips, up to 70 °C"),
        Profile::Ecss => (
            [0.5, 0.8],
            "ECSS-Q-ST-30-11C Rev. 2 for film chips, up to 85 °C",
        ),
    };
    (shares, Basis::Limit(origin))
}

/// Spec, footprint, ends, voltage between them and its basis, for parts with the same stress.
type Loaded<'a> = (Spec, &'a str, [NetId; 2], ElectricPotential, Basis);

fn loaded<'a>(subject: &Subject<'a>, kind: Passive) -> Groups<Loaded<'a>> {
    let mut groups = Groups::new();
    for (id, part) in subject.design.numbered() {
        let Some((found, _)) = part.passive() else {
            continue;
        };
        // The heat of a thermistor is not that of its resistance when it is cold.
        let Some(mut ends) = part.ends().filter(|_| found == kind && !part.varies()) else {
            continue;
        };
        ends.sort_unstable();
        let Some((volts, basis)) = subject.across(ends) else {
            continue;
        };
        if volts.into_base() > 0. {
            let key = (part.spec, part.footprint.as_str(), ends, volts, basis);
            groups.add(key, id);
        }
    }
    groups
}

/// Usual rated voltages.
const RATINGS: [f64; 22] = [
    2.5, 4., 6.3, 10., 16., 25., 35., 50., 63., 80., 100., 160., 200., 250., 350., 400., 450.,
    500., 630., 1000., 2000., 3000.,
];

fn capacitor(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    for ((spec, _, ends, volts, basis), parts) in loaded(subject, Passive::Capacitor).0 {
        let (Some(nominal), Some(rated)) = (spec.nominal, spec.voltage) else {
            continue;
        };
        let share = (volts / rated).into_base();
        let limit = voltage_share(subject.conditions.profile, spec.construction);
        let allowed = limit.as_ref().map_or(1., |(share, _)| *share);
        // A ratio such as 12/20 rounds.
        if share <= allowed * (1. + 1e-9) {
            continue;
        }
        let level = if share > 1. + 1e-9 {
            Level::Error
        } else {
            Level::Warning
        };
        let needed = volts.into_base() / allowed;
        let next = RATINGS.into_iter().find(|v| *v >= needed * (1. - 1e-9));
        let parts = &parts;
        let message = format!(
            "{} ({}, {} rated) at {}: {} of the rated voltage.",
            some(subject.design, parts),
            shown(nominal),
            Measure::from(rated),
            Measure::from(volts),
            Measure::share(share),
        );
        let advice = match next {
            Some(next) => format!(
                "Use a rating of {} or more.",
                Measure::from(ElectricPotential::from_base(next))
            ),
            None => "Use a higher rating, or capacitors in series with balancing resistors.".into(),
        };
        // Above its rating the construction does not matter.
        let guessed = spec.construction == Some(Construction::Molded) && level < Level::Error;
        let verdict = if guessed {
            Verdict::Review
        } else {
            Verdict::Found
        };
        let mut finding = subject
            .finding(&CAPACITOR, (level, verdict), parts, &ends, message, advice)
            .because("voltage across the part", volts, basis)
            .because("rated voltage", rated, Basis::Schematic);
        if guessed {
            finding = finding.assuming(
                "solid tantalum capacitor with manganese dioxide",
                "the footprint is that of a molded chip; a polymer one allows more",
            );
        }
        if let Some((share, basis)) = limit {
            finding = finding.because("allowed share", Measure::share(share), basis);
        }
        if let Some(next) = next {
            let after = Measure::share(volts.into_base() / next);
            finding = finding.gain(
                "share of the rated voltage",
                Measure::share(share),
                after,
                Basis::Calculated,
            );
        }
        out.push(finding);
    }
}

fn resistor(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    let ([most_power, most_voltage], limit) = resistor_shares(subject.conditions.profile);
    for ((spec, _, ends, volts, basis), parts) in loaded(subject, Passive::Resistor).0 {
        let Some(Nominal::Resistance(ohms)) = spec.nominal else {
            continue;
        };
        if ohms.into_base() <= 0. {
            continue;
        }
        let usual = Basis::Assumed("usual for a thick film chip of this size");
        let power: Power = volts * volts / ohms;
        let rated = match (spec.power, spec.chip) {
            (Some(rated), _) => Some((rated, Basis::Schematic)),
            (None, Some(chip)) => Some((chip.power(), usual.clone())),
            (None, None) => None,
        };
        let working = spec.voltage.map(|v| (v, Basis::Schematic));
        let working = working.or(spec.chip.map(|chip| (chip.voltage(), usual)));
        let share = |part: Dimensionless| part.into_base();
        let heat = rated.as_ref().map(|(rated, _)| share(power / *rated));
        let field = working.as_ref().map(|(most, _)| share(volts / *most));
        let hot = heat.is_some_and(|s| s > most_power * (1. + 1e-9));
        let high = field.is_some_and(|s| s > most_voltage * (1. + 1e-9));
        if !hot && !high {
            continue;
        }
        let worst = heat.unwrap_or(0.).max(field.unwrap_or(0.));
        // A usual rating can be wrong for a special part.
        let sure = |basis: &Basis| *basis == Basis::Schematic;
        let known = (!hot || rated.as_ref().is_some_and(|r| sure(&r.1)))
            && (!high || working.as_ref().is_some_and(|w| sure(&w.1)));
        let verdict = if known {
            Verdict::Found
        } else {
            Verdict::Review
        };
        let level = if worst > 1. + 1e-9 {
            Level::Error
        } else {
            Level::Warning
        };
        let parts = &parts;
        let message = format!(
            "{} ({}) at {}: {} of heat.",
            some(subject.design, parts),
            Measure::from(ohms),
            Measure::from(volts),
            Measure::from(power),
        );
        let advice = if hot {
            format!(
                "Use a part rated for {} or more, or raise the value.",
                Measure::from(power / Dimensionless::from_base(most_power))
            )
        } else {
            "Use a larger part, or two in series that share the voltage.".to_owned()
        };
        let mut finding = subject
            .finding(&RESISTOR, (level, verdict), parts, &ends, message, advice)
            .because("voltage across the part", volts, basis)
            .because("power", power, Basis::Calculated);
        if hot && let Some((rated, basis)) = rated {
            finding = finding.because("rated power", rated, basis).because(
                "allowed share of the power",
                Measure::share(most_power),
                limit.clone(),
            );
        }
        if high && let Some((most, basis)) = working {
            finding = finding
                .because("largest working voltage", most, basis)
                .because(
                    "allowed share of the voltage",
                    Measure::share(most_voltage),
                    limit.clone(),
                );
        }
        out.push(finding);
    }
}

fn bias(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    let mut groups = Groups::new();
    for ((spec, _, _, volts, basis), parts) in loaded(subject, Passive::Capacitor).0 {
        let (Some(nominal), Some(rated)) = (spec.nominal, spec.voltage) else {
            continue;
        };
        let share = (volts / rated).into_base();
        // Small values are thick enough to keep theirs, and a class 1 part has no loss.
        let ceramic = spec.construction == Some(Construction::Ceramic);
        let loses = spec.dielectric.is_none_or(|d| d.loses_value());
        if ceramic && loses && nominal.base() > 0.99e-6 && (0.5 - 1e-9..=1.).contains(&share) {
            // One question for all values at the same share of the same rating.
            for part in parts {
                groups.add((rated, volts, basis.clone()), part);
            }
        }
    }
    for ((rated, volts, basis), parts) in groups.0 {
        let mut values: Vec<Nominal> = Vec::new();
        for id in &parts {
            let value = subject.design.part(*id).spec.nominal;
            values.extend(value.filter(|value| !values.contains(value)));
        }
        values.sort_by(|a, b| a.base().total_cmp(&b.base()));
        let values: Vec<String> = values.into_iter().map(|v| shown(v).to_string()).collect();
        let message = format!(
            "{} ({}, {} rated) at {}: {} of the rated voltage, where a class 2 ceramic holds much \
             less than its nominal value.",
            some(subject.design, &parts),
            values.join(", "),
            Measure::from(rated),
            Measure::from(volts),
            Measure::share((volts / rated).into_base()),
        );
        let advice = "Read the capacitance at this voltage from the curve of the maker. If it is \
                      too low, take a higher rating in a larger size, or a polymer capacitor.";
        out.push(
            subject
                .finding(
                    &BIAS,
                    (Level::Note, Verdict::Open),
                    &parts,
                    &[],
                    message,
                    advice.to_owned(),
                )
                .because("voltage across the part", volts, basis)
                .because("rated voltage", rated, Basis::Schematic),
        );
    }
}
