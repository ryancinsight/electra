//! Coils that a transistor switches.
use super::{Rule, Source, Subject};
use crate::design::{Kind, NetId, PartId, Passive};
use crate::finding::{Aim, Finding, Level, Verdict};

/// Coil of a relay, valve or motor whose current has no path when its transistor opens.
pub static CLAMP: Rule = Rule {
    id: "coil-without-clamp",
    title: "A transistor switches a coil, and nothing limits the voltage when it opens.",
    aim: Aim::Robustness,
    keep: &[
        "The transistor is rated for the avalanche energy of the coil at its switching rate.",
        "The diode is inside the relay.",
    ],
    risks: &[
        "A plain diode slows the release. A Zener diode in series with it keeps the release fast.",
    ],
    sources: &[Source {
        title: "TE Connectivity 13C3311, Coil suppression can reduce relay life",
        url: "https://www.te.com/commerce/DocumentDelivery/DDEController?Action=srchrtrv&DocNm=13C3311_AppNote&DocType=CS&DocLang=EN",
    }],
    check,
};

/// Nets of the coil of a relay or motor.
fn coil(subject: &Subject<'_>, id: PartId) -> Option<[NetId; 2]> {
    let part = subject.design.part(id);
    let named = |names: &[&str]| {
        part.pins
            .iter()
            .find(|pin| {
                names
                    .iter()
                    .any(|n| pin.name.eq_ignore_ascii_case(n) || pin.number.eq_ignore_ascii_case(n))
            })
            .map(|pin| pin.net)
    };
    let ends = part.ends().or_else(|| {
        Some([
            named(&["A1", "COIL+", "COIL1"])?,
            named(&["A2", "COIL-", "COIL2"])?,
        ])
    })?;
    (ends[0] != ends[1]).then_some(ends)
}

fn check(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    for (id, part) in subject.design.numbered() {
        if part.kind != Kind::Actuator || part.absent {
            continue;
        }
        let Some(ends) = coil(subject, id) else {
            continue;
        };
        for (net, far) in [(ends[0], ends[1]), (ends[1], ends[0])] {
            if subject.is_ground(net)
                || subject.is_supply(net)
                || clamped(subject, net)
                || clamped(subject, far) && !subject.is_supply(far) && !subject.is_ground(far)
            {
                continue;
            }
            let mut switches = Vec::new();
            let mut known = true;
            for (other, like, pin) in subject.design.on(net) {
                match like.kind {
                    Kind::Transistor => {
                        // The control pin of a transistor does not open the coil.
                        if !["G", "B", "GATE", "BASE"]
                            .contains(&pin.name.to_ascii_uppercase().as_str())
                        {
                            switches.push(other);
                        }
                    }
                    _ if other == id => {}
                    Kind::Passive(_) => {}
                    // A driver circuit or something behind a connector can hold the clamp.
                    _ => known = false,
                }
            }
            // Two transistors are a half bridge, whose diodes take over the current.
            if switches.len() != 1 || !known {
                continue;
            }
            let transistor = &subject.design.part(switches[0]).reference;
            let message = format!(
                "{transistor} switches the coil of {}, and no diode takes over its current.",
                part.reference
            );
            let advice = "Put a diode across the coil, or a Zener diode or suppressor across the transistor.".to_owned();
            let parts: Vec<PartId> = switches.into_iter().chain([id]).collect();
            out.push(
                subject
                    .finding(
                        &CLAMP,
                        (Level::Warning, Verdict::Review),
                        &parts,
                        &[net],
                        message,
                        advice,
                    )
                    .assuming(
                        "neither the coil nor the transistor holds a clamp of its own",
                        "the schematic shows none",
                    ),
            );
        }
    }
}

/// Whether a part on a net can take the current of a coil: a diode, a suppressor, or a capacitor
/// with or without its resistor.
fn clamped(subject: &Subject<'_>, net: NetId) -> bool {
    subject.design.on(net).any(|(_, part, _)| match part.kind {
        Kind::Diode => true,
        Kind::Passive(Passive::Capacitor) => true,
        Kind::Passive(Passive::Resistor) => part.ends().is_some_and(|[a, b]| {
            let other = if a == net { b } else { a };
            subject.design.net(other).pins.len() == 2
                && subject
                    .design
                    .on(other)
                    .any(|(_, p, _)| matches!(p.kind, Kind::Passive(Passive::Capacitor)))
        }),
        Kind::Other => {
            let letters = part
                .reference
                .trim_end_matches(|c: char| c.is_ascii_digit());
            ["RV", "VR", "MOV", "VDR"].contains(&letters)
        }
        _ => false,
    })
}
