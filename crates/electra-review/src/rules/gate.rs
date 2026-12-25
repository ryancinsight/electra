//! Gates that nothing holds.
use super::{Rule, Subject};
use crate::design::{Kind, NetId, Part, Passive};
use crate::finding::{Aim, Finding, Level, Verdict};

/// Gate of a transistor that only a connector or a port of a processor drives.
pub static FLOATING: Rule = Rule {
    id: "floating-gate",
    title: "The gate of a transistor is only driven by a pin that can be open, so the transistor can turn on by itself.",
    aim: Aim::Robustness,
    keep: &["The port has its own pull resistor from the first moment of the supply on."],
    risks: &["A pull resistor draws a small current while the gate is on."],
    sources: &[],
    check,
};

/// Whether a pin is a general port of a processor, which is open until the program sets it.
fn port(name: &str) -> bool {
    let first = name
        .split(['/', '-', '('])
        .next()
        .unwrap_or(name)
        .to_ascii_uppercase();
    let digits = |text: &str| !text.is_empty() && text.bytes().all(|b| b.is_ascii_digit());
    let after = |prefix: &str| {
        first
            .strip_prefix(prefix)
            .map(|rest| rest.trim_start_matches('_'))
    };
    // `GPIO12`, `IO5`, `PA3` and `P0.13`.
    ["GPIO", "IO"]
        .iter()
        .any(|prefix| after(prefix).is_some_and(digits))
        || after("P").is_some_and(|rest| {
            let letter = rest.strip_prefix(|c: char| c.is_ascii_uppercase());
            letter.is_some_and(digits)
                || rest
                    .split_once('.')
                    .is_some_and(|(a, b)| digits(a) && digits(b))
        })
}

fn gate(part: &Part) -> Option<NetId> {
    let pin = |names: [&str; 2]| {
        part.pins
            .iter()
            .find(|pin| names.contains(&pin.name.to_ascii_uppercase().as_str()))
    };
    // A source beside the gate tells a field-effect transistor from a bipolar one.
    pin(["S", "SOURCE"])?;
    pin(["G", "GATE"]).map(|pin| pin.net)
}

fn check(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    for (id, part) in subject.design.numbered() {
        if part.kind != Kind::Transistor || part.absent {
            continue;
        }
        let Some(net) = gate(part) else { continue };
        // One resistor in series can lead to the pin that drives the gate.
        let mut nets = vec![net];
        let mut drivers = Vec::new();
        let mut held = subject.is_ground(net) || subject.is_supply(net);
        let mut at = 0;
        while at < nets.len() && !held {
            for (other, like, pin) in subject.design.on(nets[at]) {
                if other == id || like.kind == Kind::Transistor && gate(like) == Some(pin.net) {
                    continue;
                }
                match (like.kind, like.ends()) {
                    (Kind::Connector, _) => drivers.push(other),
                    (Kind::Integrated, _) if port(&pin.name) => drivers.push(other),
                    // To ground it cannot hold a gate, but only slow it.
                    (Kind::Passive(Passive::Capacitor), _) => {}
                    (Kind::Passive(Passive::Resistor), Some([a, b])) => {
                        let next = if a == nets[at] { b } else { a };
                        let through = nets.contains(&next)
                            || !subject.is_ground(next)
                                && !subject.is_supply(next)
                                && nets.len() == 1;
                        if through && !nets.contains(&next) {
                            nets.push(next);
                        }
                        held |= !through;
                    }
                    _ => held = true,
                }
            }
            at += 1;
        }
        if held || drivers.is_empty() {
            continue;
        }
        drivers.dedup();
        let driver = subject.design.part(drivers[0]);
        let when = if driver.kind == Kind::Connector {
            "nothing is plugged in"
        } else {
            "the program sets the port"
        };
        let until = if driver.kind == Kind::Connector {
            "while"
        } else {
            "until"
        };
        let message = format!(
            "The gate of {} is only on {}, and floats {until} {when}.",
            part.reference, driver.reference
        );
        let advice = "Add a resistor of 10 kΩ to 100 kΩ from the gate to the source.".to_owned();
        let mut parts = vec![id];
        parts.extend(drivers);
        let (what, why) = if driver.kind == Kind::Connector {
            (
                "the board gets its supply while nothing drives the connector",
                "the schematic does not say what is plugged in",
            )
        } else {
            (
                "the port has no pull resistor from the start",
                "most ports are open until the program sets them",
            )
        };
        out.push(
            subject
                .finding(
                    &FLOATING,
                    (Level::Warning, Verdict::Review),
                    &parts,
                    &[net],
                    message,
                    advice,
                )
                .assuming(what, why),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::port;

    #[test]
    fn ports_are_known_by_their_names() {
        for name in ["PA3", "P0.13", "GPIO12", "IO5", "PB12/SPI2_NSS", "GPIO_4"] {
            assert!(port(name), "{name}");
        }
        for name in ["OUT", "PGOOD", "HO", "IOUT", "LX", "P", "PWM1", "IO"] {
            assert!(!port(name), "{name}");
        }
    }
}
