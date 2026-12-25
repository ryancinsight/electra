//! Supplies without a capacitor.
use super::{Rule, Source, Subject, some};
use crate::design::rail::{ground, input_pin, supply_pin};
use crate::design::{Kind, NetId, Pin};
use crate::finding::{Aim, Finding, Level, Verdict};
use aequitas::systems::si::quantities::ElectricalImpedance;
use electra_schematic::kicad::PinType;

/// Supply pins of circuits on a net without any capacitor to ground.
pub static DECOUPLING: Rule = Rule {
    id: "no-decoupling",
    title: "A net feeds the supply pin of a circuit and has no capacitor to ground or to another supply.",
    aim: Aim::Robustness,
    keep: &["The circuit has its capacitors inside, as many modules do."],
    risks: &["Place the capacitor at the pin, with a short way to ground."],
    sources: &[Source {
        title: "Analog Devices MT-101, Decoupling techniques",
        url: "https://www.analog.com/media/en/training-seminars/tutorials/MT-101.pdf",
    }],
    check,
};

/// Whether a pin takes a supply that a capacitor has to hold. A library can type a port or a
/// reference as a supply input, so the name has to agree.
fn needs(pin: &Pin) -> bool {
    supply_pin(&pin.name) || pin.kind == PinType::PowerInput && input_pin(&pin.name)
}

fn check(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    for at in 0..subject.design.nets.len() {
        let net = NetId(at);
        if subject.is_ground(net) {
            continue;
        }
        let mut fed: Vec<_> = subject
            .design
            .on(net)
            .filter(|(_, part, pin)| part.kind == Kind::Integrated && needs(pin))
            .map(|(id, ..)| id)
            .collect();
        fed.dedup();
        if fed.is_empty() {
            continue;
        }
        // The net at the ground pin of a circuit is its ground, whatever its name.
        let returns: Vec<NetId> = fed
            .iter()
            .flat_map(|id| &subject.design.part(*id).pins)
            .filter(|pin| ground(&pin.name) && pin.net != net)
            .map(|pin| pin.net)
            .collect();
        // A link or a small resistor does not part a circuit from its capacitor.
        let whole = subject.joined(net, ElectricalImpedance::from_base(1.), |_| false);
        let held = whole.iter().any(|net| {
            subject.design.on(*net).any(|(_, part, _)| {
                part.stores()
                    && part.pins.iter().any(|pin| {
                        subject.is_ground(pin.net)
                            || returns.contains(&pin.net)
                            || !whole.contains(&pin.net) && subject.is_supply(pin.net)
                    })
            })
        });
        // A net without a driver is one that the drawing leaves open.
        let driven = whole
            .iter()
            .flat_map(|net| subject.design.on(*net))
            .any(|(id, ..)| !fed.contains(&id));
        // The drawing of a simulation has sources without any resistance.
        let ideal = whole
            .iter()
            .flat_map(|net| subject.design.on(*net))
            .any(|(_, part, _)| {
                part.field("Sim.Device") == Some("V")
                    || part.symbol.to_ascii_uppercase().contains("SPICE")
            });
        if held || !driven || ideal {
            continue;
        }
        let message = format!(
            "{} feeds {} and has no capacitor to ground.",
            subject.design.net(net).name,
            some(subject.design, &fed)
        );
        let advice = "Add a ceramic capacitor of about 100 nF at each supply pin.".to_owned();
        out.push(
            subject
                .finding(
                    &DECOUPLING,
                    (Level::Warning, Verdict::Review),
                    &fed,
                    &[net],
                    message,
                    advice,
                )
                .assuming(
                    "the circuits have no capacitor inside",
                    "the schematic does not say whether one is a module",
                ),
        );
    }
}
