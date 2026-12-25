//! Supplies without a capacitor.
use super::{Rule, Source, Subject, some};
use crate::design::rail::supply_pin;
use crate::design::{Kind, NetId, Passive};
use crate::finding::{Aim, Finding, Level, Verdict};
use aequitas::systems::si::quantities::ElectricalImpedance;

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

fn check(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    for at in 0..subject.design.nets.len() {
        let net = NetId(at);
        if subject.is_ground(net) {
            continue;
        }
        let mut fed: Vec<_> = subject
            .design
            .on(net)
            .filter(|(_, part, pin)| part.kind == Kind::Integrated && supply_pin(&pin.name))
            .map(|(id, ..)| id)
            .collect();
        fed.dedup();
        if fed.is_empty() {
            continue;
        }
        // A link or a small resistor does not part a circuit from its capacitor.
        let whole = subject.joined(net, ElectricalImpedance::from_base(1.));
        let held = whole.iter().any(|net| {
            subject.design.on(*net).any(|(_, part, _)| {
                matches!(part.kind, Kind::Passive(Passive::Capacitor))
                    && part.pins.iter().any(|pin| {
                        subject.is_ground(pin.net)
                            || !whole.contains(&pin.net) && subject.is_supply(pin.net)
                    })
            })
        });
        // A net without a driver is one that the drawing leaves open.
        let driven = whole
            .iter()
            .map(|n| subject.design.net(*n).pins.len())
            .sum::<usize>()
            > fed.len();
        if held || !driven {
            continue;
        }
        let message = format!(
            "{} feeds {} and has no capacitor to ground.",
            subject.design.net(net).name,
            some(subject.design, &fed)
        );
        let advice = "Add a ceramic capacitor of about 100 nF at each supply pin.".to_owned();
        out.push(subject.finding(
            &DECOUPLING,
            (Level::Warning, Verdict::Found),
            &fed,
            &[net],
            message,
            advice,
        ));
    }
}
