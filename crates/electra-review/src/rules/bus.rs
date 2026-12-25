//! Pull-up resistors of an I2C bus.
use super::{Rule, Source, Subject, active, some};
use crate::design::{Kind, NetId, Nominal, PartId, Passive};
use crate::finding::{Aim, Basis, Finding, Level, Verdict};
use crate::measure::Measure;
use aequitas::systems::si::quantities::{
    Capacitance, ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency, Time,
};

/// I2C pull-ups that are missing, too strong, too weak or doubled.
pub static PULL_UP: Rule = Rule {
    id: "i2c-pull-up",
    title: "The pull-up resistors of an I2C line are missing, doubled, or outside of what the sink current and the rise time allow.",
    aim: Aim::Robustness,
    keep: &[
        "A module on the bus has the pull-up inside.",
        "All devices of the bus sink 20 mA, as those of fast mode plus.",
    ],
    risks: &["A stronger pull-up raises the low level and the current of each low bit."],
    sources: &[
        Source {
            title: "NXP UM10204, I2C-bus specification, tables 9 and 10 and section 7.1",
            url: "https://www.nxp.com/docs/en/user-guide/UM10204.pdf",
        },
        Source {
            title: "TI SLVA689, I2C bus pull-up resistor calculation",
            url: "https://www.ti.com/lit/an/slva689/slva689.pdf",
        },
    ],
    check,
};

/// Resistance up to which a resistor in the line counts as a part of it.
const IN_LINE: f64 = 330.;

/// Whether a name is that of a data or clock line, as `SDA`, `I2C1_SCL` or `SCL_3V3`.
fn line(name: &str) -> bool {
    name.to_ascii_uppercase()
        .split(|c: char| !c.is_ascii_alphanumeric())
        .any(|word| ["SDA", "SCL"].contains(&word.trim_matches(|c: char| c.is_ascii_digit())))
}

fn check(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    let mut done: Vec<NetId> = Vec::new();
    for at in 0..subject.design.nets.len() {
        let net = NetId(at);
        if done.contains(&net) || !line(&subject.design.net(net).name) {
            continue;
        }
        let whole = subject.joined(net, ElectricalImpedance::from_base(IN_LINE));
        // A supply in the set means that a small resistor is the pull-up. Leave it out.
        let whole: Vec<NetId> = whole
            .into_iter()
            .filter(|n| !subject.is_supply(*n))
            .collect();
        out.extend(bus(subject, &whole));
        done.extend(whole);
    }
}

fn bus(subject: &Subject<'_>, nets: &[NetId]) -> Option<Finding> {
    let mut pulls: Vec<(PartId, NetId, ElectricalImpedance)> = Vec::new();
    let mut devices: Vec<PartId> = Vec::new();
    let mut plug = false;
    let mut settled = true;
    for (id, part, pin) in nets.iter().flat_map(|net| subject.design.on(*net)) {
        if active(part.kind) {
            plug |= part.kind == Kind::Connector;
            if !devices.contains(&id) {
                devices.push(id);
            }
        } else if let Some((Passive::Resistor, Nominal::Resistance(value))) = part.passive()
            && let Some([a, b]) = part.ends()
        {
            let other = if a == pin.net { b } else { a };
            if subject.is_supply(other) {
                pulls.push((id, other, value));
            } else if !nets.contains(&other) {
                // It leads to something that is not known, such as a switched supply.
                settled = false;
            }
        } else if !matches!(part.kind, Kind::Diode | Kind::Point) && part.passive().is_none() {
            // A transistor or a network can hold the pull-up.
            settled = false;
        }
    }
    let name = &subject.design.net(nets[0]).name;
    if pulls.is_empty() {
        // Behind a connector there can be a board that has them.
        if !settled || plug || devices.len() < 2 {
            return None;
        }
        let message = format!(
            "{name} joins {} and has no pull-up resistor.",
            some(subject.design, &devices)
        );
        let advice = "Add one pull-up resistor to the supply of the bus.".to_owned();
        return Some(subject.finding(
            &PULL_UP,
            (Level::Warning, Verdict::Review),
            &devices,
            nets,
            message,
            advice,
        ));
    }
    let parts: Vec<PartId> = pulls.iter().map(|(id, ..)| *id).collect();
    let siemens: f64 = pulls.iter().map(|(.., r)| r.into_base().recip()).sum();
    if !siemens.is_finite() {
        return None;
    }
    let total = ElectricalImpedance::from_base(siemens.recip());
    let supply = pulls[0].1;
    if pulls.iter().all(|(_, net, _)| *net == supply)
        && let Some((range, basis)) = subject.volts(supply)
    {
        // UM10204 table 9: 0.4 V at 3 mA above 2 V, and a fifth of the supply at 2 mA below.
        let volts = range[1];
        let (low, sink) = if volts.into_base() > 2. {
            (ElectricPotential::from_base(0.4), 3e-3)
        } else {
            (
                volts * aequitas::systems::si::quantities::Dimensionless::from_base(0.2),
                2e-3,
            )
        };
        let least: ElectricalImpedance = (volts - low) / ElectricCurrent::from_base(sink);
        if total < least {
            let message = format!(
                "The pull-up of {name} is {}, below the least of {} for a {} supply.",
                Measure::from(total),
                Measure::from(least),
                Measure::from(volts),
            );
            let advice = if pulls.len() > 1 {
                format!(
                    "Keep one of {}, at {} or more.",
                    some(subject.design, &parts),
                    Measure::from(least)
                )
            } else {
                format!("Use {} or more.", Measure::from(least))
            };
            let current = |r: ElectricalImpedance| (volts - low) / r;
            return Some(
                subject
                    .finding(
                        &PULL_UP,
                        (Level::Warning, Verdict::Found),
                        &parts,
                        nets,
                        message,
                        advice,
                    )
                    .because("supply of the bus", volts, basis)
                    .because(
                        "least sink current of a device",
                        ElectricCurrent::from_base(sink),
                        Basis::Assumed("standard and fast mode of UM10204"),
                    )
                    .gain(
                        "current of a low bit",
                        current(total),
                        current(least),
                        Basis::Calculated,
                    ),
            );
        }
    }
    if let Some(finding) = slow(subject, nets, &parts, devices.len(), total) {
        return Some(finding);
    }
    if pulls.len() > 1 {
        let message = format!(
            "{name} has {} pull-up resistors, {}, together {}.",
            pulls.len(),
            some(subject.design, &parts),
            Measure::from(total)
        );
        let advice = "One is enough for a bus. Keep one that suits its capacitance.".to_owned();
        return Some(
            subject
                .finding(
                    &PULL_UP,
                    (Level::Note, Verdict::Found),
                    &parts,
                    nets,
                    message,
                    advice,
                )
                .because("all in parallel", total, Basis::Calculated)
                .gain(
                    "parts",
                    Measure::count(pulls.len()),
                    Measure::count(1),
                    Basis::Schematic,
                ),
        );
    }
    None
}

/// Finding if the line rises too slowly for its clock.
fn slow(
    subject: &Subject<'_>,
    nets: &[NetId],
    parts: &[PartId],
    devices: usize,
    total: ElectricalImpedance,
) -> Option<Finding> {
    let stated = |net: &NetId| subject.conditions.net(&subject.design.net(*net).name);
    let clock = nets.iter().filter_map(stated).find_map(|c| c.clock);
    let load = nets.iter().filter_map(stated).find_map(|c| c.capacitance);
    let (speed, speed_basis) = match clock {
        Some(clock) => (clock, Basis::Conditions),
        None => (
            Frequency::from_base(100e3),
            Basis::Assumed("standard mode, the slowest"),
        ),
    };
    // UM10204 table 10: longest rise from 30 % to 70 % of the supply.
    let rise = match speed.into_base() {
        f if f <= 100e3 => 1000e-9,
        f if f <= 400e3 => 300e-9,
        f if f <= 1e6 => 120e-9,
        // High-speed mode has active pull-ups.
        _ => return None,
    };
    let rise = Time::from_base(rise);
    let (load, load_basis) = match load {
        Some(load) => (load, Basis::Conditions),
        None => (
            Capacitance::from_base(10e-12 * devices as f64),
            Basis::Assumed("10 pF for each device, the most that UM10204 allows, and no wiring"),
        ),
    };
    // From 30 % to 70 % an RC circuit takes RC ln(7/3).
    let factor = aequitas::systems::si::quantities::Dimensionless::from_base((7_f64 / 3.).ln());
    let taken: Time = total * load * factor;
    if taken <= rise {
        return None;
    }
    let most: ElectricalImpedance = rise / (load * factor);
    let verdict = if load_basis == Basis::Conditions && speed_basis == Basis::Conditions {
        Verdict::Found
    } else {
        Verdict::Review
    };
    let message = format!(
        "{} rises in {} with its pull-up of {}, and {} are allowed.",
        subject.design.net(nets[0]).name,
        Measure::from(taken),
        Measure::from(total),
        Measure::from(rise),
    );
    let advice = format!("Use {} or less.", Measure::from(most));
    Some(
        subject
            .finding(
                &PULL_UP,
                (Level::Warning, verdict),
                parts,
                nets,
                message,
                advice,
            )
            .because("clock", speed, speed_basis)
            .because("capacitance of the line", load, load_basis)
            .gain("rise time", taken, rise, Basis::Calculated),
    )
}

#[cfg(test)]
mod tests {
    use super::line;

    #[test]
    fn bus_lines_are_known_by_their_names() {
        for name in [
            "SDA",
            "I2C1_SCL",
            "SCL_3V3",
            "/Sensors/SDA1",
            "I2C.SDA",
            "sda",
        ] {
            assert!(line(name), "{name}");
        }
        for name in ["SCLK", "SPI_SCLK", "MISCSDAT", "RESCLK", "SDATA", "N12"] {
            assert!(!line(name), "{name}");
        }
    }
}
