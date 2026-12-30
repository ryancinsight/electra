//! Pull-up resistors of an I2C bus.
use super::{Rule, Source, Subject, active, some};
use crate::design::{Kind, NetId, Nominal, PartId, Passive};
use crate::finding::{Aim, Basis, Finding, Level, Verdict};
use crate::measure::Measure;
use aequitas::systems::si::quantities::{
    Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency,
    Time,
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
        // A small resistor to a supply is the pull-up, and what else is on the supply is not.
        let limit = ElectricalImpedance::from_base(IN_LINE);
        let whole = subject.joined(net, limit, |net| subject.is_supply(net));
        out.extend(bus(subject, &whole));
        done.extend(whole);
    }
}

fn bus(subject: &Subject<'_>, nets: &[NetId]) -> Option<Finding> {
    let mut pulls: Vec<Pull> = Vec::new();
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
    // The lines of a device that talks to nothing here can be set for another use.
    if devices.len() < 2 {
        return None;
    }
    let name = &subject.design.net(nets[0]).name;
    if pulls.is_empty() {
        // Behind a connector there can be a board that has them.
        if !settled || plug || left_out(subject, nets) {
            return None;
        }
        let message = format!(
            "{name} joins {} and has no pull-up resistor.",
            some(subject.design, &devices)
        );
        let advice = "Add one pull-up resistor to the supply of the bus.".to_owned();
        return Some(
            subject
                .finding(
                    &PULL_UP,
                    (Level::Warning, Verdict::Review),
                    &devices,
                    nets,
                    message,
                    advice,
                )
                .assuming(
                    "no device of the bus turns on a pull-up inside",
                    "one inside a processor is mostly too weak, but some modules have resistors",
                ),
        );
    }
    let parts: Vec<PartId> = pulls.iter().map(|(id, ..)| *id).collect();
    let total = parallel(pulls.iter())?;
    if let Some(finding) = split(subject, nets, &pulls) {
        return Some(finding);
    }
    let mut least = None;
    if let Some(rails) = pulls
        .iter()
        .map(|(_, net, _)| subject.volts(*net))
        .collect::<Option<Vec<_>>>()
        && let Some((range, basis)) = rails
            .into_iter()
            .max_by(|(a, _), (b, _)| a[1].into_base().total_cmp(&b[1].into_base()))
    {
        let sink = Sink::of(range[1], clock(subject, nets));
        least = Some(sink.least);
        if total < sink.least {
            return Some(strong(subject, nets, &parts, total, &sink, basis));
        }
    }
    if let Some(finding) = slow(subject, nets, &parts, devices.len(), total, least) {
        return Some(finding);
    }
    // One that is much weaker than the strongest has another job, such as a level at the start.
    let strongest = pulls
        .iter()
        .map(|(.., r)| r.into_base())
        .fold(f64::INFINITY, f64::min);
    let even = || {
        pulls
            .iter()
            .filter(|(.., r)| r.into_base() < 10. * strongest)
    };
    let parts: Vec<PartId> = even().map(|(id, ..)| *id).collect();
    let total = parallel(even())?;
    if parts.len() > 1 {
        let message = format!(
            "{name} has {} pull-up resistors, {}, together {}.",
            parts.len(),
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
                    Measure::count(parts.len()),
                    Measure::count(1),
                    Basis::Schematic,
                ),
        );
    }
    None
}

/// Resistor of a line with its supply and value.
type Pull = (PartId, NetId, ElectricalImpedance);

/// Resistance of some pull-ups together, unless one of them is a plain wire.
fn parallel<'a>(pulls: impl Iterator<Item = &'a Pull>) -> Option<ElectricalImpedance> {
    let siemens: f64 = pulls.map(|(.., r)| r.into_base().recip()).sum();
    siemens
        .is_finite()
        .then(|| ElectricalImpedance::from_base(siemens.recip()))
}

/// Finding for a line with pull-ups to supplies whose voltages are never the same.
fn split(subject: &Subject<'_>, nets: &[NetId], pulls: &[Pull]) -> Option<Finding> {
    let mut known: Vec<(NetId, [ElectricPotential; 2], Basis)> = Vec::new();
    let mut conflict = None;
    for &(_, net, _) in pulls {
        let Some((far, high_basis)) = subject.volts(net) else {
            continue;
        };
        if let Some((first, own, low_basis)) = known
            .iter()
            .find(|(_, own, _)| far[0] > own[1] || far[1] < own[0])
        {
            conflict = Some((*first, *own, low_basis.clone(), net, far, high_basis));
            break;
        }
        if !known.iter().any(|(seen, ..)| *seen == net) {
            known.push((net, far, high_basis));
        }
    }
    let (first, own, low_basis, other, far, high_basis) = conflict?;
    // The ends of the two ranges that are closest.
    let [low, high] = if far[0] > own[1] {
        [own[1], far[0]]
    } else {
        [own[0], far[1]]
    };
    let name = |net: NetId| &subject.design.net(net).name;
    let message = format!(
        "{} has pull-up resistors to {} and to {}, which have different voltages.",
        name(nets[0]),
        name(first),
        name(other),
    );
    let advice = "Pull the line to the supply of the device that stands the least, or put a level \
                  shifter between the two."
        .to_owned();
    let parts: Vec<PartId> = pulls.iter().map(|(id, ..)| *id).collect();
    let finding = subject.finding(
        &PULL_UP,
        (Level::Warning, Verdict::Found),
        &parts,
        nets,
        message,
        advice,
    );
    Some(
        finding
            .because(format!("voltage of {}", name(first)), low, low_basis)
            .because(format!("voltage of {}", name(other)), high, high_basis),
    )
}

/// Whether the line has a pull-up that is drawn and not fitted. Its author knows then that the
/// devices do without.
fn left_out(subject: &Subject<'_>, nets: &[NetId]) -> bool {
    let pins = nets.iter().flat_map(|net| &subject.design.net(*net).pins);
    pins.map(|(id, _)| subject.design.part(*id)).any(|part| {
        part.absent
            && part.kind == Kind::Passive(Passive::Resistor)
            && part
                .ends()
                .is_some_and(|ends| ends.iter().any(|net| subject.is_supply(*net)))
    })
}

/// Clock that the conditions state for one of the nets of a line.
fn clock(subject: &Subject<'_>, nets: &[NetId]) -> Option<Frequency> {
    let stated = |net: &NetId| subject.conditions.net(&subject.design.net(*net).name);
    nets.iter().filter_map(stated).find_map(|c| c.clock)
}

/// Least pull-up resistance that the devices of a bus can hold low.
struct Sink {
    volts: ElectricPotential,
    current: ElectricCurrent,
    least: ElectricalImpedance,
    /// The clock says which devices are on the bus.
    known: bool,
}

impl Sink {
    /// UM10204 table 9: above 2 V a device holds 0.4 V, and a fifth of the supply below. It sinks
    /// 3 mA there and 2 mA here, and 20 mA in fast mode plus.
    fn of(volts: ElectricPotential, clock: Option<Frequency>) -> Self {
        let high = volts.into_base() > 2.;
        let low = if high {
            ElectricPotential::from_base(0.4)
        } else {
            volts * Dimensionless::from_base(0.2)
        };
        let current = ElectricCurrent::from_base(match clock {
            Some(clock) if clock.into_base() > 400e3 => 20e-3,
            _ if high => 3e-3,
            _ => 2e-3,
        });
        Self {
            volts,
            current,
            least: (volts - low) / current,
            known: clock.is_some(),
        }
    }
}

/// Finding for a pull-up that the devices cannot hold low.
fn strong(
    subject: &Subject<'_>,
    nets: &[NetId],
    parts: &[PartId],
    total: ElectricalImpedance,
    sink: &Sink,
    basis: Basis,
) -> Finding {
    let message = format!(
        "The pull-up of {} is {}, below the least of {} for a {} supply.",
        subject.design.net(nets[0]).name,
        Measure::from(total),
        Measure::from(sink.least),
        Measure::from(sink.volts),
    );
    let least = Measure::from(sink.least);
    let advice = if parts.len() > 1 {
        format!(
            "Keep one of {}, at {least} or more.",
            some(subject.design, parts)
        )
    } else {
        format!("Use {least} or more.")
    };
    let (verdict, origin) = if sink.known {
        (Verdict::Found, Basis::Limit("UM10204 table 9"))
    } else {
        (
            Verdict::Review,
            Basis::Assumed("standard or fast mode of UM10204, as no clock is stated"),
        )
    };
    let current = |r: ElectricalImpedance| sink.least * sink.current / r;
    subject
        .finding(
            &PULL_UP,
            (Level::Warning, verdict),
            parts,
            nets,
            message,
            advice,
        )
        .because("supply of the bus", sink.volts, basis)
        .because("current that every device can sink", sink.current, origin)
        .gain(
            "current of a low bit",
            current(total),
            sink.current,
            Basis::Calculated,
        )
}

/// Finding if the line rises too slowly for its clock.
fn slow(
    subject: &Subject<'_>,
    nets: &[NetId],
    parts: &[PartId],
    devices: usize,
    total: ElectricalImpedance,
    least: Option<ElectricalImpedance>,
) -> Option<Finding> {
    let stated = |net: &NetId| subject.conditions.net(&subject.design.net(*net).name);
    let load = nets.iter().filter_map(stated).find_map(|c| c.capacitance);
    let (speed, speed_basis) = match clock(subject, nets) {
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
    let factor = Dimensionless::from_base((7_f64 / 3.).ln());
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
    let advice = match least {
        Some(least) if most < least => format!(
            "No single resistor fits: the rise needs {} or less, and the devices sink no less than \
             {}. Lower the clock or the capacitance, or add a bus buffer.",
            Measure::from(most),
            Measure::from(least),
        ),
        _ => format!("Use {} or less.", Measure::from(most)),
    };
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
            .because("longest rise", rise, Basis::Limit("UM10204 table 10"))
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
