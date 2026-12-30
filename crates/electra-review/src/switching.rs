//! Review of a switched circuit beyond its nominal run.
//!
//! A simulation with the wanted gate times agrees with itself whatever the parts, the driver
//! and a failure do. [`review_switching`] takes the results of
//! [`qualify`](electra_circuit::transient::circuit::qualify) and states what does not hold. A
//! check that nobody has run is a finding as well, with the verdict [`Verdict::Open`].
use crate::{Basis, Evidence, Finding, Level, Measure, Report, Verdict};
use electra_circuit::ElectricCurrent;
use electra_circuit::transient::circuit::{
    Element, Inductor, Node, Switch, SwitchedNetlist,
    qualify::{Closing, Device, Fault, GateDriver, Report as Campaign, Timeline, Wiring},
};

/// A switched circuit with what is known about it.
#[derive(Clone, Copy)]
pub struct SwitchingSubject<'a> {
    /// The circuit.
    pub net: &'a SwitchedNetlist,
    /// Its gate pattern.
    pub gates: &'a Timeline,
    /// Name of each switch.
    pub name: &'a dyn Fn(Switch) -> String,
    /// What counts as a plain connection.
    pub wiring: Wiring,
    /// Limits of the gate driver.
    pub driver: Option<GateDriver>,
    /// Sets of switches that logic at the driver keeps apart.
    pub interlock: &'a [Vec<Switch>],
    /// Coils that switches can interrupt, with their name and largest current. Leave out those
    /// of the layout.
    pub coils: &'a [(Inductor, &'a str, ElectricCurrent)],
    /// Parts with their ratings.
    pub devices: &'a [Device],
    /// Voltage at which each switch closes, over the time by which tolerances move the edge
    /// against it.
    pub closings: Option<&'a [Closing]>,
    /// Results of the runs with faults, for the same devices.
    pub faults: Option<&'a Campaign>,
}

fn finding(rule: &'static str, level: Level, verdict: Verdict, parts: Vec<String>) -> Finding {
    Finding {
        rule,
        level,
        verdict,
        parts,
        nets: Vec::new(),
        message: String::new(),
        advice: String::new(),
        evidence: Vec::new(),
        gains: Vec::new(),
    }
}
fn say(mut finding: Finding, message: impl Into<String>, advice: impl Into<String>) -> Finding {
    finding.message = message.into();
    finding.advice = advice.into();
    finding
}

/// Check a switched circuit for shorts, driver margins, coils without a path, missing ratings,
/// closings that follow a ring and stress under faults. See [`SwitchingSubject`].
#[must_use]
pub fn review_switching(subject: &SwitchingSubject<'_>) -> Report {
    let mut findings = Vec::new();
    shorts(subject, &mut findings);
    pulses(subject, &mut findings);
    coils(subject, &mut findings);
    ratings(subject, &mut findings);
    closings(subject, &mut findings);
    faults(subject, &mut findings);
    debug_assert!(findings.iter().all(Finding::honest));
    Report {
        findings,
        parts: subject.devices.len(),
        ..Report::default()
    }
}

fn shorts(subject: &SwitchingSubject<'_>, out: &mut Vec<Finding>) {
    let shorts = subject.net.shorts(&subject.wiring);
    let locked = |set: &[Switch]| {
        let inside = |lock: &Vec<Switch>| lock.len() > 1 && lock.iter().all(|s| set.contains(s));
        subject.interlock.iter().any(inside)
    };
    let names = |set: &[Switch]| set.iter().map(|s| (subject.name)(*s)).collect::<Vec<_>>();
    for short in shorts.iter().filter(|s| !locked(&s.closed)) {
        let parts = names(&short.closed);
        let (level, text, advice) = if parts.is_empty() {
            let text = "Diodes alone join two supply levels.".to_owned();
            (
                Level::Error,
                text,
                "Turn a diode around or separate the levels.",
            )
        } else {
            let text = format!("{} together join two supply levels.", parts.join(", "));
            let advice = "Keep the set apart in logic beside the driver, not only in the pattern.";
            (Level::Warning, text, advice)
        };
        out.push(
            say(
                finding("switch-short", level, Verdict::Found, parts),
                text,
                advice,
            )
            .because(
                "voltage between the levels",
                short.voltage,
                Basis::Calculated,
            ),
        );
    }
    let Some(driver) = subject.driver else {
        out.push(say(
            finding("edge-margin", Level::Warning, Verdict::Open, Vec::new()),
            "The gate driver is not known, so the gaps of the pattern are not checked.",
            "State the largest difference between the delays of two outputs and the shortest \
             pulse from its data sheet.",
        ));
        return;
    };
    for gap in subject.gates.tight(&shorts, &driver) {
        let closed = &gap.short.closed;
        let parts = names(closed);
        // Without a gap the pattern itself is wrong.
        let level = if locked(closed) && gap.gap.into_base() > 0. {
            Level::Warning
        } else {
            Level::Error
        };
        out.push(
            say(
                finding("edge-margin", level, Verdict::Found, parts.clone()),
                format!(
                    "The error of the driver can close {} together.",
                    parts.join(", ")
                ),
                "Lengthen the gap beyond the mismatch, or take a driver with matched outputs.",
            )
            .because("gap of the pattern", gap.gap, Basis::Calculated)
            .because("mismatch of the driver", driver.mismatch, Basis::Conditions)
            .because(
                "voltage between the levels",
                gap.short.voltage,
                Basis::Calculated,
            ),
        );
    }
}

fn pulses(subject: &SwitchingSubject<'_>, out: &mut Vec<Finding>) {
    let Some(driver) = subject.driver else {
        return;
    };
    for (window, pulse) in subject.gates.brief(&driver) {
        let name = (subject.name)(window.switch);
        let kind = if pulse { "pulse" } else { "pause" };
        out.push(
            say(
                finding(
                    "short-pulse",
                    Level::Error,
                    Verdict::Found,
                    vec![name.clone()],
                ),
                format!("The driver can lose a {kind} of {name}."),
                "Lengthen it, or take a driver with a shorter minimum pulse.",
            )
            .because(
                format!("length of the {kind}"),
                window.off - window.on,
                Basis::Calculated,
            )
            .because("shortest pulse", driver.pulse, Basis::Conditions)
            .because("mismatch of the driver", driver.mismatch, Basis::Conditions),
        );
    }
}

fn coils(subject: &SwitchingSubject<'_>, out: &mut Vec<Finding>) {
    // Every gate state of the pattern, and the one of a stop.
    let mut states: Vec<Vec<Switch>> = vec![Vec::new()];
    for (closed, _) in subject.gates.steps() {
        if !states.contains(&closed) {
            states.push(closed);
        }
    }
    let unrated = subject.net.unrated(subject.devices);
    let unrated: Vec<[Node; 2]> = unrated
        .iter()
        .filter_map(|p| subject.net.nodes_of(*p))
        .collect();
    for &(coil, name, current) in subject.coils {
        // The highest voltage beyond a rating, and the first end with a part that has none.
        let mut most: Option<(f64, usize)> = None;
        let mut open: Option<usize> = None;
        for (state, closed) in states.iter().enumerate() {
            for end in subject.net.stranded(coil, closed, &subject.wiring) {
                let rise = end.rise(current).into_base();
                // A device that leads away from the part that the current still reaches.
                let bounds = |ends: [Node; 2]| {
                    let [a, b] = ends.map(|node| end.reached.contains(&node));
                    a != b
                };
                let limits = subject.devices.iter().filter(|d| bounds(d.ends()));
                let limits = limits.map(|d| d.rating.voltage.into_base());
                let limit = limits.fold(f64::INFINITY, f64::min);
                if (rise > limit || rise == f64::INFINITY) && most.is_none_or(|m| rise > m.0) {
                    most = Some((rise, state));
                } else if unrated.iter().any(|ends| bounds(*ends)) {
                    open = open.or(Some(state));
                }
            }
        }
        let when = |state: usize| {
            let closed = &states[state];
            if closed.is_empty() {
                return "when every switch opens".to_owned();
            }
            let names: Vec<_> = closed.iter().map(|s| (subject.name)(*s)).collect();
            format!("with only {} closed", names.join(", "))
        };
        let new = |level, verdict| {
            let parts = vec![name.to_owned()];
            finding("coil-without-path", level, verdict, parts)
        };
        if let Some((rise, state)) = most {
            let found = say(
                new(Level::Error, Verdict::Found),
                format!("The current of {name} has no path {}.", when(state)),
                "Add a clamp at its end, or let the last switch open only after the current has \
                 ended. If the current is zero then, show it with a run of that fault.",
            )
            .because("largest current of the coil", current, Basis::Conditions);
            // Without any capacitance there is no number.
            out.push(if rise.is_finite() {
                let rise = electra_circuit::ElectricPotential::from_base(rise);
                let what = "voltage that it makes on the capacitance there";
                found.because(what, rise, Basis::Calculated)
            } else {
                found
            });
        } else if let Some(state) = open {
            out.push(
                say(
                    new(Level::Warning, Verdict::Open),
                    format!(
                        "The current of {name} has no path {}, and a part there has no rating.",
                        when(state)
                    ),
                    "Give the voltage limit of the parts at its end, or add a clamp.",
                )
                .because("largest current of the coil", current, Basis::Conditions),
            );
        }
    }
}

fn ratings(subject: &SwitchingSubject<'_>, out: &mut Vec<Finding>) {
    let unrated = subject.net.unrated(subject.devices);
    if unrated.is_empty() {
        return;
    }
    let mut diodes = 0;
    let mut parts = Vec::new();
    for part in unrated {
        match part {
            Element::Switch(switch) => parts.push((subject.name)(switch)),
            _ => diodes += 1,
        }
    }
    let mut finding = say(
        finding("no-rating", Level::Warning, Verdict::Open, parts),
        "Switches or diodes have no rating, so nothing checks their voltage and current.",
        "Give the limits from the data sheet, clamps and protection parts included.",
    );
    finding.evidence.push(Evidence {
        what: "diodes without a rating".to_owned(),
        value: Some(Measure::count(diodes)),
        basis: Basis::Calculated,
    });
    out.push(finding);
}

/// Share of the largest voltage within the span by which the voltage at a closing may change.
const STEADY: f64 = 0.2;
/// Share of its voltage limit below which a switch closes softly at any instant.
const SOFT: f64 = 0.1;

fn closings(subject: &SwitchingSubject<'_>, out: &mut Vec<Finding>) {
    let new = |level, verdict, parts| finding("closing-voltage", level, verdict, parts);
    let Some(closings) = subject.closings else {
        out.push(say(
            new(Level::Warning, Verdict::Open, Vec::new()),
            "No run shows the voltage at which the switches close.",
            "Run `SwitchedCircuit::closings` with the error of the driver and the tolerance of the \
             parts.",
        ));
        return;
    };
    for device in subject.devices {
        let own = closings.iter().filter(|c| {
            let switch = Element::Switch(c.switch);
            device.parts().any(|part| part == switch)
        });
        // The energy that a closing turns into heat grows with the voltage, so its change counts
        // against the largest one.
        let limit = SOFT * device.rating.voltage.into_base();
        let change = |c: &&Closing| {
            let most = c.range[1].into_base();
            if most.is_infinite() {
                most
            } else if most > limit {
                c.change().into_base() / most
            } else {
                0.
            }
        };
        let Some(worst) = own.max_by(|a, b| change(a).total_cmp(&change(b))) else {
            continue;
        };
        let name = &device.name;
        if worst.range[1].into_base().is_infinite() {
            out.push(
                say(
                    new(Level::Error, Verdict::Found, vec![name.clone()]),
                    format!("The current of a coil has no path if {name} closes late."),
                    "Let the switches overlap, or add a clamp.",
                )
                .because("instant of the closing", worst.at, Basis::Calculated),
            );
        } else if change(&worst) > STEADY {
            out.push(
                say(
                    new(Level::Warning, Verdict::Found, vec![name.clone()]),
                    format!("The voltage at which {name} closes depends on the instant."),
                    "If the node is still on its way, lengthen the dead time. If it rings, let a \
                     reading of the node choose the instant, damp the ring, or state the loss for \
                     the whole tolerance.",
                )
                .because(
                    "time by which the instant can move",
                    worst.span,
                    Basis::Conditions,
                )
                .because("voltage at the closing", worst.voltage, Basis::Simulated)
                .because("least within the span", worst.range[0], Basis::Simulated)
                .because(
                    "largest within the span",
                    worst.range[1],
                    Basis::Simulated,
                ),
            );
        }
    }
}

/// The fault in words.
fn describe(fault: &Fault, subject: &SwitchingSubject<'_>) -> String {
    let edges = subject.gates.edges();
    let name = |edge: &usize| {
        edges.get(*edge).map_or_else(String::new, |e| {
            let way = if e.on { "on" } else { "off" };
            format!("{} {way}", (subject.name)(e.switch))
        })
    };
    let time = |t| Measure::from(t).to_string();
    match fault {
        Fault::None => "without a fault".to_owned(),
        Fault::Delays(_) => "with the delays of one board".to_owned(),
        Fault::Shift { edge, by } => format!("with {} moved by {}", name(edge), time(*by)),
        Fault::Lost { edge } => format!("without the pulse from {}", name(edge)),
        Fault::Stuck { switch, on, .. } => {
            let way = if *on { "on" } else { "off" };
            format!("with {} stuck {way}", (subject.name)(*switch))
        }
        Fault::Shorted { switch, .. } => format!("with {} shorted", (subject.name)(*switch)),
        Fault::Bridged { from, .. } => {
            format!("with two nodes joined from {}", time(from.into_time()))
        }
        Fault::Broken { from, .. } => {
            format!("with a connection open from {}", time(from.into_time()))
        }
        Fault::Dropped { switches, from } => {
            let names: Vec<_> = switches.iter().map(|s| (subject.name)(*s)).collect();
            format!(
                "with {} dropped from {}",
                names.join(", "),
                time(from.into_time())
            )
        }
        Fault::Stop { at } => format!("with a stop at {}", time(at.into_time())),
        _ => format!("with {fault:?}"),
    }
}

fn faults(subject: &SwitchingSubject<'_>, out: &mut Vec<Finding>) {
    let missing = |what: &str| {
        say(
            finding("no-fault-run", Level::Warning, Verdict::Open, Vec::new()),
            format!("No run shows the circuit {what}."),
            "Run `Campaign::single_faults`, `Campaign::stops`, and `Fault::Bridged`, `Broken` and \
             `Dropped` at instants over a period.",
        )
    };
    let Some(campaign) = subject.faults else {
        out.push(missing("with a fault"));
        return;
    };
    let has = |kind: fn(&Fault) -> bool| campaign.cases.iter().any(|c| kind(&c.fault));
    for (kind, what) in [
        (
            (|f| matches!(f, Fault::Shift { .. } | Fault::Delays(_))) as fn(&Fault) -> bool,
            "with an edge early or late",
        ),
        (|f| matches!(f, Fault::Lost { .. }), "without a pulse"),
        (|f| matches!(f, Fault::Stuck { .. }), "with a gate stuck"),
        (
            |f| matches!(f, Fault::Shorted { .. }),
            "with a shorted transistor",
        ),
        (|f| matches!(f, Fault::Stop { .. }), "after a stop"),
        (
            |f| matches!(f, Fault::Bridged { .. }),
            "with two nodes shorted, such as those of its load",
        ),
        (
            |f| matches!(f, Fault::Broken { .. }),
            "with a connection open, such as that of its load",
        ),
        (
            |f| matches!(f, Fault::Dropped { .. }),
            "with a gate driver that has lost its supply",
        ),
    ] {
        if !has(kind) {
            out.push(missing(what));
        }
    }
    for (k, case) in campaign.cases.iter().enumerate() {
        if let Some(error) = case.error {
            let text = describe(&campaign.cases[k].fault, subject);
            out.push(say(
                finding("fault-stress", Level::Error, Verdict::Found, Vec::new()),
                format!("The run {text} ends early: {error}."),
                "Give the current a path, or model what the parts do there.",
            ));
        }
    }
    let beyond = campaign.beyond(subject.devices);
    for (k, device) in subject.devices.iter().enumerate() {
        let own: Vec<usize> = beyond.iter().filter(|b| b.1 == k).map(|b| b.0).collect();
        let cases = own.iter().map(|&c| &campaign.cases[c]);
        // Worst case by its share of either limit.
        let share = |case: &&electra_circuit::transient::circuit::qualify::Case| {
            let stress = &case.stress[k];
            let voltage = stress.voltage.into_base() / device.rating.voltage.into_base();
            voltage.max(stress.current.into_base() / device.rating.current.into_base())
        };
        let Some(worst) = cases.max_by(|a, b| share(a).total_cmp(&share(b))) else {
            continue;
        };
        let stress = &worst.stress[k];
        let normal = own.iter().any(|&c| campaign.cases[c].fault == Fault::None);
        let text = if normal {
            format!("{} exceeds a rating without any fault.", device.name)
        } else {
            let text = describe(&worst.fault, subject);
            format!(
                "{} exceeds a rating in {} cases, most {text}.",
                device.name,
                own.len()
            )
        };
        out.push(
            say(
                finding(
                    "fault-stress",
                    Level::Error,
                    Verdict::Found,
                    vec![device.name.clone()],
                ),
                text,
                "Limit the current or voltage, detect the fault sooner, or take a larger part.",
            )
            .because("largest voltage", stress.voltage, Basis::Simulated)
            .because("voltage limit", device.rating.voltage, Basis::Conditions)
            .because("largest current", stress.current, Basis::Simulated)
            .because("current limit", device.rating.current, Basis::Conditions)
            .because(
                "time above the current limit",
                stress.over,
                Basis::Simulated,
            ),
        );
    }
}

/// One supply voltage at which the circuit ran.
#[derive(Clone, Copy, Debug)]
pub struct OperatingPoint<'a> {
    /// Voltage between the supply levels.
    pub supply: electra_circuit::ElectricPotential,
    /// Parts with their ratings at this point.
    pub devices: &'a [Device],
    /// Runs with faults at this supply.
    pub faults: Option<&'a Campaign>,
}

/// Share of the supply by which a run may miss an end of the stated range.
const NEAR: f64 = 0.01;

/// Check a stated range of supply voltages against the points that ran.
///
/// Stresses under a fault do not follow from another supply by proportion: drops of diodes stay
/// the same, output capacitances change with the voltage, and channels saturate. Both ends of
/// the range need runs with faults of their own. No part may exceed its rating, and no run may
/// end early, at any point within the range.
#[must_use]
pub fn review_supply_range(
    range: [electra_circuit::ElectricPotential; 2],
    points: &[OperatingPoint<'_>],
) -> Report {
    let mut findings = Vec::new();
    let [low, high] = range.map(|v| v.into_base());
    let [low, high] = [low.min(high), low.max(high)];
    let near = |end: f64, v: f64| (v - end).abs() <= NEAR * end.abs();
    let ran = |p: &&OperatingPoint<'_>| {
        let faults = |c: &Campaign| c.cases.iter().any(|c| c.fault != Fault::None);
        p.faults.is_some_and(faults)
    };
    let ends = [low, high];
    for &end in &ends[..if low == high { 1 } else { 2 }] {
        let runs = |p: &OperatingPoint<'_>| near(end, p.supply.into_base());
        if !points.iter().filter(ran).any(runs) {
            findings.push(
                say(
                    finding("supply-range", Level::Warning, Verdict::Open, Vec::new()),
                    "No run with faults at an end of the stated supply range.",
                    "Run the campaign there. Do not scale the values of another supply.",
                )
                .because(
                    "supply without a run",
                    electra_circuit::ElectricPotential::from_base(end),
                    Basis::Conditions,
                ),
            );
        }
    }
    for point in points {
        let supply = point.supply.into_base();
        let within = low <= supply && supply <= high || near(low, supply) || near(high, supply);
        let Some(campaign) = point.faults.filter(|_| within) else {
            continue;
        };
        let early = campaign.cases.iter().filter(|c| c.error.is_some()).count();
        if early > 0 {
            findings.push(
                say(
                    finding("supply-range", Level::Error, Verdict::Found, Vec::new()),
                    format!("{early} runs within the supply range end early."),
                    "Give the current a path, or model what the parts do there.",
                )
                .because("supply", point.supply, Basis::Conditions),
            );
        }
        let beyond = campaign.beyond(point.devices);
        for (k, device) in point.devices.iter().enumerate() {
            let own: Vec<_> = beyond.iter().filter(|b| b.1 == k).map(|b| b.0).collect();
            let stress = own.iter().map(|&case| &campaign.cases[case].stress[k]);
            // The largest voltage and the largest current can come from different faults.
            let Some((voltage, current)) = stress
                .map(|s| (s.voltage, s.current))
                .reduce(|a, b| (a.0.max(b.0), a.1.max(b.1)))
            else {
                continue;
            };
            findings.push(
                say(
                    finding(
                        "supply-range",
                        Level::Error,
                        Verdict::Found,
                        vec![device.name.clone()],
                    ),
                    format!(
                        "{} exceeds a rating within the supply range in {} cases.",
                        device.name,
                        own.len()
                    ),
                    "Take a part with a higher rating or narrow the range.",
                )
                .because("supply", point.supply, Basis::Conditions)
                .because("largest voltage", voltage, Basis::Simulated)
                .because("voltage limit", device.rating.voltage, Basis::Conditions)
                .because("largest current", current, Basis::Simulated)
                .because("current limit", device.rating.current, Basis::Conditions),
            );
        }
    }
    debug_assert!(findings.iter().all(Finding::honest));
    Report {
        findings,
        parts: points.first().map_or(0, |p| p.devices.len()),
        ..Report::default()
    }
}
