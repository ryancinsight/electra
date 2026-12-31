//! Review of a switched circuit beyond its nominal run.
//!
//! A simulation with the wanted gate times agrees with itself whatever the parts, the driver
//! and a failure do. [`review_switching`] takes the results of
//! [`qualify`](electra_circuit::transient::circuit::qualify) and states what does not hold. A
//! check that nobody has run is a finding as well, with the verdict [`Verdict::Open`].
use crate::{Basis, Evidence, Finding, Level, Measure, Report, Verdict};
use aequitas::systems::si::levels::Decibel;
use aequitas::systems::si::quantities::Power;
use electra_circuit::nonlinear::{LoopMarginLimits, StabilityMargins};
use electra_circuit::receiver::BlankingWindow;
use electra_circuit::transient::circuit::{
    Element, Inductor, Node, Switch, SwitchedNetlist,
    qualify::{
        Closing, CommandLink, CurrentSense, DeadTimeBudget, Device, DiscreteLoopAudit,
        DriverTiming, Fault, GateDriver, LeadTimeBudget, Reference, Refused, Report as Campaign,
        Timeline, Wiring,
    },
};
use electra_circuit::{ElectricCurrent, ElectricPotential, Frequency, Inductance, Instant, Time};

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
    if !driver.is_valid() {
        out.push(say(
            finding("edge-margin", Level::Error, Verdict::Found, Vec::new()),
            "Gate driver timing parameters are invalid (negative or non-finite mismatch/pulse).",
            "Provide finite, non-negative driver mismatch and minimum pulse width from the data \
             sheet so shoot-through cannot be masked.",
        ));
    }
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

/// Command-interface timing, CMTI, and lead-time check input for one control node.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct CommandLinkCheck<'a> {
    /// Name of the interface or switch.
    pub name: &'a str,
    /// Control interface specification.
    pub link: CommandLink,
    /// Reference node trace from [`SwitchedCircuit::references`], if simulated.
    pub reference: Option<&'a Reference>,
    /// Optional propagation lead-time budget required ahead of switching.
    pub lead_budget: Option<LeadTimeBudget>,
}

impl<'a> CommandLinkCheck<'a> {
    /// Construct a command-link check for `name` with specification `link`.
    #[must_use]
    pub const fn new(name: &'a str, link: CommandLink) -> Self {
        Self {
            name,
            link,
            reference: None,
            lead_budget: None,
        }
    }

    /// Attach a simulated [`Reference`] path.
    #[must_use]
    pub const fn with_reference(mut self, reference: &'a Reference) -> Self {
        self.reference = Some(reference);
        self
    }

    /// Attach a [`LeadTimeBudget`] to verify quiet-window command lead headroom.
    #[must_use]
    pub const fn with_lead_budget(mut self, lead_budget: LeadTimeBudget) -> Self {
        self.lead_budget = Some(lead_budget);
        self
    }
}

/// Transmit pulse and receiver blanking coordination check.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct BlankingCheck<'a> {
    /// Name of the transmit channel or switch.
    pub name: &'a str,
    /// Active transmit intervals `[start, end]`.
    pub tx_windows: &'a [(Instant, Instant)],
    /// Post-transmit ringdown guard appended to every TX window (`>= 0`).
    pub ringdown_guard: Time,
    /// Receiver blanking windows covering transmit and ringdown.
    pub blanking_windows: &'a [BlankingWindow],
}

impl<'a> BlankingCheck<'a> {
    /// Construct a transmit/blanking coordination check.
    #[must_use]
    pub const fn new(
        name: &'a str,
        tx_windows: &'a [(Instant, Instant)],
        ringdown_guard: Time,
        blanking_windows: &'a [BlankingWindow],
    ) -> Self {
        Self {
            name,
            tx_windows,
            ringdown_guard,
            blanking_windows,
        }
    }
}

/// Current-sense overcurrent trip, false-trip, blanking, and phase-lag check.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct SenseDelayCheck<'a> {
    /// Name of the sensed switch or channel.
    pub name: &'a str,
    /// Current-sense path specification.
    pub sense: CurrentSense,
    /// Overcurrent comparator trip threshold.
    pub trip_threshold: ElectricCurrent,
    /// Peak current rating of the protected switch or inductor.
    pub peak_rating: ElectricCurrent,
    /// Maximum nominal operating peak current (for false-trip check).
    pub nominal_peak: ElectricCurrent,
    /// Voltage across the inductor during on-time (sets `di/dt = across / coil`).
    pub across: ElectricPotential,
    /// Sensed inductance.
    pub coil: Inductance,
    /// Optional leading-edge blanking (LEB) time.
    pub leb: Option<Time>,
    /// Optional minimum switch on-time paired with `leb`.
    pub min_on_time: Option<Time>,
    /// Optional control-loop crossover frequency `f_c` for sense phase-lag check.
    pub crossover_frequency: Option<Frequency>,
    /// Maximum acceptable sense phase lag at `f_c` in degrees (defaults to `10.0°`).
    pub max_phase_lag_deg: Option<f64>,
}

impl<'a> SenseDelayCheck<'a> {
    /// Construct a current-sense protection check.
    #[must_use]
    pub const fn new(
        name: &'a str,
        sense: CurrentSense,
        trip_threshold: ElectricCurrent,
        peak_rating: ElectricCurrent,
        nominal_peak: ElectricCurrent,
        across: ElectricPotential,
        coil: Inductance,
    ) -> Self {
        Self {
            name,
            sense,
            trip_threshold,
            peak_rating,
            nominal_peak,
            across,
            coil,
            leb: None,
            min_on_time: None,
            crossover_frequency: None,
            max_phase_lag_deg: None,
        }
    }

    /// Attach leading-edge blanking time and minimum switch on-time for LEB collision checking.
    #[must_use]
    pub const fn with_leb(mut self, leb: Time, min_on_time: Time) -> Self {
        self.leb = Some(leb);
        self.min_on_time = Some(min_on_time);
        self
    }

    /// Attach control-loop crossover frequency and optional phase-lag limit in degrees.
    #[must_use]
    pub const fn with_crossover(
        mut self,
        crossover_frequency: Frequency,
        max_phase_lag_deg: Option<f64>,
    ) -> Self {
        self.crossover_frequency = Some(crossover_frequency);
        self.max_phase_lag_deg = max_phase_lag_deg;
        self
    }
}

/// ZVS completion and body-diode conduction loss check for one dead-time transition.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct DeadTimeLossCheck<'a> {
    /// Name of the switching leg or transition.
    pub name: &'a str,
    /// Commanded dead time.
    pub commanded_dead_time: Time,
    /// Dead-time and ZVS transition budget.
    pub budget: DeadTimeBudget,
    /// Switching frequency.
    pub switching_frequency: Frequency,
    /// Body-diode forward voltage drop.
    pub body_diode_drop: ElectricPotential,
    /// Commutating inductor current during dead time.
    pub commutating_current: ElectricCurrent,
    /// Optional body-diode conduction loss limit for this transition.
    pub max_body_diode_loss: Option<Power>,
}

impl<'a> DeadTimeLossCheck<'a> {
    /// Construct a dead-time ZVS / body-diode loss check.
    #[must_use]
    pub const fn new(
        name: &'a str,
        commanded_dead_time: Time,
        budget: DeadTimeBudget,
        switching_frequency: Frequency,
        body_diode_drop: ElectricPotential,
        commutating_current: ElectricCurrent,
    ) -> Self {
        Self {
            name,
            commanded_dead_time,
            budget,
            switching_frequency,
            body_diode_drop,
            commutating_current,
            max_body_diode_loss: None,
        }
    }

    /// Set the maximum acceptable body-diode conduction loss for this transition.
    #[must_use]
    pub const fn with_max_loss(mut self, max_loss: Power) -> Self {
        self.max_body_diode_loss = Some(max_loss);
        self
    }
}

/// Discrete-time cycle-by-cycle timing feedback-loop check input for [`review_switching_timing`].
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct DiscreteLoopCheck<'a> {
    /// Name of the control loop.
    pub name: &'a str,
    /// Dimension-erased audit summary from [`Correction::audit`](electra_circuit::transient::circuit::qualify::Correction::audit).
    pub audit: &'a DiscreteLoopAudit,
    /// Maximum acceptable spectral radius `< 1.0` (defaults to `0.95`).
    pub max_spectral_radius: f64,
    /// Maximum acceptable discrete sensitivity peak `M_s` (defaults to `2.5`).
    pub max_sensitivity_peak: f64,
    /// Maximum acceptable reading-noise amplification (defaults to `2.0`).
    pub max_noise_amplification: f64,
}

impl<'a> DiscreteLoopCheck<'a> {
    /// Construct a discrete-time loop check with default margin thresholds.
    #[must_use]
    pub const fn new(name: &'a str, audit: &'a DiscreteLoopAudit) -> Self {
        Self {
            name,
            audit,
            max_spectral_radius: 0.95,
            max_sensitivity_peak: 2.5,
            max_noise_amplification: 2.0,
        }
    }

    /// Override maximum acceptable spectral radius, sensitivity peak, and noise amplification.
    #[must_use]
    pub const fn with_limits(
        mut self,
        max_spectral_radius: f64,
        max_sensitivity_peak: f64,
        max_noise_amplification: f64,
    ) -> Self {
        self.max_spectral_radius = max_spectral_radius;
        self.max_sensitivity_peak = max_sensitivity_peak;
        self.max_noise_amplification = max_noise_amplification;
        self
    }
}

/// Continuous-time small-signal feedback-loop stability check input for [`review_switching_timing`].
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct ContinuousLoopCheck<'a> {
    /// Name of the feedback loop (e.g. `"buck_vloop"`).
    pub name: &'a str,
    /// Computed Bode stability margins from [`compute_stability_margins`](electra_circuit::compute_stability_margins).
    pub margins: &'a StabilityMargins,
    /// Target stability-margin limits.
    pub limits: LoopMarginLimits,
}

impl<'a> ContinuousLoopCheck<'a> {
    /// Construct a continuous-time feedback-loop check against `limits`.
    #[must_use]
    pub const fn new(
        name: &'a str,
        margins: &'a StabilityMargins,
        limits: LoopMarginLimits,
    ) -> Self {
        Self {
            name,
            margins,
            limits,
        }
    }
}

/// Extended switching-timing subject for [`review_switching_timing`].
#[derive(Clone, Copy)]
#[non_exhaustive]
pub struct SwitchingTimingSubject<'a> {
    /// Base switching subject (netlist, timeline, switch naming, wiring, interlock, closings).
    pub base: SwitchingSubject<'a>,
    /// Optional per-switch asymmetric [`DriverTiming`] lookup.
    pub driver_timing: Option<&'a dyn Fn(Switch) -> DriverTiming>,
    /// Optional per-switch end-to-end [`LeadTimeBudget`] lookup (overrides `driver_timing` for
    /// dead-time bounds when present).
    pub lead_budgets: Option<&'a dyn Fn(Switch) -> LeadTimeBudget>,
    /// Whether `base.gates` has already been pre-compensated by midpoint lead times.
    pub precompensated: bool,
    /// Minimum required asymmetric dead-time margin (`>= 0`).
    pub min_dead_margin: Time,
    /// Optional digital PWM / timer quantization step for `quantization-closing-drift`.
    pub timer_step: Option<Time>,
    /// ZVS and body-diode conduction loss checks.
    pub dead_time_losses: &'a [DeadTimeLossCheck<'a>],
    /// Command-interface voltage, window, CMTI, and lead-time checks.
    pub command_links: &'a [CommandLinkCheck<'a>],
    /// Transmit/receive blanking coordination checks.
    pub blanking: &'a [BlankingCheck<'a>],
    /// Current-sense trip overshoot, false trip, LEB, and phase-lag checks.
    pub sense_delays: &'a [SenseDelayCheck<'a>],
    /// Discrete-time cycle-by-cycle timing feedback-loop audits.
    pub discrete_loops: &'a [DiscreteLoopCheck<'a>],
    /// Continuous-time small-signal feedback-loop stability checks.
    pub continuous_loops: &'a [ContinuousLoopCheck<'a>],
}

impl<'a> SwitchingTimingSubject<'a> {
    /// Wrap a [`SwitchingSubject`] with empty optional timing checks.
    #[must_use]
    pub fn new(base: SwitchingSubject<'a>) -> Self {
        Self {
            base,
            driver_timing: None,
            lead_budgets: None,
            precompensated: false,
            min_dead_margin: Time::default(),
            timer_step: None,
            dead_time_losses: &[],
            command_links: &[],
            blanking: &[],
            sense_delays: &[],
            discrete_loops: &[],
            continuous_loops: &[],
        }
    }

    /// Supply per-switch asymmetric [`DriverTiming`].
    #[must_use]
    pub fn with_driver_timing(mut self, driver_timing: &'a dyn Fn(Switch) -> DriverTiming) -> Self {
        self.driver_timing = Some(driver_timing);
        self
    }

    /// Supply per-switch end-to-end [`LeadTimeBudget`].
    #[must_use]
    pub fn with_lead_budgets(mut self, lead_budgets: &'a dyn Fn(Switch) -> LeadTimeBudget) -> Self {
        self.lead_budgets = Some(lead_budgets);
        self
    }

    /// Mark whether `base.gates` is already lead-time pre-compensated.
    #[must_use]
    pub const fn with_precompensated(mut self, precompensated: bool) -> Self {
        self.precompensated = precompensated;
        self
    }

    /// Set the minimum required asymmetric dead-time margin.
    #[must_use]
    pub const fn with_min_dead_margin(mut self, min_dead_margin: Time) -> Self {
        self.min_dead_margin = min_dead_margin;
        self
    }

    /// Set the digital timer quantization step.
    #[must_use]
    pub const fn with_timer_step(mut self, step: Time) -> Self {
        self.timer_step = Some(step);
        self
    }

    /// Attach ZVS / body-diode loss checks.
    #[must_use]
    pub const fn with_dead_time_losses(mut self, checks: &'a [DeadTimeLossCheck<'a>]) -> Self {
        self.dead_time_losses = checks;
        self
    }

    /// Attach command-link / CMTI / lead-time checks.
    #[must_use]
    pub const fn with_command_links(mut self, checks: &'a [CommandLinkCheck<'a>]) -> Self {
        self.command_links = checks;
        self
    }

    /// Attach transmit/blanking coordination checks.
    #[must_use]
    pub const fn with_blanking(mut self, checks: &'a [BlankingCheck<'a>]) -> Self {
        self.blanking = checks;
        self
    }

    /// Attach current-sense delay / trip / LEB / phase-lag checks.
    #[must_use]
    pub const fn with_sense_delays(mut self, checks: &'a [SenseDelayCheck<'a>]) -> Self {
        self.sense_delays = checks;
        self
    }

    /// Attach discrete-time cycle-by-cycle timing feedback-loop audits.
    #[must_use]
    pub const fn with_discrete_loops(mut self, checks: &'a [DiscreteLoopCheck<'a>]) -> Self {
        self.discrete_loops = checks;
        self
    }

    /// Attach continuous-time small-signal feedback-loop stability checks.
    #[must_use]
    pub const fn with_continuous_loops(mut self, checks: &'a [ContinuousLoopCheck<'a>]) -> Self {
        self.continuous_loops = checks;
        self
    }
}

/// Relative switching-frequency drift threshold (`0.01%`) above which timer quantization is
/// flagged by `quantization-closing-drift`.
const MAX_FREQ_DRIFT: f64 = 1e-4;

/// Review switching timing issues beyond nominal symmetric dead time:
///
/// 1. `asymmetric-dead-time` — directional turn-on/turn-off shoot-through margins
/// 2. `dead-time-loss` — ZVS misses and excessive dead-time body-diode conduction loss
/// 3. `command-link` — voltage withstand, quiet window, CMTI slew-rate violations (even when
///    a quiet window exists), and command lead-time deficits
/// 4. `pulse-blanking-collision` — directional brief pulses/pauses and uncovered TX/ringdown
///    intervals outside receiver blanking windows
/// 5. `quantization-closing-drift` — timer quantization pulse collapse, quantized gap
///    violations, periodic frequency drift (`> 1e-4`), and closing-span resolution loss
/// 6. `sense-delay-trip` — overcurrent trip rating overshoot (`worst_case_trip`), false trip
///    at nominal peak (`worst_case_readout`), LEB collision, and sense phase lag at `f_c`
/// 7. `feedback-loop-margin` — discrete-time timing-loop stability, corner robustness, and
///    continuous-time Bode phase, gain, sensitivity (`M_s`/`M_t`), and delay margins
#[must_use]
pub fn review_switching_timing(subject: &SwitchingTimingSubject<'_>) -> Report {
    let mut findings = Vec::new();
    asymmetric_dead_time(subject, &mut findings);
    dead_time_loss(subject, &mut findings);
    command_link_checks(subject, &mut findings);
    pulse_blanking_checks(subject, &mut findings);
    quantization_closing_drift(subject, &mut findings);
    sense_delay_checks(subject, &mut findings);
    feedback_loop_margin_checks(subject, &mut findings);
    debug_assert!(findings.iter().all(Finding::honest));
    Report {
        findings,
        parts: subject.base.devices.len(),
        ..Report::default()
    }
}

fn shift_for_switch(
    subject: &SwitchingTimingSubject<'_>,
    sw: Switch,
) -> Option<electra_circuit::transient::circuit::qualify::EdgeWindowShift> {
    if let Some(budgets) = subject.lead_budgets {
        let b = budgets(sw);
        if b.validate().is_err() {
            return None;
        }
        return Some(if subject.precompensated {
            b.precompensated_uncertainty()
        } else {
            b.command_conduction_bounds()
        });
    }
    if let Some(drivers) = subject.driver_timing {
        let d = drivers(sw);
        let b = LeadTimeBudget::from_driver(&d).ok()?;
        return Some(if subject.precompensated {
            b.precompensated_uncertainty()
        } else {
            b.command_conduction_bounds()
        });
    }
    None
}

fn asymmetric_dead_time(subject: &SwitchingTimingSubject<'_>, out: &mut Vec<Finding>) {
    let shorts = subject.base.net.shorts(&subject.base.wiring);
    if subject.lead_budgets.is_none() && subject.driver_timing.is_none() {
        if let Some(drv) = subject.base.driver
            && !drv.is_valid()
        {
            out.push(say(
                finding(
                    "asymmetric-dead-time",
                    Level::Error,
                    Verdict::Found,
                    Vec::new(),
                ),
                "Gate driver parameters are invalid (negative or non-finite mismatch/pulse).",
                "Provide valid non-negative driver timing or asymmetric DriverTiming corners.",
            ));
            return;
        }
        out.push(say(
            finding(
                "asymmetric-dead-time",
                Level::Warning,
                Verdict::Open,
                Vec::new(),
            ),
            "Asymmetric turn-on/turn-off driver or switch timing is not provided.",
            "Supply `DriverTiming` or `LeadTimeBudget` per switch to verify directional \
             shoot-through margins.",
        ));
        return;
    }

    let gaps = subject.base.gates.tight_asymmetric_within(
        &shorts,
        |sw| {
            shift_for_switch(subject, sw).unwrap_or(
                electra_circuit::transient::circuit::qualify::EdgeWindowShift {
                    on_shift: Time::from_base(f64::NAN),
                    off_shift: Time::from_base(f64::NAN),
                },
            )
        },
        subject.min_dead_margin,
    );
    let Ok(gaps) = gaps else {
        out.push(say(
            finding(
                "asymmetric-dead-time",
                Level::Error,
                Verdict::Found,
                Vec::new(),
            ),
            "Asymmetric timing inputs or dead-time margin are invalid (negative or non-finite).",
            "Check `LeadTimeBudget`, `DriverTiming`, and `min_dead_margin` for finite valid bounds.",
        ));
        return;
    };
    let locked = |set: &[Switch]| {
        let inside = |lock: &Vec<Switch>| lock.len() > 1 && lock.iter().all(|s| set.contains(s));
        subject.base.interlock.iter().any(inside)
    };
    for gap in gaps {
        let parts: Vec<String> = gap
            .short
            .closed
            .iter()
            .map(|s| (subject.base.name)(*s))
            .collect();
        let level = if locked(&gap.short.closed) && gap.effective_gap.into_base() > 0. {
            Level::Warning
        } else {
            Level::Error
        };
        let msg = if gap.effective_gap.into_base() <= 0. {
            format!(
                "Asymmetric turn-on/turn-off delays can overlap {} (shoot-through).",
                parts.join(", ")
            )
        } else {
            format!(
                "Asymmetric dead-time margin for {} is below the required minimum.",
                parts.join(", ")
            )
        };
        out.push(
            say(
                finding("asymmetric-dead-time", level, Verdict::Found, parts),
                msg,
                "Increase dead time, pre-compensate asymmetric turn-off lead time, or reduce \
                 turn-off gate resistance.",
            )
            .because("nominal gap", gap.nominal_gap, Basis::Calculated)
            .because(
                "effective worst-case gap",
                gap.effective_gap,
                Basis::Calculated,
            )
            .because(
                "voltage between the levels",
                gap.short.voltage,
                Basis::Calculated,
            ),
        );
    }
}

fn dead_time_loss(subject: &SwitchingTimingSubject<'_>, out: &mut Vec<Finding>) {
    for check in subject.dead_time_losses {
        let cmd_dt = check.commanded_dead_time.into_base();
        let t_eff = check.budget.effective_dead_time(check.commanded_dead_time);
        if !(cmd_dt.is_finite() && cmd_dt >= 0. && t_eff.into_base().is_finite()) {
            out.push(say(
                finding(
                    "dead-time-loss",
                    Level::Error,
                    Verdict::Found,
                    vec![check.name.to_owned()],
                ),
                format!(
                    "Invalid commanded dead time for {} (negative or non-finite).",
                    check.name
                ),
                "Provide a finite non-negative commanded dead time and valid dead-time budget.",
            ));
            continue;
        }
        if let Some(zvs) = check.budget.zvs {
            if !zvs.achieved {
                out.push(
                    say(
                        finding(
                            "dead-time-loss",
                            Level::Warning,
                            Verdict::Found,
                            vec![check.name.to_owned()],
                        ),
                        format!(
                            "{} does not have enough commutating energy to achieve ZVS.",
                            check.name
                        ),
                        "Increase commutating current/inductance or reduce switched-node C_oss.",
                    )
                    .because("peak reached voltage", zvs.v_peak, Basis::Calculated)
                    .because(
                        "residual hard-switched voltage",
                        zvs.residual_voltage,
                        Basis::Calculated,
                    ),
                );
            } else if let Some(t_zvs) = zvs.t_zvs {
                if t_eff < t_zvs {
                    out.push(
                        say(
                            finding(
                                "dead-time-loss",
                                Level::Warning,
                                Verdict::Found,
                                vec![check.name.to_owned()],
                            ),
                            format!(
                                "Dead time on {} is shorter than the ZVS transition time.",
                                check.name
                            ),
                            "Extend commanded dead time to at least `t_dead_opt` so the node \
                             finishes swinging before turn-on.",
                        )
                        .because("effective dead time", t_eff, Basis::Calculated)
                        .because("required ZVS time", t_zvs, Basis::Calculated)
                        .because(
                            "recommended optimal dead time",
                            check.budget.t_dead_opt,
                            Basis::Calculated,
                        ),
                    );
                } else if let Some(t_max) = zvs.t_zvs_max
                    && t_eff > t_max
                {
                    out.push(
                        say(
                            finding(
                                "dead-time-loss",
                                Level::Warning,
                                Verdict::Found,
                                vec![check.name.to_owned()],
                            ),
                            format!(
                                "Dead time on {} exceeds `t_zvs_max`; resonant current reverses \
                                 and loses ZVS.",
                                check.name
                            ),
                            "Shorten dead time toward `t_dead_opt` before inductor current \
                             reverses.",
                        )
                        .because("effective dead time", t_eff, Basis::Calculated)
                        .because("maximum ZVS dead time", t_max, Basis::Calculated)
                        .because(
                            "recommended optimal dead time",
                            check.budget.t_dead_opt,
                            Basis::Calculated,
                        ),
                    );
                }
            }
        }
        if let Some(limit) = check.max_body_diode_loss {
            let limit_w = limit.into_base();
            if !(limit_w.is_finite() && limit_w >= 0.) {
                out.push(say(
                    finding(
                        "dead-time-loss",
                        Level::Error,
                        Verdict::Found,
                        vec![check.name.to_owned()],
                    ),
                    format!(
                        "Invalid body-diode loss limit for {} (negative or non-finite).",
                        check.name
                    ),
                    "Provide a finite non-negative body-diode conduction loss budget.",
                ));
                continue;
            }
            match check.budget.body_diode_loss(
                check.commanded_dead_time,
                check.body_diode_drop,
                check.commutating_current,
                check.switching_frequency,
            ) {
                Ok(loss) if loss > limit => {
                    out.push(
                        say(
                            finding(
                                "dead-time-loss",
                                Level::Warning,
                                Verdict::Found,
                                vec![check.name.to_owned()],
                            ),
                            format!(
                                "Excess dead time on {} causes body-diode conduction loss above \
                                 budget.",
                                check.name
                            ),
                            "Tighten dead time toward `t_dead_opt` or use a lower-Vf anti-parallel \
                             Schottky diode.",
                        )
                        .because("body-diode conduction loss", loss, Basis::Calculated)
                        .because("loss limit", limit, Basis::Conditions)
                        .because(
                            "commanded dead time",
                            check.commanded_dead_time,
                            Basis::Conditions,
                        )
                        .because(
                            "recommended optimal dead time",
                            check.budget.t_dead_opt,
                            Basis::Calculated,
                        ),
                    );
                }
                Err(_) => {
                    out.push(say(
                        finding(
                            "dead-time-loss",
                            Level::Error,
                            Verdict::Found,
                            vec![check.name.to_owned()],
                        ),
                        format!(
                            "Invalid dead-time loss parameters for {} (negative or non-finite).",
                            check.name
                        ),
                        "Provide finite non-negative dead time, forward drop, current, and \
                         switching frequency.",
                    ));
                }
                Ok(_) => {}
            }
        }
    }
}

fn command_link_checks(subject: &SwitchingTimingSubject<'_>, out: &mut Vec<Finding>) {
    for check in subject.command_links {
        let parts = vec![check.name.to_owned()];
        let Some(reference) = check.reference else {
            out.push(say(
                finding("command-link", Level::Warning, Verdict::Open, parts),
                format!(
                    "Reference path of command link {} has not been simulated.",
                    check.name
                ),
                "Run `SwitchedCircuit::references` for this node to verify withstand voltage, \
                 quiet window, and CMTI slew immunity.",
            ));
            continue;
        };

        if let Some(reason) = reference.refused {
            let (msg, advice) = match reason {
                Refused::Voltage => (
                    format!(
                        "Reference voltage of {} exceeds the command link withstand rating.",
                        check.name
                    ),
                    "Use an isolator or level shifter rated above the peak reference swing.",
                ),
                Refused::Window => (
                    format!(
                        "No quiet window on {} is long enough for a command frame.",
                        check.name
                    ),
                    "Shorten the command frame, speed up the link, or use an isolator that passes \
                     at any reference level.",
                ),
            };
            out.push(
                say(
                    finding("command-link", Level::Error, Verdict::Found, parts.clone()),
                    msg,
                    advice,
                )
                .because("longest quiet window", reference.window, Basis::Simulated)
                .because("command frame", check.link.frame, Basis::Conditions)
                .because(
                    "withstand voltage",
                    check.link.withstand,
                    Basis::Conditions,
                ),
            );
        }

        // B3: Flag CMTI slew-rate violations even when a quiet window exists (`refused == None`).
        if reference.exceeds_cmti(&check.link) {
            let mut f = say(
                finding("command-link", Level::Error, Verdict::Found, parts.clone()),
                format!(
                    "Common-mode slew rate on {} exceeds the interface CMTI rating.",
                    check.name
                ),
                "Slow the switch-node dV/dt with gate resistance/snubber, or choose an isolator \
                 with higher CMTI rating.",
            );
            if reference.slew_v_per_s.is_finite()
                && check.link.slew_v_per_s.is_finite()
                && check.link.slew_v_per_s > 0.
            {
                f = f.because(
                    "peak slew relative to CMTI rating",
                    Measure::share(reference.slew_v_per_s / check.link.slew_v_per_s),
                    Basis::Simulated,
                );
            } else {
                f.evidence.push(Evidence {
                    what: "reference node exhibits an instantaneous voltage jump".to_owned(),
                    value: None,
                    basis: Basis::Simulated,
                });
            }
            out.push(f);
        }

        if let Some(budget) = check.lead_budget {
            match budget.required_command_lead(&check.link) {
                Ok(required) if reference.window < required && reference.refused.is_none() => {
                    out.push(
                        say(
                            finding("command-link", Level::Warning, Verdict::Found, parts),
                            format!(
                                "Quiet command window on {} does not cover frame plus worst-case \
                                 propagation lead time.",
                                check.name
                            ),
                            "Issue the command earlier in the cycle, shorten the command frame, \
                             or reduce upstream propagation delay.",
                        )
                        .because("longest quiet window", reference.window, Basis::Simulated)
                        .because("required command lead", required, Basis::Calculated)
                        .because(
                            "command frame",
                            check.link.frame,
                            Basis::Conditions,
                        ),
                    );
                }
                Err(_) => {
                    out.push(say(
                        finding("command-link", Level::Error, Verdict::Found, parts),
                        format!(
                            "Invalid lead-time budget or command frame for {}.",
                            check.name
                        ),
                        "Provide finite non-negative delay corners and command frame duration.",
                    ));
                }
                Ok(_) => {}
            }
        }
    }
}

fn pulse_blanking_checks(subject: &SwitchingTimingSubject<'_>, out: &mut Vec<Finding>) {
    if let Some(drivers) = subject.driver_timing {
        match subject.base.gates.brief_asymmetric(drivers) {
            Ok(briefs) => {
                for (window, is_pulse) in briefs {
                    let name = (subject.base.name)(window.switch);
                    let kind = if is_pulse { "pulse" } else { "pause" };
                    let drv = drivers(window.switch);
                    let shrinkage = if is_pulse {
                        drv.on_pulse_shrinkage()
                    } else {
                        drv.off_pause_shrinkage()
                    };
                    out.push(
                        say(
                            finding(
                                "pulse-blanking-collision",
                                Level::Error,
                                Verdict::Found,
                                vec![name.clone()],
                            ),
                            format!("Asymmetric driver distortion can swallow a {kind} of {name}."),
                            "Lengthen the pulse/pause beyond `min_pulse` plus directional \
                             shrinkage, or choose a driver with tighter PWD.",
                        )
                        .because(
                            format!("length of the {kind}"),
                            window.off - window.on,
                            Basis::Calculated,
                        )
                        .because("minimum driver pulse", drv.min_pulse, Basis::Conditions)
                        .because(
                            "directional shrinkage",
                            shrinkage,
                            Basis::Calculated,
                        ),
                    );
                }
            }
            Err(_) => {
                out.push(say(
                    finding(
                        "pulse-blanking-collision",
                        Level::Error,
                        Verdict::Found,
                        Vec::new(),
                    ),
                    "Invalid `DriverTiming` parameters prevented asymmetric pulse check.",
                    "Ensure all driver timing fields are finite and within physical bounds.",
                ));
            }
        }
    }

    for check in subject.blanking {
        let guard = check.ringdown_guard.into_base();
        if !(guard.is_finite() && guard >= 0.) {
            out.push(say(
                finding(
                    "pulse-blanking-collision",
                    Level::Error,
                    Verdict::Found,
                    vec![check.name.to_owned()],
                ),
                format!("Invalid ringdown guard duration for {}.", check.name),
                "Provide a finite non-negative ringdown guard duration.",
            ));
            continue;
        }
        for &(tx_start, tx_end) in check.tx_windows {
            let s = tx_start.into_time().into_base();
            let e = tx_end.into_time().into_base();
            if !(s.is_finite() && e.is_finite() && s <= e) {
                out.push(say(
                    finding(
                        "pulse-blanking-collision",
                        Level::Error,
                        Verdict::Found,
                        vec![check.name.to_owned()],
                    ),
                    format!("Invalid or inverted transmit window for {}.", check.name),
                    "Ensure every transmit window has finite `start <= end`.",
                ));
                continue;
            }
            let Ok(guarded_end) = Instant::new(tx_end.into_time() + check.ringdown_guard) else {
                continue;
            };
            let uncovered =
                BlankingWindow::uncovered_duration(check.blanking_windows, tx_start, guarded_end);
            if uncovered.into_base() > 0. {
                out.push(
                    say(
                        finding(
                            "pulse-blanking-collision",
                            Level::Error,
                            Verdict::Found,
                            vec![check.name.to_owned()],
                        ),
                        format!(
                            "Receiver blanking does not cover transmit pulse and ringdown guard \
                             of {}.",
                            check.name
                        ),
                        "Extend or realign the receiver blanking window to cover the full TX \
                         window plus ringdown guard.",
                    )
                    .because(
                        "uncovered TX/ringdown duration",
                        uncovered,
                        Basis::Calculated,
                    )
                    .because("ringdown guard", check.ringdown_guard, Basis::Conditions)
                    .because(
                        "transmit duration",
                        tx_end.into_time() - tx_start.into_time(),
                        Basis::Conditions,
                    ),
                );
            }
        }
    }
}

fn quantization_closing_drift(subject: &SwitchingTimingSubject<'_>, out: &mut Vec<Finding>) {
    let Some(step) = subject.timer_step else {
        return;
    };
    let step_s = step.into_base();
    if !(step_s.is_finite() && step_s > 0.) {
        out.push(say(
            finding(
                "quantization-closing-drift",
                Level::Error,
                Verdict::Found,
                Vec::new(),
            ),
            "Digital timer quantization step must be finite and positive.",
            "Specify a positive timer resolution step.",
        ));
        return;
    }

    let shorts = subject.base.net.shorts(&subject.base.wiring);
    match subject.base.gates.rounded(step) {
        Err(_) => {
            out.push(
                say(
                    finding(
                        "quantization-closing-drift",
                        Level::Error,
                        Verdict::Found,
                        Vec::new(),
                    ),
                    "Timer quantization collapses a pulse or merges adjacent switching windows.",
                    "Use a finer timer step or widen short pulses and pauses.",
                )
                .because("timer step", step, Basis::Conditions),
            );
        }
        Ok(quantized) => {
            // Check quantized gaps.
            if subject.lead_budgets.is_some() || subject.driver_timing.is_some() {
                match quantized.tight_asymmetric_within(
                    &shorts,
                    |sw| {
                        shift_for_switch(subject, sw).unwrap_or(
                            electra_circuit::transient::circuit::qualify::EdgeWindowShift {
                                on_shift: Time::from_base(f64::NAN),
                                off_shift: Time::from_base(f64::NAN),
                            },
                        )
                    },
                    subject.min_dead_margin,
                ) {
                    Ok(gaps) => {
                        for gap in gaps {
                            let parts: Vec<String> = gap
                                .short
                                .closed
                                .iter()
                                .map(|s| (subject.base.name)(*s))
                                .collect();
                            let level = if gap.effective_gap.into_base() <= 0. {
                                Level::Error
                            } else {
                                Level::Warning
                            };
                            out.push(
                                say(
                                    finding(
                                        "quantization-closing-drift",
                                        level,
                                        Verdict::Found,
                                        parts.clone(),
                                    ),
                                    format!(
                                        "Timer quantization erodes dead-time margin for {}.",
                                        parts.join(", ")
                                    ),
                                    "Increase commanded dead time by at least one timer tick or use a \
                                     higher-resolution PWM timer.",
                                )
                                .because("timer step", step, Basis::Conditions)
                                .because(
                                    "quantized effective gap",
                                    gap.effective_gap,
                                    Basis::Calculated,
                                ),
                            );
                        }
                    }
                    Err(_) => {
                        out.push(say(
                            finding(
                                "quantization-closing-drift",
                                Level::Error,
                                Verdict::Found,
                                Vec::new(),
                            ),
                            "Invalid asymmetric timing or dead-time margin prevented quantized gap check.",
                            "Ensure `LeadTimeBudget`, `DriverTiming`, and `min_dead_margin` are finite and valid.",
                        ));
                    }
                }
            } else if let Some(driver) = subject.base.driver {
                for gap in quantized.tight(&shorts, &driver) {
                    let parts: Vec<String> = gap
                        .short
                        .closed
                        .iter()
                        .map(|s| (subject.base.name)(*s))
                        .collect();
                    let level = if gap.gap.into_base() <= 0. {
                        Level::Error
                    } else {
                        Level::Warning
                    };
                    out.push(
                        say(
                            finding(
                                "quantization-closing-drift",
                                level,
                                Verdict::Found,
                                parts.clone(),
                            ),
                            format!(
                                "Timer quantization violates gap margin for {}.",
                                parts.join(", ")
                            ),
                            "Increase commanded dead time by at least one timer tick or use a \
                             finer timer step.",
                        )
                        .because("timer step", step, Basis::Conditions)
                        .because(
                            "quantized gap",
                            gap.gap,
                            Basis::Calculated,
                        ),
                    );
                }
            }

            // B9: Periodic frequency quantization drift > 1e-4.
            if let Ok(Some(drift)) = subject.base.gates.rounded_period_drift(step)
                && drift > MAX_FREQ_DRIFT
            {
                let mut f = say(
                    finding(
                        "quantization-closing-drift",
                        Level::Warning,
                        Verdict::Found,
                        Vec::new(),
                    ),
                    "Timer quantization shifts the periodic switching frequency by more than \
                     0.01%.",
                    "Choose a period that is an integer multiple of the timer step, use a finer \
                     timer clock, or enable dithering.",
                )
                .because("timer step", step, Basis::Conditions)
                .because(
                    "relative frequency drift",
                    Measure::share(drift),
                    Basis::Calculated,
                );
                if let Some(period) = subject.base.gates.period() {
                    f = f.because("nominal period", period, Basis::Conditions);
                }
                out.push(f);
            }
        }
    }

    // Closing-span resolution check: step > 0.5 * closing.span.
    if let Some(closings) = subject.base.closings {
        for closing in closings {
            let span = closing.span.into_base();
            if span.is_finite() && step_s > 0.5 * span {
                let name = (subject.base.name)(closing.switch);
                out.push(
                    say(
                        finding(
                            "quantization-closing-drift",
                            Level::Warning,
                            Verdict::Found,
                            vec![name.clone()],
                        ),
                        format!(
                            "Timer step exceeds half the closing-voltage drift span of {name}."
                        ),
                        "Use a finer timer step or closed-loop valley detection so switching edges \
                         can hit the soft-switching minimum.",
                    )
                    .because("timer step", step, Basis::Conditions)
                    .because(
                        "closing drift span",
                        closing.span,
                        Basis::Calculated,
                    ),
                );
            }
        }
    }
}

fn sense_delay_checks(subject: &SwitchingTimingSubject<'_>, out: &mut Vec<Finding>) {
    for check in subject.sense_delays {
        let parts = vec![check.name.to_owned()];
        let trip_a = check.trip_threshold.into_base();
        let peak_a = check.peak_rating.into_base();
        let nom_a = check.nominal_peak.into_base();
        if !(trip_a.is_finite()
            && trip_a >= 0.
            && peak_a.is_finite()
            && peak_a > 0.
            && nom_a.is_finite()
            && nom_a >= 0.)
        {
            out.push(say(
                finding("sense-delay-trip", Level::Error, Verdict::Found, parts),
                format!(
                    "Current-sense threshold or rating parameters for {} are invalid (negative or \
                     non-finite).",
                    check.name
                ),
                "Provide finite non-negative trip threshold/nominal peak and positive peak rating.",
            ));
            continue;
        }
        let err_trip = check
            .sense
            .checked_error(check.trip_threshold, check.across, check.coil);
        let err_nom = check
            .sense
            .checked_error(check.nominal_peak, check.across, check.coil);
        let (Ok(err_trip), Ok(err_nom)) = (err_trip, err_nom) else {
            out.push(say(
                finding("sense-delay-trip", Level::Error, Verdict::Found, parts),
                format!(
                    "Current-sense parameters for {} are invalid (non-positive resistance/coil \
                     or negative/non-finite error terms).",
                    check.name
                ),
                "Provide finite positive sense resistance and coil inductance with non-negative \
                 spread, offset, inductance, delay, and jitter.",
            ));
            continue;
        };

        // 1. Overcurrent trip rating overshoot via worst_case_trip.
        match err_trip.worst_case_trip(check.sense.spread) {
            Ok(overshoot) => {
                let worst_peak = check.trip_threshold + overshoot;
                if worst_peak > check.peak_rating {
                    out.push(
                        say(
                            finding(
                                "sense-delay-trip",
                                Level::Error,
                                Verdict::Found,
                                parts.clone(),
                            ),
                            format!(
                                "Worst-case current at overcurrent trip on {} exceeds the peak \
                                 current rating.",
                                check.name
                            ),
                            "Lower the overcurrent trip threshold, tighten shunt tolerance, \
                             reduce comparator/driver delay, or select a higher-rated part.",
                        )
                        .because("trip threshold", check.trip_threshold, Basis::Conditions)
                        .because("worst-case trip overshoot", overshoot, Basis::Calculated)
                        .because("worst-case peak current", worst_peak, Basis::Calculated)
                        .because(
                            "peak current rating",
                            check.peak_rating,
                            Basis::Conditions,
                        ),
                    );
                }
            }
            Err(_) => {
                out.push(say(
                    finding(
                        "sense-delay-trip",
                        Level::Error,
                        Verdict::Found,
                        parts.clone(),
                    ),
                    format!(
                        "Shunt spread on {} must be strictly less than 100% to bound trip \
                         overshoot.",
                        check.name
                    ),
                    "Use a current-sense element with tolerance < 100%.",
                ));
            }
        }

        // 2. False overcurrent trip at nominal peak via worst_case_readout.
        if let Ok(readout_err) = err_nom.worst_case_readout(check.sense.spread) {
            let apparent_peak = check.nominal_peak + readout_err;
            if apparent_peak >= check.trip_threshold {
                let level = if check.nominal_peak >= check.trip_threshold {
                    Level::Error
                } else {
                    Level::Warning
                };
                out.push(
                    say(
                        finding("sense-delay-trip", level, Verdict::Found, parts.clone()),
                        format!(
                            "Worst-case current-sense readout error on {} can falsely trip \
                             overcurrent protection at nominal peak load.",
                            check.name
                        ),
                        "Raise the trip threshold (if peak rating allows), reduce sense-loop \
                         inductance/offset, or tighten shunt tolerance.",
                    )
                    .because(
                        "nominal peak current",
                        check.nominal_peak,
                        Basis::Conditions,
                    )
                    .because("worst-case readout error", readout_err, Basis::Calculated)
                    .because(
                        "trip threshold",
                        check.trip_threshold,
                        Basis::Conditions,
                    ),
                );
            }
        }

        // 3. Leading-edge blanking (LEB) collision.
        if let (Some(leb), Some(min_on)) = (check.leb, check.min_on_time) {
            let (l, m) = (leb.into_base(), min_on.into_base());
            if !(l.is_finite() && l >= 0. && m.is_finite() && m > 0.) {
                out.push(say(
                    finding(
                        "sense-delay-trip",
                        Level::Error,
                        Verdict::Found,
                        parts.clone(),
                    ),
                    format!(
                        "Invalid LEB or minimum on-time parameters for {}.",
                        check.name
                    ),
                    "Provide finite non-negative LEB and positive minimum on-time.",
                ));
            } else if leb >= min_on {
                out.push(
                    say(
                        finding(
                            "sense-delay-trip",
                            Level::Error,
                            Verdict::Found,
                            parts.clone(),
                        ),
                        format!(
                            "Leading-edge blanking on {} masks the entire minimum switch on-time, \
                             blinding cycle-by-cycle overcurrent protection.",
                            check.name
                        ),
                        "Shorten the leading-edge blanking window or damp turn-on ringing so \
                         overcurrent sensing is active before minimum on-time ends.",
                    )
                    .because("leading-edge blanking", leb, Basis::Conditions)
                    .because(
                        "minimum switch on-time",
                        min_on,
                        Basis::Conditions,
                    ),
                );
            }
        }

        // 4. Current-sense phase lag at control-loop crossover frequency f_c.
        if let Some(fc) = check.crossover_frequency {
            let f_hz = fc.into_base();
            let max_lag = check.max_phase_lag_deg.unwrap_or(10.0);
            if !(f_hz.is_finite() && f_hz > 0. && max_lag.is_finite() && max_lag > 0.) {
                out.push(say(
                    finding("sense-delay-trip", Level::Error, Verdict::Found, parts),
                    format!(
                        "Invalid crossover frequency or phase-lag limit for {}.",
                        check.name
                    ),
                    "Provide finite positive crossover frequency and phase-lag budget.",
                ));
            } else {
                let lag_deg = 360.0 * f_hz * check.sense.delay.into_base();
                if lag_deg > max_lag {
                    let limit_basis = if check.max_phase_lag_deg.is_some() {
                        Basis::Conditions
                    } else {
                        Basis::Limit("default 10 deg sense phase-lag budget")
                    };
                    out.push(
                        say(
                            finding("sense-delay-trip", Level::Warning, Verdict::Found, parts),
                            format!(
                                "Current-sense delay on {} introduces {lag_deg:.1} deg of phase \
                                 lag at crossover (limit {max_lag:.1} deg).",
                                check.name
                            ),
                            "Use a faster current-sense amplifier/comparator or lower the loop \
                             crossover frequency.",
                        )
                        .because("sense delay", check.sense.delay, Basis::Conditions)
                        .because("crossover frequency", fc, Basis::Conditions)
                        .because(
                            "phase lag fraction of 360 deg",
                            Measure::share(lag_deg / 360.0),
                            Basis::Calculated,
                        )
                        .because(
                            "allowed phase lag fraction of 360 deg",
                            Measure::share(max_lag / 360.0),
                            limit_basis,
                        ),
                    );
                }
            }
        }
    }
}

#[cfg(doc)]
use electra_circuit::transient::circuit::SwitchedCircuit;

fn feedback_loop_margin_checks(subject: &SwitchingTimingSubject<'_>, out: &mut Vec<Finding>) {
    for check in subject.discrete_loops {
        let parts = vec![check.name.to_owned()];
        let limits_ok = check.max_spectral_radius.is_finite()
            && (0.0..=1.0).contains(&check.max_spectral_radius)
            && check.max_sensitivity_peak.is_finite()
            && check.max_sensitivity_peak >= 0.0
            && check.max_noise_amplification.is_finite()
            && check.max_noise_amplification >= 0.0;
        if !limits_ok {
            out.push(say(
                finding("feedback-loop-margin", Level::Error, Verdict::Found, parts),
                format!(
                    "Invalid margin limits for discrete timing feedback loop {}.",
                    check.name
                ),
                "Provide finite non-negative spectral-radius (<= 1), sensitivity-peak, and \
                 noise-amplification limits.",
            ));
            continue;
        }
        let audit = check.audit;
        if !audit.spectral_radius.is_finite() || audit.spectral_radius >= 1.0 {
            let mut f = say(
                finding(
                    "feedback-loop-margin",
                    Level::Error,
                    Verdict::Found,
                    parts.clone(),
                ),
                format!(
                    "Discrete timing feedback loop {} is unstable (spectral radius {:.3} >= 1).",
                    check.name, audit.spectral_radius
                ),
                "Reduce the damping factor `part` below `largest_part_delayed`, use \
                 `Correction::regularized`, or reduce pipeline delay.",
            )
            .because(
                "pipeline delay cycles",
                Measure::count(audit.delay),
                Basis::Conditions,
            );
            if audit.spectral_radius.is_finite() {
                f = f.because(
                    "spectral radius",
                    Measure::share(audit.spectral_radius),
                    Basis::Calculated,
                );
            }
            out.push(f);
            continue;
        }

        if let Some(robust) = audit.robust {
            if !robust.all_corners_stable {
                let mut f = say(
                    finding(
                        "feedback-loop-margin",
                        Level::Error,
                        Verdict::Found,
                        parts.clone(),
                    ),
                    format!(
                        "Discrete timing feedback loop {} becomes unstable at a plant \
                         tolerance corner (worst spectral radius {:.3}).",
                        check.name, robust.worst_corner_rest
                    ),
                    "Lower `part` for higher gain margin or synthesize a regularized / \
                     noise-weighted controller.",
                )
                .because(
                    "nominal spectral radius",
                    Measure::share(robust.nominal_rest),
                    Basis::Calculated,
                );
                if robust.worst_corner_rest.is_finite() {
                    f = f.because(
                        "worst-corner spectral radius",
                        Measure::share(robust.worst_corner_rest),
                        Basis::Calculated,
                    );
                }
                out.push(f);
            } else if !robust.peak_sensitivity.is_finite()
                || robust.peak_sensitivity > check.max_sensitivity_peak
            {
                let mut f = say(
                    finding(
                        "feedback-loop-margin",
                        Level::Warning,
                        Verdict::Found,
                        parts.clone(),
                    ),
                    format!(
                        "Discrete timing feedback loop {} has excessive sensitivity peaking \
                         (M_s = {:.2} > {:.2}).",
                        check.name, robust.peak_sensitivity, check.max_sensitivity_peak
                    ),
                    "Reduce damping factor `part` away from the stability boundary to lower \
                     waterbed sensitivity peaking.",
                );
                if robust.peak_sensitivity.is_finite() {
                    f = f.because(
                        "peak sensitivity M_s",
                        Measure::share(robust.peak_sensitivity),
                        Basis::Calculated,
                    );
                }
                f = f.because(
                    "allowed peak sensitivity",
                    Measure::share(check.max_sensitivity_peak),
                    Basis::Conditions,
                );
                out.push(f);
            }
        }

        if audit.spectral_radius > check.max_spectral_radius {
            out.push(
                say(
                    finding(
                        "feedback-loop-margin",
                        Level::Warning,
                        Verdict::Found,
                        parts.clone(),
                    ),
                    format!(
                        "Discrete timing feedback loop {} settles slowly (spectral radius {:.3} > \
                         {:.3}).",
                        check.name, audit.spectral_radius, check.max_spectral_radius
                    ),
                    "Tune `part` toward `Correction::optimal_part()` or improve decoupling of K S.",
                )
                .because(
                    "spectral radius",
                    Measure::share(audit.spectral_radius),
                    Basis::Calculated,
                )
                .because(
                    "target spectral radius ceiling",
                    Measure::share(check.max_spectral_radius),
                    Basis::Conditions,
                ),
            );
        }

        if let Some(amp) = audit.noise_amplification
            && (!amp.is_finite() || amp > check.max_noise_amplification)
        {
            let mut f = say(
                finding(
                    "feedback-loop-margin",
                    Level::Warning,
                    Verdict::Found,
                    parts,
                ),
                format!(
                    "Discrete timing feedback loop {} amplifies measurement noise by {amp:.2}x \
                     (limit {:.2}x).",
                    check.name, check.max_noise_amplification
                ),
                "Lower `part` or synthesize `Correction::noise_weighted` with Tikhonov \
                 regularization.",
            );
            if amp.is_finite() {
                f = f.because(
                    "noise amplification",
                    Measure::share(amp),
                    Basis::Calculated,
                );
            }
            f = f.because(
                "allowed noise amplification",
                Measure::share(check.max_noise_amplification),
                Basis::Conditions,
            );
            out.push(f);
        }
    }

    for check in subject.continuous_loops {
        let parts = vec![check.name.to_owned()];
        let m = check.margins;
        let lim = check.limits;
        let min_gm_db = lim.min_gain_margin.square_law_power().in_unit::<Decibel>();
        let delay_limit_ok = lim
            .min_delay_margin
            .is_none_or(|min_dm| min_dm.into_base().is_finite() && min_dm.into_base() >= 0.0);
        let limits_ok = lim.min_phase_margin_deg.is_finite()
            && lim.min_phase_margin_deg >= 0.0
            && min_gm_db.is_finite()
            && min_gm_db >= 0.0
            && lim.max_sensitivity_peak.is_finite()
            && lim.max_sensitivity_peak >= 0.0
            && lim.max_complementary_peak.is_finite()
            && lim.max_complementary_peak >= 0.0
            && delay_limit_ok;
        if !limits_ok {
            out.push(say(
                finding("feedback-loop-margin", Level::Error, Verdict::Found, parts),
                format!("Invalid margin limits for feedback loop {}.", check.name),
                "Provide finite non-negative phase-margin, gain-margin, sensitivity-peak, \
                 complementary-peak, and delay-margin limits.",
            ));
            continue;
        }

        if let Some(pm) = m.phase_margin_deg {
            if !pm.is_finite() || pm <= 0.0 {
                let mut f = say(
                    finding(
                        "feedback-loop-margin",
                        Level::Error,
                        Verdict::Found,
                        parts.clone(),
                    ),
                    format!(
                        "Feedback loop {} has non-positive phase margin ({pm:.1} deg) and is \
                         unstable.",
                        check.name
                    ),
                    "Re-synthesize the compensator with lower crossover frequency or additional \
                     phase boost (Type-II/Type-III).",
                );
                if let Some(fc) = m.crossover_frequency {
                    f = f.because("crossover frequency", fc, Basis::Simulated);
                }
                out.push(f);
            } else if pm < lim.min_phase_margin_deg {
                let mut f = say(
                    finding(
                        "feedback-loop-margin",
                        Level::Warning,
                        Verdict::Found,
                        parts.clone(),
                    ),
                    format!(
                        "Feedback loop {} phase margin ({pm:.1} deg) is below the {:.1} deg \
                         minimum.",
                        check.name, lim.min_phase_margin_deg
                    ),
                    "Increase compensator phase boost or lower the crossover frequency.",
                )
                .because(
                    "phase margin fraction of 360 deg",
                    Measure::share(pm / 360.0),
                    Basis::Simulated,
                )
                .because(
                    "required phase margin fraction of 360 deg",
                    Measure::share(lim.min_phase_margin_deg / 360.0),
                    Basis::Conditions,
                );
                if let Some(fc) = m.crossover_frequency {
                    f = f.because("crossover frequency", fc, Basis::Simulated);
                }
                out.push(f);
            }
        } else {
            out.push(say(
                finding(
                    "feedback-loop-margin",
                    Level::Warning,
                    Verdict::Open,
                    parts.clone(),
                ),
                format!(
                    "Feedback loop {} has no unity-gain (0 dB) crossover in the swept frequency \
                     range.",
                    check.name
                ),
                "Extend the Bode frequency sweep across the loop crossover frequency or verify \
                 DC loop gain exceeds 0 dB.",
            ));
        }

        if let Some(gm) = m.gain_margin {
            let gm_db = gm.square_law_power().in_unit::<Decibel>();
            let lim_db = lim.min_gain_margin.square_law_power().in_unit::<Decibel>();
            if gm_db.is_nan() || gm_db <= 0.0 {
                let mut f = say(
                    finding(
                        "feedback-loop-margin",
                        Level::Error,
                        Verdict::Found,
                        parts.clone(),
                    ),
                    format!(
                        "Feedback loop {} has non-positive gain margin ({gm_db:.1} dB) and is \
                         unstable.",
                        check.name
                    ),
                    "Reduce open-loop gain or move compensator poles/zeros to restore positive \
                     gain margin.",
                );
                if let Some(fpc) = m.phase_crossover_frequency {
                    f = f.because("phase crossover frequency", fpc, Basis::Simulated);
                }
                out.push(f);
            } else if gm_db < lim_db {
                let mut f = say(
                    finding(
                        "feedback-loop-margin",
                        Level::Warning,
                        Verdict::Found,
                        parts.clone(),
                    ),
                    format!(
                        "Feedback loop {} gain margin ({gm_db:.1} dB) is below the {lim_db:.1} dB \
                         minimum.",
                        check.name
                    ),
                    "Add high-frequency roll-off or reduce loop bandwidth for stronger gain margin.",
                );
                if let Some(fpc) = m.phase_crossover_frequency {
                    f = f.because("phase crossover frequency", fpc, Basis::Simulated);
                }
                out.push(f);
            }
        }

        if !m.peak_sensitivity.is_finite() || m.peak_sensitivity > lim.max_sensitivity_peak {
            let level = if m.peak_sensitivity.is_finite() {
                Level::Warning
            } else {
                Level::Error
            };
            let mut f = say(
                finding("feedback-loop-margin", level, Verdict::Found, parts.clone()),
                format!(
                    "Feedback loop {} sensitivity peak M_s = {:.2} exceeds {:.2}.",
                    check.name, m.peak_sensitivity, lim.max_sensitivity_peak
                ),
                "Increase phase and gain margins near crossover to move the Nyquist locus away \
                 from -1.",
            );
            if m.peak_sensitivity.is_finite() {
                f = f.because(
                    "peak sensitivity M_s",
                    Measure::share(m.peak_sensitivity),
                    Basis::Simulated,
                );
            }
            f = f.because(
                "allowed M_s limit",
                Measure::share(lim.max_sensitivity_peak),
                Basis::Conditions,
            );
            if let Some(fs) = m.peak_sensitivity_frequency {
                f = f.because("peak sensitivity frequency", fs, Basis::Simulated);
            }
            out.push(f);
        }

        if !m.peak_complementary_sensitivity.is_finite()
            || m.peak_complementary_sensitivity > lim.max_complementary_peak
        {
            let level = if m.peak_complementary_sensitivity.is_finite() {
                Level::Warning
            } else {
                Level::Error
            };
            let mut f = say(
                finding("feedback-loop-margin", level, Verdict::Found, parts.clone()),
                format!(
                    "Feedback loop {} closed-loop peaking M_t = {:.2} exceeds {:.2}.",
                    check.name, m.peak_complementary_sensitivity, lim.max_complementary_peak
                ),
                "Increase phase margin near crossover to damp closed-loop step overshoot.",
            );
            if m.peak_complementary_sensitivity.is_finite() {
                f = f.because(
                    "peak complementary sensitivity M_t",
                    Measure::share(m.peak_complementary_sensitivity),
                    Basis::Simulated,
                );
            }
            f = f.because(
                "allowed M_t limit",
                Measure::share(lim.max_complementary_peak),
                Basis::Conditions,
            );
            if let Some(ft) = m.peak_complementary_sensitivity_frequency {
                f = f.because("peak M_t frequency", ft, Basis::Simulated);
            }
            out.push(f);
        }

        if let Some(min_dm) = lim.min_delay_margin {
            if let Some(dm) = m.delay_margin {
                if !dm.into_base().is_finite() || dm < min_dm {
                    let level = if !dm.into_base().is_finite() || dm.into_base() <= 0.0 {
                        Level::Error
                    } else {
                        Level::Warning
                    };
                    let mut f = say(
                        finding("feedback-loop-margin", level, Verdict::Found, parts),
                        format!(
                            "Feedback loop {} delay margin is below the required transport-delay \
                             budget.",
                            check.name
                        ),
                        "Lower crossover frequency or increase phase margin to tolerate modulator / \
                         sense delay.",
                    );
                    if dm.into_base().is_finite() {
                        f = f.because("delay margin", dm, Basis::Simulated);
                    }
                    f = f.because("required delay margin", min_dm, Basis::Conditions);
                    out.push(f);
                }
            } else if m.phase_margin_deg.is_some() {
                out.push(
                    say(
                        finding("feedback-loop-margin", Level::Warning, Verdict::Open, parts),
                        format!(
                            "Feedback loop {} delay margin is missing while a transport-delay \
                             budget is required.",
                            check.name
                        ),
                        "Compute delay margin from the loop gain-crossing sweep or pass margins \
                         produced by `compute_stability_margins`.",
                    )
                    .because(
                        "required delay margin",
                        min_dm,
                        Basis::Conditions,
                    ),
                );
            }
        }
    }
}
