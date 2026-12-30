//! Power circuits whose loss another circuit avoids. Both are solved, and the gain is stated.
use super::{Rule, Source, Subject, some};
use crate::design::rail::switch_pin;
use crate::design::{Kind, NetId, Nominal, Part, PartId, Passive, Pin, Role};
use crate::finding::{Aim, Basis, Evidence, Finding, Level, Verdict};
use crate::measure::Measure;
use aequitas::systems::si::quantities::{
    Capacitance, ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency, Inductance,
    Power, Time,
};
use electra_circuit::transient::power::{
    Converter, ConverterPoint, PowerSwitch, Rectifier, Topology,
};

const TI_BUCK: Source = Source {
    title: "TI SLYT358, Efficiency of synchronous versus nonsynchronous buck converters",
    url: "https://www.ti.com/lit/pdf/slyt358",
};
const TI_DIODE: Source = Source {
    title: "TI SLVAE57, Basics of ideal diodes",
    url: "https://www.ti.com/lit/pdf/slvae57",
};

/// Linear regulator that turns more into heat than a converter would.
pub static LINEAR: Rule = Rule {
    id: "linear-regulator-loss",
    title: "A linear regulator turns power into heat that a step-down converter would save.",
    aim: Aim::Modernization,
    keep: &[
        "The rail feeds a radio, a clock, a converter of signals or another circuit that needs a quiet supply.",
        "The stated current flows only for short times.",
        "The regulator removes the ripple of a converter in front of it.",
        "Cost, height or the emissions of a converter count for more than its gain.",
    ],
    risks: &[
        "A converter adds ripple and emissions. Repeat the tests of electromagnetic compatibility.",
        "It needs an inductor and a layout with short loops.",
    ],
    sources: &[TI_BUCK],
    check: linear,
};

/// Converter with a diode where a transistor would lose less.
pub static DIODE: Rule = Rule {
    id: "diode-rectifier",
    title: "A switching converter has a diode where a synchronous transistor would lose less.",
    aim: Aim::Modernization,
    keep: &[
        "The load is light most of the time, where a diode stops the current and a transistor lets it turn around.",
        "The output is close to the input, so the diode conducts for a small part of the time.",
        "The input voltage is beyond that of common synchronous parts.",
        "The circuit has a synchronous transistor of its own, and the diode only helps in the dead times.",
    ],
    risks: &[
        "A synchronous part has other pins and other compensation, and its transistors must never conduct together.",
    ],
    sources: &[TI_BUCK],
    check: rectifier,
};

/// Diode in the way of a supply.
pub static SERIES: Rule = Rule {
    id: "series-diode",
    title: "A diode in series with a supply loses voltage and power that an ideal diode circuit would save.",
    aim: Aim::Modernization,
    keep: &[
        "The current is small, and the supply has voltage to spare.",
        "The diode has to block faster than the control of an ideal diode, or at a higher voltage.",
    ],
    risks: &[
        "Test the reversed input, the short of the input and the change between supplies again.",
    ],
    sources: &[TI_DIODE],
    check: series,
};

/// Least saving that is worth a finding.
const WORTH: f64 = 0.2;
/// Loss that the question about a current names.
const HOT: f64 = 0.5;

fn volt(value: f64) -> ElectricPotential {
    ElectricPotential::from_base(value)
}
fn ohm(value: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(value)
}

/// Switches of a common synchronous converter for 3 A. Beyond that current a part with less
/// resistance is in use, so that the voltage across it stays the same.
fn transistors(load: ElectricCurrent) -> [PowerSwitch; 2] {
    let share = (3. / load.into_base()).min(1.);
    [0.12, 0.07].map(|on| PowerSwitch {
        on: ohm(on * share),
        gate: aequitas::systems::si::quantities::ElectricCharge::from_base(5e-9 / share),
    })
}
const USUAL: Basis = Basis::Assumed(
    "switches of 120 mΩ and 70 mΩ as in the TPS54325 of TI SLYT358, with 5 nC at 5 V for each \
     gate, and above 3 A with less resistance and more charge in proportion, edges of 10 ns, dead \
     times of 20 ns in body diodes of 0.7 V, a winding that loses 2 % of the output, and 1 mA for \
     the control",
);
/// Switching frequency of a common converter.
const COMMON: f64 = 500e3;

/// Converter with usual parts for its voltages and current.
fn usual(
    topology: Topology,
    [input, output]: [ElectricPotential; 2],
    load: ElectricCurrent,
    frequency: Frequency,
) -> Converter {
    let [v, o] = [input, output].map(ElectricPotential::into_base);
    // An inductor for a ripple of 30 % of its current.
    let (across, share, current) = match topology {
        Topology::Buck => (v - o, o / v, load.into_base()),
        Topology::Boost => (v, 1. - v / o, load.into_base() * o / v),
    };
    let inductance = across * share / (0.3 * current * frequency.into_base());
    let [control, second] = transistors(load);
    Converter {
        topology,
        input,
        output,
        load,
        frequency,
        inductance: Inductance::from_base(inductance),
        // A winding that loses 2 % of the delivered power.
        winding: ohm(0.02 * o * load.into_base() / (current * current)),
        capacitance: Capacitance::from_base(22e-6),
        control,
        edge: Time::from_base(10e-9),
        rectifier: Rectifier::Synchronous {
            switch: second,
            body: volt(0.7),
            dead: Time::from_base(20e-9),
        },
        drive: volt(5.),
        quiescent: ElectricCurrent::from_base(1e-3),
    }
}

/// Net of the pin with one of some names, in any case. The first name that a pin has counts.
fn pin(part: &Part, names: &[&str]) -> Option<NetId> {
    // `VIN1` and `VIN_2` are the same input as `VIN`.
    let bare = |pin: &Pin| {
        pin.name
            .trim_end_matches(|c: char| c.is_ascii_digit() || c == '_')
            .to_owned()
    };
    names.iter().find_map(|name| {
        let mut pins = part.pins.iter();
        pins.find(|pin| bare(pin).eq_ignore_ascii_case(name))
            .map(|pin| pin.net)
    })
}
/// Names of the input of a converter, the surest first. `VCC` is often the output of its own
/// regulator.
const INPUTS: [&str; 6] = ["VIN", "PVIN", "IN", "VI", "VCC", "VDD"];

/// Net of the first pin that a converter switches.
fn swing(part: &Part) -> Option<NetId> {
    let mut pins = part.pins.iter();
    pins.find(|pin| switch_pin(&pin.name)).map(|pin| pin.net)
}

/// Beginnings of the names of linear regulators.
const LINEAR_PARTS: [&str; 59] = [
    "LM78", "UA78", "L78", "MC78", "LM79", "L79", "LM317", "LM1117", "LM1084", "LM1085", "LM1086",
    "LM2937", "LM2940", "LP29", "LP38", "LP39", "LP59", "TPS7", "TLV70", "TLV71", "TLV73", "TLV74",
    "TLV75", "TLV76", "TLV1117", "AP2112", "AP2114", "AP2127", "AP2204", "AP72", "AP73", "AP1117",
    "AZ1117", "AMS1117", "LD1117", "LD39", "LDL1", "LDK", "MIC52", "MIC53", "MIC55", "MIC29",
    "MCP170", "MCP182", "XC62", "HT73", "HT75", "RT90", "RT91", "ME6211", "NCP1117", "NCP730",
    "ADP15", "ADP17", "LT176", "LT1963", "LT30", "SPX3819", "NCP114",
];

/// Input and output of a part that is known as a linear regulator.
fn regulator(part: &Part) -> Option<[NetId; 2]> {
    if part.kind != Kind::Integrated || part.absent {
        return None;
    }
    let symbol = part.symbol.to_ascii_uppercase();
    let (library, name) = symbol.rsplit_once(':').unwrap_or(("", &symbol));
    let value = part.value.to_ascii_uppercase();
    // `7805`, `78L05` and `78M05`, but not the switching `78SR`.
    let plain = |text: &str| {
        let rest = text.strip_prefix("78");
        rest.is_some_and(|rest| rest.starts_with(|c: char| c.is_ascii_digit() || "LMT".contains(c)))
    };
    // `Linear_Technology` is a maker of converters as well.
    let known = library.contains("REGULATOR") && library.contains("LINEAR")
        || [name, &value]
            .iter()
            .any(|text| plain(text) || LINEAR_PARTS.iter().any(|front| text.starts_with(front)));
    // A pin of a switching part shows that the name misleads.
    let switches = swing(part).is_some() || pin(part, &["BOOT", "BST", "CB", "RT/CLK"]).is_some();
    let ends = [
        pin(part, &["VIN", "IN", "VI"])?,
        pin(part, &["VOUT", "OUT", "VO"])?,
    ];
    (known && !switches && ends[0] != ends[1]).then_some(ends)
}

/// Names of supply pins of analog circuits.
fn quiet(name: &str) -> bool {
    let upper = name.to_ascii_uppercase();
    [
        "AVDD", "VDDA", "AVCC", "VCCA", "PLL", "VDDRF", "VCCRF", "VREF", "AVD",
    ]
    .iter()
    .any(|word| upper.contains(word))
}

/// Facts that a rule lacks, for one finding.
#[derive(Default)]
struct Open {
    parts: Vec<PartId>,
    nets: Vec<NetId>,
    /// Statements of the operating conditions that would answer it.
    lines: Vec<String>,
    evidence: Vec<Evidence>,
}

impl Open {
    /// Ask for the current of a net. `limit` is the one at which the part turns [`HOT`] into heat.
    fn current(
        &mut self,
        subject: &Subject<'_>,
        part: PartId,
        net: NetId,
        (limit, basis): (ElectricCurrent, Basis),
    ) {
        self.ask(subject, part, net, "current 0.5A");
        self.evidence.push(Evidence {
            what: format!(
                "current of {} at which {} turns {} into heat",
                subject.design.net(net).name,
                subject.design.part(part).reference,
                Measure::from(Power::from_base(HOT)),
            ),
            value: Some(limit.into()),
            basis,
        });
    }

    fn ask(&mut self, subject: &Subject<'_>, part: PartId, net: NetId, what: &str) {
        if !self.parts.contains(&part) {
            self.parts.push(part);
        }
        if !self.nets.contains(&net) {
            self.nets.push(net);
        }
        let line = format!("`net {} {what}`", subject.design.net(net).name);
        if !self.lines.contains(&line) {
            self.lines.push(line);
        }
    }

    fn finding(
        self,
        subject: &Subject<'_>,
        rule: &'static Rule,
        [one, many]: [&str; 2],
    ) -> Option<Finding> {
        let what = match self.parts.len() {
            0 => return None,
            1 => one,
            _ => many,
        };
        let message = format!(
            "{} {what}. How much this costs depends on facts that are not stated.",
            some(subject.design, &self.parts)
        );
        let advice = format!(
            "State them in the operating conditions with your own values: {}.",
            self.lines.join(", ")
        );
        let mut finding = subject.finding(
            rule,
            (Level::Note, Verdict::Open),
            &self.parts,
            &self.nets,
            message,
            advice,
        );
        finding.evidence = self.evidence;
        Some(finding)
    }
}

/// The largest load current of a net that the conditions state.
fn current(subject: &Subject<'_>, net: NetId) -> Option<ElectricCurrent> {
    subject
        .conditions
        .net(&subject.design.net(net).name)?
        .current
}

/// Level of a loss that a change saves.
fn level(saved: Power) -> Level {
    // More than a watt in one part needs copper or a heat sink.
    if saved.into_base() > 1. {
        Level::Warning
    } else {
        Level::Note
    }
}

/// Gains that both circuits show.
fn compared(finding: Finding, before: Power, after: Power, delivered: Power) -> Finding {
    let efficiency = |loss: Power| Measure::share((delivered / (delivered + loss)).into_base());
    finding
        .gain(
            "loss at the stated current",
            before,
            after,
            Basis::Simulated,
        )
        .gain(
            "efficiency",
            efficiency(before),
            efficiency(after),
            Basis::Simulated,
        )
}

fn linear(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    let mut open = Open::default();
    for (id, part) in subject.design.numbered() {
        let Some([input, output]) = regulator(part) else {
            continue;
        };
        // Two on one output share the current in a way that the schematic does not state.
        let beside = subject.design.on(output).any(|(other, like, _)| {
            other != id && regulator(like).is_some_and(|[_, own]| own == output)
        });
        if beside {
            continue;
        }
        let (Some((from, from_basis)), Some((to, to_basis))) =
            (subject.volts(input), subject.volts(output))
        else {
            continue;
        };
        let (high, low) = (from[1], to[0]);
        // Near the output voltage there is little to save.
        if low.into_base() <= 0. || low.into_base() > 0.8 * high.into_base() {
            continue;
        }
        let step = high - low;
        let Some(load) = current(subject, output) else {
            let limit = Power::from_base(HOT) / step;
            open.current(subject, id, output, (limit, Basis::Calculated));
            continue;
        };
        let before: Power = step * load;
        let frequency = Frequency::from_base(COMMON);
        let converter = usual(Topology::Buck, [high, low], load, frequency);
        let Ok(point) = converter.steady() else {
            continue;
        };
        let saved = before - point.loss();
        if saved.into_base() < WORTH {
            continue;
        }
        let mut analog: Vec<PartId> = Vec::new();
        for (part, _, pin) in subject.design.on(output) {
            if quiet(&pin.name) && !analog.contains(&part) {
                analog.push(part);
            }
        }
        let mut message = format!(
            "{} brings {} down to {} for {} and turns {} into heat.",
            part.reference,
            Measure::from(high),
            Measure::from(low),
            Measure::from(load),
            Measure::from(before),
        );
        if !analog.is_empty() {
            message += &format!(
                " It also feeds an analog supply pin of {}.",
                some(subject.design, &analog)
            );
        }
        let advice = format!(
            "A synchronous step-down converter loses {} here. Where the rail must be quiet, let a \
             converter bring the input close to the output and keep the regulator behind it.",
            Measure::from(point.loss())
        );
        let finding = subject
            .finding(
                &LINEAR,
                (level(saved), Verdict::Review),
                &[id],
                &[input, output],
                message,
                advice,
            )
            .because("input voltage", high, from_basis)
            .because("output voltage", low, to_basis)
            .because("load current", load, Basis::Conditions)
            .because("heat in the regulator", before, Basis::Calculated)
            .because(
                "inductance of the converter",
                converter.inductance,
                Basis::Assumed("ripple of 30 % at 500 kHz"),
            )
            .because("all losses of the converter", point.loss(), USUAL);
        out.push(compared(finding, before, point.loss(), low * load));
    }
    out.extend(open.finding(
        subject,
        &LINEAR,
        [
            "is a linear regulator with a large step",
            "are linear regulators with large steps",
        ],
    ));
}

/// Kind of a rectifier diode by its name, with its forward voltage and series resistance.
#[derive(Clone, Copy, PartialEq)]
enum Junction {
    Schottky,
    Silicon,
}

impl Junction {
    fn of(part: &Part) -> Option<Self> {
        let symbol = part.symbol.rsplit(':').next().unwrap_or_default();
        let words = format!(
            "{} {symbol} {}",
            part.value,
            part.number.as_deref().unwrap_or_default()
        );
        let upper = words.to_ascii_uppercase();
        let starts = |fronts: &[&str]| {
            upper
                .split([' ', '_', '/', ','])
                .any(|word| fronts.iter().any(|front| word.starts_with(front)))
        };
        // Diodes that emit, clamp or hold a voltage are there for that.
        if starts(&[
            "LED", "TVS", "ESD", "ZENER", "SMAJ", "SMBJ", "SMCJ", "BZX", "BZT", "MM3Z", "MMSZ",
            "1N47", "1N52", "PESD", "USBLC", "PTVS", "P6",
        ]) || upper.contains("LED")
            || upper.contains("TVS")
            || upper.contains("ZENER")
        {
            return None;
        }
        if upper.contains("SCHOTTKY")
            || starts(&[
                "1N58", "MBR", "SS1", "SS2", "SS3", "SS5", "SK", "B120", "B130", "B140", "B150",
                "B160", "B220", "B230", "B240", "B260", "B320", "B330", "B340", "B350", "B360",
                "B540", "BAT", "STPS", "PMEG", "RB", "SB", "NSR", "DFLS", "PDS", "CDBA", "CDBB",
                "VSSA", "SBR", "10BQ", "30BQ",
            ])
        {
            return Some(Self::Schottky);
        }
        starts(&[
            "1N400", "1N540", "S1", "S2", "S3", "GS1", "M7", "RS1", "RS2", "RS3", "US1", "ES1",
            "ES2", "ES3", "MUR", "UF4", "UF5", "1N41", "RL2", "SM400",
        ])
        .then_some(Self::Silicon)
    }

    /// Forward voltage at the onset and its rise up to 3 A, or to a larger current for a larger
    /// part.
    fn volts(self) -> ([f64; 2], Basis) {
        // At 3 A the Schottky has the 0.5 V that SLYT358 gives for the B340A.
        let (onset, why) = match self {
            Self::Schottky => (
                0.35,
                "Schottky diode with 0.35 V, and 0.5 V at 3 A as the B340A of TI SLYT358 or at the \
                 load of a larger one",
            ),
            Self::Silicon => (
                0.75,
                "silicon diode with 0.75 V, and 0.9 V at 3 A or at the load of a larger one",
            ),
        };
        ([onset, 0.15], Basis::Assumed(why))
    }

    /// Forward voltage and resistance for a part that suits its current.
    fn model(self, load: ElectricCurrent) -> (ElectricPotential, ElectricalImpedance, Basis) {
        let ([onset, rise], basis) = self.volts();
        (volt(onset), ohm(rise / load.into_base().max(3.)), basis)
    }

    /// Current at which the diode turns `heat` into heat.
    fn limit(self, heat: f64) -> (ElectricCurrent, Basis) {
        let ([onset, rise], basis) = self.volts();
        // onset I + (rise / 3 A) I² = heat, and onset + rise beyond 3 A.
        let slope = rise / 3.;
        let small = ((onset * onset + 4. * slope * heat).sqrt() - onset) / (2. * slope);
        let current = if small <= 3. {
            small
        } else {
            heat / (onset + rise)
        };
        (ElectricCurrent::from_base(current), basis)
    }
}

/// Current at which a diode turns [`HOT`] into heat if it conducts for a share of the time, with
/// its stated forward voltage if there is one.
fn hot(
    junction: Junction,
    stated: Option<ElectricPotential>,
    share: f64,
) -> (ElectricCurrent, Basis) {
    let heat = HOT / share;
    match stated {
        Some(drop) => (Power::from_base(heat) / drop, Basis::Calculated),
        None => junction.limit(heat),
    }
}

/// Anode and cathode of a diode with two pins that name them.
fn poles(part: &Part) -> Option<[NetId; 2]> {
    if part.kind != Kind::Diode || part.absent || part.pins.len() != 2 {
        return None;
    }
    let ends = [
        pin(part, &["A", "ANODE"])?,
        pin(part, &["K", "C", "CATHODE", "KATHODE"])?,
    ];
    (ends[0] != ends[1]).then_some(ends)
}

/// Converter of a circuit with a switch pin, a diode and an inductor.
struct Stage {
    circuit: PartId,
    diode: PartId,
    coil: PartId,
    topology: Topology,
    input: NetId,
    output: NetId,
}

/// Find the stages with a diode.
fn stages(subject: &Subject<'_>) -> Vec<Stage> {
    let design = subject.design;
    let mut found = Vec::new();
    for (id, part) in design.numbered() {
        if part.kind != Kind::Integrated || part.absent {
            continue;
        }
        let Some(swing) = swing(part) else {
            continue;
        };
        let mut coils = Vec::new();
        let mut diodes = Vec::new();
        for (other, like, _) in design.on(swing) {
            if like.kind == Kind::Passive(Passive::Inductor)
                && let Some([a, b]) = like.ends()
            {
                coils.push((other, if a == swing { b } else { a }));
            } else if let Some(ends) = poles(like) {
                diodes.push((other, ends));
            }
        }
        let ([(coil, far)], [(diode, [anode, cathode])]) = (&coils[..], &diodes[..]) else {
            continue;
        };
        let Some(supply) = pin(part, &INPUTS) else {
            continue;
        };
        // The control switch of a step-down converter joins the input, and the synchronous one of
        // a step-up converter the output. The other one can have a resistor to ground.
        let down = *cathode == swing;
        let synchronous = design.on(swing).any(|(_, like, _)| {
            let joins = |net| like.pins.iter().any(|pin| pin.net == net);
            let second = if down {
                !joins(supply)
            } else {
                joins(*cathode)
            };
            like.kind == Kind::Transistor && second
        });
        if synchronous {
            continue;
        }
        let stage = |topology, input, output| Stage {
            circuit: id,
            diode: *diode,
            coil: *coil,
            topology,
            input,
            output,
        };
        if down && subject.is_ground(*anode) {
            found.push(stage(Topology::Buck, supply, *far));
        } else if *anode == swing && !subject.is_ground(*cathode) && supply != *cathode {
            // With the cathode on its own input, the circuit switches the low side of a step-down
            // converter.
            found.push(stage(Topology::Boost, *far, *cathode));
        }
    }
    found
}

fn rectifier(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    let design = subject.design;
    let mut open = Open::default();
    for stage in stages(subject) {
        let ends = [stage.input, stage.output];
        let known = ends.map(|net| subject.volts(net));
        let [Some((from, from_basis)), Some((to, to_basis))] = known else {
            for (net, known) in ends.into_iter().zip(&known) {
                if known.is_none() {
                    open.ask(subject, stage.diode, net, "voltage 12V");
                }
            }
            if current(subject, stage.output).is_none() {
                open.ask(subject, stage.diode, stage.output, "current 0.5A");
            }
            continue;
        };
        let output = to[0];
        if !(from[0].into_base() > 0.0 && from[1].into_base() > 0.0 && output.into_base() > 0.0) {
            continue;
        }
        // The diode of a buck conducts longest at the highest input, and that of a boost at the
        // lowest one.
        let (input, share) = match stage.topology {
            Topology::Buck => (from[1], 1. - (output / from[1]).into_base()),
            Topology::Boost => (from[0], (from[0] / output).into_base()),
        };
        if share.is_nan() || !(0.0..1.).contains(&share) || share == 0. {
            continue;
        }
        let diode = design.part(stage.diode);
        let junction = Junction::of(diode).unwrap_or(Junction::Schottky);
        let stated = subject
            .conditions
            .part(&diode.reference)
            .and_then(|part| part.drop);
        let Some(load) = current(subject, stage.output) else {
            let mean = match stage.topology {
                Topology::Buck => share,
                // The whole load passes the diode of a boost.
                Topology::Boost => 1.,
            };
            open.current(
                subject,
                stage.diode,
                stage.output,
                hot(junction, stated, mean),
            );
            continue;
        };
        let stated_frequency = subject
            .conditions
            .part(&design.part(stage.circuit).reference)
            .and_then(|part| part.frequency);
        let (frequency, frequency_basis) = match stated_frequency {
            Some(frequency) => (frequency, Basis::Conditions),
            None => (
                Frequency::from_base(COMMON),
                Basis::Assumed("a common value"),
            ),
        };
        let mut present = usual(stage.topology, [input, output], load, frequency);
        let mut inductance_basis = Basis::Assumed("ripple of 30 %");
        if let Some(Nominal::Inductance(value)) = design.part(stage.coil).spec.nominal {
            present.inductance = value;
            inductance_basis = Basis::Schematic;
        }
        let alternative = present;
        let (drop, on, drop_basis) = match stated {
            Some(drop) => (drop, ohm(1e-3), Basis::Conditions),
            None => junction.model(load),
        };
        present.rectifier = Rectifier::Diode { drop, on };
        let (Ok(before), Ok(after)) = (present.steady(), alternative.steady()) else {
            continue;
        };
        let saved = before.loss() - after.loss();
        if saved.into_base() < WORTH {
            continue;
        }
        out.push(
            replaced(subject, &stage, [&before, &after], load)
                .because("input voltage", input, from_basis)
                .because("output voltage", output, to_basis)
                .because("load current", load, Basis::Conditions)
                .because("forward voltage of the diode", drop, drop_basis)
                .because("inductance", present.inductance, inductance_basis)
                .because("switching frequency", present.frequency, frequency_basis)
                .because(
                    "all losses with a synchronous transistor",
                    after.loss(),
                    USUAL,
                )
                .assuming(
                    "all other parts are the same usual ones in both",
                    "the schematic does not state those of the present converter",
                )
                .assuming(
                    "the converter has no synchronous transistor inside",
                    "the schematic does not show the inside",
                ),
        );
    }
    out.extend(open.finding(
        subject,
        &DIODE,
        [
            "rectifies for a converter, and the schematic shows no synchronous transistor",
            "rectify for converters, and the schematic shows no synchronous transistors",
        ],
    ));
}

fn replaced(
    subject: &Subject<'_>,
    stage: &Stage,
    [before, after]: [&ConverterPoint; 2],
    load: ElectricCurrent,
) -> Finding {
    let design = subject.design;
    let (circuit, diode) = (
        &design.part(stage.circuit).reference,
        &design.part(stage.diode).reference,
    );
    let message = format!(
        "{diode} rectifies for {circuit} at {} and turns {} into heat.",
        Measure::from(load),
        Measure::from(before.rectifier),
    );
    let advice = format!(
        "A converter with a synchronous transistor in its place has {} there.",
        Measure::from(after.rectifier)
    );
    let finding = subject.finding(
        &DIODE,
        (level(before.loss() - after.loss()), Verdict::Review),
        &[stage.circuit, stage.diode, stage.coil],
        &[stage.input, stage.output],
        message,
        advice,
    );
    compared(finding, before.loss(), after.loss(), before.delivered)
}

/// Whether a net gives or takes a supply: by its name, or because a regulator takes it.
fn supplies(subject: &Subject<'_>, net: NetId) -> bool {
    match subject.design.net(net).role {
        Role::Supply(_) => true,
        Role::Ground => false,
        Role::Signal => subject
            .design
            .on(net)
            .any(|(_, part, _)| regulator(part).is_some_and(|[input, _]| input == net)),
    }
}

/// Whether a net without the name of a supply brings one from a connector. A signal goes to a
/// circuit, a transistor or a resistor as well.
fn plugged(subject: &Subject<'_>, net: NetId) -> bool {
    let kinds = || subject.design.on(net).map(|(_, part, _)| part.kind);
    let other = |kind| {
        matches!(
            kind,
            Kind::Integrated
                | Kind::Transistor
                | Kind::Switch
                | Kind::Actuator
                | Kind::Passive(Passive::Resistor | Passive::Inductor)
        )
    };
    // One that joins two connectors only passes the board.
    kinds().filter(|kind| *kind == Kind::Connector).count() == 1 && !kinds().any(other)
}

/// Whether a diode from `anode` to `cathode` can carry the current of a supply.
fn forward(subject: &Subject<'_>, id: PartId, [anode, cathode]: [NetId; 2]) -> bool {
    let design = subject.design;
    if subject.is_ground(anode)
        || !supplies(subject, cathode)
        || !(supplies(subject, anode) || plugged(subject, anode))
    {
        return false;
    }
    // From a lower supply to a higher one it only protects.
    let volts = |net| subject.volts(net).map(|(range, _)| range);
    if let (Some(from), Some(to)) = (volts(anode), volts(cathode))
        && from[1] < to[0]
    {
        return false;
    }
    // Another part between the two nets carries or controls the current: a regulator whose input
    // falls before its output, a transistor, a link, or a second diode that takes a share.
    let carries = |part: &Part, pin: &Pin| {
        // The gate only controls, as that of a transistor which parts a battery from a plug.
        part.kind != Kind::Transistor
            || !["G", "GATE", "B", "BASE"]
                .iter()
                .any(|name| pin.name.eq_ignore_ascii_case(name))
    };
    let beside = design.on(anode).any(|(other, like, own)| {
        let far = |pin: &Pin| pin.net == cathode && carries(like, pin);
        other != id
            && like.kind != Kind::Passive(Passive::Capacitor)
            && carries(like, own)
            && like.pins.iter().any(far)
    });
    // At an inductor or a switched node the diode is a part of a converter.
    let converts = |net| {
        design.on(net).any(|(_, like, pin)| {
            like.kind == Kind::Passive(Passive::Inductor) || switch_pin(&pin.name)
        })
    };
    !(beside || converts(anode) || converts(cathode))
}

fn series(subject: &Subject<'_>, out: &mut Vec<Finding>) {
    let design = subject.design;
    let mut open = Open::default();
    for (id, part) in design.numbered() {
        let (Some([anode, cathode]), Some(junction)) = (poles(part), Junction::of(part)) else {
            continue;
        };
        if !forward(subject, id, [anode, cathode]) {
            continue;
        }
        let stated = subject
            .conditions
            .part(&part.reference)
            .and_then(|p| p.drop);
        let Some(load) = current(subject, cathode) else {
            open.current(subject, id, cathode, hot(junction, stated, 1.));
            continue;
        };
        let (drop, basis) = match stated {
            Some(drop) => (drop, Basis::Conditions),
            None => {
                let (drop, on, basis) = junction.model(load);
                (drop + on * load, basis)
            }
        };
        // SLVAE57: the control holds 20 mV up to 5.7 A, and has 35 mV at 10 A.
        let ideal = volt(0.02).max(ohm(3.5e-3) * load);
        let [before, after] = [drop, ideal].map(|drop| drop * load);
        if (before - after).into_base() < WORTH {
            continue;
        }
        let message = format!(
            "{} carries the {} of {} while it feeds it, and turns {} into heat.",
            part.reference,
            Measure::from(load),
            design.net(cathode).name,
            Measure::from(before),
        );
        let advice = format!(
            "A transistor with an ideal diode control loses {}.",
            Measure::from(after)
        );
        out.push(
            subject
                .finding(
                    &SERIES,
                    (level(before - after), Verdict::Review),
                    &[id],
                    &[anode, cathode],
                    message,
                    advice,
                )
                .because("load current", load, Basis::Conditions)
                .because("forward voltage at this current", drop, basis)
                .because(
                    "voltage across the ideal diode",
                    ideal,
                    Basis::Assumed(
                        "20 mV up to 5.7 A and 3.5 mΩ beyond, as the LM74700-Q1 of TI SLVAE57",
                    ),
                )
                .gain(
                    "loss at the stated current",
                    before,
                    after,
                    Basis::Calculated,
                )
                .gain("voltage lost", drop, ideal, Basis::Calculated),
        );
    }
    out.extend(open.finding(
        subject,
        &SERIES,
        ["is in series with a supply", "are in series with a supply"],
    ));
}
