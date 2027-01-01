//! Timing signals and supplies that a circuit takes for granted.
use crate::{Finding, Level, Report, Verdict};
use electra_circuit::nonlinear::{Ideal, NonlinearCircuit};

/// Report what runs of a circuit cannot show, because an ideal source stands for a driver, a wire
/// or a supply.
///
/// Every result of such a run rests on these assumptions, so each finding stays open until the
/// circuit contains what is missing. [`electra_ac::interconnect::WireBundle`] gives the wires.
///
/// [`electra_ac::interconnect::WireBundle`]: https://docs.rs/electra-ac
///
/// ```
/// use electra_circuit::{nonlinear::NonlinearCircuit, parse_nonlinear};
///
/// let deck = parse_nonlinear(
///     "V1 rail 0 5\nV2 gate 0 PULSE(0 5 0 1n 1n 50n 100n)\nS1 rail out gate 0 sw\n\
///      R1 out 0 100\n.model sw SW VT=2 VH=-0.5",
/// )?;
/// let report = electra_review::review_ideals(&deck.build()?);
/// let rules: Vec<_> = report.findings.iter().map(|finding| finding.rule).collect();
/// assert_eq!(rules, ["ideal-timing", "ideal-supply"]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[must_use]
pub fn review_ideals(circuit: &NonlinearCircuit<'_>) -> Report {
    let finding = |ideal: Ideal| {
        let (rule, parts, message, advice) = match ideal {
            Ideal::Timing { source, devices } => (
                "ideal-timing",
                [vec![source.clone()], devices].concat(),
                format!("{source} switches devices with no impedance in between. The runs have no late or disturbed edge."),
                "Put the output impedance of the driver, the wire and the input capacitance of the devices between them.",
            ),
            Ideal::Alone { sources } => (
                "no-crosstalk",
                sources,
                "These signals have no capacitance, mutual inductance or shared impedance to any other signal. The runs have no crosstalk.".to_owned(),
                "Model the wires of the signals together, with their mutual inductances and capacitances.",
            ),
            Ideal::Supply { source, devices } => (
                "ideal-supply",
                [vec![source.clone()], devices].concat(),
                format!("{source} feeds devices with no impedance in between. The runs have no supply noise."),
                "Put the resistance and inductance of the supply path and the capacitors at the devices between them.",
            ),
            _ => return None,
        };
        Some(Finding {
            rule,
            level: Level::Warning,
            verdict: Verdict::Open,
            parts,
            nets: Vec::new(),
            message,
            advice: advice.to_owned(),
            evidence: Vec::new(),
            gains: Vec::new(),
        })
    };
    Report {
        findings: circuit.ideals().into_iter().filter_map(finding).collect(),
        ..Report::default()
    }
}
