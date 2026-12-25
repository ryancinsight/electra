use super::{ParseError, number::magnitude, value::Unit};
use crate::{
    Circuit, Element, LinearSweep, SweepError, SweepRange, TranSpec, analysis::sweep::SweepPlan,
};
use aequitas::Quantity;

/// Analyses that a deck asks for. `S` tells where a card stands.
pub(super) struct Requests<S> {
    pub sweep: Option<S>,
    directive: Option<TranSpec>,
    command: Option<TranSpec>,
    /// Last card of a `.control` block that has not ended.
    open: Option<S>,
}

impl<S: Copy> Requests<S> {
    pub fn new() -> Self {
        Self {
            sweep: None,
            directive: None,
            command: None,
            open: None,
        }
    }

    /// Read a card that asks for an analysis or belongs to a `.control` block. Returns false
    /// for any other card.
    pub fn read(&mut self, card: &str, at: S) -> Result<bool, String> {
        let mut words = card.split_whitespace();
        let word = words.next().unwrap_or("");
        let is = |name: &str| word.eq_ignore_ascii_case(name);
        let alone = words.clone().next().is_none();
        let once = |fresh: bool, what: &str| {
            let error = || format!("duplicate {what}");
            fresh.then_some(true).ok_or_else(error)
        };
        if self.open.is_some() {
            self.open = Some(at);
            if is(".endc") && alone {
                self.open = None;
                return Ok(true);
            }
            if is("tran") {
                let spec = tran_spec(words)?;
                return once(
                    self.command.replace(spec).is_none(),
                    "tran command in .control",
                );
            }
            return Err(format!(
                "unsupported control command '{word}': only tran is supported"
            ));
        }
        if is(".dc") {
            return once(self.sweep.replace(at).is_none(), ".dc directive");
        }
        if is(".tran") {
            let spec = tran_spec(words)?;
            return once(self.directive.replace(spec).is_none(), ".tran directive");
        }
        if !is(".op") && !is(".control") {
            return Ok(false);
        }
        if !alone {
            return Err(format!("unexpected fields after {word}"));
        }
        if is(".control") {
            self.open = Some(at);
        }
        Ok(true)
    }

    /// The transient analysis to run. A `tran` command in a `.control` block is the executed
    /// request and wins over a `.tran` directive. A block without an end returns its last
    /// card.
    pub fn transient(&self) -> Result<Option<TranSpec>, (S, String)> {
        match self.open {
            Some(at) => Err((at, "unterminated .control block (missing .endc)".to_owned())),
            None => Ok(self.command.or(self.directive)),
        }
    }
}

/// Parse the values after a `.tran` head (or a `tran` control command)
/// into a checked spec.
fn tran_spec<'a>(values: impl Iterator<Item = &'a str>) -> Result<TranSpec, String> {
    let read = |token| Unit::Second.number(token).map_err(|_| token);
    let numbers: Result<Vec<_>, _> = values.map(read).collect();
    let numbers = numbers.map_err(|token| format!(".tran: invalid time value '{token}'"))?;
    TranSpec::from_values(&numbers)
}

pub(super) fn parse_card(
    circuit: &Circuit,
    line: usize,
    card: &str,
) -> Result<SweepPlan, ParseError> {
    let err = |message: String| ParseError::new(line, message);
    let mut fields = card.split_whitespace().skip(1);
    let (Some(name), Some(start), Some(stop), Some(step), None) = (
        fields.next(),
        fields.next(),
        fields.next(),
        fields.next(),
        fields.next(),
    ) else {
        return Err(err("expected .dc SOURCE START STOP STEP".to_owned()));
    };
    let numbers = [start, stop, step].map(magnitude);
    let [Some(start), Some(stop), Some(step)] = numbers else {
        return Err(err(
            "expected finite sweep values in source units with optional scale factors".to_owned(),
        ));
    };
    fn range<D>(start: f64, stop: f64, step: f64) -> LinearSweep<D> {
        LinearSweep {
            start: Quantity::from_base(start),
            stop: Quantity::from_base(stop),
            step: Quantity::from_base(step),
        }
    }
    let index = circuit.source(name).map_err(|e| err(e.to_string()))?;
    let range = match circuit.parts[index].element {
        Element::Voltage { .. } => SweepRange::Voltage(range(start, stop, step)),
        Element::Current { .. } => SweepRange::Current(range(start, stop, step)),
        _ => return Err(err(SweepError::SourceType(name.to_owned()).to_string())),
    };
    circuit
        .plan_at(index, range)
        .map_err(|e| err(e.to_string()))
}
