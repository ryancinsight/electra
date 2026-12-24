use super::{ParseError, number::magnitude};
use crate::{
    Circuit, Element, LinearSweep, SweepError, SweepRange, TranSpec, analysis::sweep::SweepPlan,
};
use aequitas::Quantity;

/// Parse the values after a `.tran` head (or a `tran` control command)
/// into a checked spec.
pub(super) fn tran_spec(line: usize, values: &[&str]) -> Result<TranSpec, ParseError> {
    let err = |message: String| ParseError::new(line, message);
    let mut numbers = Vec::with_capacity(values.len());
    for token in values {
        numbers.push(
            magnitude(token).ok_or_else(|| err(format!(".tran: invalid time value '{token}'")))?,
        );
    }
    TranSpec::from_values(&numbers).map_err(err)
}

/// Parse a whole `.tran` directive card into a checked spec.
pub(super) fn parse_tran_card(line: usize, card: &str) -> Result<TranSpec, ParseError> {
    let values: Vec<&str> = card.split_whitespace().skip(1).collect();
    tran_spec(line, &values)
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
