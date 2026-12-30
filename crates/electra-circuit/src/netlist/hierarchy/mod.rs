mod declarations;
mod expand;
mod link;
mod parameters;
mod source;
mod template;

use super::{Circuit, FileError, control, title::title};
use std::path::Path;

pub(super) fn parse(text: &str, path: Option<&Path>) -> Result<Circuit, FileError> {
    let (deck, cards) = source::Deck::load(text, path)?;
    let definitions = declarations::Definitions::read(&deck, cards)?;
    let sweep = definitions.sweep;
    let tran = definitions.tran;
    let measures = definitions.measures.clone();
    let control = definitions.control.clone();
    let mut models = definitions
        .blocks
        .iter()
        .map(|block| template::Template::compile(block, &definitions, &deck))
        .collect::<Result<Vec<_>, _>>()?;
    link::qualify(&mut models, &deck)?;
    let mut circuit = expand::build(&models, &deck, tran.is_some())?;
    if let Some(s) = sweep {
        circuit.sweep = Some(
            control::parse_card_with(&circuit, s.at.line, deck.text(s), |tok, unit| {
                definitions.eval_root(tok, unit)
            })
            .map_err(|e| deck.error(s.at, e.message))?,
        );
    }
    drop(definitions);
    circuit.tran = tran;
    circuit.measures = measures;
    circuit.control = control;
    circuit.title = title(text).map(Into::into);
    Ok(circuit)
}
