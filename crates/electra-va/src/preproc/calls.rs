use super::{Engine, quotes::Quotes, split_ident};

/// State at the end of the consumed prefix. Each physical line is fed once,
/// including blank lines before the argument list and within a nested call.
#[derive(Default)]
pub(super) struct Calls {
    awaiting_args: bool,
    depth: usize,
    quotes: Quotes,
}

impl Calls {
    pub fn incomplete(&mut self, engine: &Engine<'_>, line: &str) -> bool {
        let mut i = 0;
        while i < line.len() {
            let byte = line.as_bytes()[i];
            i += 1;
            if self.quotes.inside {
                self.quotes.feed(byte);
                continue;
            }
            if self.awaiting_args {
                if matches!(byte, b' ' | b'\t' | b'\r' | b'\n') {
                    continue;
                }
                self.awaiting_args = false;
                if byte == b'(' {
                    self.depth = 1;
                    continue;
                }
            }
            match byte {
                b'"' => self.quotes.feed(byte),
                b'(' if self.depth > 0 => self.depth += 1,
                b')' if self.depth > 0 => self.depth -= 1,
                b'`' if self.depth == 0 => {
                    let (name, _) = split_ident(&line[i..]);
                    i += name.len();
                    self.awaiting_args =
                        engine.macros.get(name).is_some_and(|m| m.params.is_some());
                }
                _ => {}
            }
        }
        self.awaiting_args || self.depth > 0
    }
}
