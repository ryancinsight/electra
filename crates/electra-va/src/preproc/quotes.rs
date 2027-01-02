//! Logical quote state. A removed line splice does not consume an escape.
#[derive(Default)]
pub(super) struct Quotes {
    pub inside: bool,
    escaped: bool,
}
impl Quotes {
    pub fn feed(&mut self, byte: u8) {
        if self.escaped {
            self.escaped = false
        } else if byte == b'"' {
            self.inside = !self.inside;
        } else if self.inside && byte == b'\\' {
            self.escaped = true;
        }
    }
}

/// Offset just after a directive's backslash, optional padding and newline.
pub(super) fn splice(bytes: &[u8], start: usize) -> Option<usize> {
    let mut end = start + 1;
    while matches!(bytes.get(end), Some(b' ' | b'\t' | b'\r')) {
        end += 1
    }
    (bytes.get(end) == Some(&b'\n')).then_some(end + 1)
}
