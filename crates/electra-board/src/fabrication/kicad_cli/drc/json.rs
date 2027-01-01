//! Strict JSON syntax with duplicate detection after unescaping object keys.
use std::collections::BTreeMap;

pub(super) fn parse(text: &str) -> Option<BTreeMap<String, JsonVal>> {
    let mut parser = Parser::new(text);
    let JsonVal::Object(root) = parser.parse_value()? else {
        return None;
    };
    parser.skip_ws();
    (parser.pos == text.len()).then_some(root)
}

/// A decimal coefficient times 10^scale is integral iff every discarded
/// digit is zero. Test that condition before any rounding or range conversion.
/// Retain the existing interoperable upper bound and the platform size bound.
fn exact_count(token: &str) -> Option<usize> {
    let (base, exponent) = token.split_once(['e', 'E']).unwrap_or((token, "0"));
    let (whole, frac) = base.split_once('.').unwrap_or((base, ""));
    let coefficient = format!("{}{frac}", whole.trim_start_matches('-'));
    let digits = coefficient.trim_start_matches('0');
    if digits.is_empty() {
        return Some(0);
    }
    if token.starts_with('-') {
        return None;
    }
    let scale = exponent
        .parse::<i64>()
        .ok()?
        .checked_sub(i64::try_from(frac.len()).ok()?)?;
    let count = if scale < 0 {
        let cut = digits
            .len()
            .checked_sub(usize::try_from(scale.unsigned_abs()).ok()?)?;
        if !digits[cut..].bytes().all(|b| b == b'0') {
            return None;
        }
        digits[..cut].parse::<u64>().ok()?
    } else {
        digits
            .parse::<u64>()
            .ok()?
            .checked_mul(10_u64.checked_pow(u32::try_from(scale).ok()?)?)?
    };
    if count > 1 << 53 {
        return None;
    }
    usize::try_from(count).ok()
}

#[derive(Debug)]
pub(super) enum JsonVal {
    Null,
    Bool,
    Number(Option<usize>),
    Str(String),
    Array(Vec<JsonVal>),
    Object(BTreeMap<String, JsonVal>),
}

struct Parser<'a> {
    text: &'a str,
    bytes: &'a [u8],
    pos: usize,
    depth: usize,
}

impl<'a> Parser<'a> {
    fn new(text: &'a str) -> Self {
        Self {
            text,
            bytes: text.as_bytes(),
            pos: 0,
            depth: 0,
        }
    }

    fn skip_ws(&mut self) {
        while let Some(&b) = self.bytes.get(self.pos) {
            if matches!(b, b' ' | b'\t' | b'\r' | b'\n') {
                self.pos += 1;
            } else {
                break;
            }
        }
    }

    fn parse_value(&mut self) -> Option<JsonVal> {
        self.skip_ws();
        let &b = self.bytes.get(self.pos)?;
        match b {
            b'{' => self.parse_object(),
            b'[' => self.parse_array(),
            b'"' => self.parse_string().map(JsonVal::Str),
            b't' if self.bytes[self.pos..].starts_with(b"true") => {
                self.pos += 4;
                Some(JsonVal::Bool)
            }
            b'f' if self.bytes[self.pos..].starts_with(b"false") => {
                self.pos += 5;
                Some(JsonVal::Bool)
            }
            b'n' if self.bytes[self.pos..].starts_with(b"null") => {
                self.pos += 4;
                Some(JsonVal::Null)
            }
            b'-' | b'0'..=b'9' => self.parse_number().map(JsonVal::Number),
            _ => None,
        }
    }

    fn parse_string(&mut self) -> Option<String> {
        if *self.bytes.get(self.pos)? != b'"' {
            return None;
        }
        self.pos += 1;
        let mut out = String::new();
        let mut start = self.pos;
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            if b < 0x20 {
                return None;
            }
            if b == b'"' {
                out.push_str(&self.text[start..self.pos]);
                self.pos += 1;
                return Some(out);
            }
            if b == b'\\' {
                out.push_str(&self.text[start..self.pos]);
                self.pos += 1;
                let esc = *self.bytes.get(self.pos)?;
                self.pos += 1;
                match esc {
                    b'"' => out.push('"'),
                    b'\\' => out.push('\\'),
                    b'/' => out.push('/'),
                    b'b' => out.push('\u{0008}'),
                    b'f' => out.push('\u{000C}'),
                    b'n' => out.push('\n'),
                    b'r' => out.push('\r'),
                    b't' => out.push('\t'),
                    b'u' => {
                        let hex = self.text.get(self.pos..self.pos + 4)?;
                        if !hex.bytes().all(|b| b.is_ascii_hexdigit()) {
                            return None;
                        }
                        let code = u32::from_str_radix(hex, 16).ok()?;
                        self.pos += 4;
                        if (0xD800..=0xDBFF).contains(&code) {
                            // High UTF-16 surrogate must be followed by `\uXXXX` low surrogate.
                            if self.bytes.get(self.pos..self.pos + 2) != Some(b"\\u") {
                                return None;
                            }
                            self.pos += 2;
                            let lo_hex = self.text.get(self.pos..self.pos + 4)?;
                            let lo = u32::from_str_radix(lo_hex, 16).ok()?;
                            if !(0xDC00..=0xDFFF).contains(&lo) {
                                return None;
                            }
                            self.pos += 4;
                            let scalar = 0x10000 + (((code - 0xD800) << 10) | (lo - 0xDC00));
                            out.push(char::from_u32(scalar)?);
                        } else if (0xDC00..=0xDFFF).contains(&code) {
                            // Lone low surrogate is invalid JSON.
                            return None;
                        } else {
                            out.push(char::from_u32(code)?);
                        }
                    }
                    _ => return None,
                }
                start = self.pos;
            } else {
                // `b'"'` and `b'\\'` are ASCII (< 0x80) and never appear inside multi-byte
                // UTF-8 sequences, so slicing `self.text[start..self.pos]` on them is always
                // on valid UTF-8 char boundaries in O(N) total time.
                self.pos += 1;
            }
        }
        None
    }

    fn digits(&mut self) -> Option<()> {
        let start = self.pos;
        while self.bytes.get(self.pos).is_some_and(u8::is_ascii_digit) {
            self.pos += 1;
        }
        (self.pos != start).then_some(())
    }

    fn take(&mut self, byte: u8) -> bool {
        if self.bytes.get(self.pos) == Some(&byte) {
            self.pos += 1;
            true
        } else {
            false
        }
    }

    // The grammar applies even to metadata. Only counts need integer values.
    fn parse_number(&mut self) -> Option<Option<usize>> {
        let start = self.pos;
        self.take(b'-');
        if !self.take(b'0') {
            self.digits()?;
        }
        if self.take(b'.') {
            self.digits()?;
        }
        if self.take(b'e') || self.take(b'E') {
            if !self.take(b'+') {
                self.take(b'-');
            }
            self.digits()?;
        }
        Some(exact_count(&self.text[start..self.pos]))
    }

    fn parse_array(&mut self) -> Option<JsonVal> {
        if self.depth >= 128 {
            return None;
        }
        self.depth += 1;
        self.pos += 1; // '['
        let mut items = Vec::new();
        self.skip_ws();
        if self.bytes.get(self.pos) == Some(&b']') {
            self.pos += 1;
            self.depth -= 1;
            return Some(JsonVal::Array(items));
        }
        loop {
            items.push(self.parse_value()?);
            self.skip_ws();
            match self.bytes.get(self.pos)? {
                b',' => self.pos += 1,
                b']' => {
                    self.pos += 1;
                    self.depth -= 1;
                    return Some(JsonVal::Array(items));
                }
                _ => return None,
            }
        }
    }

    fn parse_object(&mut self) -> Option<JsonVal> {
        if self.depth >= 128 {
            return None;
        }
        self.depth += 1;
        self.pos += 1; // '{'
        let mut fields = BTreeMap::new();
        self.skip_ws();
        if self.bytes.get(self.pos) == Some(&b'}') {
            self.pos += 1;
            self.depth -= 1;
            return Some(JsonVal::Object(fields));
        }
        loop {
            self.skip_ws();
            let key = self.parse_string()?;
            self.skip_ws();
            if *self.bytes.get(self.pos)? != b':' {
                return None;
            }
            self.pos += 1;
            let val = self.parse_value()?;
            if fields.insert(key, val).is_some() {
                return None;
            }
            self.skip_ws();
            match self.bytes.get(self.pos)? {
                b',' => self.pos += 1,
                b'}' => {
                    self.pos += 1;
                    self.depth -= 1;
                    return Some(JsonVal::Object(fields));
                }
                _ => return None,
            }
        }
    }
}
