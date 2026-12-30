//! KiCad DRC report model and version-tolerant JSON parser.

/// Result of an external KiCad DRC run.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct DrcReport {
    /// Number of `violations[]` (hard errors) in the DRC report.
    pub violations: usize,
    /// Number of `unconnected_items[]` (open pins / dangling copper).
    pub unconnected_items: usize,
    /// Number of `schematic_parity[]` hard errors (KiCad 8/9/10).
    pub schematic_parity: usize,
    /// Number of `warnings[]` (best-practice hits, not hard rejects).
    pub warnings: usize,
    /// Per-KiCad defect-type counts from `type` fields in `violations[]` and `unconnected_items[]`.
    pub defect_counts: Vec<DrcDefectCount>,
    /// Full DRC JSON, preserved for diagnostic inspection.
    pub raw_json: String,
}

/// Count of one KiCad DRC defect `type`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DrcDefectCount {
    /// The string identifier or category of the DRC defect type.
    pub kind: String,
    /// The number of occurrences of this defect type.
    pub count: usize,
}

impl DrcReport {
    /// True iff hard-error `violations`, `unconnected_items`, and `schematic_parity` are all zero.
    #[must_use]
    pub fn passes(&self) -> bool {
        self.violations == 0 && self.unconnected_items == 0 && self.schematic_parity == 0
    }
}

/// Parse a `kicad-cli pcb drc --format json` payload across KiCad 7/8/9/10 formats without
/// external JSON dependencies.
#[must_use]
pub fn parse_drc_json(text: &str) -> DrcReport {
    use std::collections::BTreeMap;

    #[derive(Debug)]
    enum JsonVal {
        Null,
        Bool,
        Number(f64),
        Str(String),
        Array(Vec<JsonVal>),
        Object(Vec<(String, JsonVal)>),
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

        fn parse_number(&mut self) -> Option<f64> {
            let start = self.pos;
            while let Some(&b) = self.bytes.get(self.pos) {
                if matches!(b, b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E') {
                    self.pos += 1;
                } else {
                    break;
                }
            }
            std::str::from_utf8(&self.bytes[start..self.pos])
                .ok()?
                .parse::<f64>()
                .ok()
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
            let mut fields = Vec::new();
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
                fields.push((key, val));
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

    fn obj_field<'a>(fields: &'a [(String, JsonVal)], keys: &[&str]) -> Option<&'a JsonVal> {
        keys.iter()
            .find_map(|k| fields.iter().find(|(fk, _)| fk == k).map(|(_, v)| v))
    }

    fn obj_str<'a>(fields: &'a [(String, JsonVal)], key: &str) -> Option<&'a str> {
        fields.iter().find_map(|(k, v)| {
            if k == key
                && let JsonVal::Str(s) = v
            {
                Some(s.as_str())
            } else {
                None
            }
        })
    }

    fn as_count(val: &JsonVal) -> Option<usize> {
        const MAX_SAFE_INT: f64 = 9_007_199_254_740_992.0; // 2^53
        match val {
            JsonVal::Array(items) => Some(items.len()),
            JsonVal::Number(n)
                if n.is_finite()
                    && *n >= 0.0
                    && n.fract() == 0.0
                    && *n <= MAX_SAFE_INT.min(usize::MAX as f64) =>
            {
                Some(*n as usize)
            }
            _ => None,
        }
    }

    let fail_closed = || DrcReport {
        violations: 1,
        unconnected_items: 0,
        schematic_parity: 0,
        warnings: 0,
        defect_counts: vec![DrcDefectCount {
            kind: "drc_json_parse_error".to_string(),
            count: 1,
        }],
        raw_json: text.to_string(),
    };

    let mut parser = Parser::new(text);
    let parsed_root = parser.parse_value();
    parser.skip_ws();
    let Some(JsonVal::Object(root)) = parsed_root.filter(|_| parser.pos == parser.bytes.len())
    else {
        // Fail closed on empty, truncated, or malformed DRC JSON so corrupted payloads never
        // report `passes() == true`.
        return fail_closed();
    };

    let v_field = obj_field(&root, &["violations", "violation_count"]);
    let u_field = obj_field(&root, &["unconnected_items", "unconnected"]);
    let p_field = obj_field(&root, &["schematic_parity"]);
    let w_field = obj_field(&root, &["warnings", "warning_count"]);
    // Fail closed on unrecognized / error-wrapper JSON objects (e.g. `{}` or `{"error":"..."}`)
    // that carry none of violations, unconnected_items, or schematic_parity.
    if v_field.is_none() && u_field.is_none() && p_field.is_none() {
        return fail_closed();
    }

    let mut violations = 0usize;
    let mut warnings = 0usize;
    let mut defect_map: BTreeMap<String, usize> = BTreeMap::new();

    if let Some(v_val) = v_field {
        match v_val {
            JsonVal::Array(items) => {
                for item in items {
                    if let JsonVal::Object(fields) = item {
                        match obj_str(fields, "severity")
                            .map(str::to_ascii_lowercase)
                            .as_deref()
                        {
                            Some("warning") => {
                                warnings += 1;
                                if let Some(kind) = obj_str(fields, "type") {
                                    *defect_map.entry(kind.to_owned()).or_default() += 1;
                                }
                            }
                            Some("exclusion" | "ignore") => {}
                            _ => {
                                violations += 1;
                                if let Some(kind) = obj_str(fields, "type") {
                                    *defect_map.entry(kind.to_owned()).or_default() += 1;
                                }
                            }
                        }
                    } else {
                        violations += 1;
                    }
                }
            }
            other => {
                let Some(count) = as_count(other) else {
                    return fail_closed();
                };
                violations = count;
            }
        }
    }

    let mut schematic_parity = 0usize;
    if let Some(p_val) = p_field {
        match p_val {
            JsonVal::Array(items) => {
                for item in items {
                    if let JsonVal::Object(fields) = item {
                        match obj_str(fields, "severity")
                            .map(str::to_ascii_lowercase)
                            .as_deref()
                        {
                            Some("warning") => {
                                warnings += 1;
                            }
                            Some("exclusion" | "ignore") => {}
                            _ => {
                                schematic_parity += 1;
                            }
                        }
                    } else {
                        schematic_parity += 1;
                    }
                }
            }
            other => {
                let Some(count) = as_count(other) else {
                    return fail_closed();
                };
                schematic_parity = count;
            }
        }
    }

    let mut unconnected_items = 0usize;
    if let Some(u_val) = u_field {
        match u_val {
            JsonVal::Array(items) => {
                for item in items {
                    if let JsonVal::Object(fields) = item {
                        match obj_str(fields, "severity")
                            .map(str::to_ascii_lowercase)
                            .as_deref()
                        {
                            Some("exclusion" | "ignore") => {}
                            Some("warning") => {
                                warnings += 1;
                                if let Some(kind) = obj_str(fields, "type") {
                                    *defect_map.entry(kind.to_owned()).or_default() += 1;
                                }
                            }
                            _ => {
                                unconnected_items += 1;
                                if let Some(kind) = obj_str(fields, "type") {
                                    *defect_map.entry(kind.to_owned()).or_default() += 1;
                                }
                            }
                        }
                    } else {
                        unconnected_items += 1;
                    }
                }
            }
            other => {
                let Some(count) = as_count(other) else {
                    return fail_closed();
                };
                unconnected_items = count;
            }
        }
    }

    if let Some(w_val) = w_field {
        let Some(count) = as_count(w_val) else {
            return fail_closed();
        };
        warnings = warnings.saturating_add(count);
    }

    let defect_counts = defect_map
        .into_iter()
        .map(|(kind, count)| DrcDefectCount { kind, count })
        .collect();

    DrcReport {
        violations,
        unconnected_items,
        schematic_parity,
        warnings,
        defect_counts,
        raw_json: text.to_string(),
    }
}
