//! KiCad bus names: vectors such as `D[0..7]`, groups such as `USB{DP DM}`, and aliases.
use super::sexpr::invalid;
use std::collections::HashMap;
use std::io::Result;

/// Members of the aliases of a sheet or project.
pub(super) type Aliases = HashMap<String, Vec<String>>;

/// Most nets of one bus.
const MOST_MEMBERS: usize = 65_536;

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Member {
    /// Net name, with the prefix of its group.
    pub name: String,
    /// Name without the prefix, by which the members of two groups match.
    pub local: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum BusKind {
    /// Vector bus such as `D[0..7]`.
    Vector,
    /// Named group bus such as `USB{DP DM}`.
    Group,
    /// Single-net tap label placed on a bus (matches only by member name, never positionally).
    Single,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Bus {
    /// Classification of the bus for pairing semantics.
    pub kind: BusKind,
    pub members: Vec<Member>,
}

impl Bus {
    /// A single net that stands on a bus.
    pub fn single(name: &str) -> Self {
        Self {
            kind: BusKind::Single,
            members: vec![Member {
                name: name.into(),
                local: name.into(),
            }],
        }
    }

    /// Read a bus. `None` for the name of a single net.
    pub fn read(name: &str, aliases: &Aliases) -> Option<Self> {
        let plain = |name: String| Member {
            local: name.clone(),
            name,
        };
        if let Some(members) = vector(name) {
            return Some(Self {
                kind: BusKind::Vector,
                members: members.into_iter().map(plain).collect(),
            });
        }
        let mut members = Vec::new();
        group(name, aliases, 0, &mut members)?;
        Some(Self {
            kind: BusKind::Group,
            members,
        })
    }

    /// Pairs of places in `self` and `other` that hold the same net when the buses touch.
    ///
    /// Symmetric in `(self, other)`:
    /// - Both vectors: positional pairing up to the shorter length.
    /// - Either single-net tap, or both groups: pairing strictly by `member.local` name (never
    ///   shorting a non-member single-net label onto `D0`).
    /// - One vector and one group: symmetric name matching first, falling back to positional
    ///   pairing only when zero names match.
    pub fn pairs(&self, other: &Self) -> Vec<(usize, usize)> {
        let positional = || {
            let count = self.members.len().min(other.members.len());
            (0..count).map(|i| (i, i)).collect()
        };
        if self.kind == BusKind::Vector && other.kind == BusKind::Vector {
            return positional();
        }
        let mut names: HashMap<&str, usize> = HashMap::new();
        for (at, member) in self.members.iter().enumerate() {
            names.entry(&member.local).or_insert(at);
        }
        let named: Vec<(usize, usize)> = other
            .members
            .iter()
            .enumerate()
            .filter_map(|(at, member)| {
                names
                    .get(member.local.as_str())
                    .copied()
                    .map(|found| (found, at))
            })
            .collect();
        if self.kind == BusKind::Single
            || other.kind == BusKind::Single
            || (self.kind == BusKind::Group && other.kind == BusKind::Group)
        {
            return named;
        }
        if !named.is_empty() {
            named
        } else {
            positional()
        }
    }
}

/// Whether a brace at a byte offset opens a format, as in `~{RESET}`.
fn formats(text: &str, brace: usize) -> bool {
    matches!(
        text.as_bytes().get(brace.wrapping_sub(1)),
        Some(b'~' | b'_' | b'^')
    )
}

/// Members of `prefix[first..last]suffix` in rising order.
fn vector(name: &str) -> Option<Vec<String>> {
    let open = name.find('[')?;
    let (mut prefix, rest) = (name[..open].to_owned(), &name[open + 1..]);
    let (range, suffix) = rest.split_once(']')?;
    if prefix.contains([' ', ']']) {
        return None;
    }
    // A brace that opens a format around the range or around the name.
    let mut nesting = 0_usize;
    for (at, c) in prefix.char_indices() {
        match c {
            '{' if formats(&prefix, at) => nesting += 1,
            '{' => return None,
            '}' => nesting = nesting.checked_sub(1)?,
            _ => {}
        }
    }
    let mut suffix = suffix.to_owned();
    if nesting == 1 && prefix.ends_with('{') {
        prefix.truncate(prefix.len() - 2);
        suffix = suffix.strip_prefix('}')?.into();
        nesting = 0;
    }
    if suffix.matches('}').count() != nesting
        || !suffix
            .chars()
            .all(|c| matches!(c, '+' | '-' | 'P' | 'N' | '}'))
    {
        return None;
    }
    let (first, last) = range.split_once("..")?;
    let digits = |text: &str| !text.is_empty() && text.bytes().all(|b| b.is_ascii_digit());
    if !digits(first) || !digits(last) {
        return None;
    }
    let padded = [first, last]
        .iter()
        .any(|t| t.len() > 1 && t.starts_with('0'));
    let width = if padded {
        first.len().max(last.len())
    } else {
        0
    };
    let (first, last): (usize, usize) = (first.parse().ok()?, last.parse().ok()?);
    let (low, high) = (first.min(last), first.max(last));
    if low == high || high - low >= MOST_MEMBERS {
        return None;
    }
    let member = |i| format!("{prefix}{i:0width$}{suffix}");
    Some((low..=high).map(member).collect())
}

/// Split a KiCad bus-group member list on top-level spaces or commas while keeping nested
/// brace groups (e.g. `SUB{A B}`) and formatting spans (e.g. `~{A B}`) intact.
fn split_group_members(inner: &str) -> Option<Vec<&str>> {
    let mut words = Vec::new();
    let mut depth = 0usize;
    let mut start: Option<usize> = None;
    for (at, ch) in inner.char_indices() {
        match ch {
            '{' => {
                if start.is_none() {
                    start = Some(at);
                }
                depth += 1;
            }
            '}' => {
                depth = depth.checked_sub(1)?;
            }
            ' ' | ',' if depth == 0 => {
                if let Some(s) = start.take() {
                    words.push(&inner[s..at]);
                }
            }
            _ => {
                if start.is_none() {
                    start = Some(at);
                }
            }
        }
    }
    if depth != 0 {
        return None;
    }
    if let Some(s) = start {
        words.push(&inner[s..]);
    }
    Some(words)
}

/// Append the members of `prefix{a b c}`, each of which can be a vector, a group or an alias.
fn group(name: &str, aliases: &Aliases, depth: usize, out: &mut Vec<Member>) -> Option<()> {
    if depth > 8 {
        return None;
    }
    let open = name
        .match_indices('{')
        .map(|(at, _)| at)
        .find(|at| !formats(name, *at))?;
    let (prefix, rest) = (&name[..open], &name[open + 1..]);
    if prefix.contains([' ', '[', ']']) {
        return None;
    }
    let inner = rest.strip_suffix('}')?;
    let prefix = if prefix.is_empty() {
        String::new()
    } else {
        format!("{prefix}.")
    };
    let words = split_group_members(inner)?;
    let mut pending: Vec<(&str, usize)> = words.into_iter().map(|word| (word, depth)).collect();
    pending.reverse();
    let start = out.len();
    while let Some((word, level)) = pending.pop() {
        if let Some(members) = aliases.get(word)
            && level < 8
        {
            pending.extend(members.iter().rev().map(|m| (m.as_str(), level + 1)));
            continue;
        }
        if let Some(members) = vector(word) {
            out.extend(members.into_iter().map(|local| Member {
                name: format!("{prefix}{local}"),
                local,
            }));
        } else {
            let from = out.len();
            if group(word, aliases, depth + 1, out).is_some() {
                for member in &mut out[from..] {
                    member.local = member.name.clone();
                    member.name.insert_str(0, &prefix);
                }
            } else {
                out.truncate(from);
                out.push(Member {
                    name: format!("{prefix}{word}"),
                    local: word.into(),
                });
            }
        }
        if out.len() > MOST_MEMBERS {
            return None;
        }
    }
    (out.len() > start).then_some(())
}

/// Expand KiCad bus notation into its nets.
///
/// Supports numeric ranges (`DATA[0..3]` and `DATA[3..0]`, both in rising order as in KiCad)
/// and groups (`{A B}`, `BUS{CLK MOSI}` with the nets `BUS.CLK` and `BUS.MOSI`). Other names
/// return themselves.
#[must_use]
pub fn expand_bus_name(name: &str) -> Vec<String> {
    let name = name.trim();
    match Bus::read(name, &Aliases::new()) {
        Some(bus) => bus.members.into_iter().map(|member| member.name).collect(),
        None => vec![name.to_owned()],
    }
}

/// Bus aliases of a `.kicad_pro` file, which is JSON.
pub(super) fn project_aliases(text: &str) -> Result<Aliases> {
    let bad = || invalid("the project file holds no valid JSON");
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut json = Json { text, at: 0 };
    let mut aliases = Aliases::new();
    // Names of the objects and lists around a value.
    let mut path: Vec<Option<String>> = Vec::new();
    let mut key: Option<String> = None;
    while let Some(token) = json.token().ok_or_else(bad)? {
        match token {
            Token::Open => path.push(key.take()),
            Token::Close => {
                path.pop().ok_or_else(bad)?;
            }
            Token::Key(name) => key = Some(name),
            Token::Text(value) => {
                key = None;
                if let [None, Some(part), Some(aliases_of), Some(name)] = &path[..]
                    && part == "schematic"
                    && aliases_of == "bus_aliases"
                {
                    aliases.entry(name.clone()).or_default().push(value);
                }
            }
            Token::Other => key = None,
        }
    }
    if path.is_empty() {
        Ok(aliases)
    } else {
        Err(bad())
    }
}

enum Token {
    Open,
    Close,
    Key(String),
    Text(String),
    Other,
}

struct Json<'t> {
    text: &'t str,
    at: usize,
}

impl Json<'_> {
    /// Next token. The outer value is `None` for a malformed text, and the inner one at the end.
    fn token(&mut self) -> Option<Option<Token>> {
        let rest = &self.text[self.at..];
        let skipped = rest.trim_start_matches(|c: char| c.is_whitespace() || c == ',');
        self.at += rest.len() - skipped.len();
        let Some(first) = skipped.chars().next() else {
            return Some(None);
        };
        let token = match first {
            '{' | '[' => Token::Open,
            '}' | ']' => Token::Close,
            '"' => {
                let text = self.string()?;
                let after = self.text[self.at..].trim_start();
                if after.starts_with(':') {
                    self.at = self.text.len() - after.len() + 1;
                    return Some(Some(Token::Key(text)));
                }
                return Some(Some(Token::Text(text)));
            }
            c if c.is_ascii_alphanumeric() || c == '-' => {
                let end = skipped.find(|c: char| !(c.is_ascii_alphanumeric() || "+-.".contains(c)));
                self.at += end.unwrap_or(skipped.len());
                return Some(Some(Token::Other));
            }
            _ => return None,
        };
        self.at += 1;
        Some(Some(token))
    }

    /// Read a string that begins at the current position.
    fn string(&mut self) -> Option<String> {
        let mut chars = self.text[self.at + 1..].char_indices();
        let mut out = String::new();
        while let Some((at, c)) = chars.next() {
            match c {
                '"' => {
                    self.at += at + 2;
                    return Some(out);
                }
                '\\' => match chars.next()?.1 {
                    'n' => out.push('\n'),
                    't' => out.push('\t'),
                    'r' => out.push('\r'),
                    'b' | 'f' => {}
                    'u' => {
                        let digits: String = chars.by_ref().take(4).map(|(_, c)| c).collect();
                        let code = u32::from_str_radix(&digits, 16).ok()?;
                        out.push(char::from_u32(code).unwrap_or(char::REPLACEMENT_CHARACTER));
                    }
                    other => out.push(other),
                },
                c => out.push(c),
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_names_as_kicad_does() {
        for (name, members) in [
            ("D[2..0]", vec!["D0", "D1", "D2"]),
            ("A[08..10]", vec!["A08", "A09", "A10"]),
            ("~{CS[0..1]}", vec!["~{CS0}", "~{CS1}"]),
            ("D_{[1..2]}", vec!["D1", "D2"]),
            ("USB[1..2]+", vec!["USB1+", "USB2+"]),
            ("USB{DP DM}", vec!["USB.DP", "USB.DM"]),
            ("{CLK, D[0..1] ~{RST}}", vec!["CLK", "D0", "D1", "~{RST}"]),
            ("~{RESET}", vec!["~{RESET}"]),
            ("V[3]", vec!["V[3]"]),
            ("X[1..1]", vec!["X[1..1]"]),
            ("X[0..99999999999]", vec!["X[0..99999999999]"]),
            ("{", vec!["{"]),
        ] {
            assert_eq!(expand_bus_name(name), members, "{name}");
        }
        let aliases = Aliases::from([
            ("PAIR".into(), vec!["P".into(), "N".into()]),
            ("LOOP".into(), vec!["LOOP".into()]),
        ]);
        let bus = Bus::read("X{PAIR}", &aliases).unwrap();
        assert_eq!(bus.members[1].name, "X.N");
        assert!(Bus::read("{LOOP}", &aliases).is_some());
        let one = Bus::read("{D[0..1] CLK}", &aliases).unwrap();
        let two = Bus::read("Q{CLK D[0..1]}", &aliases).unwrap();
        assert_eq!(one.pairs(&two), [(2, 0), (0, 1), (1, 2)]);
        let vector = Bus::read("A[4..5]", &aliases).unwrap();
        assert_eq!(vector.pairs(&one), [(0, 0), (1, 1)]);
    }

    #[test]
    fn a_project_file_holds_aliases() {
        let text = r#"{"board": {"bus_aliases": {"NO": ["x"]}, "n": [1, -2.5e3, {"a": null}]},
            "schematic": {"bus_aliases": {"PAIR": ["P", "N\u0031"], "E": []}, "z": true}}"#;
        let aliases = project_aliases(text).unwrap();
        assert_eq!(
            aliases,
            Aliases::from([("PAIR".into(), vec!["P".into(), "N1".into()])])
        );
        assert!(project_aliases("{\"a\": [").is_err());
        assert!(project_aliases("{\"a").is_err());
        assert!(project_aliases("").unwrap().is_empty());
    }

    #[test]
    fn nested_groups_preserve_subgroup_prefix_in_local() {
        let aliases = Aliases::new();
        let outer1 = Bus::read("OUTER1{SUB1{A B} SUB2{A} CLK}", &aliases).unwrap();
        let outer2 = Bus::read("OUTER2{SUB2{A} SUB1{A B} CLK}", &aliases).unwrap();
        let locals1: Vec<&str> = outer1.members.iter().map(|m| m.local.as_str()).collect();
        let names1: Vec<&str> = outer1.members.iter().map(|m| m.name.as_str()).collect();
        assert_eq!(locals1, ["SUB1.A", "SUB1.B", "SUB2.A", "CLK"]);
        assert_eq!(
            names1,
            [
                "OUTER1.SUB1.A",
                "OUTER1.SUB1.B",
                "OUTER1.SUB2.A",
                "OUTER1.CLK"
            ]
        );
        // Pairing outer1 with outer2 must match SUB1.A<->SUB1.A and SUB2.A<->SUB2.A without collision.
        assert_eq!(outer1.pairs(&outer2), [(2, 0), (0, 1), (1, 2), (3, 3)]);
        let rev: Vec<(usize, usize)> = outer2
            .pairs(&outer1)
            .into_iter()
            .map(|(a, b)| (b, a))
            .collect();
        assert_eq!(rev, [(0, 1), (1, 2), (2, 0), (3, 3)]);

        // Three-level nesting preserves full sub-group chain in `local`.
        let deep = Bus::read("A{B{C{X}}}", &aliases).unwrap();
        assert_eq!(deep.members[0].name, "A.B.C.X");
        assert_eq!(deep.members[0].local, "B.C.X");
    }

    #[test]
    fn pairs_is_symmetric_and_never_shorts_single_tap_or_group_to_vector() {
        let aliases = Aliases::new();
        let vec_bus = Bus::read("D[0..3]", &aliases).unwrap();
        let single_d2 = Bus::single("D2");
        // Single-net tap D2 on vector D[0..3] pairs ONLY with D2 (index 2), symmetrically.
        assert_eq!(vec_bus.pairs(&single_d2), [(2, 0)]);
        assert_eq!(single_d2.pairs(&vec_bus), [(0, 2)]);

        // R12-11: Single-net non-member tap CLK on vector D[0..3] must NEVER short to D0.
        let single_clk = Bus::single("CLK");
        assert!(vec_bus.pairs(&single_clk).is_empty());
        assert!(single_clk.pairs(&vec_bus).is_empty());

        // Group with partial name overlap pairs ONLY matching names, never positionally shorting CLK to D0/D1.
        let grp_overlap = Bus::read("Q{CLK D2 D0}", &aliases).unwrap();
        assert_eq!(vec_bus.pairs(&grp_overlap), [(2, 1), (0, 2)]);
        assert_eq!(grp_overlap.pairs(&vec_bus), [(2, 0), (1, 2)]);

        // Group with zero name overlap falls back to positional pairing symmetrically.
        let grp_disjoint = Bus::read("Q{A B}", &aliases).unwrap();
        assert_eq!(vec_bus.pairs(&grp_disjoint), [(0, 0), (1, 1)]);
        assert_eq!(grp_disjoint.pairs(&vec_bus), [(0, 0), (1, 1)]);

        // Both vectors pair positionally symmetrically even if names match out of order.
        let vec_other = Bus::read("Q[0..2]", &aliases).unwrap();
        assert_eq!(vec_bus.pairs(&vec_other), [(0, 0), (1, 1), (2, 2)]);
        assert_eq!(vec_other.pairs(&vec_bus), [(0, 0), (1, 1), (2, 2)]);
    }
}
