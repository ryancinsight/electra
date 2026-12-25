//! Compact name storage and lookup without regard to ASCII case.
use std::hash::{Hash, Hasher};

/// Names in one allocation, addressed by position.
#[derive(Clone, Debug, Default)]
pub(crate) struct Names {
    text: String,
    ends: Vec<usize>,
}

impl Names {
    /// Append a name given as a prefix and a label. Returns its position.
    pub fn push(&mut self, prefix: &str, label: &str) -> usize {
        self.text.push_str(prefix);
        self.text.push_str(label);
        self.ends.push(self.text.len());
        self.ends.len() - 1
    }

    pub fn len(&self) -> usize {
        self.ends.len()
    }

    pub fn get(&self, position: usize) -> &str {
        let start = position
            .checked_sub(1)
            .map_or(0, |before| self.ends[before]);
        &self.text[start..self.ends[position]]
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = &str> {
        (0..self.len()).map(|position| self.get(position))
    }

    pub fn try_reserve_exact(
        &mut self,
        names: usize,
    ) -> Result<(), std::collections::TryReserveError> {
        self.ends.try_reserve_exact(names)
    }

    pub fn shrink_to_fit(&mut self) {
        self.text.shrink_to_fit();
        self.ends.shrink_to_fit();
    }
}

/// A borrowed name that equals any spelling of it in other ASCII case.
#[derive(Clone, Copy)]
pub(crate) struct Folded<'a>(pub &'a str);

impl PartialEq for Folded<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.0.eq_ignore_ascii_case(other.0)
    }
}

impl Eq for Folded<'_> {}

impl Hash for Folded<'_> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        for chunk in self.0.as_bytes().chunks(32) {
            let mut lower = [0; 32];
            let lower = &mut lower[..chunk.len()];
            lower.copy_from_slice(chunk);
            lower.make_ascii_lowercase();
            state.write(lower);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    #[test]
    fn names_keep_their_spelling_and_position() {
        let mut names = Names::default();
        assert_eq!(names.push("", "0"), 0);
        assert_eq!(names.push("", ""), 1);
        assert_eq!(names.push("X1/", "Vin"), 2);
        names.shrink_to_fit();
        assert_eq!(names.iter().collect::<Vec<_>>(), ["0", "", "X1/Vin"]);
        assert_eq!((names.len(), names.get(2)), (3, "X1/Vin"));
    }

    #[test]
    fn folded_names_ignore_ascii_case_only() {
        let long = "Channel/Amplifier/Feedback_Network_Node";
        let map = HashMap::from([(Folded("Out\u{c4}"), 1), (Folded(long), 2)]);
        assert_eq!(map.get(&Folded("oUT\u{c4}")), Some(&1));
        assert_eq!(map.get(&Folded("out\u{e4}")), None);
        assert_eq!(map.get(&Folded(&long.to_uppercase())), Some(&2));
        assert_eq!(map.get(&Folded(&long[1..])), None);
    }
}
