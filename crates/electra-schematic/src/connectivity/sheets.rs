//! Components of each sheet, and the sheet of each component.
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

/// Both directions share one copy of each sheet name. A component has one sheet at most.
#[derive(Default)]
pub(super) struct Sheets {
    parts: BTreeMap<Arc<str>, BTreeSet<u64>>,
    sheet: BTreeMap<u64, Arc<str>>,
}

impl Sheets {
    pub(super) fn len(&self) -> usize {
        self.parts.len()
    }

    /// Sheets in name order.
    pub(super) fn iter(&self) -> impl Iterator<Item = (&str, &BTreeSet<u64>)> {
        self.parts.iter().map(|(name, parts)| (&**name, parts))
    }

    pub(super) fn parts(&self, name: &str) -> Option<&BTreeSet<u64>> {
        self.parts.get(name)
    }

    pub(super) fn of(&self, component: u64) -> Option<&str> {
        self.sheet.get(&component).map(|name| &**name)
    }

    /// Add components that no sheet has yet. Returns whether the sheet is new.
    pub(super) fn add(&mut self, name: String, mut parts: BTreeSet<u64>) -> bool {
        let known = self.parts.get_key_value(name.as_str());
        let shared = known.map_or_else(|| Arc::from(name), |(name, _)| name.clone());
        for &component in &parts {
            self.sheet.insert(component, shared.clone());
        }
        let count = self.parts.len();
        self.parts.entry(shared).or_default().append(&mut parts);
        self.parts.len() > count
    }

    /// Take a component off its sheet. A sheet without components goes too.
    pub(super) fn remove(&mut self, component: u64) {
        let Some(name) = self.sheet.remove(&component) else {
            return;
        };
        if let Some(parts) = self.parts.get_mut(&name) {
            parts.remove(&component);
            if parts.is_empty() {
                self.parts.remove(&name);
            }
        }
    }
}
