//! Which nets a project already uses, so that a block placement need not visit every pin.
use super::{NetId, Pin, PinId, Schematic};
use std::collections::{BTreeMap, BTreeSet};

/// Nets that a pin or bus has used since the first block with private nets was placed.
///
/// A net stays listed after its last connection goes, so a listed net needs a check of
/// the pins. A net that is not listed is free.
pub(super) struct UsedNets {
    nets: BTreeSet<NetId>,
    /// Pins lent for editing. Their nets are read at the next check.
    lent: BTreeSet<PinId>,
}

impl UsedNets {
    fn new(pins: &BTreeMap<PinId, Pin>, buses: &BTreeMap<String, Vec<NetId>>) -> Self {
        let pins = pins.values().filter_map(|pin| pin.net);
        Self {
            nets: pins.chain(buses.values().flatten().copied()).collect(),
            lent: BTreeSet::new(),
        }
    }

    pub(super) fn add(&mut self, nets: impl IntoIterator<Item = NetId>) {
        self.nets.extend(nets);
    }

    pub(super) fn lend(&mut self, id: PinId) {
        self.lent.insert(id);
    }
}

impl Schematic {
    /// Whether a pin or a bus may use one of `nets`. False is certain.
    pub(super) fn may_use(&mut self, nets: &BTreeSet<NetId>) -> bool {
        let used = self
            .used
            .get_or_insert_with(|| UsedNets::new(&self.pins, &self.buses));
        for id in std::mem::take(&mut used.lent) {
            used.nets.extend(self.pins.get(&id).and_then(|pin| pin.net));
        }
        nets.iter().any(|net| used.nets.contains(net))
    }
}
