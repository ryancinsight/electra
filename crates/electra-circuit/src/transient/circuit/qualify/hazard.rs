//! Paths that the connections alone decide.
use super::super::{GROUND, Inductor, Node, Switch, SwitchedNetlist, netlist::Groups};
use crate::{
    ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{Capacitance, Inductance},
};

/// What counts as a plain connection in the search for paths.
///
/// The inductance of a layout delays a short circuit by nanoseconds and does not
/// prevent it, and neither does a damping resistor beside it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wiring {
    /// Largest inductance that counts as a wire.
    pub inductance: Inductance,
    /// Largest resistor that counts as a wire. A closed switch does so whatever its
    /// resistance is.
    pub resistance: ElectricalImpedance,
}
impl Default for Wiring {
    /// 10 nH and 10 Ω.
    fn default() -> Self {
        Self {
            inductance: Inductance::from_base(10e-9),
            resistance: ElectricalImpedance::from_base(10.),
        }
    }
}

/// Smallest set of switches that joins two supply levels when all of them are closed.
#[derive(Clone, Debug, PartialEq)]
pub struct Short {
    /// The switches, in construction order. Empty if diodes alone join the levels.
    pub closed: Vec<Switch>,
    /// Level that delivers the current.
    pub from: Node,
    /// Level that takes it.
    pub to: Node,
    /// Voltage between the levels less the drops of the diodes on the way.
    pub voltage: ElectricPotential,
}

/// End of a coil that has no path for the current of the coil.
#[derive(Clone, Debug, PartialEq)]
pub struct Stranded {
    /// The coil.
    pub coil: Inductor,
    /// The end without a path.
    pub node: Node,
    /// The current flows from the coil into this node, and not out of it.
    pub into: bool,
    /// Inductance of the coil.
    pub inductance: Inductance,
    /// Nodes that the current still reaches, the end itself included. A device between one of
    /// them and any other node takes the voltage.
    pub reached: Vec<Node>,
    /// Capacitance that the current charges instead. Curved capacitors count with
    /// their smallest value.
    pub capacitance: Capacitance,
}
impl Stranded {
    /// Change of the node voltage when the coil empties a current into the capacitance,
    /// `I sqrt(L / C)`. Infinite without a capacitance.
    ///
    /// The other end counts as held. It is an estimate for the choice of the cases to
    /// simulate, and a lower bound as long as no diode catches the node on the way.
    #[must_use]
    pub fn rise(&self, current: ElectricCurrent) -> ElectricPotential {
        let i = current.into_base().abs();
        let l = self.inductance.into_base();
        if i == 0.0 || l == 0.0 {
            return ElectricPotential::from_base(0.0);
        }
        let ratio = l / self.capacitance.into_base();
        ElectricPotential::from_base(i * ratio.sqrt())
    }
}

/// One way for a current from the first to the second node.
#[derive(Clone, Copy)]
struct Way {
    from: usize,
    to: usize,
    /// Switch that has to be closed.
    switch: Option<usize>,
    drop: f64,
}

/// A path found so far: the switches it needs and the supplies that it passed, both sorted,
/// and the voltage lost on it.
#[derive(Clone, PartialEq)]
struct Label {
    needs: Vec<usize>,
    passed: Vec<usize>,
    drop: f64,
}
impl Label {
    fn along(&self, way: &Way) -> Self {
        let mut next = self.clone();
        if let Some(switch) = way.switch {
            insert(&mut next.needs, switch);
        }
        next.drop += way.drop;
        next
    }
    /// Can go wherever the other can, needs nothing beyond it and loses no more.
    fn covers(&self, other: &Self) -> bool {
        self.drop <= other.drop
            && within(&self.needs, &other.needs)
            && within(&self.passed, &other.passed)
    }
}

/// Keep a sorted list of different members.
fn insert(list: &mut Vec<usize>, member: usize) {
    if let Err(at) = list.binary_search(&member) {
        list.insert(at, member);
    }
}
/// Whether every member of a sorted list is in another.
fn within(few: &[usize], many: &[usize]) -> bool {
    few.iter().all(|x| many.binary_search(x).is_ok())
}

/// Block of every way: the largest parts of the network that no single node or supply separates.
/// A loop without a repeated node lies within one of them.
fn blocks(ways: &[Way], place: &[usize]) -> Vec<usize> {
    let mut beside: Vec<Vec<(usize, usize)>> = vec![Vec::new(); place.len()];
    for (k, way) in ways.iter().enumerate() {
        let [a, b] = [place[way.from], place[way.to]];
        beside[a].push((k, b));
        beside[b].push((k, a));
    }
    let mut block: Vec<usize> = (0..ways.len()).collect();
    let mut order = vec![0; place.len()];
    let mut low = vec![0; place.len()];
    let mut count = 0;
    let mut stack = Vec::new();
    for root in 0..place.len() {
        if order[root] != 0 {
            continue;
        }
        count += 1;
        (order[root], low[root]) = (count, count);
        // Node, way that led to it, next neighbor to look at.
        let mut open = vec![(root, usize::MAX, 0)];
        while let Some((node, came, next)) = open.last_mut() {
            let (at, came) = (*node, *came);
            if let Some(&(way, to)) = beside[at].get(*next) {
                *next += 1;
                if way == came || to == at {
                    continue;
                }
                if order[to] == 0 {
                    count += 1;
                    (order[to], low[to]) = (count, count);
                    stack.push(way);
                    open.push((to, way, 0));
                } else if order[to] < order[at] {
                    stack.push(way);
                    low[at] = low[at].min(order[to]);
                }
            } else {
                open.pop();
                let Some(&(before, ..)) = open.last() else {
                    break;
                };
                low[before] = low[before].min(low[at]);
                if low[at] >= order[before] {
                    while let Some(way) = stack.pop() {
                        block[way] = came;
                        if way == came {
                            break;
                        }
                    }
                }
            }
        }
    }
    block
}

/// Part of the largest voltage that counts as rounding.
const ROUNDING: f64 = 1e-9;

impl SwitchedNetlist {
    /// Every way that a current can take without an inductor above the limit.
    fn ways(&self, wiring: &Wiring) -> Vec<Way> {
        let mut ways = Vec::new();
        let mut both = |ends: [usize; 2], switch| {
            for [from, to] in [ends, [ends[1], ends[0]]] {
                ways.push(Way {
                    from,
                    to,
                    switch,
                    drop: 0.,
                });
            }
        };
        let least = wiring.resistance.into_base().recip();
        for part in self
            .resistors
            .iter()
            .filter(|r| r.value.into_base() >= least)
        {
            both(part.ends, None);
        }
        for part in self
            .inductors
            .iter()
            .filter(|l| l.value.into_base() <= wiring.inductance.into_base())
        {
            both(part.ends, None);
        }
        for (k, part) in self.switches.iter().enumerate() {
            both(part.ends, Some(k));
        }
        ways.extend(self.diodes.iter().map(|part| Way {
            from: part.ends[0],
            to: part.ends[1],
            switch: None,
            drop: part.value.drop.into_base(),
        }));
        ways
    }

    /// Supply of every node that voltage sources tie to others, as the smallest node of the
    /// supply and the voltage above it. The reference is a supply of its own.
    fn supplies(&self) -> Vec<Option<(usize, f64)>> {
        let mut joined = Groups::new(self.nodes + 1);
        for source in &self.voltages {
            joined.join(source.ends);
        }
        let mut level = vec![None; self.nodes + 1];
        for node in self.voltages.iter().flat_map(|v| v.ends).chain([GROUND.0]) {
            let first = joined.of(node);
            level[first] = Some((first, 0.));
        }
        // Each round reaches at least one more node of a chain of sources.
        for _ in 0..self.voltages.len() {
            for part in &self.voltages {
                let ([a, b], v) = (part.ends, part.value.into_base());
                match (level[a], level[b]) {
                    (Some((supply, x)), None) => level[b] = Some((supply, x - v)),
                    (None, Some((supply, x))) => level[a] = Some((supply, x + v)),
                    _ => {}
                }
            }
        }
        level
    }

    /// Smallest sets of switches that join two levels held by voltage sources without
    /// a coil between them. A diode counts in its own direction only, so the two
    /// transistors of a pair that blocks both ways are told apart. A supply that nothing ties to
    /// the reference has levels of its own, and a path can lead through another supply.
    ///
    /// These are the sets that an interlock must keep from closing together. Any other
    /// overlap is harmless in this respect. A level that a large capacitor holds has to
    /// be given as a source. The sets are sorted by their switches.
    #[must_use]
    pub fn shorts(&self, wiring: &Wiring) -> Vec<Short> {
        let (ways, supplies) = (self.ways(wiring), self.supplies());
        let place: Vec<usize> = supplies
            .iter()
            .enumerate()
            .map(|(n, s)| s.map_or(n, |s| s.0))
            .collect();
        let block = blocks(&ways, &place);
        let volts = self.voltages.iter().map(|v| v.value.into_base().abs());
        let least = ROUNDING * volts.sum::<f64>();
        let mut found: Vec<(Label, Short)> = Vec::new();
        for (from, start) in supplies.iter().enumerate() {
            let Some((own, start)) = *start else { continue };
            let mut labels: Vec<Vec<Label>> = vec![Vec::new(); supplies.len()];
            let mut open = vec![(
                from,
                None,
                Label {
                    needs: Vec::new(),
                    passed: vec![own],
                    drop: 0.,
                },
            )];
            while let Some((node, within, label)) = open.pop() {
                let ways = ways.iter().zip(&block);
                for (way, &part) in ways.filter(|(w, _)| w.from == node) {
                    if within.is_some_and(|w| w != part) {
                        continue;
                    }
                    let next = label.along(way);
                    let mut add = |node: usize, next: Label| {
                        let known = &mut labels[node];
                        if !known.iter().any(|l| l.covers(&next)) {
                            known.retain(|l| !next.covers(l));
                            known.push(next.clone());
                            open.push((node, Some(part), next));
                        }
                    };
                    match supplies[way.to] {
                        None => add(way.to, next),
                        Some((supply, level)) if supply == own => {
                            let voltage = start - level - next.drop;
                            if voltage > least {
                                let short = Short {
                                    closed: next.needs.iter().map(|&k| Switch(k)).collect(),
                                    from: Node(from),
                                    to: Node(way.to),
                                    voltage: ElectricPotential::from_base(voltage),
                                };
                                found.push((next, short));
                            }
                        }
                        // Through another supply, once, and on from any of its nodes.
                        Some((supply, level)) if !next.passed.contains(&supply) => {
                            let nodes = supplies.iter().enumerate();
                            for (out, to) in nodes.filter_map(|(n, s)| Some((n, (*s)?))) {
                                if to.0 == supply {
                                    let mut next = next.clone();
                                    insert(&mut next.passed, supply);
                                    next.drop += level - to.1;
                                    add(out, next);
                                }
                            }
                        }
                        Some(_) => {}
                    }
                }
            }
        }
        // The highest voltage first, so that it stays for a set that joins several levels.
        found.sort_by(|(a, x), (b, y)| {
            let voltage = y.voltage.into_base().total_cmp(&x.voltage.into_base());
            a.needs.cmp(&b.needs).then(voltage)
        });
        found.dedup_by(|(a, _), (b, _)| a.needs == b.needs);
        let least = |needs: &[usize]| {
            let smaller = |l: &Label| l.needs.len() < needs.len() && within(&l.needs, needs);
            !found.iter().any(|(l, _)| smaller(l))
        };
        found
            .iter()
            .filter(|(label, _)| least(&label.needs))
            .map(|(_, short)| short.clone())
            .collect()
    }

    /// Ends of a coil whose current has no path while only `closed` are closed, for a current
    /// into the end and for one out of it. A path leads to a supply that is tied to the reference
    /// or back to the other end. An end that a diode or the reverse conduction of a transistor
    /// catches is not in the list.
    ///
    /// Call it for every gate state of a pattern, for the state in which all switches
    /// are open, and for the states of a stop.
    #[must_use]
    pub fn stranded(&self, coil: Inductor, closed: &[Switch], wiring: &Wiring) -> Vec<Stranded> {
        let Some(part) = self.inductors.get(coil.0) else {
            return Vec::new();
        };
        let usable = |w: &Way| w.switch.is_none_or(|k| closed.contains(&Switch(k)));
        let mut ways: Vec<Way> = self.ways(wiring).into_iter().filter(usable).collect();
        // A source carries current both ways.
        for [from, to] in self
            .voltages
            .iter()
            .flat_map(|v| [v.ends, [v.ends[1], v.ends[0]]])
        {
            let (switch, drop) = (None, 0.);
            ways.push(Way {
                from,
                to,
                switch,
                drop,
            });
        }
        let mut list = Vec::new();
        let [first, second] = part.ends;
        let cases = [(first, second), (second, first)];
        for ((node, other), into) in cases.into_iter().flat_map(|n| [(n, true), (n, false)]) {
            let mut reached = vec![false; self.nodes + 1];
            reached[node] = true;
            let mut open = vec![node];
            while let Some(at) = open.pop() {
                for way in &ways {
                    let [near, far] = if into {
                        [way.from, way.to]
                    } else {
                        [way.to, way.from]
                    };
                    if near == at && !reached[far] {
                        reached[far] = true;
                        open.push(far);
                    }
                }
            }
            if reached[GROUND.0] || reached[other] {
                continue;
            }
            let crossing = |ends: [usize; 2]| reached[ends[0]] != reached[ends[1]];
            let capacitance: Capacitance = self
                .capacitors
                .iter()
                .filter(|c| crossing(c.ends))
                .fold(Capacitance::default(), |sum, c| sum + c.value);
            list.push(Stranded {
                coil,
                node: Node(node),
                into,
                inductance: part.value,
                capacitance,
                reached: (0..reached.len())
                    .filter(|&n| reached[n])
                    .map(Node)
                    .collect(),
            });
        }
        list
    }
}
