//! The fast causal inference algorithm with the complete orientation rules of Zhang (2008).
use crate::{Mark, MixedGraph};
use Mark::{Arrow, Circle, Tail};
use std::collections::HashMap;

/// Source of answers to which variables are independent of each other.
pub trait Independence {
    /// Whether `a` and `b` are independent once the variables in `given` are known.
    fn independent(&self, a: usize, b: usize, given: &[usize]) -> bool;
}

/// What independences tell about causes: a partial ancestral graph.
#[derive(Clone, Debug)]
pub struct Pag {
    /// Tails and arrows hold for every graph of causes that has the same independences. A circle
    /// stands where such graphs differ.
    pub graph: MixedGraph,
    /// For two variables without an edge, the variables that made them independent.
    separators: HashMap<[usize; 2], Vec<usize>>,
}

impl Pag {
    /// The variables that made `a` and `b` independent, if they have no edge.
    #[must_use]
    pub fn separator(&self, a: usize, b: usize) -> Option<&[usize]> {
        self.separators
            .get(&[a.min(b), a.max(b)])
            .map(Vec::as_slice)
    }
}

/// Find what the independences of variables `0..len` tell about their causes.
///
/// Hidden variables and selection are allowed for. Independences must come from the causes alone:
/// quantities that fix each other exactly, such as a voltage and the same voltage divided by two,
/// break this, and one of them has to be left out. `most` limits the number of variables in a
/// condition. Fewer conditions need less data and time, and can leave edges that do not belong.
#[must_use]
pub fn discover(len: usize, source: &impl Independence, most: Option<usize>) -> Pag {
    let mut search = Pag {
        graph: MixedGraph::new(len),
        separators: HashMap::new(),
    };
    for a in 0..len {
        (a + 1..len).for_each(|b| search.graph.join(a, b, [Circle; 2]));
    }
    let most = most.unwrap_or(len);
    // Conditions among the neighbors, by size. Neighbors are fixed for each size, so that the
    // result does not depend on the order of the variables.
    for size in 0..=most.min(len.saturating_sub(2)) {
        let near: Vec<Vec<usize>> = (0..len)
            .map(|a| search.graph.neighbors(a).collect())
            .collect();
        search.thin(source, size, |_, a| near[a].clone());
    }
    search.colliders();
    // With hidden variables the condition can lie further away.
    let far: Vec<Vec<usize>> = (0..len).map(|a| search.reach(a)).collect();
    for size in 0..=most.min(len.saturating_sub(2)) {
        search.thin(source, size, |_, a| far[a].clone());
    }
    for a in 0..len {
        for b in 0..len {
            search.graph.set(a, b, Circle);
        }
    }
    search.colliders();
    search.orient();
    search
}

/// Call `check` with all subsets of `size` of `items` until it returns true.
fn subsets(items: &[usize], size: usize, check: &mut impl FnMut(&[usize]) -> bool) -> bool {
    fn go(
        items: &[usize],
        size: usize,
        chosen: &mut Vec<usize>,
        check: &mut impl FnMut(&[usize]) -> bool,
    ) -> bool {
        if size == 0 {
            return check(chosen);
        }
        for at in 0..(items.len() + 1).saturating_sub(size) {
            chosen.push(items[at]);
            if go(&items[at + 1..], size - 1, chosen, check) {
                return true;
            }
            chosen.pop();
        }
        false
    }
    go(items, size, &mut Vec::new(), check)
}

impl Pag {
    /// Remove edges whose ends are independent given `size` of the candidates of one of them.
    fn thin(
        &mut self,
        source: &impl Independence,
        size: usize,
        candidates: impl Fn(&Self, usize) -> Vec<usize>,
    ) {
        for a in 0..self.graph.len() {
            for b in 0..self.graph.len() {
                if a == b || !self.graph.adjacent(a, b) {
                    continue;
                }
                let mut others = candidates(self, a);
                others.retain(|c| *c != a && *c != b);
                let mut found = None;
                subsets(&others, size, &mut |given| {
                    let separates = source.independent(a, b, given);
                    if separates {
                        found = Some(given.to_vec());
                    }
                    separates
                });
                if let Some(given) = found {
                    self.graph.part(a, b);
                    self.separators.insert([a.min(b), a.max(b)], given);
                }
            }
        }
    }

    fn separates(&self, a: usize, b: usize, middle: usize) -> bool {
        self.separator(a, b)
            .is_some_and(|given| given.contains(&middle))
    }

    /// Put arrows at variables that did not help to make two of their neighbors independent.
    fn colliders(&mut self) {
        let found: Vec<[usize; 3]> = self
            .triples()
            .filter(|[a, b, c]| !self.separates(*a, *c, *b))
            .collect();
        for [a, b, c] in found {
            self.graph.set(a, b, Arrow);
            self.graph.set(c, b, Arrow);
        }
    }

    /// Variables `a`, `b`, `c` with edges from `b` to the others and none between these.
    fn triples(&self) -> impl Iterator<Item = [usize; 3]> + '_ {
        let graph = &self.graph;
        (0..graph.len()).flat_map(move |b| {
            graph.neighbors(b).flat_map(move |a| {
                let apart = move |c: &usize| *c != a && !graph.adjacent(a, *c);
                graph.neighbors(b).filter(apart).map(move |c| [a, b, c])
            })
        })
    }

    /// Variables that can be in a condition for `a`: those on paths on which each inner variable
    /// has two arrows at it or lies in a triangle.
    fn reach(&self, a: usize) -> Vec<usize> {
        let (graph, len) = (&self.graph, self.graph.len());
        let mut seen = vec![false; len * len];
        let mut waiting: Vec<[usize; 2]> = graph.neighbors(a).map(|b| [a, b]).collect();
        let mut found = vec![false; len];
        while let Some([from, at]) = waiting.pop() {
            if std::mem::replace(&mut seen[from * len + at], true) {
                continue;
            }
            found[at] = true;
            for next in graph
                .neighbors(at)
                .filter(|next| *next != from && *next != a)
            {
                let both = [from, next].map(|end| graph.mark(end, at)) == [Some(Arrow); 2];
                if both || graph.adjacent(from, next) {
                    waiting.push([at, next]);
                }
            }
        }
        (0..len).filter(|node| found[*node]).collect()
    }

    /// Apply the rules until none changes a mark.
    fn orient(&mut self) {
        while self.arrows() | self.discriminate() | self.selection() | self.tails() {}
    }

    /// Pairs `a`, `b` with a circle at `b`.
    fn circles(&self) -> Vec<[usize; 2]> {
        let len = self.graph.len();
        let pairs = (0..len).flat_map(|a| (0..len).map(move |b| [a, b]));
        pairs
            .filter(|[a, b]| self.graph.mark(*a, *b) == Some(Circle))
            .collect()
    }

    /// Rules 1 to 3.
    fn arrows(&mut self) -> bool {
        let mut changed = false;
        // 1: another arrow at b would have shown in the independences of a and c.
        let first: Vec<_> = self.triples().collect();
        for [a, b, c] in first {
            if self.graph.mark(a, b) == Some(Arrow) && self.graph.mark(c, b) == Some(Circle) {
                changed |= self.graph.set(c, b, Tail) | self.graph.set(b, c, Arrow);
            }
        }
        for [a, c] in self.circles() {
            let graph = &self.graph;
            // 2: a tail at c would make a loop.
            let second = graph.neighbors(a).any(|b| {
                graph.mark(a, b) == Some(Arrow)
                    && graph.mark(b, c) == Some(Arrow)
                    && (graph.directed(a, b) || graph.directed(b, c))
            });
            // 3, with d = a and b = c of the paper.
            let (d, b) = (a, c);
            let near: Vec<usize> = graph
                .neighbors(d)
                .filter(|x| graph.mark(*x, d) == Some(Circle) && graph.mark(*x, b) == Some(Arrow))
                .collect();
            let third = near
                .iter()
                .any(|x| near.iter().any(|y| x != y && !graph.adjacent(*x, *y)));
            if second || third {
                changed |= self.graph.set(a, c, Arrow);
            }
        }
        changed
    }

    /// Rule 4: paths that tell of their last inner variable whether it is a collider.
    fn discriminate(&mut self) -> bool {
        let mut changed = false;
        for [c, b] in self.circles() {
            let near: Vec<usize> = self.graph.neighbors(b).collect();
            for a in near {
                if self.graph.mark(c, b) != Some(Circle) {
                    break;
                }
                let inner =
                    a != c && self.graph.mark(b, a) == Some(Arrow) && self.graph.directed(a, c);
                let Some(start) = inner.then(|| self.path_start(a, b, c)).flatten() else {
                    continue;
                };
                if self.separates(start, c, b) {
                    changed |= self.graph.set(c, b, Tail) | self.graph.set(b, c, Arrow);
                } else {
                    changed |= self.graph.set(a, b, Arrow)
                        | self.graph.set(b, a, Arrow)
                        | self.graph.set(c, b, Arrow)
                        | self.graph.set(b, c, Arrow);
                }
            }
        }
        changed
    }

    /// First variable of a path to `a`, `b`, `c` whose inner variables all cause `c` and have
    /// arrows from both sides, and which itself has no edge to `c`.
    fn path_start(&self, a: usize, b: usize, c: usize) -> Option<usize> {
        let graph = &self.graph;
        let mut seen = vec![false; graph.len()];
        [a, b, c].iter().for_each(|node| seen[*node] = true);
        let mut waiting = std::collections::VecDeque::from([a]);
        while let Some(node) = waiting.pop_front() {
            for before in graph.neighbors(node) {
                if seen[before] || graph.mark(before, node) != Some(Arrow) {
                    continue;
                }
                if !graph.adjacent(before, c) {
                    return Some(before);
                }
                if graph.directed(before, c) && graph.mark(node, before) == Some(Arrow) {
                    seen[before] = true;
                    waiting.push_back(before);
                }
            }
        }
        None
    }

    /// Rules 5 to 7, which find edges that come from a selection.
    fn selection(&mut self) -> bool {
        let mut changed = false;
        // 5: a cycle of circles without chords can only be undirected.
        for [a, b] in self.circles() {
            if self.graph.mark(b, a) != Some(Circle) {
                continue;
            }
            let plain = |g: &MixedGraph, x, y| [g.mark(x, y), g.mark(y, x)] == [Some(Circle); 2];
            let path = self.uncovered(a, None, &plain, &|graph, path| {
                let [.., d, last] = *path else { return false };
                last == b && path.len() > 3 && !graph.adjacent(a, d) && !graph.adjacent(b, path[1])
            });
            if let Some(mut path) = path {
                path.push(a);
                for edge in path.windows(2) {
                    changed |= self.graph.set(edge[0], edge[1], Tail);
                    changed |= self.graph.set(edge[1], edge[0], Tail);
                }
            }
        }
        for [c, b] in self.circles() {
            let graph = &self.graph;
            let from = graph.neighbors(b).filter(|a| *a != c).any(|a| {
                graph.mark(b, a) == Some(Tail)
                    && match graph.mark(a, b) {
                        // 6
                        Some(Tail) => true,
                        // 7
                        Some(Circle) => !graph.adjacent(a, c),
                        _ => false,
                    }
            });
            if from {
                changed |= self.graph.set(c, b, Tail);
            }
        }
        changed
    }

    /// Rules 8 to 10, which find the remaining tails.
    fn tails(&mut self) -> bool {
        let mut changed = false;
        for [c, a] in self.circles() {
            let graph = &self.graph;
            if graph.mark(a, c) != Some(Arrow) {
                continue;
            }
            let forward =
                |g: &MixedGraph, x, y| g.mark(y, x) != Some(Arrow) && g.mark(x, y) != Some(Tail);
            // 8: a path of tails leads from a to c.
            let eighth = graph.neighbors(a).any(|b| {
                graph.directed(b, c)
                    && graph.mark(b, a) == Some(Tail)
                    && matches!(graph.mark(a, b), Some(Arrow | Circle))
            });
            // 9: a path that can only lead from a to c starts beside the edge.
            let ninth = || {
                let ends = |graph: &MixedGraph, path: &[usize]| {
                    path.len() > 3 && path.last() == Some(&c) && !graph.adjacent(path[1], c)
                };
                self.uncovered(a, None, &forward, &ends).is_some()
            };
            // 10: one of two ways out of a must be a way to a parent of c.
            let tenth = || {
                let parents: Vec<usize> =
                    (0..graph.len()).filter(|b| graph.directed(*b, c)).collect();
                // For each first step the parents that it can lead to.
                let ways: Vec<(usize, Vec<usize>)> = graph
                    .neighbors(a)
                    .filter(|first| *first != c && forward(graph, a, *first))
                    .map(|first| {
                        let to = parents.iter().copied().filter(|parent| {
                            let ends = |_: &MixedGraph, path: &[usize]| path.last() == Some(parent);
                            self.uncovered(a, Some(first), &forward, &ends).is_some()
                        });
                        (first, to.collect())
                    })
                    .collect();
                ways.iter().enumerate().any(|(at, (m, to))| {
                    ways[at + 1..].iter().any(|(w, other)| {
                        let two = to.iter().any(|b| other.iter().any(|d| b != d));
                        two && !graph.adjacent(*m, *w)
                    })
                })
            };
            if eighth || ninth() || tenth() {
                changed |= self.graph.set(c, a, Tail);
            }
        }
        changed
    }

    /// A path from `start` on edges that `passes` allows and that `ends` accepts. No variable of
    /// it has an edge between the two beside it.
    fn uncovered(
        &self,
        start: usize,
        first: Option<usize>,
        passes: &impl Fn(&MixedGraph, usize, usize) -> bool,
        ends: &impl Fn(&MixedGraph, &[usize]) -> bool,
    ) -> Option<Vec<usize>> {
        let graph = &self.graph;
        let mut waiting: Vec<Vec<usize>> = vec![vec![start]];
        while let Some(path) = waiting.pop() {
            if path.len() > 1 && ends(graph, &path) {
                return Some(path);
            }
            let last = path[path.len() - 1];
            for next in graph.neighbors(last) {
                let fits = match path.len() {
                    1 => first.is_none_or(|first| first == next),
                    n => !graph.adjacent(path[n - 2], next),
                };
                if fits && !path.contains(&next) && passes(graph, last, next) {
                    let mut longer = path.clone();
                    longer.push(next);
                    waiting.push(longer);
                }
            }
        }
        None
    }
}
