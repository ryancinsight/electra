//! Graphs whose edges have a mark at each end.
use crate::Digraph;

/// End of an edge of a [`MixedGraph`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Mark {
    /// This variable is a cause of the other one or of the selection.
    Tail,
    /// This variable is no cause of the other one.
    Arrow,
    /// Either is possible.
    Circle,
}

/// Graph of variables with at most one edge between two of them and a [`Mark`] at each end.
///
/// `a -> b` (tail at `a`, arrow at `b`) says that `a` causes `b`, and `a <-> b` that neither
/// causes the other, so that a hidden variable acts on both. For graphs of causes with loops see
/// [`CausalGraph::project`](crate::CausalGraph::project).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MixedGraph {
    len: usize,
    /// At `a * len + b` the mark at `b` of the edge between `a` and `b`.
    marks: Vec<Option<Mark>>,
}

impl MixedGraph {
    /// Graph without edges.
    #[must_use]
    pub fn new(len: usize) -> Self {
        Self {
            len,
            marks: vec![None; len * len],
        }
    }

    /// Number of variables.
    #[must_use]
    pub fn len(&self) -> usize {
        self.len
    }

    /// Whether there are no variables.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Put an edge between `a` and `b` with these marks at them, in place of the one there.
    ///
    /// # Panics
    ///
    /// If `a` and `b` are the same or not in the graph.
    pub fn join(&mut self, a: usize, b: usize, [at_a, at_b]: [Mark; 2]) {
        assert!(
            a != b && a < self.len && b < self.len,
            "two variables of the graph"
        );
        self.marks[a * self.len + b] = Some(at_b);
        self.marks[b * self.len + a] = Some(at_a);
    }

    /// Remove the edge between two variables.
    pub(crate) fn part(&mut self, a: usize, b: usize) {
        self.marks[a * self.len + b] = None;
        self.marks[b * self.len + a] = None;
    }

    /// Mark at `at` of the edge between `from` and `at`, if there is one.
    #[must_use]
    pub fn mark(&self, from: usize, at: usize) -> Option<Mark> {
        self.marks[from * self.len + at]
    }

    /// Change the mark at `at` of the edge from `from`, if there is one. Returns whether the mark
    /// was another one.
    pub(crate) fn set(&mut self, from: usize, at: usize, mark: Mark) -> bool {
        match &mut self.marks[from * self.len + at] {
            Some(known) => std::mem::replace(known, mark) != mark,
            None => false,
        }
    }

    /// Whether there is an edge.
    #[must_use]
    pub fn adjacent(&self, a: usize, b: usize) -> bool {
        self.mark(a, b).is_some()
    }

    /// Variables with an edge to this one.
    pub fn neighbors(&self, node: usize) -> impl Iterator<Item = usize> + '_ {
        (0..self.len).filter(move |other| self.adjacent(node, *other))
    }

    /// Whether `from -> to`.
    #[must_use]
    pub fn directed(&self, from: usize, to: usize) -> bool {
        self.mark(to, from) == Some(Mark::Tail) && self.mark(from, to) == Some(Mark::Arrow)
    }

    /// The edges `a -> b` alone.
    #[must_use]
    pub fn directions(&self) -> Digraph {
        let mut graph = Digraph::new(self.len);
        for a in 0..self.len {
            (0..self.len)
                .filter(|b| self.directed(a, *b))
                .for_each(|b| graph.link(a, b));
        }
        graph
    }

    /// Whether the variables in `given` make `a` and `b` independent in all systems with this
    /// graph (m-separation). The graph must not have circles.
    #[must_use]
    pub fn separated(&self, a: usize, b: usize, given: &[usize]) -> bool {
        let mut known = vec![false; self.len];
        given.iter().for_each(|node| known[*node] = true);
        let opened = self.directions().ancestors(given.iter().copied());
        // Whether a node was reached with an arrow at it (1) or without (0).
        let mut seen = vec![[false; 2]; self.len];
        let mut waiting: Vec<(usize, bool)> = Vec::new();
        let arrow = |from, at| self.mark(from, at) == Some(Mark::Arrow);
        waiting.extend(self.neighbors(a).map(|next| (next, arrow(a, next))));
        while let Some((node, entered)) = waiting.pop() {
            if node == b {
                return false;
            }
            if std::mem::replace(&mut seen[node][usize::from(entered)], true) {
                continue;
            }
            for next in self.neighbors(node) {
                let collider = entered && arrow(next, node);
                if if collider { opened[node] } else { !known[node] } {
                    waiting.push((next, arrow(node, next)));
                }
            }
        }
        true
    }
}
