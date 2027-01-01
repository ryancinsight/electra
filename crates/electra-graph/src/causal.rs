//! Causes among variables, some of which are not seen.
use crate::{Digraph, Independence, Mark, MixedGraph};
use std::fmt;

/// Variable of a [`CausalGraph`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Variable(usize);

/// What is known of a variable.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Role {
    /// It is measured.
    #[default]
    Seen,
    /// It acts but is not measured, as a temperature that nobody recorded.
    Hidden,
    /// Data were kept in accordance with it, as boards that passed a test.
    Selected,
}

/// Why a causal graph is refused.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum CausalError {
    /// A variable cannot be its own cause.
    Itself(Variable),
}

impl fmt::Display for CausalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self::Itself(variable) = self;
        write!(f, "variable {} cannot be its own cause", variable.0)
    }
}

impl std::error::Error for CausalError {}

/// Graph of causes. It may have feedback.
///
/// The variables of a loop act on each other, and everything that acts on one of them acts on all
/// of them. For independences the loop is therefore replaced: each of its variables gets the
/// causes of the whole loop, and one more hidden variable acts on all of them (σ-separation of
/// Forré and Mooij). Without loops this is the usual d-separation.
///
/// ```
/// use electra_graph::{CausalGraph, Mark, Role, discover};
/// let mut graph = CausalGraph::new();
/// let heat = graph.variable("temperature", Role::Hidden);
/// let [load, droop] = ["load", "supply droop"].map(|name| graph.variable(name, Role::Seen));
/// let [first, second] = ["delay 1", "delay 2"].map(|name| graph.variable(name, Role::Seen));
/// graph.cause(load, droop)?;
/// graph.cause(droop, first)?;
/// graph.cause(heat, first)?;
/// graph.cause(heat, second)?;
/// // The order of the seen variables: load, droop, delay 1, delay 2.
/// let seen = graph.project();
/// assert_eq!([seen.mark(3, 2), seen.mark(2, 3)], [Some(Mark::Arrow); 2]);
/// // Independences alone show that neither delay causes the other.
/// let found = discover(4, &graph, None).graph;
/// assert_eq!([found.mark(3, 2), found.mark(1, 2)], [Some(Mark::Arrow); 2]);
/// # Ok::<(), electra_graph::CausalError>(())
/// ```
#[derive(Clone, Debug, Default)]
pub struct CausalGraph {
    names: Vec<String>,
    roles: Vec<Role>,
    causes: Digraph,
}

impl CausalGraph {
    /// Graph without variables.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Add a variable.
    pub fn variable(&mut self, name: &str, role: Role) -> Variable {
        self.names.push(name.into());
        self.roles.push(role);
        Variable(self.causes.push())
    }

    /// State that a variable acts directly on another one.
    ///
    /// # Errors
    ///
    /// [`CausalError::Itself`] if both are the same.
    pub fn cause(&mut self, from: Variable, to: Variable) -> Result<(), CausalError> {
        if from == to {
            return Err(CausalError::Itself(from));
        }
        self.causes.link(from.0, to.0);
        Ok(())
    }

    /// Whether a variable is a cause of another one, directly or through others.
    #[must_use]
    pub fn acts_on(&self, from: Variable, to: Variable) -> bool {
        from != to && self.causes.ancestors([to.0])[from.0]
    }

    /// Names of the seen variables, in the order of the graphs made from this one.
    pub fn seen(&self) -> impl Iterator<Item = &str> {
        self.with(Role::Seen).map(|at| &*self.names[at])
    }

    fn with(&self, role: Role) -> impl Iterator<Item = usize> {
        let roles = self.roles.iter().enumerate();
        roles.filter_map(move |(at, r)| (*r == role).then_some(at))
    }

    /// The graph without loops that has the same independences.
    fn opened(&self) -> Digraph {
        let mut graph = Digraph::new(self.names.len());
        let blocks = self.causes.blocks();
        let mut block_of = vec![0; self.names.len()];
        for (at, block) in blocks.iter().enumerate() {
            block.iter().for_each(|node| block_of[*node] = at);
        }
        for from in 0..self.names.len() {
            for &to in self.causes.successors(from) {
                if block_of[from] != block_of[to] {
                    let block = &blocks[block_of[to]];
                    block.iter().for_each(|node| graph.link(from, *node));
                }
            }
        }
        for block in blocks.iter().filter(|block| block.len() > 1) {
            let shared = graph.push();
            block.iter().for_each(|node| graph.link(shared, *node));
        }
        graph
    }

    /// Directed edges as a mixed graph.
    fn mixed(graph: &Digraph) -> MixedGraph {
        let mut mixed = MixedGraph::new(graph.len());
        for from in 0..graph.len() {
            for &to in graph.successors(from) {
                mixed.join(from, to, [Mark::Tail, Mark::Arrow]);
            }
        }
        mixed
    }

    /// The maximal ancestral graph of the seen variables.
    ///
    /// Two variables have an edge if nothing seen makes them independent. Without loops the marks
    /// tell which of them is a cause of the other.
    ///
    /// With loops the graph still has the independences of the causes, but an arrow no longer rules
    /// out a cause: the variables of a loop have edges with two arrows, and so can a variable of a
    /// loop and one that the loop acts on. Use [`acts_on`](Self::acts_on) for the causes.
    #[must_use]
    pub fn project(&self) -> MixedGraph {
        let graph = self.opened();
        let mixed = Self::mixed(&graph);
        let seen: Vec<usize> = self.with(Role::Seen).collect();
        let kept: Vec<usize> = self.with(Role::Selected).collect();
        let mut result = MixedGraph::new(seen.len());
        for (i, &a) in seen.iter().enumerate() {
            for (j, &b) in seen.iter().enumerate().skip(i + 1) {
                // If any set separates them, the seen ancestors of both do.
                let above = graph.ancestors(kept.iter().copied().chain([a, b]));
                let others = seen.iter().filter(|c| **c != a && **c != b && above[**c]);
                let given: Vec<usize> = others.chain(&kept).copied().collect();
                if mixed.separated(a, b, &given) {
                    continue;
                }
                let mark = |of: usize, on: usize| {
                    let above = graph.ancestors(kept.iter().copied().chain([on]));
                    if above[of] { Mark::Tail } else { Mark::Arrow }
                };
                result.join(i, j, [mark(a, b), mark(b, a)]);
            }
        }
        result
    }
}

/// Independences that the graph forces, by the places of the seen variables.
impl Independence for CausalGraph {
    fn independent(&self, a: usize, b: usize, given: &[usize]) -> bool {
        let seen: Vec<usize> = self.with(Role::Seen).collect();
        let given = given.iter().map(|at| seen[*at]);
        let given: Vec<usize> = given.chain(self.with(Role::Selected)).collect();
        Self::mixed(&self.opened()).separated(seen[a], seen[b], &given)
    }
}
