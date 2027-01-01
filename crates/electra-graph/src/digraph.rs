//! Directed graph with the order of its dependencies.

/// Directed graph over the nodes `0..len`.
#[derive(Clone, Debug, Default)]
pub struct Digraph {
    successors: Vec<Vec<usize>>,
}

impl Digraph {
    /// Graph without edges.
    #[must_use]
    pub fn new(len: usize) -> Self {
        Self {
            successors: vec![Vec::new(); len],
        }
    }

    /// Number of nodes.
    #[must_use]
    pub fn len(&self) -> usize {
        self.successors.len()
    }

    /// Whether there are no nodes.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.successors.is_empty()
    }

    /// Add a node. Returns its index.
    pub fn push(&mut self) -> usize {
        self.successors.push(Vec::new());
        self.len() - 1
    }

    /// Add an edge. Adding it twice changes nothing but [`successors`](Self::successors).
    ///
    /// # Panics
    ///
    /// If one of the nodes is not in the graph.
    pub fn link(&mut self, from: usize, to: usize) {
        assert!(to < self.len(), "node {to} is not in the graph");
        self.successors[from].push(to);
    }

    /// Nodes that the edges from `node` lead to.
    #[must_use]
    pub fn successors(&self, node: usize) -> &[usize] {
        &self.successors[node]
    }

    /// The blocks of nodes that depend on each other, each after all blocks that it depends on.
    ///
    /// A block of one node is part of a loop only if the node has an edge to itself. Blocks are
    /// the smallest sets of equations that can be solved one after another.
    #[must_use]
    pub fn blocks(&self) -> Vec<Vec<usize>> {
        const NEW: usize = usize::MAX;
        let count = self.len();
        let (mut found, mut low) = (vec![NEW; count], vec![0; count]);
        let mut open = vec![false; count];
        let (mut stack, mut blocks, mut next) = (Vec::new(), Vec::new(), 0);
        // The algorithm of Tarjan, with a list in place of recursion for long chains.
        let mut calls: Vec<(usize, usize)> = Vec::new();
        for root in 0..count {
            if found[root] != NEW {
                continue;
            }
            calls.push((root, 0));
            while let Some((node, at)) = calls.pop() {
                if at == 0 {
                    found[node] = next;
                    low[node] = next;
                    next += 1;
                    stack.push(node);
                    open[node] = true;
                } else {
                    let child = self.successors[node][at - 1];
                    low[node] = low[node].min(low[child]);
                }
                let mut at = at;
                let mut entered = false;
                while let Some(&child) = self.successors[node].get(at) {
                    at += 1;
                    if found[child] == NEW {
                        calls.push((node, at));
                        calls.push((child, 0));
                        entered = true;
                        break;
                    }
                    if open[child] {
                        low[node] = low[node].min(found[child]);
                    }
                }
                if !entered && low[node] == found[node] {
                    let start = stack.iter().rposition(|n| *n == node).unwrap_or(0);
                    let block = stack.split_off(start);
                    block.iter().for_each(|n| open[*n] = false);
                    blocks.push(block);
                }
            }
        }
        // A block is complete only after those that it leads to.
        blocks.reverse();
        blocks
    }

    /// An order in which each node comes after all nodes that lead to it.
    ///
    /// # Errors
    ///
    /// The nodes of a loop, each with an edge to the next one and the last with one to the first.
    pub fn order(&self) -> Result<Vec<usize>, Vec<usize>> {
        let blocks = self.blocks();
        let looped =
            |block: &&Vec<usize>| block.len() > 1 || self.successors[block[0]].contains(&block[0]);
        match blocks.iter().find(looped) {
            Some(block) => Err(self.cycle(block)),
            None => Ok(blocks.into_iter().flatten().collect()),
        }
    }

    /// A loop inside a block.
    fn cycle(&self, block: &[usize]) -> Vec<usize> {
        // Places in the walk, for the nodes of the block alone.
        let mut place = vec![None; self.len()];
        block
            .iter()
            .for_each(|node| place[*node] = Some(usize::MAX));
        let mut walk = Vec::new();
        let mut node = block[0];
        loop {
            match place[node] {
                Some(usize::MAX) => place[node] = Some(walk.len()),
                start => return walk.split_off(start.unwrap_or(0)),
            }
            walk.push(node);
            // Every node of a block leads to another one of it.
            match self.successors[node].iter().find(|n| place[**n].is_some()) {
                Some(next) => node = *next,
                None => return walk,
            }
        }
    }

    /// For each node whether one of `ends` can be reached from it. The ends are in the set.
    #[must_use]
    pub fn ancestors(&self, ends: impl IntoIterator<Item = usize>) -> Vec<bool> {
        let mut before = vec![Vec::new(); self.len()];
        for (from, successors) in self.successors.iter().enumerate() {
            successors.iter().for_each(|to| before[*to].push(from));
        }
        let mut reached = vec![false; self.len()];
        let mut waiting: Vec<usize> = ends.into_iter().collect();
        while let Some(node) = waiting.pop() {
            if !std::mem::replace(&mut reached[node], true) {
                waiting.extend(&before[node]);
            }
        }
        reached
    }
}
