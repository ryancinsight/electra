use super::{FreeRow, Topology, anchors};
use crate::{
    Branch,
    solve::{Error, Si},
};
use std::ops::AddAssign;

impl<'a, G> Topology<'a, G>
where
    Si<G>: AddAssign,
{
    pub fn new<P, F>(fixed: &[Option<Si<P>>], branches: &'a [Branch<G>]) -> Result<Self, Error<F>> {
        let n = fixed.len();
        if n == 0 || fixed.iter().flatten().any(|q| !q.as_base().is_finite()) {
            return Err(Error::InvalidInput);
        }
        let fixed: Vec<_> = fixed.iter().map(Option::is_some).collect();
        let mut offsets = vec![0; n + 1];
        let mut diagonal = vec![Si::default(); n];
        let mut boundary_edges = 0;
        for (index, edge) in branches.iter().enumerate() {
            if edge.from >= n
                || edge.to >= n
                || edge.from == edge.to
                || !edge.conductance.as_base().is_finite()
                || edge.conductance <= Si::default()
            {
                return Err(Error::InvalidBranch(index));
            }
            for (row, other) in edge.free_ends([fixed[edge.from], fixed[edge.to]]) {
                diagonal[row] += edge.conductance;
                if fixed[other] {
                    boundary_edges += 1;
                } else {
                    offsets[row + 1] += 1;
                }
            }
        }
        // Each cell starts as a degree, becomes its row's write cursor, and
        // finishes as the exclusive row end. Slot zero stays the CSR sentinel.
        let mut entries = 0;
        for cell in &mut offsets[1..] {
            let degree = *cell;
            *cell = entries;
            entries += degree;
        }
        let mut neighbours = vec![(0, Si::default()); entries];
        let mut boundary = Vec::with_capacity(boundary_edges);
        for edge in branches {
            for (row, other) in edge.free_ends([fixed[edge.from], fixed[edge.to]]) {
                if fixed[other] {
                    boundary.push(edge);
                } else {
                    let cursor = &mut offsets[row + 1];
                    neighbours[*cursor] = (other, edge.conductance);
                    *cursor += 1;
                }
            }
        }
        anchors::check(&fixed, &boundary, &offsets, &neighbours)?;
        if diagonal.iter().any(|q| !q.as_base().is_finite()) {
            return Err(Error::Arithmetic);
        }
        let mut rows = Vec::with_capacity(fixed.iter().filter(|&&v| !v).count());
        for (node, diagonal) in diagonal.into_iter().enumerate() {
            if !fixed[node] {
                rows.push(FreeRow {
                    node,
                    diagonal,
                    neighbours: offsets[node + 1] - offsets[node],
                });
            }
        }
        Ok(Self {
            branches,
            fixed,
            rows,
            neighbours,
            boundary,
        })
    }
}
