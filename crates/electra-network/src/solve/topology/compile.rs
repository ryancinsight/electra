use super::{Boundary, Csr, FreeRow, Index, Neighbour, Rows, Storage, Topology, anchors};
use crate::{
    Branch, RowCursors,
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
        let cursors = RowCursors::from_degrees(&mut offsets);
        let entries = cursors.entries();
        // Boundary indices also encode one bit of orientation. The branch
        // slice bounds its length to well below half the machine-word range.
        let storage = if u32::try_from(n.max(entries).max(branches.len() * 2)).is_ok() {
            Storage::Compact(assemble(
                &fixed,
                branches,
                cursors,
                diagonal,
                boundary_edges,
            )?)
        } else {
            Storage::Wide(assemble(
                &fixed,
                branches,
                cursors,
                diagonal,
                boundary_edges,
            )?)
        };
        Ok(Self {
            branches,
            fixed,
            storage,
        })
    }
}

/// Fill each row in the caller's branch order, then check connectivity using
/// only the endpoint stream. Both index representations use the same assembly.
fn assemble<G, F, I: Index>(
    fixed: &[bool],
    branches: &[Branch<G>],
    mut cursors: RowCursors<'_>,
    diagonal: Vec<Si<G>>,
    boundary_edges: usize,
) -> Result<Csr<G, I>, Error<F>> {
    let mut neighbours: Vec<_> = (0..cursors.entries())
        .map(|_| I::Entry::new(0, Si::default()))
        .collect();
    let mut boundary = Vec::with_capacity(boundary_edges);
    for (index, edge) in branches.iter().enumerate() {
        for (row, other) in edge.free_ends([fixed[edge.from], fixed[edge.to]]) {
            if fixed[other] {
                boundary.push(Boundary::new(index, row != edge.from));
            } else {
                neighbours[cursors.next_slot(row)] = I::Entry::new(other, edge.conductance);
            }
        }
    }
    let offsets = cursors.finish();
    anchors::check::<G, F, I>(fixed, branches, &boundary, offsets, &neighbours)?;
    let free_count = fixed.iter().filter(|&&v| !v).count();
    let free_rows = diagonal
        .into_iter()
        .zip(fixed)
        .zip(offsets.windows(2))
        .enumerate()
        .filter_map(|(node, ((diagonal, &prescribed), limits))| {
            (!prescribed).then_some((node, diagonal, limits[1] - limits[0]))
        });
    let rows = if neighbours.is_empty() {
        Rows::Independent(collect_rows(free_rows, free_count, |node, diagonal, _| {
            I::Entry::new(node, diagonal)
        })?)
    } else {
        Rows::Coupled(collect_rows(
            free_rows,
            free_count,
            |node, diagonal, neighbours| FreeRow {
                node: I::encode(node),
                diagonal,
                neighbours: I::encode(neighbours),
            },
        )?)
    };
    Ok(Csr {
        rows,
        neighbours,
        boundary,
    })
}

fn collect_rows<G, F, R>(
    free_rows: impl Iterator<Item = (usize, Si<G>, usize)>,
    free_count: usize,
    make_row: impl Fn(usize, Si<G>, usize) -> R,
) -> Result<Vec<R>, Error<F>> {
    let mut rows = Vec::with_capacity(free_count);
    for (node, diagonal, neighbours) in free_rows {
        if !diagonal.as_base().is_finite() {
            return Err(Error::Arithmetic);
        }
        rows.push(make_row(node, diagonal, neighbours));
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use aequitas::systems::si::{
        dimensions::{ElectricConductance as G, ElectricCurrent as F},
        quantities::{ElectricConductance, ElectricCurrent, ElectricPotential},
    };

    #[test]
    fn independent_rows_preserve_division_bits_for_both_widths() {
        let fixed =
            [Some(7.0), None, Some(-5.0), None].map(|v| v.map(ElectricPotential::from_base));
        let edges = [(0, 1, 2.0), (1, 2, 3.0), (2, 3, 4.0)].map(|(from, to, conductance)| Branch {
            from,
            to,
            conductance: ElectricConductance::from_base(conductance),
        });
        let mut graph = Topology::new::<_, F>(&fixed, &edges).unwrap();
        let Storage::Compact(compact) = &graph.storage else {
            panic!("the fixture fits in compact storage");
        };
        assert!(matches!(&compact.rows, Rows::Independent(rows) if rows.len() == 2));
        let wide = assemble::<G, F, usize>(
            &graph.fixed,
            &edges,
            RowCursors::from_degrees(&mut [0; 5]),
            [0.0, 5.0, 0.0, 4.0]
                .map(ElectricConductance::from_base)
                .into(),
            3,
        )
        .unwrap();
        assert!(matches!(&wide.rows, Rows::Independent(rows) if rows.len() == 2));

        let initial = [7.0, 0.0, -5.0, 0.0].map(ElectricPotential::from_base);
        let rhs = [99.0, -0.0, 99.0, 14.0].map(ElectricCurrent::from_base);
        let expected = [7.0_f64, -0.0, -5.0, 3.5].map(f64::to_bits);
        let mut compact_points = initial;
        graph.sweep(&mut compact_points, &rhs);
        assert_eq!(compact_points.map(|v| v.into_base().to_bits()), expected);
        graph.storage = Storage::Wide(wide);
        let mut wide_points = initial;
        graph.sweep(&mut wide_points, &rhs);
        assert_eq!(wide_points.map(|v| v.into_base().to_bits()), expected);
    }

    #[test]
    fn index_widths_preserve_stored_bits_and_relaxation_order() {
        let fixed = [Some(3.0), None, None, None].map(|v| v.map(ElectricPotential::from_base));
        let tiny = f64::from_bits(1);
        let edges = [
            (0, 1, 2.0),
            (1, 2, 2.0),
            (2, 1, 0.5),
            (3, 0, 3.0),
            (2, 3, tiny),
        ]
        .map(|(from, to, conductance)| Branch {
            from,
            to,
            conductance: ElectricConductance::from_base(conductance),
        });
        let mut graph = Topology::new::<_, F>(&fixed, &edges).unwrap();
        let Storage::Compact(compact) = &graph.storage else {
            panic!("the fixture fits in compact storage");
        };
        let wide = assemble::<G, F, usize>(
            &graph.fixed,
            &edges,
            RowCursors::from_degrees(&mut [0, 0, 2, 3, 1]),
            [0.0, 4.5, 2.5, 3.0]
                .map(ElectricConductance::from_base)
                .into(),
            2,
        )
        .unwrap();
        let terms = [(1, 0, 2.0), (3, 0, 3.0)]
            .map(|(row, fixed, g)| (row, fixed, ElectricConductance::from_base(g)));
        assert!(super::super::boundary_terms(&edges, &compact.boundary).eq(terms));
        assert!(super::super::boundary_terms(&edges, &wide.boundary).eq(terms));
        let entry = |node, weight: ElectricConductance| (node, weight.into_base().to_bits());
        assert!(
            compact
                .neighbours
                .iter()
                .map(|n| entry(n.node(), n.conductance()))
                .eq(wide.neighbours.iter().map(|&(n, g)| entry(n, g)))
        );
        assert!(
            compact
                .neighbours
                .iter()
                .any(|n| n.conductance().into_base() == tiny)
        );

        let mut narrow_points = [3.0, 2.0e16, -2.0e16, 0.0].map(ElectricPotential::from_base);
        let mut wide_points = narrow_points;
        let rhs = [0.0, 6.0, 1.0, 9.0].map(ElectricCurrent::from_base);
        graph.sweep(&mut narrow_points, &rhs);
        graph.storage = Storage::Wide(wide);
        graph.sweep(&mut wide_points, &rhs);
        assert_eq!(
            narrow_points.map(|v| v.into_base().to_bits()),
            wide_points.map(|v| v.into_base().to_bits())
        );

        assert_eq!(std::mem::size_of::<<u32 as Index>::Entry<G>>(), 12);
        assert_eq!(std::mem::size_of::<FreeRow<G, u32>>(), 16);
        assert_eq!(std::mem::size_of::<Boundary<u32>>(), 4);
    }
}
