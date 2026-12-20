//! Bounded-degree row interchange for a weak nonzero leaf pivot.
//! The neighbor's equation becomes the recovery row. Eliminating the leaf
//! column from the old leaf equation leaves the same neighbor topology.
use super::{Recovery, Row, Step, pivot, quotient, requeue};
use electra_ac::{Complex64, PhasorSum};
use std::collections::VecDeque;

/// Bound both the recovery row and the work of each row interchange.
pub(super) const MAX_NEIGHBOR_DEGREE: usize = 3;

pub(super) fn try_eliminate(
    i: usize,
    rows: &mut [Option<Row>],
    queue: &mut VecDeque<usize>,
) -> Option<Recovery> {
    let leaf = rows[i].as_ref()?;
    if leaf.edges.len() != 1 {
        return None;
    }
    let (&j, to_parent) = leaf.edges.first_key_value()?;
    let parent = rows[j].as_ref()?;
    if parent.edges.len() > MAX_NEIGHBOR_DEGREE {
        return None;
    }
    let weak = leaf.diagonal.total();
    let incoming = parent.edges.get(&i)?.total();
    if weak == Complex64::default()
        || !weak.re.is_finite()
        || !weak.im.is_finite()
        || !pivot::accepts(incoming, [weak])
    {
        return None;
    }
    let multiplier = quotient(weak, incoming).ok()?;
    let leaf_rhs = leaf.rhs.total();
    let to_parent = to_parent.total();
    let parent = rows[j].as_mut().unwrap();
    parent.edges.remove(&i).unwrap();

    let mut edges = Vec::with_capacity(parent.edges.len() + 1);
    edges.push((j, parent.diagonal.total()));
    let rhs = parent.rhs.total();
    let mut diagonal = PhasorSum::default();
    diagonal.add(to_parent);
    diagonal.add(-multiplier * parent.diagonal.total());
    parent.diagonal = diagonal;
    let mut reduced_rhs = PhasorSum::default();
    reduced_rhs.add(leaf_rhs);
    reduced_rhs.add(-multiplier * rhs);
    parent.rhs = reduced_rhs;

    for (&k, value) in &mut parent.edges {
        let coefficient = value.total();
        edges.push((k, coefficient));
        *value = PhasorSum::default();
        value.add(-multiplier * coefficient);
    }
    requeue(j, parent, queue);
    rows[i] = None;
    Some(Recovery::PivotedLeaf(Step {
        slot: i,
        diagonal: incoming,
        rhs,
        edges,
    }))
}
