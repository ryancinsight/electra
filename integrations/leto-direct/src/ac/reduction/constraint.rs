//! A zero-diagonal leaf directly prescribes its neighbor's voltage. Recover
//! the leaf later from that neighbor's original equation (a two-node pivot).
use super::{ForwardOp, Recovery, Row, Step, requeue};
use std::collections::VecDeque;

pub(super) fn eliminate(
    i: usize,
    rows: &mut [Option<Row>],
    queue: &mut VecDeque<usize>,
) -> (ForwardOp, Recovery) {
    let leaf = rows[i].take().unwrap();
    let (&j, to_parent) = leaf.edges.first_key_value().unwrap();
    let to_parent = to_parent.total();
    let mut parent = rows[j].take().unwrap();
    let parent_diag = parent.diagonal.total();
    let diagonal = parent.edges.remove(&i).unwrap().total();
    let mut neighbors = Vec::with_capacity(parent.edges.len());
    let mut edges = Vec::with_capacity(parent.edges.len());
    for (k, y) in parent.edges {
        let neighbor = rows[k].as_mut().unwrap();
        let incoming = neighbor.edges.remove(&j).unwrap().total();
        neighbors.push((k, incoming));
        edges.push((k, y.total()));
        requeue(k, neighbor, queue);
    }
    (
        ForwardOp::Constraint {
            leaf: i,
            parent: j,
            to_parent,
            parent_diag,
            neighbors,
        },
        Recovery::Constraint(Step {
            slot: i,
            diagonal,
            rhs_slot: j,
            edges,
        }),
    )
}
