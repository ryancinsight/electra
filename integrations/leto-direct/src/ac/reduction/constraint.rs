//! A zero-diagonal leaf directly prescribes its neighbor's voltage. Recover
//! the leaf later from that neighbor's original equation (a two-node pivot).
use super::{Link, Row, Step, requeue};
use std::collections::VecDeque;

pub(super) fn eliminate(i: usize, rows: &mut [Option<Row>], queue: &mut VecDeque<usize>) -> Step {
    let leaf = rows[i].take().unwrap();
    let (&j, to_parent) = leaf.edges.first_key_value().unwrap();
    let mut parent = rows[j].take().unwrap();
    let pivot = parent.edges.remove(&i).unwrap().total();
    let mut links = Vec::with_capacity(parent.edges.len());
    for (k, y) in parent.edges {
        let neighbor = rows[k].as_mut().unwrap();
        let incoming = neighbor.edges.remove(&j).unwrap().total();
        links.push(Link {
            slot: k,
            out: y.total(),
            factor: incoming,
        });
        requeue(k, neighbor, queue);
    }
    Step::Constraint {
        leaf: i,
        parent: j,
        to_parent: to_parent.total(),
        parent_diagonal: parent.diagonal.total(),
        pivot,
        links,
    }
}
