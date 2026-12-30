//! Round-9 bug-hunt regression tests for `electra-board`:
//! - Verify `lvs` catches 45° diagonal X-crossing shorts between different nets on the same layer
//!   without false-positiving adjacent parallel 45° diagonal tracks.

use electra_board::board::{Board, LayerId, NetClassKind, Pad, Track};
use electra_board::geom::{GridSpec, Nm, Point};
use electra_board::verify::lvs;

fn pt(x_mm: f64, y_mm: f64) -> Point {
    Point::new(Nm::from_mm(x_mm), Nm::from_mm(y_mm))
}

#[test]
fn lvs_detects_45_degree_diagonal_x_crossing_short() {
    let spec = GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(10.0), Nm::from_mm(1.0), 2).unwrap();

    // Two 45-degree diagonals crossing at (1.5 mm, 1.5 mm) without sharing a lattice vertex.
    let mut b_cross = Board::new(spec);
    let n1 = b_cross.add_net("A", NetClassKind::Signal);
    let n2 = b_cross.add_net("B", NetClassKind::Signal);
    for (p, n) in [
        (pt(1.0, 1.0), n1),
        (pt(2.0, 2.0), n1),
        (pt(1.0, 2.0), n2),
        (pt(2.0, 1.0), n2),
    ] {
        b_cross.add_pad(Pad {
            pos: p,
            layers: vec![LayerId(0)],
            net: Some(n),
        });
    }
    b_cross.tracks.push(Track {
        start: pt(1.0, 1.0),
        end: pt(2.0, 2.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n1,
    });
    b_cross.tracks.push(Track {
        start: pt(1.0, 2.0),
        end: pt(2.0, 1.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n2,
    });
    let rep_cross = lvs(&b_cross);
    assert!(!rep_cross.pass, "45-degree X-crossing must fail LVS");
    assert_eq!(rep_cross.shorts, vec![("A".to_string(), "B".to_string())]);

    // Adjacent parallel 45-degree diagonals on the same layer must pass LVS cleanly.
    let mut b_par = Board::new(spec);
    let n1 = b_par.add_net("A", NetClassKind::Signal);
    let n2 = b_par.add_net("B", NetClassKind::Signal);
    for (p, n) in [
        (pt(1.0, 1.0), n1),
        (pt(2.0, 2.0), n1),
        (pt(2.0, 1.0), n2),
        (pt(3.0, 2.0), n2),
    ] {
        b_par.add_pad(Pad {
            pos: p,
            layers: vec![LayerId(0)],
            net: Some(n),
        });
    }
    b_par.tracks.push(Track {
        start: pt(1.0, 1.0),
        end: pt(2.0, 2.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n1,
    });
    b_par.tracks.push(Track {
        start: pt(2.0, 1.0),
        end: pt(3.0, 2.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n2,
    });
    let rep_par = lvs(&b_par);
    assert!(
        rep_par.pass && rep_par.shorts.is_empty() && rep_par.opens.is_empty(),
        "parallel 45-degree diagonals must pass LVS: {rep_par:?}"
    );
}
