use super::{Conductor, Finding, Nm, Point, check, check_sweep};
use crate::board::NetId;
use std::collections::BTreeSet;

#[test]
fn compact_and_wide_storage_preserve_ordered_findings() {
    let pad = |x, net| Conductor {
        net: NetId(net),
        axis: [Point::new(Nm(x), Nm(0)); 2],
        width: Nm(10),
        layers: [0, 0],
        terminal: true,
        drill: None,
    };
    let items = [
        pad(60, 1),
        pad(0, 1),
        pad(0, 1),
        pad(8, 2),
        Conductor {
            drill: Some(Nm(8)),
            ..pad(22, 3)
        },
    ];
    let deferred = BTreeSet::new();
    let mut compact = Vec::new();
    check(&items, Nm(5), Nm(9), Nm(2), &deferred, |f| compact.push(f)).unwrap();

    let mut wide = Vec::new();
    check_sweep(
        &items,
        Nm(5),
        Nm(9),
        Nm(2),
        &deferred,
        0..items.len(),
        |f| wide.push(f),
    );
    assert_eq!(compact, wide);
    assert_eq!(
        compact,
        [
            Finding::Short(1, 3),
            Finding::Short(2, 3),
            Finding::Drill(4),
            Finding::Ring(4),
            Finding::Clearance(3, 4),
            Finding::Open(NetId(1)),
        ]
    );
}

#[test]
fn extreme_widths_preserve_sweep_order_and_extreme_clearance_keeps_distant_pairs() {
    let pad = |coordinate, net, width| Conductor {
        net: NetId(net),
        axis: [Point::new(Nm(coordinate), Nm(coordinate)); 2],
        width: Nm(width),
        layers: [0, 0],
        terminal: true,
        drill: None,
    };
    let min = i64::from(i32::MIN);
    let max = i64::from(i32::MAX);
    let deferred = BTreeSet::new();
    let mut findings = Vec::new();
    let wide = [
        pad(min, 0, i64::MAX - 2),
        pad(min, 1, i64::MAX),
        pad(max, 2, 1),
    ];
    check(&wide, Nm(0), Nm(0), Nm(0), &deferred, |f| findings.push(f)).unwrap();
    assert_eq!(
        findings,
        [
            Finding::Short(1, 0),
            Finding::Short(1, 2),
            Finding::Short(0, 2),
        ]
    );

    findings.clear();
    let thin = [pad(min, 0, 1), pad(max, 1, 1)];
    check(&thin, Nm(i64::MAX), Nm(0), Nm(0), &deferred, |f| {
        findings.push(f)
    })
    .unwrap();
    assert_eq!(findings, [Finding::Clearance(0, 1)]);
}
