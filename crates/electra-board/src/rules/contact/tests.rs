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

#[test]
fn strips_find_every_near_pair_in_sweep_order() {
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut draw = |below: i64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 20) as i64 % below
    };
    let edges = i64::from(i32::MIN)..=i64::from(i32::MAX);
    let mut found = 0;
    for case in 0..400 {
        // Small crowded boards, full-range boards, and boards with a few huge objects.
        let side = [200, 20_000, i64::from(i32::MAX)][case % 3];
        let clearance = Nm([0, 7, side / 3, i64::MAX][case % 4]);
        let items: Vec<_> = (0..60)
            .map(|_| {
                let at = Point::new(Nm(draw(2 * side) - side), Nm(draw(2 * side) - side));
                let run = [0, 30, side][draw(3) as usize];
                let end = [at.x, at.y].map(|v| Nm((v.0 + run).clamp(*edges.start(), *edges.end())));
                let end = [at, Point::new(end[0], at.y), Point::new(at.x, end[1])];
                let low = draw(3) as u16;
                Conductor {
                    net: NetId(draw(9) as u32),
                    axis: [at, end[draw(3) as usize]],
                    width: Nm(1 + [draw(40), draw(side), i64::MAX - 1][(draw(30) / 14) as usize]),
                    layers: [low, low + draw(2) as u16],
                    terminal: false,
                    drill: None,
                }
            })
            .collect();
        let mut order: Vec<_> = (0..items.len()).collect();
        order.sort_by_key(|&i| {
            let item = &items[i];
            2 * i128::from(item.axis[0].x.0.min(item.axis[1].x.0)) - i128::from(item.width.0)
        });
        let mut expected = Vec::new();
        for (rank, &i) in order.iter().enumerate() {
            let a = &items[i];
            for &j in &order[..rank] {
                let b = &items[j];
                if a.net == b.net || a.layers[0] > b.layers[1] || b.layers[0] > a.layers[1] {
                    continue;
                }
                let gap = super::dist_seg_seg_nm(a.axis[0], a.axis[1], b.axis[0], b.axis[1])
                    - (a.width.0 as f64 + b.width.0 as f64) * 0.5;
                if gap <= 0. {
                    expected.push(Finding::Short(j, i));
                } else if gap < clearance.0 as f64 {
                    expected.push(Finding::Clearance(j, i));
                }
            }
        }
        let mut actual = Vec::new();
        let none = BTreeSet::new();
        check(&items, clearance, Nm(0), Nm(0), &none, |f| actual.push(f)).unwrap();
        assert_eq!(actual, expected, "board {case}");
        found += actual.len();
    }
    assert!(found > 10_000, "{found}");
}
