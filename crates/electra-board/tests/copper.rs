//! Check exact clearance boundaries, layer isolation and ordinary via connectivity.
use electra_board::{
    board::{LayerId, NetId, Via, ViaKind},
    geom::{Nm, Point},
    rules::contact::{Conductor, Finding, check},
};
use std::collections::BTreeSet;
fn pad(net: u32, x: i64, layer: u16) -> Conductor {
    let p = Point::new(Nm(x), Nm(0));
    Conductor {
        net: NetId(net),
        axis: [p, p],
        width: Nm(100),
        layers: [layer, layer],
        terminal: true,
        drill: None,
    }
}
fn findings(items: &[Conductor]) -> Vec<Finding> {
    let mut result = Vec::new();
    check(items, Nm(20), Nm(10), Nm(5), &BTreeSet::new(), |f| {
        result.push(f)
    })
    .unwrap();
    result
}
#[test]
fn gap_equality_is_legal_and_touch_is_a_short_only_on_common_layers() {
    assert!(findings(&[pad(1, 0, 0), pad(2, 120, 0)]).is_empty());
    assert_eq!(
        findings(&[pad(1, 0, 0), pad(2, 119, 0)]),
        [Finding::Clearance(0, 1)]
    );
    assert_eq!(
        findings(&[pad(1, 0, 0), pad(2, 100, 0)]),
        [Finding::Short(0, 1)]
    );
    assert!(findings(&[pad(1, 0, 0), pad(2, 0, 1)]).is_empty());
}
#[test]
fn buried_and_through_vias_connect_only_layers_within_their_span() {
    let ends = [pad(3, 0, 0), pad(3, 0, 3)];
    assert_eq!(findings(&ends), [Finding::Open(NetId(3))]);
    let mut via = Conductor {
        layers: [1, 2],
        terminal: false,
        drill: Some(Nm(90)),
        ..ends[0]
    };
    assert_eq!(
        findings(&[ends[0], ends[1], via]),
        [Finding::Open(NetId(3))]
    );
    via.layers = [0, 3];
    assert!(findings(&[ends[0], ends[1], via]).is_empty());
}

#[test]
fn vertical_filter_preserves_odd_width_contacts_and_clearances() {
    let a = pad(1, 0, 0);
    let at_y = |y| Conductor {
        width: Nm(99),
        axis: [Point::new(Nm(0), Nm(y)); 2],
        ..pad(2, 0, 0)
    };
    assert_eq!(findings(&[a, at_y(99)]), [Finding::Short(0, 1)]);
    assert_eq!(findings(&[a, at_y(119)]), [Finding::Clearance(0, 1)]);
    assert!(findings(&[a, at_y(120)]).is_empty());

    let long = Conductor {
        axis: [Point::new(Nm(0), Nm(-500)), Point::new(Nm(0), Nm(500))],
        ..a
    };
    assert_eq!(findings(&[long, at_y(400)]), [Finding::Short(0, 1)]);

    let wide = Conductor {
        width: Nm(i64::MAX),
        axis: [Point::new(Nm(0), Nm(i64::from(i32::MIN))); 2],
        ..a
    };
    assert_eq!(
        findings(&[wide, at_y(i64::from(i32::MAX))]),
        [Finding::Short(0, 1)]
    );
}

#[test]
fn sweep_preserves_finding_order_and_reports_each_open_once() {
    let mut via = pad(2, 250, 0);
    via.drill = Some(Nm(5));
    let items = [
        pad(1, -200, 0),
        pad(1, 250, 0),
        pad(1, 500, 0),
        pad(1, 750, 0),
        via,
        pad(3, 250, 0),
        pad(4, 239, 0),
        pad(3, 500, 1),
    ];
    let expected = [
        Finding::Short(6, 1),
        Finding::Drill(4),
        Finding::Short(6, 4),
        Finding::Short(1, 4),
        Finding::Short(6, 5),
        Finding::Short(1, 5),
        Finding::Short(4, 5),
        Finding::Open(NetId(1)),
        Finding::Open(NetId(3)),
    ];
    assert_eq!(findings(&items), expected);

    let mut actual = Vec::new();
    check(
        &items,
        Nm(20),
        Nm(10),
        Nm(5),
        &BTreeSet::from([NetId(1)]),
        |finding| actual.push(finding),
    )
    .unwrap();
    assert_eq!(
        actual,
        expected
            .into_iter()
            .filter(|finding| *finding != Finding::Open(NetId(1)))
            .collect::<Vec<_>>()
    );
}

#[test]
fn a_layer_span_has_one_via_kind_on_any_stack() {
    let kind = |a, b, layers| Via::classify(LayerId(a), LayerId(b), layers);
    for (a, b, layers, expected) in [
        (0, 3, 4, ViaKind::Through),
        (3, 0, 4, ViaKind::Through),
        (0, 1, 4, ViaKind::Micro),
        (2, 3, 4, ViaKind::Micro),
        (0, 2, 4, ViaKind::Blind),
        (1, 3, 4, ViaKind::Blind),
        (1, 2, 4, ViaKind::Buried),
        (0, 0, 1, ViaKind::Through),
        // A stack without layers has no last one.
        (1, 2, 0, ViaKind::Buried),
        // The count does not wrap at the size of a layer number.
        (1, 3, 65_540, ViaKind::Buried),
    ] {
        assert_eq!(kind(a, b, layers), expected, "{a} {b} {layers}");
    }
}

#[test]
fn an_exact_clearance_on_a_slope_is_legal() {
    // Tracks along (3, 4) whose centre lines are 5 × 40 µm apart.
    let (run, gap) = (1_000_000, 40_000);
    let track = |net, x, y| Conductor {
        axis: [
            Point::new(Nm(x), Nm(y)),
            Point::new(Nm(x + 3 * run), Nm(y + 4 * run)),
        ],
        width: Nm(5 * gap - 20),
        terminal: false,
        ..pad(net, 0, 0)
    };
    for shift in (1..run).step_by(701) {
        let other = track(2, 3 * shift - 4 * gap, 4 * shift + 3 * gap);
        assert!(findings(&[track(1, 0, 0), other]).is_empty(), "{shift}");
    }
}
