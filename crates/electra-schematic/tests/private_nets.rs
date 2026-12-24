//! A block's private nets are refused while the project uses them, whichever edit wired them.
use electra_schematic::{NetId, Pin, PinId, PlacementError, Rewire, Role, Schematic};
use std::collections::BTreeMap;

const LOCAL: NetId = NetId(1);

fn pin(net: Option<NetId>) -> Pin {
    Pin {
        required: false,
        role: Role::Passive,
        net,
    }
}

fn at(instance: u64) -> PinId {
    PinId { instance, pin: 1 }
}

/// Place a one-part block whose labelled net becomes `net`.
fn place(project: &mut Schematic, instance: u64, net: u64) -> Result<(), PlacementError> {
    let mut block = Schematic::default();
    block.insert(at(0), pin(Some(LOCAL)));
    block.set_label(LOCAL, "sense".into()).unwrap();
    project.place_block(
        &block,
        &format!("U{instance}"),
        &BTreeMap::from([(0, instance)]),
        &BTreeMap::from([(LOCAL, NetId(net))]),
    )
}

#[test]
fn every_way_to_wire_a_net_reserves_it_and_unwiring_frees_it() {
    let mut project = Schematic::default();
    project.insert(at(1), pin(Some(NetId(10))));
    project.insert(at(2), pin(None));
    let taken = |net| Err(PlacementError::OccupiedNet(NetId(net)));

    // The first placement reads the pins present so far.
    assert_eq!(place(&mut project, 100, 10), taken(10));
    assert_eq!(place(&mut project, 100, 20), Ok(()));

    project.insert(at(3), pin(Some(NetId(30))));
    assert_eq!(place(&mut project, 101, 30), taken(30));

    // The borrow ends after the edit, so the project sees the net only later.
    project.pin_mut(at(2)).unwrap().net = Some(NetId(40));
    assert_eq!(place(&mut project, 101, 40), taken(40));
    project.pin_mut(at(2)).unwrap().net = None;
    assert_eq!(place(&mut project, 101, 40), Ok(()));

    let mut rewire = Rewire::default();
    rewire.add(at(3), Some(NetId(30)), Some(NetId(50))).unwrap();
    rewire.apply(&mut project).unwrap();
    assert_eq!(place(&mut project, 102, 50), taken(50));
    rewire.undo(&mut project).unwrap();
    assert_eq!(place(&mut project, 102, 30), taken(30));
    assert_eq!(place(&mut project, 102, 50), Ok(()));

    project.set_bus("data".into(), vec![NetId(60)]).unwrap();
    assert_eq!(place(&mut project, 103, 60), taken(60));
    project.remove_bus("data").unwrap();
    assert_eq!(place(&mut project, 103, 60), Ok(()));

    // Remove the label of a placed net: its pin still reserves the net.
    project.remove_label(NetId(20)).unwrap();
    assert_eq!(place(&mut project, 104, 20), taken(20));
    project.remove_pin(at(100)).unwrap();
    assert_eq!(place(&mut project, 104, 20), Ok(()));
}
