use aequitas::systems::si::quantities::{
    Area, DynamicViscosity, HydraulicResistance, MassDensity, Pressure, SpecificHeatCapacity,
    ThermalConductivity, Velocity, VolumetricFlowRate,
};
use cfd_1d::{Edge, MatrixAssembler, Network, Node};
use cfd_core::physics::fluid::ConstantPropertyFluid;
use cfd_schematics::domain::model::{EdgeKind, NodeKind};
use petgraph::Graph;

fn check_stamp(reverse: bool, injected_flow: f64) {
    let mut graph = Graph::new();
    let inlet = graph.add_node(Node::<f64>::new("inlet".into(), NodeKind::Inlet));
    let middle = graph.add_node(Node::<f64>::new("middle".into(), NodeKind::Junction));
    let outlet = graph.add_node(Node::<f64>::new("outlet".into(), NodeKind::Outlet));

    for (name, from, to, conductance) in [
        ("upstream", inlet, middle, 1.0),
        ("downstream", middle, outlet, 2.0),
    ] {
        let (from, to) = if reverse { (to, from) } else { (from, to) };
        graph.add_edge(
            from,
            to,
            Edge {
                id: name.into(),
                edge_type: EdgeKind::Pipe,
                flow_rate: VolumetricFlowRate::from_base(0.0),
                resistance: HydraulicResistance::from_base(1.0 / conductance),
                quad_coeff: Default::default(),
                area: Area::from_base(1.0),
            },
        );
    }
    let fluid = ConstantPropertyFluid::new(
        "water".into(),
        MassDensity::from_base(1000.0),
        DynamicViscosity::from_base(0.001),
        SpecificHeatCapacity::from_base(4180.0),
        ThermalConductivity::from_base(0.6),
        Velocity::from_base(1480.0),
    );
    let mut network = Network::new(graph, fluid);
    network.set_pressure(inlet, Pressure::from_base(100.0));
    network.set_pressure(outlet, Pressure::from_base(10.0));
    network.set_neumann_flow(middle, VolumetricFlowRate::from_base(injected_flow));

    let (matrix, rhs) = MatrixAssembler::<f64>::new().assemble(&network).unwrap();
    for (row, diagonal) in [1.0, 3.0, 1.0].into_iter().enumerate() {
        for column in 0..3 {
            let expected = if column == row { diagonal } else { 0.0 };
            assert_eq!(matrix.get(row, column).copied().unwrap_or(0.0), expected);
        }
    }
    assert_eq!(
        [rhs[0], rhs[1], rhs[2]],
        [100.0, 120.0 + injected_flow, 10.0]
    );
}

#[test]
fn fixed_nodes_and_signed_flow_stamp_the_same_in_both_orientations() {
    for reverse in [false, true] {
        for injected_flow in [-0.25, 0.0, 0.25] {
            check_stamp(reverse, injected_flow);
        }
    }
}
