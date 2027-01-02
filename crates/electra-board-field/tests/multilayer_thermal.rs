//! Analytical verification of Track 3 multi-layer anisotropic 3D thermal solver (`electra-network::sweep` + `proteus::TemperatureLaw`).
use aequitas::systems::si::quantities::{
    Length, MassDensity, Power, ReciprocalTemperature, SpecificHeatCapacity, ThermalConductivity,
    ThermodynamicTemperature,
};
use electra_board::geom::{GridSpec, Nm};
use electra_board_field::thermal::multilayer::{
    MultilayerThermalSpec, ThermalLayer, ThermalViaColumn, solve_multilayer_3d,
    solve_multilayer_3d_with_law,
};
use electra_board_field::thermal::{HeatTransferCoefficient, ThermalConductance};
use proteus::{
    ConstantResponse, LinearResponse, ResponseSet, TemperatureLaw, ThermophysicalProperties,
};

#[test]
fn multilayer_3d_matches_exact_1d_series_resistance_and_captures_anisotropy_and_vias() {
    // 1. Uniform heat flux on top of a 2-layer stack (bottom insulated or fixed to ambient via h_bottom)
    //    with adiabatic side edges -> exact 1D series thermal resistance!
    let grid = GridSpec::cover(Nm(3_000_000), Nm(3_000_000), Nm(1_000_000), 1).unwrap(); // 4x4 grid, 1 mm pitch
    let t0 = 1.0e-3; // 1 mm FR-4 (k_z = 0.3 W/mK)
    let t1 = 0.07e-3; // 70 um copper (k_z = 400 W/mK)
    let k0_z = 0.3;
    let k1_z = 400.0;
    let h_bot = 100.0; // W/(m^2 K)
    let spec = MultilayerThermalSpec {
        grid,
        layers: vec![
            ThermalLayer {
                thickness: Length::from_base(t0),
                k_in_plane: ThermalConductivity::from_base(1.0),
                k_through_plane: ThermalConductivity::from_base(k0_z),
            },
            ThermalLayer {
                thickness: Length::from_base(t1),
                k_in_plane: ThermalConductivity::from_base(400.0),
                k_through_plane: ThermalConductivity::from_base(k1_z),
            },
        ],
        ambient: ThermodynamicTemperature::from_base(300.0),
        h_bottom: HeatTransferCoefficient::from_base(h_bot),
        h_top: HeatTransferCoefficient::from_base(0.0),
        edge_dirichlet: false,
        edge_convection: None,
    };

    // Inject 10 mW per cell uniformly on top layer (layer 1), total 160 mW across 16 cells (16 mm^2).
    let q_cell = 0.010;
    let mut sources = vec![Power::default(); 4 * 4 * 2];
    for iy in 0..4 {
        for ix in 0..4 {
            sources[(4 + iy) * 4 + ix] = Power::from_base(q_cell);
        }
    }
    let field = solve_multilayer_3d(&spec, &sources, &[], &[], 8000);

    // Exact 1D series resistance from layer 1 center -> layer 0 center -> bottom surface -> ambient:
    // R_bot_to_amb = t0/(2 k0_z A) + 1/(h_bot A)
    // R_1_to_0 = t1/(2 k1_z A) + t0/(2 k0_z A)
    let area = 1e-6; // 1 mm^2 per cell
    let r_0_amb = 0.5 * t0 / (k0_z * area) + 1.0 / (h_bot * area);
    let r_1_0 = 0.5 * t1 / (k1_z * area) + 0.5 * t0 / (k0_z * area);
    let dt0_exact = q_cell * r_0_amb;
    let dt1_exact = q_cell * (r_0_amb + r_1_0);

    let dt0 = field.at(2, 2, 0).unwrap().into_base();
    let dt1 = field.at(2, 2, 1).unwrap().into_base();
    assert!(
        (dt0 - dt0_exact).abs() / dt0_exact < 1e-4,
        "dt0={dt0} exact={dt0_exact}"
    );
    assert!(
        (dt1 - dt1_exact).abs() / dt1_exact < 1e-4,
        "dt1={dt1} exact={dt1_exact}"
    );

    // 2. Point hotspot on top layer with a thermal via directly underneath lowers peak temperature!
    let mut point_src = vec![Power::default(); 4 * 4 * 2];
    point_src[(4 + 2) * 4 + 2] = Power::from_base(0.25);
    let without_via = solve_multilayer_3d(&spec, &point_src, &[], &[], 600);
    let with_via = solve_multilayer_3d(
        &spec,
        &point_src,
        &[ThermalViaColumn {
            ix: 2,
            iy: 2,
            lower_layer: 0,
            conductance: ThermalConductance::from_base(0.05),
        }],
        &[],
        600,
    );
    assert!(with_via.peak().into_base() < without_via.peak().into_base());
}

#[test]
fn multilayer_3d_with_proteus_temperature_law_tracks_negative_tcr_conductivity_drop() {
    // Silicon-like material whose thermal conductivity decreases with rising temperature:
    // k(T) = k_ref * (1 - 0.003 * (T - 300 K)).
    // Lower k at elevated T must yield a strictly HIGHER peak temperature than constant-k linear solve!
    let grid = GridSpec::cover(Nm(2_000_000), Nm(2_000_000), Nm(1_000_000), 1).unwrap(); // 3x3 grid
    let t_ref = ThermodynamicTemperature::from_base(300.0);
    let k_ref = ThermalConductivity::from_base(10.0);
    let props = ThermophysicalProperties::new(
        proteus::MassDensity::new(MassDensity::from_base(2330.0)).unwrap(),
        proteus::SpecificHeatCapacity::new(SpecificHeatCapacity::from_base(700.0)).unwrap(),
        proteus::ThermalConductivity::new(k_ref).unwrap(),
    )
    .unwrap();
    let cond_resp = LinearResponse::new(ReciprocalTemperature::from_base(-0.003)).unwrap();
    let law = TemperatureLaw::new(
        props,
        t_ref,
        ResponseSet::new(ConstantResponse, ConstantResponse, cond_resp),
    )
    .unwrap();

    let spec = MultilayerThermalSpec {
        grid,
        layers: vec![ThermalLayer {
            thickness: Length::from_base(0.5e-3),
            k_in_plane: k_ref,
            k_through_plane: k_ref,
        }],
        ambient: t_ref,
        h_bottom: HeatTransferCoefficient::from_base(50.0),
        h_top: HeatTransferCoefficient::from_base(0.0),
        edge_dirichlet: true,
        edge_convection: None,
    };

    let mut src = vec![Power::default(); 9];
    src[4] = Power::from_base(0.5); // 0.5 W in center cell
    let linear = solve_multilayer_3d(&spec, &src, &[], &[], 500);
    let nonlinear = solve_multilayer_3d_with_law(&spec, &[law], &src, &[], &[], 8, 500).unwrap();
    assert!(
        nonlinear.peak().into_base() > linear.peak().into_base(),
        "negative dk/dT must increase peak T: lin={} nonlin={}",
        linear.peak().into_base(),
        nonlinear.peak().into_base()
    );
}

#[test]
fn multilayer_3d_explicit_anchor_beats_edge_dirichlet() {
    use aequitas::systems::si::quantities::TemperatureDifference;
    let grid = GridSpec::cover(Nm(2_000_000), Nm(2_000_000), Nm(1_000_000), 1).unwrap(); // 3x3
    let spec = MultilayerThermalSpec {
        grid,
        layers: vec![ThermalLayer {
            thickness: Length::from_base(1e-3),
            k_in_plane: ThermalConductivity::from_base(10.0),
            k_through_plane: ThermalConductivity::from_base(10.0),
        }],
        ambient: ThermodynamicTemperature::from_base(300.0),
        h_bottom: HeatTransferCoefficient::from_base(10.0),
        h_top: HeatTransferCoefficient::from_base(0.0),
        edge_dirichlet: true,
        edge_convection: None,
    };
    let sources = vec![Power::default(); 9];
    // Explicitly fix edge node (0, 0, 0) to +15 K while edge_dirichlet is enabled.
    let field = solve_multilayer_3d(
        &spec,
        &sources,
        &[],
        &[(0, TemperatureDifference::from_base(15.0))],
        100,
    );
    let corner = field.at(0, 0, 0).unwrap().into_base();
    assert!(
        (corner - 15.0).abs() < 1e-12,
        "explicit anchor on edge was overwritten by edge_dirichlet: got {corner}"
    );

    // Preconditioned CG solver matches exact 1D copper/FR-4 series resistance to < 1e-10!
    use electra_board_field::thermal::multilayer::solve_multilayer_3d_cg;
    use electra_network::SolveOptions;
    let grid4 = GridSpec::cover(Nm(3_000_000), Nm(3_000_000), Nm(1_000_000), 1).unwrap();
    let t0 = 1.0e-3;
    let t1 = 0.07e-3;
    let k0_z = 0.3;
    let k1_z = 400.0;
    let h_bot = 100.0;
    let spec_aniso = MultilayerThermalSpec {
        grid: grid4,
        layers: vec![
            ThermalLayer {
                thickness: Length::from_base(t0),
                k_in_plane: ThermalConductivity::from_base(1.0),
                k_through_plane: ThermalConductivity::from_base(k0_z),
            },
            ThermalLayer {
                thickness: Length::from_base(t1),
                k_in_plane: ThermalConductivity::from_base(400.0),
                k_through_plane: ThermalConductivity::from_base(k1_z),
            },
        ],
        ambient: ThermodynamicTemperature::from_base(300.0),
        h_bottom: HeatTransferCoefficient::from_base(h_bot),
        h_top: HeatTransferCoefficient::from_base(0.0),
        edge_dirichlet: false,
        edge_convection: None,
    };
    let q_cell = 0.010;
    let mut src4 = vec![Power::default(); 32];
    src4[16..32].fill(Power::from_base(q_cell));
    let cg_field = solve_multilayer_3d_cg(
        &spec_aniso,
        &src4,
        &[],
        &[],
        SolveOptions {
            max_sweeps: 200,
            ..Default::default()
        },
    )
    .unwrap();
    let area = 1e-6;
    let r_0_amb = 0.5 * t0 / (k0_z * area) + 1.0 / (h_bot * area);
    let r_1_0 = 0.5 * t1 / (k1_z * area) + 0.5 * t0 / (k0_z * area);
    let dt1_exact = q_cell * (r_0_amb + r_1_0);
    let dt1_cg = cg_field.at(2, 2, 1).unwrap().into_base();
    assert!(
        (dt1_cg - dt1_exact).abs() / dt1_exact < 1e-9,
        "CG dt1={dt1_cg} exact={dt1_exact}"
    );
}

#[test]
fn pareto_board_cooptimization_returns_nondominated_front_and_supports_static_audit() {
    use electra_board::{
        audit::AuditPolicy,
        board::{Board, LayerId, NetClassKind},
        geom::Point,
        place::{
            AnnealParams, Axis, Component, FootprintDef, PadDef, PlaceConfig, PlaceWeights,
            Placement, Role, Rot,
        },
        rules::DesignRules,
    };
    use electra_board_field::pipeline::{CoOpt, cooptimize_pareto, cooptimize_pareto_with_audit};

    let spec = GridSpec::cover(Nm::from_mm(30.0), Nm::from_mm(20.0), Nm::from_mm(1.0), 2).unwrap();
    let mut tmpl = Board::new(spec);
    let n0 = tmpl.add_net("N0", NetClassKind::Signal);
    let n1 = tmpl.add_net("N1", NetClassKind::Signal);

    let fp = FootprintDef::new(
        "IC",
        (Nm::from_mm(3.0), Nm::from_mm(3.0)),
        Role::ActiveIc,
        vec![
            PadDef {
                offset: Point::new(-Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.8), Nm::from_mm(0.8)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.8), Nm::from_mm(0.8)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
        ],
    );
    let lib = vec![fp];
    let mk = |a, b, x, y, refdes: &str| Component {
        fp: 0,
        nets: vec![Some(a), Some(b)],
        refdes: refdes.into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(x), Nm::from_mm(y)),
            rot: Rot::R0,
        },
        ..Default::default()
    };
    let comps = vec![
        mk(n0, n1, 6.0, 6.0, "U1"),
        mk(n1, n0, 18.0, 6.0, "U2"),
        mk(n0, n1, 12.0, 14.0, "U3"),
    ];

    let cfg = CoOpt {
        rounds: 1,
        patience: 1,
        place: PlaceConfig {
            board: (Nm::from_mm(30.0), Nm::from_mm(20.0)),
            margin: Nm::from_mm(1.0),
            thermal_spacing: Nm::from_mm(5.0),
            courtyard_clearance: Nm::from_mm(0.5),
            weights: PlaceWeights::default(),
            isolation_axis: Axis::X,
        },
        anneal: AnnealParams {
            steps: 500,
            ..Default::default()
        },
        emi_weight: 0.0,
        ..Default::default()
    };

    let sizes = [
        (Nm::from_mm(26.0), Nm::from_mm(20.0)),
        (Nm::from_mm(36.0), Nm::from_mm(26.0)),
    ];
    let layers = [2usize];
    let thermal_weights = [0.0_f64, 2.0_f64];

    let front = cooptimize_pareto(
        &tmpl,
        &comps,
        &lib,
        &DesignRules::holohv(),
        &cfg,
        &sizes,
        &layers,
        &thermal_weights,
    );
    assert!(!front.is_empty(), "Pareto front must be non-empty");
    for c in &front {
        assert!(c.area.into_base() > 0.0);
        assert!(c.peak_temp_rise.into_base() > 0.0);
        assert!(c.wirelength.into_base() >= 0.0);
        assert!(c.risk_score.is_finite());
    }
    // Verify strict non-dominance across every pair on the Pareto front!
    for (i, a) in front.iter().enumerate() {
        let oa = [
            a.area.into_base(),
            a.peak_temp_rise.into_base(),
            a.risk_score,
            a.wirelength.into_base(),
        ];
        for (j, b) in front.iter().enumerate() {
            if i == j {
                continue;
            }
            let ob = [
                b.area.into_base(),
                b.peak_temp_rise.into_base(),
                b.risk_score,
                b.wirelength.into_base(),
            ];
            let a_dom_b = oa.iter().zip(ob).all(|(&x, y)| x <= y + 1e-12)
                && oa.iter().zip(ob).any(|(&x, y)| x + 1e-12 < y);
            assert!(
                !a_dom_b,
                "candidate {i} dominated candidate {j} on returned Pareto front: {oa:?} vs {ob:?}"
            );
        }
    }

    // Verify static-dispatch `cooptimize_pareto_with_audit` invokes custom domain overlay!
    struct AddRisk(f64);
    impl electra_board_field::pipeline::DomainAudit for AddRisk {
        fn overlay(
            &self,
            _board: &Board<GridSpec>,
            _comps: &[Component],
            _lib: &[FootprintDef],
            _rules: &DesignRules,
            report: &mut electra_board::audit::FaultReport,
        ) {
            report.risk_score += self.0;
        }
    }
    let front_audited = cooptimize_pareto_with_audit(
        &tmpl,
        &comps,
        &lib,
        &DesignRules::holohv(),
        &cfg,
        &AuditPolicy::default(),
        &AddRisk(1.5),
        &sizes[..1],
        &layers,
        &[0.0],
    );
    assert_eq!(front_audited.len(), 1);
    assert!(front_audited[0].risk_score >= 1.5);
}
